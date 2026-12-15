/*
 * dsolve_linsys.c — DSolve`LinearFirstOrderSystem + shared fundamental-matrix
 *                   machinery (declared in dsolve_linsys.h).
 *
 * Solves a first-order linear system with constant coefficients
 *     Y' == A Y + b(x),   A an n x n constant matrix,
 * for ANY constant A (diagonalizable OR defective) via the fundamental matrix
 * Phi(x) = e^{Ax}, assembled from the Jordan decomposition A = S J S^{-1}:
 *
 *     e^{Jx} = e^{Dx} e^{Nx},   J = D + N  (D diagonal eigenvalues,
 *                                           N strictly-upper nilpotent),
 *     e^{Dx} = DiagonalMatrix[Exp[lambda_i x]],
 *     e^{Nx} = sum_{m<n} N^m x^m / m!      (finite: N is nilpotent, N^n == 0),
 *     Phi    = S e^{Jx} S^{-1}.
 *
 * D and N commute (each Jordan block is scalar on its diagonal), so the split is
 * exact.  The homogeneous solution is Y = Phi . {C[1],...,C[n]}; a forcing b(x)
 * is added by variation of parameters, Y = Phi . (C + Integrate[Phi^{-1} b, x]),
 * which subsumes the older -A^{-1} b particular and stays valid when A is
 * singular.  Each body is realified/tidied by
 * Simplify[ComplexExpand[.]] //. (Cosh[a]+Sinh[a] -> E^a): complex eigenvalues
 * collapse to e^{alpha x} Cos/Sin[beta x], and the Cosh/Sinh form Simplify
 * introduces for a repeated real eigenvalue is folded back to E^{lambda x}.
 *
 * Symbolic MatrixExp is currently inert, so Phi is built from Jordan directly.
 *
 * The extraction (Y' == A Y + b), the matrix exponential e^{Mt}, the realifier,
 * and the "Phi . (C + VoP)" assembler are exposed via dsolve_linsys.h so the
 * variable-coefficient sibling (dsolve_linsys_varcoeff.c) reuses them: for a
 * scalar-factor system Y' == f(x) B Y the change of variable t = Integrate[f, x]
 * turns it into dY/dt == B Y, so Phi = e^{B Integrate[f,x]} is exactly this same
 * assembler with `t` = the antiderivative instead of the bare symbol x.
 */
#include "dsolve_linsys.h"
#include "dsolve_common.h"
#include "../core.h"          /* leaf_count_internal */
#include "../sym_names.h"
#include "../eval.h"
#include "../parse.h"
#include "../sym_intern.h"
#include "../symtab.h"
#include "../attr.h"
#include "../common.h"
#include "../internal.h"
#include <stdlib.h>
#include <stdio.h>
#include "checked_alloc.h"   /* mth_x*alloc: internal buffers never NULL */

static Expr* ev(const char* head, Expr* a) { return eval_and_free(ds_call1(head, a)); }
static Expr* mul(Expr* a, Expr* b) { return eval_and_free(ds_call2(SYM_Times, a, b)); }
static Expr* add(Expr* a, Expr* b) { return eval_and_free(ds_call2(SYM_Plus, a, b)); }

/* True for a plain rational eigenvalue (Integer / big integer / Rational).  Such
 * an eigenvalue is left concrete in the variation-of-parameters integral so the
 * integrator still resolves genuine resonance (a forcing exponent equal to the
 * eigenvalue).  A NON-rational eigenvalue (radical, Root, Complex, symbolic
 * parameter) is instead abstracted to a fresh symbol before the integral — see
 * the forcing branch of dsolve_linsys_assemble for why (Integrate rationalises a
 * 1/lambda^k coefficient into a hundreds-of-digit integer and spins on it), and
 * why the abstraction is resonance-safe (an irrational/complex eigenvalue cannot
 * equal a rational/integer forcing exponent). */
static bool linsys_is_rational_scalar(const Expr* e) {
    if (!e) return false;
    if (expr_is_integer_like(e)) return true;
    return head_is((Expr*)e, SYM_Rational);
}

/* The rewrite rule  Cosh[a_] + Sinh[a_] :> E^a  (RuleDelayed), used to fold the
 * hyperbolic form Simplify prefers for a real repeated eigenvalue back to a
 * plain exponential without disturbing genuine Cos/Sin from complex spectra. */
static Expr* cosh_sinh_rule(void) {
    Expr* blank1 = expr_new_function(expr_new_symbol(SYM_Blank), NULL, 0);
    Expr* blank2 = expr_new_function(expr_new_symbol(SYM_Blank), NULL, 0);
    Expr* pa1 = expr_new_function(expr_new_symbol(SYM_Pattern),
                    (Expr*[]){ expr_new_symbol("a"), blank1 }, 2);
    Expr* pa2 = expr_new_function(expr_new_symbol(SYM_Pattern),
                    (Expr*[]){ expr_new_symbol("a"), blank2 }, 2);
    Expr* lhs = expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){
                    expr_new_function(expr_new_symbol(SYM_Cosh), (Expr*[]){ pa1 }, 1),
                    expr_new_function(expr_new_symbol(SYM_Sinh), (Expr*[]){ pa2 }, 1) }, 2);
    Expr* rhs = expr_new_function(expr_new_symbol(SYM_Power),
                    (Expr*[]){ expr_new_symbol(SYM_E), expr_new_symbol("a") }, 2);
    return expr_new_function(expr_new_symbol(SYM_RuleDelayed), (Expr*[]){ lhs, rhs }, 2);
}

/* True iff `e` contains the imaginary unit (a Complex[...] node) anywhere. */
static bool expr_contains_complex(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_is((Expr*)e, SYM_Complex)) return true;
    if (expr_contains_complex(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (expr_contains_complex(e->data.function.args[i])) return true;
    return false;
}

/* Node count, capped: returns >= limit as soon as the budget is exceeded. */
static long linsys_node_count(const Expr* e, long limit) {
    if (!e || limit <= 0) return 0;
    long c = 1;
    if (e->type == EXPR_FUNCTION) {
        c += linsys_node_count(e->data.function.head, limit - c);
        for (size_t i = 0; i < e->data.function.arg_count && c < limit; i++)
            c += linsys_node_count(e->data.function.args[i], limit - c);
    }
    return c;
}

/* Set *has_exp / *has_trig if the body carries an exponential (E^…) resp. a
 * circular/hyperbolic function.  A body with BOTH — the mixed real+imaginary
 * spectrum of an augmented higher-order system, e.g. E^{2t} together with
 * Cos[2t] — is exactly the case where a full Simplify's Together spins trying
 * to put them over a common denominator. */
static void linsys_body_kind(const Expr* e, bool* has_exp, bool* has_trig) {
    if (!e || e->type != EXPR_FUNCTION) return;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL) {
        const char* n = h->data.symbol.name;
        if (n == SYM_Power && e->data.function.arg_count == 2) {
            const Expr* base = e->data.function.args[0];
            if (base->type == EXPR_SYMBOL && base->data.symbol.name == SYM_E)
                *has_exp = true;
        } else if (n == SYM_Cos || n == SYM_Sin ||
                   n == SYM_Cosh || n == SYM_Sinh) {
            *has_trig = true;
        }
    }
    linsys_body_kind(h, has_exp, has_trig);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        linsys_body_kind(e->data.function.args[i], has_exp, has_trig);
}

/* Realify + tidy a solution body; consumes `body`, returns owned.
 * ComplexExpand is applied ONLY when the body actually carries the imaginary unit
 * (a complex spectrum needing e^{a+ib x} -> e^{ax}Cos/Sin[bx]).  On an already-real
 * body it is skipped: ComplexExpand assumes real-but-possibly-negative variables and
 * would gratuitously split Log[x] -> Log[Abs[x]] + I Arg[x] (which arises in the
 * variable-coefficient forcing integral, e.g. Integrate[x^{-1}, x] = Log[x]).
 *
 * The final canonicalisation is content-adaptive: a body with NO exponential (a
 * pure polynomial/rational body — trivial or nilpotent-only spectrum) gets the
 * pretty full Simplify; any body carrying an exponential — OR a LARGE body from a
 * state-augmented higher-order system — gets Expand instead.  Two reasons Simplify
 * is unsafe on an exponential body: (1) a large body spends tens of seconds in
 * Together/simp_search for no correctness gain; (2) more seriously, `Simplify` of a
 * SUM of real exponentials with WIDELY-SEPARATED decay rates hangs — its zero-test
 * numericises e^{-10 t} against e^{-100 t}, whose catastrophic dynamic range drives
 * the precision ladder to its ceiling (Simplify[Exp[-10 t] + Exp[-100 t]] does not
 * return).  A 2x2 as ordinary as x'=-50x+20y, y'=100x-60y (eigenvalues -10,-100)
 * hits exactly this, so an exponential body must never reach Simplify here.  Expand
 * yields a correct (if less combined) form and the result is back-substitution-
 * verified regardless; ComplexExpand already cancels the imaginary unit. */
#define LINSYS_TIDY_SIMPLIFY_LIMIT 180
Expr* dsolve_linsys_tidy(Expr* body) {
    Expr* ce   = expr_contains_complex(body)
                     ? eval_and_free(ds_call1("ComplexExpand", body)) : body;
    bool has_exp = false, has_trig = false;
    linsys_body_kind(ce, &has_exp, &has_trig);
    bool heavy = has_exp ||
                 linsys_node_count(ce, LINSYS_TIDY_SIMPLIFY_LIMIT) >= LINSYS_TIDY_SIMPLIFY_LIMIT;
    Expr* si   = eval_and_free(ds_call1(heavy ? "Expand" : "Simplify", ce));
    Expr* rule = cosh_sinh_rule();
    return eval_and_free(internal_replace_repeated((Expr*[]){ si, rule }, 2));
}

/* e^{M t} for M = S J S^{-1}, given the Jordan factors S (change of basis) and
 * J (Jordan form, upper-triangular with the eigenvalues on the diagonal).
 * S, J, t are borrowed; the returned n x n matrix (List of Lists) is owned. */
Expr* dsolve_linsys_matexp(Expr* S, Expr* J, Expr* t, size_t n) {
    /* e^{Dt} (diagonal Exp[J_ii t]) and N = J with the diagonal zeroed */
    Expr** drows = mth_xmalloc(n * sizeof(Expr*));
    Expr** nrows = mth_xmalloc(n * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) {
        Expr** dcol = mth_xmalloc(n * sizeof(Expr*));
        Expr** ncol = mth_xmalloc(n * sizeof(Expr*));
        Expr* Ji = J->data.function.args[i];
        for (size_t j = 0; j < n; j++) {
            Expr* Jij = Ji->data.function.args[j];
            if (i == j) {
                dcol[j] = ev("Exp", mul(expr_copy(Jij), expr_copy(t)));
                ncol[j] = expr_new_integer(0);
            } else {
                dcol[j] = expr_new_integer(0);
                ncol[j] = expr_copy(Jij);
            }
        }
        drows[i] = expr_new_function(expr_new_symbol(SYM_List), dcol, n); free(dcol);
        nrows[i] = expr_new_function(expr_new_symbol(SYM_List), ncol, n); free(ncol);
    }
    Expr* eD   = expr_new_function(expr_new_symbol(SYM_List), drows, n); free(drows);
    Expr* Nmat = expr_new_function(expr_new_symbol(SYM_List), nrows, n); free(nrows);

    /* e^{Nt} = sum_{m=0}^{n-1} MatrixPower[N,m] t^m / m!  (finite, N nilpotent) */
    Expr* eN = NULL;
    long fact = 1;                                /* fact == m! at loop head */
    for (size_t m = 0; m < n; m++) {
        if (m >= 2) fact *= (long)m;
        Expr* Npow = eval_and_free(ds_call2("MatrixPower",
                         expr_copy(Nmat), expr_new_integer((long)m)));
        Expr* scal = mul(expr_new_function(expr_new_symbol(SYM_Power),
                             (Expr*[]){ expr_copy(t), expr_new_integer((long)m) }, 2),
                         expr_new_function(expr_new_symbol(SYM_Power),
                             (Expr*[]){ expr_new_integer(fact), expr_new_integer(-1) }, 2));
        Expr* term = mul(scal, Npow);
        eN = eN ? add(eN, term) : term;
    }
    expr_free(Nmat);

    Expr* eJt  = eval_and_free(ds_call2(SYM_Dot, eD, eN));
    Expr* SeJt = eval_and_free(ds_call2(SYM_Dot, expr_copy(S), eJt));
    return eval_and_free(ds_call2(SYM_Dot, SeJt,
                             eval_and_free(ds_call1("Inverse", expr_copy(S)))));
}

/* Extract Y' == A Y + b from the parsed square system.  See dsolve_linsys.h. */
/* Fallback extractor for a COUPLED leading form: an equation may carry more than
 * one leading derivative (e.g. `2 y1' + y2' - ... == f`), so the "one derivative
 * per equation" solve in dsolve_linsys_extract_Ab below declines.  Build the full
 * n x n leading matrix L (L[e][j] = d(eq_e)/d(y_j')) and the constant part c
 * (eq_e with every y'=0); the derivative vector is y' == LinearSolve[L, -c], which
 * reproduces the per-equation 1/coeff division when L is diagonal and additionally
 * handles a non-diagonal L.  Declines a singular L (a differential-algebraic
 * leading form) and, via the same A = dY'/dY linearity gate, a nonlinear system.
 * Only reached when the per-equation path failed, so it can only ADD solutions.
 * A may depend on x (a variable leading coeff); the constant-A decision stays the
 * caller's, exactly as for the per-equation path. */
static bool linsys_extract_Ab_coupled(DSolveProblem* P, Expr** Aout, Expr** bout, bool* b_zero_out) {
    size_t n = P->nfun;
    const char* xvar = P->ind_names[0];
    if (P->neq != n) return false;
    for (size_t i = 0; i < n; i++) if (P->max_order[i] != 1) return false;

    const char** Dn = mth_xmalloc(n * sizeof(char*));
    const char** Yn = mth_xmalloc(n * sizeof(char*));
    for (size_t j = 0; j < n; j++) {
        char b1[40], b2[40];
        snprintf(b1, sizeof(b1), "DSolve`sysD%zu", j); Dn[j] = intern_symbol(b1);
        snprintf(b2, sizeof(b2), "DSolve`sysY%zu", j); Yn[j] = intern_symbol(b2);
    }
    Expr** ralg = mth_xmalloc(n * sizeof(Expr*));
    for (size_t e = 0; e < n; e++) {
        Expr* r = expr_copy(P->eq_residuals[e]);
        for (size_t j = 0; j < n; j++)
            r = ds_subst(r, ds_make_funcapp(P->fun_names[j], 1, xvar), expr_new_symbol(Dn[j]));
        for (size_t j = 0; j < n; j++)
            r = ds_subst(r, ds_make_funcapp(P->fun_names[j], 0, xvar), expr_new_symbol(Yn[j]));
        ralg[e] = r;
    }

    bool ok = true;
    Expr** Lrows = mth_xmalloc(n * sizeof(Expr*));   /* leading-matrix rows   */
    Expr** cneg  = mth_xmalloc(n * sizeof(Expr*));   /* -(eq|_{y'=0}) column  */
    for (size_t e = 0; e < n; e++) { Lrows[e] = NULL; cneg[e] = NULL; }
    for (size_t e = 0; e < n && ok; e++) {
        Expr** cols = mth_xmalloc(n * sizeof(Expr*));
        for (size_t j = 0; j < n; j++) {
            Expr* d = ds_d(expr_copy(ralg[e]), expr_new_symbol(Dn[j]));   /* coeff of y_j' */
            /* linear in the derivatives (coeff free of every y_k') and in the
             * dependent vars (coeff free of every y_k) */
            for (size_t k = 0; k < n; k++) if (!ds_free_of(d, Dn[k])) ok = false;
            for (size_t k = 0; k < n; k++) if (!ds_free_of(d, Yn[k])) ok = false;
            cols[j] = d;
        }
        Lrows[e] = expr_new_function(expr_new_symbol(SYM_List), cols, n);   /* adopts cols */
        free(cols);
        Expr* r0 = expr_copy(ralg[e]);
        for (size_t j = 0; j < n; j++) r0 = ds_subst(r0, expr_new_symbol(Dn[j]), expr_new_integer(0));
        cneg[e] = eval_and_free(ds_call2(SYM_Times, expr_new_integer(-1), r0));
    }
    for (size_t e = 0; e < n; e++) expr_free(ralg[e]);
    free(ralg);

    Expr* Amat = NULL; Expr* bvec = NULL; bool b_zero = true;
    if (ok) {
        Expr* Lmat = expr_new_function(expr_new_symbol(SYM_List), Lrows, n);  /* adopts Lrows[] */
        Expr* cvec = expr_new_function(expr_new_symbol(SYM_List), cneg, n);   /* adopts cneg[]  */
        free(Lrows); free(cneg); Lrows = NULL; cneg = NULL;
        Expr* det = eval_and_free(ds_call1("Det", expr_copy(Lmat)));
        if (ds_is_zero(det)) ok = false;    /* singular leading matrix -> DAE, decline */
        expr_free(det);
        Expr* Dvec = ok ? ds_delist(eval_and_free(ds_call2("LinearSolve",
                              expr_copy(Lmat), expr_copy(cvec)))) : NULL;
        expr_free(Lmat); expr_free(cvec);
        if (!Dvec || !head_is(Dvec, SYM_List)
            || Dvec->data.function.arg_count != n) { ok = false; if (Dvec) expr_free(Dvec); Dvec = NULL; }
        if (Dvec) {
            Expr** rows = mth_xmalloc(n * sizeof(Expr*));
            Expr** bs   = mth_xmalloc(n * sizeof(Expr*));
            for (size_t i = 0; i < n; i++) {
                Expr* Di = Dvec->data.function.args[i];     /* y_i' as a function of Y (and x) */
                Expr** cols = mth_xmalloc(n * sizeof(Expr*));
                for (size_t j = 0; j < n; j++) cols[j] = ds_d(expr_copy(Di), expr_new_symbol(Yn[j]));
                rows[i] = expr_new_function(expr_new_symbol(SYM_List), cols, n);
                free(cols);
                Expr* bi = expr_copy(Di);
                for (size_t j = 0; j < n; j++) bi = ds_subst(bi, expr_new_symbol(Yn[j]), expr_new_integer(0));
                if (!ds_is_zero(bi)) b_zero = false;
                bs[i] = bi;
            }
            Amat = expr_new_function(expr_new_symbol(SYM_List), rows, n); free(rows);
            bvec = expr_new_function(expr_new_symbol(SYM_List), bs, n); free(bs);
            expr_free(Dvec);
        }
    }
    if (Lrows) { for (size_t e = 0; e < n; e++) if (Lrows[e]) expr_free(Lrows[e]); free(Lrows); }
    if (cneg)  { for (size_t e = 0; e < n; e++) if (cneg[e])  expr_free(cneg[e]);  free(cneg);  }
    /* linearity gate: A = dY'/dY free of every Y_j */
    if (ok && Amat)
        for (size_t j = 0; j < n && ok; j++)
            if (!ds_free_of(Amat, Yn[j])) ok = false;
    free(Dn); free(Yn);
    if (!ok) { if (Amat) expr_free(Amat); if (bvec) expr_free(bvec); return false; }
    *Aout = Amat; *bout = bvec; *b_zero_out = b_zero;
    return true;
}

bool dsolve_linsys_extract_Ab(DSolveProblem* P, Expr** Aout, Expr** bout, bool* b_zero_out) {
    size_t n = P->nfun;
    const char* xvar = P->ind_names[0];
    if (P->neq != n) return false;
    for (size_t i = 0; i < n; i++) if (P->max_order[i] != 1) return false;

    /* algebraic residuals: y_j'[x] -> Dsym[j], y_j[x] -> Ysym[j] */
    const char** Dn = mth_xmalloc(n * sizeof(char*));
    const char** Yn = mth_xmalloc(n * sizeof(char*));
    for (size_t j = 0; j < n; j++) {
        char b1[40], b2[40];
        snprintf(b1, sizeof(b1), "DSolve`sysD%zu", j); Dn[j] = intern_symbol(b1);
        snprintf(b2, sizeof(b2), "DSolve`sysY%zu", j); Yn[j] = intern_symbol(b2);
    }
    Expr** ralg = mth_xmalloc(n * sizeof(Expr*));
    for (size_t e = 0; e < n; e++) {
        Expr* r = expr_copy(P->eq_residuals[e]);
        for (size_t j = 0; j < n; j++)
            r = ds_subst(r, ds_make_funcapp(P->fun_names[j], 1, xvar), expr_new_symbol(Dn[j]));
        for (size_t j = 0; j < n; j++)
            r = ds_subst(r, ds_make_funcapp(P->fun_names[j], 0, xvar), expr_new_symbol(Yn[j]));
        ralg[e] = r;
    }

    /* solve each equation for its (unique) leading derivative -> RHS[k] */
    Expr** RHS = mth_xcalloc(n, sizeof(Expr*));
    bool ok = true;
    for (size_t e = 0; e < n && ok; e++) {
        long lead = -1;
        Expr* coeff = NULL;
        for (size_t j = 0; j < n; j++) {
            Expr* d = ds_d(expr_copy(ralg[e]), expr_new_symbol(Dn[j]));
            if (!ds_is_zero(d)) {
                if (lead >= 0) { ok = false; }            /* two derivatives in one eqn */
                lead = (long)j; if (coeff) expr_free(coeff); coeff = d;
            } else expr_free(d);
        }
        /* The leading-derivative coefficient may depend on the independent
         * variable (e.g. `t x' + y == 0`): dividing through gives a VARIABLE A,
         * which the caller then routes — constant A to LinearFirstOrderSystem,
         * f(x)·B scalar-factor A to LinearSystemVarCoeff.  It must, however, be
         * free of the dependent variables (linearity). */
        if (!ok || lead < 0) { if (coeff) expr_free(coeff); ok = false; break; }
        for (size_t j = 0; j < n; j++) if (!ds_free_of(coeff, Yn[j])) ok = false;
        if (RHS[lead]) ok = false;                        /* two eqns for same function */
        if (!ok) { expr_free(coeff); break; }
        /* RHS_lead = -(ralg|_{all D=0}) / coeff */
        Expr* r0 = expr_copy(ralg[e]);
        for (size_t j = 0; j < n; j++) r0 = ds_subst(r0, expr_new_symbol(Dn[j]), expr_new_integer(0));
        RHS[lead] = eval_and_free(ds_call2(SYM_Times, expr_new_integer(-1),
                        ds_call2(SYM_Times, r0,
                            expr_new_function(expr_new_symbol(SYM_Power),
                                (Expr*[]){ coeff, expr_new_integer(-1) }, 2))));
    }
    for (size_t e = 0; e < n; e++) expr_free(ralg[e]);
    free(ralg);
    for (size_t k = 0; k < n && ok; k++) if (!RHS[k]) ok = false;

    /* A[i][j] = dRHS_i/dY_j, b[i] = RHS_i|_{Y=0}.  NB: no x-dependence guard here —
     * A/b may depend on x; the constant-A decision is the caller's. */
    Expr* Amat = NULL; Expr* bvec = NULL; bool b_zero = true;
    if (ok) {
        Expr** rows = mth_xmalloc(n * sizeof(Expr*));
        Expr** bs = mth_xmalloc(n * sizeof(Expr*));
        for (size_t i = 0; i < n; i++) {
            Expr** cols = mth_xmalloc(n * sizeof(Expr*));
            for (size_t j = 0; j < n; j++)
                cols[j] = ds_d(expr_copy(RHS[i]), expr_new_symbol(Yn[j]));
            rows[i] = expr_new_function(expr_new_symbol(SYM_List), cols, n);
            free(cols);
            Expr* bi = expr_copy(RHS[i]);
            for (size_t j = 0; j < n; j++) bi = ds_subst(bi, expr_new_symbol(Yn[j]), expr_new_integer(0));
            if (!ds_is_zero(bi)) b_zero = false;
            bs[i] = bi;
        }
        Amat = expr_new_function(expr_new_symbol(SYM_List), rows, n); free(rows);
        bvec = expr_new_function(expr_new_symbol(SYM_List), bs, n); free(bs);
    }
    /* Linearity gate: A = dRHS/dY must be free of every Y_j, else the system is
     * nonlinear and neither the constant-A nor scalar-factor linear solver
     * applies — building e^{A x} of a Y-dependent matrix diverges (the
     * x'=y, y'=y^2/x family hung here).  Decline so the cascade moves on. */
    if (ok && Amat)
        for (size_t j = 0; j < n && ok; j++)
            if (!ds_free_of(Amat, Yn[j])) ok = false;
    for (size_t k = 0; k < n; k++) if (RHS[k]) expr_free(RHS[k]);
    free(RHS); free(Dn); free(Yn);

    if (!ok) {
        if (Amat) expr_free(Amat);
        if (bvec) expr_free(bvec);
        /* The per-equation solve declined (most often a coupled leading form:
         * two y' in one equation).  Try the full leading-matrix LinearSolve. */
        return linsys_extract_Ab_coupled(P, Aout, bout, b_zero_out);
    }
    *Aout = Amat; *bout = bvec; *b_zero_out = b_zero;
    return true;
}

/* Second-pass mode (dsolve_linsys_solve_trig): rewrite a complex-exponential VoP
 * integrand to real trig when that is a genuine cancellation, and carry Log-bearing
 * antiderivatives past the ComplexExpand tidy.  OFF on the first pass, so every
 * system the original assembly closes keeps its exact answer -- the trig form of a
 * Csc/Sec forcing gives Log[1 + Tan^2] antiderivatives whose residual the system
 * verify cannot discharge in time (§2.2.15-1439 closes only in exponential form),
 * while for (E^(-I t) + E^(I t))/2 Sec[t] == 1 it is the exponential form that fails
 * (§2.2.46-4550/4575).  `fired` records whether the rewrite ever applied, so the
 * second pass declines instead of repeating the first. */
static bool g_ls_trig_pass  = false;
static bool g_ls_trig_fired = false;

/* Y = tidy( e^{M t} . (C + Integrate[e^{-M t} b, x]) ).  See dsolve_linsys.h. */
static Expr** linsys_assemble_exact(Expr* M, Expr* t, const char* xvar,
                                    Expr* b, bool b_zero, size_t n);

/* INEXACT data: JordanDecomposition of a decimal matrix cannot tell a double
 * eigenvalue 2.0 (computed as 2 +- 1e-8) from two simple ones, so the defect is
 * missed and the answer is huge cancelling terms (or identically 0).  Solve the
 * Rationalize'd system exactly and numericise the result, as the exact input
 * would be solved.  Falls back to the plain path when rationalising leaves
 * inexact literals (no nearby simple rational). */
Expr** dsolve_linsys_assemble(Expr* M, Expr* t, const char* xvar,
                              Expr* b, bool b_zero, size_t n) {
    if (dsolve_has_inexact(M) || (b && dsolve_has_inexact(b))) {
        Expr* Mr = eval_and_free(ds_call1("Rationalize", expr_copy(M)));
        Expr* br = b ? eval_and_free(ds_call1("Rationalize", expr_copy(b))) : NULL;
        bool still = dsolve_has_inexact(Mr) || (br && dsolve_has_inexact(br));
        Expr** Y = still ? NULL
                         : linsys_assemble_exact(Mr, t, xvar, br, b_zero, n);
        expr_free(Mr);
        if (br) expr_free(br);
        if (Y) {
            for (size_t i = 0; i < n; i++)
                if (Y[i]) {
                    /* N turns E into 2.71828...; fold it back so the answer reads
                     * E^(2.0 t) like the other decimal paths. */
                    Y[i] = eval_and_free(ds_call1("N", Y[i]));
                    Expr* fold = parse_expression(
                        "Power[bb_Real, uu_] /; bb == 2.718281828459045 :> E^uu");
                    if (fold) Y[i] = eval_and_free(ds_call2("ReplaceAll", Y[i], fold));
                }
            return Y;
        }
    }
    return linsys_assemble_exact(M, t, xvar, b, b_zero, n);
}

static Expr** linsys_assemble_exact(Expr* M, Expr* t, const char* xvar,
                                    Expr* b, bool b_zero, size_t n) {
    Expr** Y = NULL;
    Expr* jd = ds_delist(eval_and_free(ds_call1("JordanDecomposition", expr_copy(M))));
    if (head_is(jd, SYM_List) && jd->data.function.arg_count == 2) {
        Expr* S = jd->data.function.args[0];
        Expr* J = jd->data.function.args[1];
        bool shape = head_is(S, SYM_List) && head_is(J, SYM_List)
            && S->data.function.arg_count == n && J->data.function.arg_count == n;
        for (size_t i = 0; shape && i < n; i++)
            if (!head_is(J->data.function.args[i], SYM_List)
                || J->data.function.args[i]->data.function.arg_count != n) shape = false;
        if (shape) {
            Expr* Phi = dsolve_linsys_matexp(S, J, t, n);

            /* rhs = {C[1..n]} (+ variation of parameters if forced) */
            Expr** rc = mth_xmalloc(n * sizeof(Expr*));
            for (size_t i = 0; i < n; i++) rc[i] = ds_const((int)i + 1);
            /* Real (I-free) Log-bearing antiderivatives ride through the Dot + tidy as opaque
             * placeholders and are substituted back after it: the tidy's
             * ComplexExpand assumes every symbol real but splits a Log of a
             * possibly-negative argument, turning -Integrate[Tan[t]] == Log[Cos[t]]
             * into 1/2 Log[Cos[t]^2] + I Arg[Cos[t]] -- equal, and unreadable.  Log-free
             * antiderivatives (polynomial / exponential / trig) still go through the
             * tidy, so every previously-closing system keeps its exact form. */
            Expr** anti_real = mth_xcalloc(n, sizeof(Expr*));
            const char** anti_sym = mth_xcalloc(n, sizeof(char*));
            bool force_ok = true;
            if (!b_zero) {
                /* Abstract every NON-rational eigenvalue on J's diagonal to a
                 * fresh symbol before the variation-of-parameters integral.  An
                 * irrational/algebraic eigenvalue lambda makes ds_integrate
                 * rationalise the 1/lambda^k coefficient of Integrate[E^{-lambda x}
                 * x^m, x] into a hundreds-of-digit integer and spin for many
                 * seconds per term (Sqrt[89] in system 2.2.10-924 blew past 90 s);
                 * a fresh symbol integrates in closed form instantly and the true
                 * eigenvalue is substituted back afterwards.  Rational eigenvalues
                 * stay concrete so genuine resonance is still handled by the
                 * integrator — and an irrational/complex eigenvalue can never equal
                 * a rational/integer forcing exponent, so abstracting it is
                 * resonance-safe.  PhiInv uses the abstracted diagonal (Jsym); Phi
                 * keeps the real eigenvalues, and the two meet only in Dot/Expand. */
                Expr* Jsym = expr_copy(J);
                const char** evn = mth_xmalloc(n * sizeof(char*));
                Expr** evval = mth_xmalloc(n * sizeof(Expr*));
                size_t nev = 0;
                for (size_t i = 0; i < n; i++) {
                    Expr* Jii = Jsym->data.function.args[i]->data.function.args[i];
                    /* Abstract only REAL-irrational eigenvalues (radicals/Root).  A
                     * complex eigenvalue a+ib is left concrete: it does not drive the
                     * 1/lambda^k rationalisation blow-up (its e^{a x}Cos/Sin[b x] real
                     * form is handled by the existing ComplexExpand path), and
                     * abstracting it would needlessly route the integrand through the
                     * expensive Simplify below — which times out on a 4x4 forced
                     * system such as 2.2.10-927 (spectrum {2, -1+-I, 0}). */
                    if (!linsys_is_rational_scalar(Jii) && !expr_contains_complex(Jii)) {
                        char nm[48];
                        snprintf(nm, sizeof(nm), "DSolve`sysEv%zu", i);
                        evn[nev]   = intern_symbol(nm);
                        evval[nev] = expr_copy(Jii);
                        expr_free(Jii);
                        Jsym->data.function.args[i]->data.function.args[i] =
                            expr_new_symbol(evn[nev]);
                        nev++;
                    }
                }
                Expr* negt   = mul(expr_new_integer(-1), expr_copy(t));
                Expr* PhiInv = dsolve_linsys_matexp(S, Jsym, negt, n);
                expr_free(negt);
                Expr* integ  = ds_delist(eval_and_free(
                                   ds_call2(SYM_Dot, PhiInv, expr_copy(b))));
                if (head_is(integ, SYM_List) && integ->data.function.arg_count == n) {
                    for (size_t i = 0; i < n && force_ok; i++) {
                        /* Expand the variation-of-parameters integrand first: the
                         * e^{-Mt} b component is a Together'd product of the
                         * fundamental exponentials/trigs with the forcing, and
                         * Expand distributes it into a sum that Integrate's
                         * linearity pass integrates term-by-term (fast) instead
                         * of routing the whole product through a slow substitution
                         * search — the forced-augmented-system slowdown. */
                        Expr* ig = eval_and_free(ds_call1("Expand",
                                       expr_copy(integ->data.function.args[i])));
                        /* When eigenvalues were abstracted (nev>0) the fundamental
                         * matrix carries the eigenvectors' algebraic-number entries
                         * as UN-reduced nested fractions (e.g. Sqrt[89] over
                         * (3/2+Sqrt[89]/2)(3/2-Sqrt[89]/2), which is just -20);
                         * ds_integrate spins trying to normalise those coefficients.
                         * A Simplify collapses them to closed algebraic numbers and
                         * is SAFE here precisely because the exponents are now
                         * symbols (DSolve`sysEv_k), not real exponentials — so the
                         * widely-separated-decay-rate Simplify hang does not apply. */
                        if (nev > 0) ig = eval_and_free(ds_call1("Simplify", ig));
                        /* A complex-eigenvalue fundamental matrix leaves e^{+-i t} in
                         * the integrand even when the product with a TRIG forcing is
                         * real and simple: (E^(-I t) + E^(I t))/2 Sec[t] is just 1
                         * (§2.2.46-4550/4575).  Integrated in exponential form it comes
                         * back as a branch-shifted complex Log pair that the assembled
                         * answer cannot be tidied from, so the system declined.  Rewrite
                         * to trig first, keeping it only when that removes I and STRICTLY
                         * shrinks the integrand (a genuine cancellation, as there): a
                         * same-size trig rewrite of Csc/Sec forcing over a non-unit
                         * frequency integrates far slower than the exponential form
                         * (§2.2.15-1439: 2 s -> >20 s), and a pure-exponential
                         * integrand (polynomial / e^{a t} forcing) is left as before. */
                        if (g_ls_trig_pass && (ds_contains(ig, SYM_Complex) || ds_contains(ig, SYM_I))) {
                            Expr* tr = eval_and_free(ds_call1(SYM_Together,
                                           eval_and_free(ds_call1("ExpToTrig", expr_copy(ig)))));
                            if (!ds_contains(tr, SYM_Complex) && !ds_contains(tr, SYM_I)
                                && leaf_count_internal(tr, true) < leaf_count_internal(ig, true)) {
                                expr_free(ig); ig = tr; g_ls_trig_fired = true;
                            } else expr_free(tr);
                        }
                        Expr* anti = ds_integrate(ig, expr_new_symbol(xvar));
                        if (ds_has_head(anti, SYM_Integrate)) { expr_free(anti); force_ok = false; }
                        else {
                            /* restore the real eigenvalues in the antiderivative */
                            for (size_t k = 0; k < nev; k++)
                                anti = ds_subst(anti, expr_new_symbol(evn[k]),
                                                      expr_copy(evval[k]));
                            if (g_ls_trig_pass && ds_contains(anti, SYM_Log)   /* only what CE splits */
                                && !ds_contains(anti, SYM_Complex) && !ds_contains(anti, SYM_I)) {
                                char nm[48];
                                snprintf(nm, sizeof(nm), "DSolve`sysF%zu", i);
                                anti_sym[i] = intern_symbol(nm);
                                anti_real[i] = anti;
                                anti = expr_new_symbol(anti_sym[i]);
                            }
                            rc[i] = add(rc[i], anti);
                        }
                    }
                } else force_ok = false;
                expr_free(integ);
                for (size_t k = 0; k < nev; k++) expr_free(evval[k]);
                free(evn); free(evval);
                expr_free(Jsym);
            }

            if (force_ok) {
                Expr* rhs = expr_new_function(expr_new_symbol(SYM_List), rc, n);
                free(rc);
                Expr* Yvec = ds_delist(eval_and_free(ds_call2(SYM_Dot, expr_copy(Phi), rhs)));
                if (head_is(Yvec, SYM_List) && Yvec->data.function.arg_count == n) {
                    Y = mth_xmalloc(n * sizeof(Expr*));
                    for (size_t i = 0; i < n; i++) {
                        Y[i] = dsolve_linsys_tidy(expr_copy(Yvec->data.function.args[i]));
                        for (size_t k = 0; k < n; k++)
                            if (anti_real[k])
                                Y[i] = ds_subst(Y[i], expr_new_symbol(anti_sym[k]),
                                                expr_copy(anti_real[k]));
                    }
                }
                expr_free(Yvec);
            } else {
                for (size_t i = 0; i < n; i++) expr_free(rc[i]);
                free(rc);
            }
            for (size_t i = 0; i < n; i++) if (anti_real[i]) expr_free(anti_real[i]);
            free(anti_real); free((void*)anti_sym);
            expr_free(Phi);
        }
    }
    expr_free(jd);
    return Y;
}

Expr** dsolve_linsys_solve(DSolveProblem* P) {
    Expr* A = NULL; Expr* b = NULL; bool b_zero = true;
    if (!dsolve_linsys_extract_Ab(P, &A, &b, &b_zero)) return NULL;
    size_t n = P->nfun;
    const char* xvar = P->ind_names[0];

    /* This method claims CONSTANT A (a variable A(x) is
     * DSolve`LinearSystemVarCoeff's job); the forcing b(x) MAY depend on x —
     * dsolve_linsys_assemble carries it by variation of parameters
     * Phi.(C + Integrate[Phi^{-1} b, x]) and declines gracefully (returns NULL)
     * if that integral is not elementary.  (Previously variable b was rejected
     * up front, dropping const-A systems with an honest forcing such as
     * b == 2/(E^t - 1) through the whole cascade.) */
    if (!ds_free_of(A, xvar)) {
        expr_free(A); expr_free(b); return NULL;
    }

    Expr* t = expr_new_symbol(xvar);
    Expr** Y = dsolve_linsys_assemble(A, t, xvar, b, b_zero, n);
    expr_free(t);
    expr_free(A); expr_free(b);
    return Y;   /* NULL on decline */
}

/* Second pass after dsolve_linsys_solve declines (see g_ls_trig_pass): the same
 * assembly with the trig rewrite of complex-exponential VoP integrands enabled.
 * Returns NULL unless the rewrite actually fired, so it never repeats the first
 * pass's work as an answer. */
Expr** dsolve_linsys_solve_trig(DSolveProblem* P) {
    g_ls_trig_pass = true;
    g_ls_trig_fired = false;
    Expr** Y = dsolve_linsys_solve(P);
    g_ls_trig_pass = false;
    if (Y && !g_ls_trig_fired) {
        for (size_t i = 0; i < P->nfun; i++) expr_free(Y[i]);
        free(Y);
        return NULL;
    }
    return Y;
}

static Expr* builtin_dsolve_linsys(Expr* res) {
    return dsolve_method_builtin_system(res, dsolve_linsys_solve);
}

void dsolve_linsys_init(void) {
    symtab_add_builtin("DSolve`LinearFirstOrderSystem", builtin_dsolve_linsys);
    symtab_get_def("DSolve`LinearFirstOrderSystem")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("DSolve`LinearFirstOrderSystem",
        "DSolve`LinearFirstOrderSystem[{eqns}, {y1, y2, ...}, x] solves a "
        "constant-coefficient linear system Y' == A Y + b(x) for ANY constant matrix A "
        "(diagonalizable OR defective). The fundamental matrix Phi = e^{Ax} = S.e^{Jx}.S^{-1} "
        "is built from JordanDecomposition (diagonalizable -> C e^{lambda x} v; defective -> "
        "x^k e^{lambda x} generalized-eigenvector terms; complex pairs -> real "
        "e^{a x}Cos/Sin[b x] via ComplexExpand). Forcing b(x) by variation of parameters "
        "Phi.(C + Integral[Phi^{-1} b]), which stays valid for singular A. The general "
        "backstop for irreducibly-coupled constant systems; tried after DecoupleSystem "
        "and TriangularSystem.");
}
