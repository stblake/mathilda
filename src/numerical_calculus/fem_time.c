/* Mathilda -- time integration of a finite-element semi-discretisation.
 * See fem_time.h. */
#include "fem_time.h"
#include "fem_chol.h"
#include "../sparse/sparse_la.h"
#include "../sym_names.h"
#include "../sym_intern.h"
#include "../eval.h"
#include "../common.h"
#include "../message.h"
#include <math.h>
#include <float.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

typedef struct { FemChol* C; SpFactor* F; } FtSolver;

static void ft_solver_free(FtSolver* S) { fem_chol_free(S->C); spf_free(S->F); S->C = NULL; S->F = NULL; }

static bool ft_solver_factor(FtSolver* S, int64_t n, const int64_t* rp, const int64_t* ci,
                             const double* x, const double* xy, bool symmetric) {
    ft_solver_free(S);
    if (symmetric) {
        const char* why;
        S->C = fem_chol_factor(n, rp, ci, x, xy, &why);
        if (S->C) return true;
    }
    SpMat A; memset(&A, 0, sizeof A);
    A.m = A.n = n; A.nnz = rp[n]; A.rp = rp; A.ci = ci; A.x = x;
    SpfStatus st;
    S->F = spf_factor(&A, SPF_WANT_LU, &st);
    return S->F != NULL;
}

static bool ft_solve(const FtSolver* S, const double* b, double* x) {
    if (S->C) { fem_chol_solve(S->C, b, x); return true; }
    return S->F && spf_solve(S->F, b, x, 1, false);
}

static void ft_mv(const int64_t* rp, const int64_t* ci, const double* x, int64_t n,
                  const double* v, double* out) {
    for (int64_t i = 0; i < n; i++) {
        double s = 0.0;
        for (int64_t p = rp[i]; p < rp[i + 1]; p++) s += x[p] * v[ci[p]];
        out[i] = s;
    }
}

typedef struct {
    FemTimeProblem* T;
    FtSolver Ms;                  /* M, factored once (the right-hand side) */
    /* the mass-matrix form handed to the implicit integrators (constant):
     * first order  m1 M U' = F - K U,
     * second order (U' = V, m2 M V' = F - K U - m1 M V):
     *   mass blockdiag(I, m2 M),  Jacobian [[0, I], [-K, -m1 M]] */
    int64_t *Brp, *Bci; double* Bx;   /* mass matrix                        */
    int64_t *Grp, *Gci; double* Gx;   /* Jacobian of the right side         */
    double *F, *g, *gd, *gdd, *r, *w;
    long nrhs;
    bool src_done, fix_done;
} FtEng;

/* F(t) = Fs(t) - Kc g - m1 Mc g' - m2 Mc g'' */
static bool ft_load(FtEng* E, double t) {
    FemTimeProblem* T = E->T;
    int64_t n = T->n;
    if (!(T->source_const && E->src_done)) {
        if (T->source) { if (!T->source(T->ctx, t, E->F)) return false; }
        else memset(E->F, 0, sizeof(double) * (size_t)n);
        E->src_done = true;
    }
    memcpy(E->r, E->F, sizeof(double) * (size_t)n);
    if (T->nfix > 0 && T->fixed) {
        if (!(T->fixed_const && E->fix_done)) {
            if (!T->fixed(T->ctx, t, E->g, E->gd, E->gdd)) return false;
            E->fix_done = true;
        }
        for (int64_t i = 0; i < n; i++) {
            double s = 0.0;
            for (int64_t p = T->Kcrp[i]; p < T->Kcrp[i + 1]; p++) s += T->Kcx[p] * E->g[T->Kcci[p]];
            for (int64_t p = T->Mcrp[i]; p < T->Mcrp[i + 1]; p++)
                s += T->Mcx[p] * (T->m1 * E->gd[T->Mcci[p]] + T->m2 * E->gdd[T->Mcci[p]]);
            E->r[i] -= s;
        }
    }
    return true;
}

static bool ft_rhs(NdProblem* P, double t, const double* Y, double* out) {
    FtEng* E = (FtEng*)P->hook_ctx;
    FemTimeProblem* T = E->T;
    int64_t n = T->n;
    E->nrhs++;
    if (!ft_load(E, t)) return false;
    ft_mv(T->Krp, T->Kci, T->Kx, n, Y, E->w);
    for (int64_t i = 0; i < n; i++) E->r[i] -= E->w[i];
    if (!ft_solve(&E->Ms, E->r, E->w)) return false;
    if (T->torder == 1) {
        for (int64_t i = 0; i < n; i++) out[i] = E->w[i] / T->m1;
    } else {
        const double* V = Y + n;
        for (int64_t i = 0; i < n; i++) { out[i] = V[i]; out[n + i] = E->w[i] / T->m2 - (T->m1 / T->m2) * V[i]; }
    }
    for (int64_t i = 0; i < (T->torder == 1 ? n : 2 * n); i++) if (!isfinite(out[i])) return false;
    return true;
}

static bool ft_jac(NdProblem* P, double t, const double* Y, const int64_t** rp,
                   const int64_t** ci, const double** x) {
    FtEng* E = (FtEng*)P->hook_ctx;
    (void)t; (void)Y;
    *rp = E->Grp; *ci = E->Gci; *x = E->Gx;
    return true;
}

/* Append row i of the CSR (rp, ci, x) scaled by s, its columns offset by c0. */
static void ft_put_row(int64_t* ci_out, double* x_out, int64_t* w, const int64_t* rp, const int64_t* ci,
                       const double* x, int64_t i, double s, int64_t c0) {
    for (int64_t p = rp[i]; p < rp[i + 1]; p++) { ci_out[*w] = ci[p] + c0; x_out[*w] = s * x[p]; (*w)++; }
}

/* The constant mass matrix and Jacobian of the mass-matrix form. */
static bool ft_build_forms(FtEng* E) {
    FemTimeProblem* T = E->T;
    int64_t n = T->n, nm = T->Mrp[n], nk = T->Krp[n];
    if (T->torder == 1) {
        E->Brp = malloc(sizeof(int64_t) * (size_t)(n + 1)); E->Bci = malloc(sizeof(int64_t) * (size_t)(nm ? nm : 1));
        E->Bx = malloc(sizeof(double) * (size_t)(nm ? nm : 1));
        E->Grp = malloc(sizeof(int64_t) * (size_t)(n + 1)); E->Gci = malloc(sizeof(int64_t) * (size_t)(nk ? nk : 1));
        E->Gx = malloc(sizeof(double) * (size_t)(nk ? nk : 1));
        if (!E->Brp || !E->Bci || !E->Bx || !E->Grp || !E->Gci || !E->Gx) return false;
        int64_t wb = 0, wg = 0;
        E->Brp[0] = E->Grp[0] = 0;
        for (int64_t i = 0; i < n; i++) {
            ft_put_row(E->Bci, E->Bx, &wb, T->Mrp, T->Mci, T->Mx, i, T->m1, 0);
            ft_put_row(E->Gci, E->Gx, &wg, T->Krp, T->Kci, T->Kx, i, -1.0, 0);
            E->Brp[i + 1] = wb; E->Grp[i + 1] = wg;
        }
        return true;
    }
    int64_t d = 2 * n;
    size_t bn = (size_t)(n + nm), gn = (size_t)(n + nk + nm);
    E->Brp = malloc(sizeof(int64_t) * (size_t)(d + 1)); E->Bci = malloc(sizeof(int64_t) * bn);
    E->Bx = malloc(sizeof(double) * bn);
    E->Grp = malloc(sizeof(int64_t) * (size_t)(d + 1)); E->Gci = malloc(sizeof(int64_t) * gn);
    E->Gx = malloc(sizeof(double) * gn);
    if (!E->Brp || !E->Bci || !E->Bx || !E->Grp || !E->Gci || !E->Gx) return false;
    int64_t wb = 0, wg = 0;
    E->Brp[0] = E->Grp[0] = 0;
    for (int64_t i = 0; i < n; i++) {           /* U rows: U' = V */
        E->Bci[wb] = i; E->Bx[wb] = 1.0; wb++;
        E->Gci[wg] = n + i; E->Gx[wg] = 1.0; wg++;
        E->Brp[i + 1] = wb; E->Grp[i + 1] = wg;
    }
    for (int64_t i = 0; i < n; i++) {           /* V rows */
        ft_put_row(E->Bci, E->Bx, &wb, T->Mrp, T->Mci, T->Mx, i, T->m2, n);
        ft_put_row(E->Gci, E->Gx, &wg, T->Krp, T->Kci, T->Kx, i, -1.0, 0);
        if (T->m1 != 0.0) ft_put_row(E->Gci, E->Gx, &wg, T->Mrp, T->Mci, T->Mx, i, -T->m1, n);
        E->Brp[n + i + 1] = wb; E->Grp[n + i + 1] = wg;
    }
    return true;
}

static const char* ft_key(const Expr* r) {
    if (!r || r->type != EXPR_FUNCTION || r->data.function.arg_count != 2) return NULL;
    if (!head_is((Expr*)r, SYM_Rule) && !head_is((Expr*)r, SYM_RuleDelayed)) return NULL;
    const Expr* l = r->data.function.args[0];
    return l->type == EXPR_SYMBOL ? l->data.symbol.name : l->type == EXPR_STRING ? l->data.string : NULL;
}

static bool ft_num(Expr* e, double* v) { return nd_eval_to_double(e, numeric_machine_spec(), v) && isfinite(*v); }

bool fem_time_solve(FemTimeProblem* T, Expr** opts, size_t nopt, const char* tvar,
                    double t0, double tmin, double tmax, NdSolution* sol) {
    NdOpts o; nd_opts_default(&o);
    /* AccuracyGoal Automatic: WorkingPrecision/2, as the method of lines (a
     * machine-precision absolute floor asks for relative accuracy on the
     * rounding-level values of a decayed solution) */
    o.acc_goal = -1.0;
    for (size_t i = 0; i < nopt; i++) {
        const char* k = ft_key(opts[i]);
        if (!k) continue;
        Expr* v = eval_and_free(expr_copy(opts[i]->data.function.args[1]));
        double z;
        if (k == SYM_PrecisionGoal && ft_num(v, &z)) o.prec_goal = z;
        else if (k == SYM_AccuracyGoal && ft_num(v, &z)) o.acc_goal = z;
        else if (strcmp(k, "MaxSteps") == 0 && ft_num(v, &z)) o.max_steps = (int64_t)z;
        else if (strcmp(k, "MaxStepSize") == 0 && ft_num(v, &z)) o.max_step_size = z;
        else if (strcmp(k, "StartingStepSize") == 0 && ft_num(v, &z)) o.starting_step = z;
        else if (k == SYM_Method) {
            /* a time integrator name, alone or as Method -> {.., Method -> name} */
            Expr* m = v;
            if (head_is(m, SYM_List))
                for (size_t j = 0; j < m->data.function.arg_count; j++) {
                    const char* kk = ft_key(m->data.function.args[j]);
                    if (kk && kk == SYM_Method) {
                        Expr* mm = m->data.function.args[j]->data.function.args[1];
                        if (mm->type == EXPR_STRING) o.method = intern_symbol(mm->data.string);
                    }
                }
            else if (m && m->type == EXPR_STRING && strcmp(m->data.string, "FiniteElement") != 0)
                o.method = intern_symbol(m->data.string);
        }
        expr_free(v);
    }
    int64_t n = T->n;
    size_t d = (size_t)(T->torder == 1 ? n : 2 * n);
    FtEng E; memset(&E, 0, sizeof E);
    E.T = T;
    bool ok = n > 0 && ft_solver_factor(&E.Ms, n, T->Mrp, T->Mci, T->Mx, T->xy, true);
    if (!ok) { mth_message("NDSolve", "femfail", "The finite element mass matrix is singular."); return false; }
    if (!ft_build_forms(&E)) {
        ft_solver_free(&E.Ms);
        free(E.Brp); free(E.Bci); free(E.Bx); free(E.Grp); free(E.Gci); free(E.Gx);
        mth_message("NDSolve", "femfail", "Out of memory setting up the finite element time integration.");
        return false;
    }
    size_t nz = (size_t)n;
    E.F = malloc(sizeof(double) * nz); E.r = malloc(sizeof(double) * nz); E.w = malloc(sizeof(double) * nz);
    size_t nf = (size_t)(T->nfix > 0 ? T->nfix : 1);
    E.g = calloc(nf, sizeof(double)); E.gd = calloc(nf, sizeof(double)); E.gdd = calloc(nf, sizeof(double));

    NdProblem P; memset(&P, 0, sizeof P);
    P.d = d; P.spec = numeric_machine_spec(); P.tvar = tvar;
    P.t0 = t0; P.tmin = tmin; P.tmax = tmax;
    P.Y0 = malloc(sizeof(double) * d);
    memcpy(P.Y0, T->U0, sizeof(double) * (size_t)n);
    if (T->torder == 2) memcpy(P.Y0 + n, T->V0, sizeof(double) * (size_t)n);
    P.hook_ctx = &E; P.rhs_hook = ft_rhs;
    /* the implicit integrators factor a B - G from the mass-matrix form */
    P.jac_csr_hook = ft_jac;
    P.mass_rp = E.Brp; P.mass_ci = E.Bci; P.mass_x = E.Bx;
    /* second order: the stiff family factors the Schur complement on V,
     * a^2 m2 M + a m1 M + K; the factored unknowns are the free nodes in both
     * forms, whose planar coordinates order the nested-dissection Cholesky of
     * that symmetric positive definite matrix */
    P.hook_second_order = T->torder == 2;
    P.hook_xy = T->xy;
    const NdStepper* S = o.method ? nd_lookup_stepper(o.method)
                                  : (T->torder == 1 ? nd_lookup_stepper("BDF") : nd_default_stepper());
    if (!S) S = T->torder == 1 ? nd_lookup_stepper("BDF") : nd_default_stepper();
    nd_solution_init(sol, d);
    NdStatus st = nd_integrate(&P, S, &o, sol);
    if (st == ND_ERR_MAXSTEPS) mth_message("NDSolve", "mxst", "Maximum number of steps reached; returning the partial solution.");
    else if (st == ND_ERR_STEPSIZE) mth_message("NDSolve", "ndsz", "At %s == %.10g, step size is effectively zero; singularity or stiff system suspected.",
                                                tvar, sol->n ? sol->ts[sol->n - 1] : t0);
    else if (st == ND_ERR_NONCONV) mth_message("NDSolve", "ndcf", "Repeated convergence test failure; the corrector did not converge.");
    else if (st == ND_ERR_SAMPLE) mth_message("NDSolve", "femfail", "The finite element right-hand side did not evaluate to numbers.");
    ok = sol->n >= 2;
    if (getenv("MATHILDA_MOLVEC_STATS"))
        fprintf(stderr, "femtime: n=%lld steps=%zu rhs=%ld\n", (long long)n,
                sol->n ? sol->n - 1 : 0, E.nrhs);
    free(P.Y0);
    ft_solver_free(&E.Ms);
    free(E.Brp); free(E.Bci); free(E.Bx); free(E.Grp); free(E.Gci); free(E.Gx);
    free(E.F); free(E.r); free(E.w); free(E.g); free(E.gd); free(E.gdd);
    return ok;
}
