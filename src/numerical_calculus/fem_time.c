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
    FtSolver Ms;                  /* M, factored once                      */
    /* the merged pattern of M and K, and where each entry of M and K goes */
    int64_t *Arp, *Aci; double* Ax; int64_t *mpos, *kpos;
    FtSolver As; double As_c; bool As_valid;
    double *F, *g, *gd, *gdd, *r, *w, *G, *dz, *Z, *f;
    long nfac, nrhs, nnewt;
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

/* A = a M + b K on the merged pattern, factored */
static bool ft_iter_factor(FtEng* E, double c) {
    FemTimeProblem* T = E->T;
    int64_t n = T->n;
    double a, b;
    if (T->torder == 1) { a = T->m1; b = c; }
    else { a = T->m2 + c * T->m1; b = c * c; }
    memset(E->Ax, 0, sizeof(double) * (size_t)E->Arp[n]);
    for (int64_t p = 0; p < T->Mrp[n]; p++) E->Ax[E->mpos[p]] += a * T->Mx[p];
    for (int64_t p = 0; p < T->Krp[n]; p++) E->Ax[E->kpos[p]] += b * T->Kx[p];
    E->nfac++;
    if (!ft_solver_factor(&E->As, n, E->Arp, E->Aci, E->Ax, T->xy, T->symmetric)) return false;
    E->As_c = c; E->As_valid = true;
    return true;
}

static bool ft_newton(NdProblem* P, double t1, const double* Ybase, double h, double theta,
                      const double* rc, const double* Zguess, double* Ynew, NdTol tol) {
    FtEng* E = (FtEng*)P->hook_ctx;
    FemTimeProblem* T = E->T;
    int64_t n = T->n, d = (int64_t)P->d;
    double c = h * theta;
    bool exact = false;
    if (!E->As_valid || fabs(c / E->As_c - 1.0) > 0.3) { if (!ft_iter_factor(E, c)) return false; exact = true; }
    else exact = (c == E->As_c);
    memcpy(E->Z, Zguess ? Zguess : Ybase, sizeof(double) * (size_t)d);
    double prev = 0.0;
    for (int it = 0; it < 8; it++) {
        if (!ft_rhs(P, t1, E->Z, E->f)) return false;
        for (int64_t i = 0; i < d; i++) E->G[i] = E->Z[i] - Ybase[i] - c * E->f[i] - (rc ? rc[i] : 0.0);
        /* structured solve of (I - c J) dz = G */
        if (T->torder == 1) {
            ft_mv(T->Mrp, T->Mci, T->Mx, n, E->G, E->w);
            for (int64_t i = 0; i < n; i++) E->w[i] *= T->m1;
            if (!ft_solve(&E->As, E->w, E->dz)) return false;
        } else {
            const double* GU = E->G; const double* GV = E->G + n;
            ft_mv(T->Mrp, T->Mci, T->Mx, n, GV, E->w);
            ft_mv(T->Krp, T->Kci, T->Kx, n, GU, E->r);
            for (int64_t i = 0; i < n; i++) E->w[i] = T->m2 * E->w[i] - c * E->r[i];
            double* dV = E->dz + n;
            if (!ft_solve(&E->As, E->w, dV)) return false;
            for (int64_t i = 0; i < n; i++) E->dz[i] = GU[i] + c * dV[i];
        }
        for (int64_t i = 0; i < d; i++) E->Z[i] -= E->dz[i];
        double dn = nd_wrms_norm((size_t)d, E->dz, E->Z, NULL, tol);
        /* the Jacobian is exact: with the factor at this c one iteration
         * solves the linear stage equation */
        if (exact || dn < 1e-10) break;
        if (it > 0) {
            double rate = prev > 0 ? dn / prev : 0.0;
            if (rate >= 1.0) {
                if (!ft_iter_factor(E, c)) return false;
                exact = true;
                memcpy(E->Z, Zguess ? Zguess : Ybase, sizeof(double) * (size_t)d);
                prev = 0.0; continue;
            }
            if (rate / (1.0 - rate) * dn < 1e-3) break;
        }
        prev = dn;
    }
    memcpy(Ynew, E->Z, sizeof(double) * (size_t)d);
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
    o.acc_goal = NUMERIC_MACHINE_PRECISION_DIGITS;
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
    /* merged pattern of M and K (rows sorted by column) */
    E.Arp = malloc(sizeof(int64_t) * (size_t)(n + 1));
    int64_t cap = T->Mrp[n] + T->Krp[n];
    E.Aci = malloc(sizeof(int64_t) * (size_t)(cap ? cap : 1));
    E.mpos = malloc(sizeof(int64_t) * (size_t)(T->Mrp[n] ? T->Mrp[n] : 1));
    E.kpos = malloc(sizeof(int64_t) * (size_t)(T->Krp[n] ? T->Krp[n] : 1));
    int64_t* mark = malloc(sizeof(int64_t) * (size_t)n);
    for (int64_t i = 0; i < n; i++) mark[i] = -1;
    int64_t w = 0; E.Arp[0] = 0;
    for (int64_t i = 0; i < n; i++) {
        int64_t rs = w;
        for (int64_t p = T->Mrp[i]; p < T->Mrp[i + 1]; p++) {
            int64_t c = T->Mci[p];
            if (mark[c] < rs) { mark[c] = w; E.Aci[w++] = c; }
            E.mpos[p] = mark[c];
        }
        for (int64_t p = T->Krp[i]; p < T->Krp[i + 1]; p++) {
            int64_t c = T->Kci[p];
            if (mark[c] < rs) { mark[c] = w; E.Aci[w++] = c; }
            E.kpos[p] = mark[c];
        }
        /* sort the row's columns, remapping the positions */
        int64_t len = w - rs;
        for (int64_t a = rs + 1; a < w; a++) {
            int64_t cc = E.Aci[a], b = a - 1;
            while (b >= rs && E.Aci[b] > cc) { E.Aci[b + 1] = E.Aci[b]; b--; }
            E.Aci[b + 1] = cc;
        }
        for (int64_t a = rs; a < w; a++) mark[E.Aci[a]] = a;
        for (int64_t p = T->Mrp[i]; p < T->Mrp[i + 1]; p++) E.mpos[p] = mark[T->Mci[p]];
        for (int64_t p = T->Krp[i]; p < T->Krp[i + 1]; p++) E.kpos[p] = mark[T->Kci[p]];
        (void)len;
        E.Arp[i + 1] = w;
    }
    free(mark);
    E.Ax = malloc(sizeof(double) * (size_t)(w ? w : 1));
    size_t nz = (size_t)n;
    E.F = malloc(sizeof(double) * nz); E.r = malloc(sizeof(double) * nz); E.w = malloc(sizeof(double) * nz);
    size_t nf = (size_t)(T->nfix > 0 ? T->nfix : 1);
    E.g = calloc(nf, sizeof(double)); E.gd = calloc(nf, sizeof(double)); E.gdd = calloc(nf, sizeof(double));
    E.G = malloc(sizeof(double) * d); E.dz = malloc(sizeof(double) * d);
    E.Z = malloc(sizeof(double) * d); E.f = malloc(sizeof(double) * d);

    NdProblem P; memset(&P, 0, sizeof P);
    P.d = d; P.spec = numeric_machine_spec(); P.tvar = tvar;
    P.t0 = t0; P.tmin = tmin; P.tmax = tmax;
    P.Y0 = malloc(sizeof(double) * d);
    memcpy(P.Y0, T->U0, sizeof(double) * (size_t)n);
    if (T->torder == 2) memcpy(P.Y0 + n, T->V0, sizeof(double) * (size_t)n);
    P.hook_ctx = &E; P.rhs_hook = ft_rhs; P.newton_hook = ft_newton;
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
        fprintf(stderr, "femtime: n=%lld steps=%zu rhs=%ld factorizations=%ld\n", (long long)n,
                sol->n ? sol->n - 1 : 0, E.nrhs, E.nfac);
    free(P.Y0);
    ft_solver_free(&E.Ms); ft_solver_free(&E.As);
    free(E.Arp); free(E.Aci); free(E.Ax); free(E.mpos); free(E.kpos);
    free(E.F); free(E.r); free(E.w); free(E.g); free(E.gd); free(E.gdd);
    free(E.G); free(E.dz); free(E.Z); free(E.f);
    return ok;
}
