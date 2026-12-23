/* Mathilda — NDSolve differential-algebraic solver (see ndsolve_dae.h). */
#include "ndsolve_dae.h"
#include "../compile/compile.h"
#include "../eval.h"
#include "../message.h"
#include "../sym_names.h"
#include <math.h>
#include <float.h>
#include <stdlib.h>
#include <string.h>

#define DAE_MAXORD 5
#define DAE_EPSNEWT 0.03

/* ------------------------------------------------------------------ *
 *  Residual evaluation: compiled (Compile[] engine) or interpreted    *
 * ------------------------------------------------------------------ */
typedef struct {
    size_t n, ng;
    CompiledProgram** prog;     /* [n] residuals, or NULL (interpreted)       */
    CompiledProgram** gprog;    /* [ng] invariants, or NULL                    */
    double* args;               /* [2n+1]: Y, Y', t                            */
    NdProblem sh;               /* shell for nd_eval_bound / nd_bind_point     */
    NdBind* bp;                 /* [n] binds of the derivative symbols         */
    NdDaeProblem* D;
    int64_t nres;               /* residual evaluations (statistics)           */
    /* exact Jacobian dF/dY (jy) and dF/dY' (jp), compiled entry by entry
     * (NULL entry = identically zero), when every entry compiles */
    CompiledProgram** jy;
    CompiledProgram** jp;
    bool    jac_exact;
} DaeEval;

/* Build the compiled symbolic Jacobian (only for moderate n: 2 n^2 entries). */
static CompiledProgram** dae_compile(Expr** body, size_t m, const NdDaeProblem* D);
static void dae_build_jacobian(DaeEval* E) {
    size_t n = E->n;
    if (n > 64 || !E->prog) return;
    E->jy = calloc(n * n, sizeof(CompiledProgram*));
    E->jp = calloc(n * n, sizeof(CompiledProgram*));
    bool ok = true;
    for (size_t i = 0; i < n && ok; i++)
        for (size_t j = 0; j < n && ok; j++)
            for (int w = 0; w < 2 && ok; w++) {
                Expr* v = w ? E->D->ypsym[j] : E->D->ysym[j];
                Expr* dv = eval_and_free(nd_call2(SYM_D, expr_copy(E->D->F[i]), expr_copy(v)));
                if (dv && dv->type == EXPR_INTEGER && dv->data.integer == 0) { expr_free(dv); continue; }
                CompiledProgram** p = dv ? dae_compile(&dv, 1, E->D) : NULL;
                expr_free(dv);
                if (!p) { ok = false; break; }
                (w ? E->jp : E->jy)[i * n + j] = p[0];
                free(p);
            }
    if (!ok) {
        for (size_t q = 0; q < n * n; q++) {
            if (E->jy[q]) compiled_free(E->jy[q]);
            if (E->jp[q]) compiled_free(E->jp[q]);
        }
        free(E->jy); free(E->jp); E->jy = E->jp = NULL;
        return;
    }
    E->jac_exact = true;
}

/* J = dF/dY + alpha dF/dY' at (t, Y, Y') from the compiled exact entries. */
static bool dae_exact_jacobian(DaeEval* E, double t, const double* Y, const double* Yp,
                               double alpha, double* J) {
    size_t n = E->n;
    memcpy(E->args, Y, sizeof(double) * n);
    memcpy(E->args + n, Yp, sizeof(double) * n);
    E->args[2 * n] = t;
    for (size_t q = 0; q < n * n; q++) {
        double a = 0.0, b = 0.0;
        if (E->jy[q] && !compiled_eval_real(E->jy[q], E->args, &a)) return false;
        if (E->jp[q] && !compiled_eval_real(E->jp[q], E->args, &b)) return false;
        J[q] = a + alpha * b;
        if (!isfinite(J[q])) return false;
    }
    return true;
}

static bool dae_bind(DaeEval* E, double t, const double* Y, const double* Yp) {
    nd_bind_point(&E->sh, t, Y);
    for (size_t i = 0; i < E->n; i++) nd_bind_set(&E->bp[i], expr_new_real(Yp ? Yp[i] : 0.0));
    eval_clock_bump();
    return true;
}

static bool dae_res(DaeEval* E, double t, const double* Y, const double* Yp, double* out) {
    size_t n = E->n;
    E->nres++;
    if (E->sh.eval_monitor) {
        dae_bind(E, t, Y, Yp);
        nd_fire_monitor(E->sh.eval_monitor);
        if (eval_unwind_pending()) return false;
    }
    if (E->prog) {
        memcpy(E->args, Y, sizeof(double) * n);
        memcpy(E->args + n, Yp, sizeof(double) * n);
        E->args[2 * n] = t;
        if (compiled_eval_real_batch((const CompiledProgram* const*)E->prog, n,
                                     E->args, 2 * n + 1, out)) {
            for (size_t i = 0; i < n; i++) if (!isfinite(out[i])) return false;
            return true;
        }
        return false;
    }
    dae_bind(E, t, Y, Yp);
    for (size_t i = 0; i < n; i++)
        if (!nd_eval_bound(&E->sh, E->D->F[i], &out[i])) return false;
    return true;
}

static bool dae_inv(DaeEval* E, double t, const double* Y, double* out) {
    size_t n = E->n;
    if (E->gprog) {
        memcpy(E->args, Y, sizeof(double) * n);
        memset(E->args + n, 0, sizeof(double) * n);
        E->args[2 * n] = t;
        return compiled_eval_real_batch((const CompiledProgram* const*)E->gprog, E->ng,
                                        E->args, 2 * n + 1, out);
    }
    dae_bind(E, t, Y, NULL);
    for (size_t i = 0; i < E->ng; i++)
        if (!nd_eval_bound(&E->sh, E->D->G[i], &out[i])) return false;
    return true;
}

static CompiledProgram** dae_compile(Expr** body, size_t m, const NdDaeProblem* D) {
    size_t n = D->n;
    const char** names = malloc(sizeof(char*) * (2 * n + 1));
    CompileType* types = malloc(sizeof(CompileType) * (2 * n + 1));
    for (size_t i = 0; i < n; i++) {
        names[i] = D->ysym[i]->data.symbol.name; types[i] = CT_REAL;
        names[n + i] = D->ypsym[i]->data.symbol.name; types[n + i] = CT_REAL;
    }
    names[2 * n] = D->tvar; types[2 * n] = CT_REAL;
    CompiledProgram** p = calloc(m ? m : 1, sizeof(CompiledProgram*));
    bool ok = true;
    for (size_t i = 0; i < m && ok; i++) {
        p[i] = compile_expr(body[i], names, types, 2 * n + 1);
        if (!p[i] || compiled_result_type(p[i]) != CT_REAL) ok = false;
    }
    free(names); free(types);
    if (!ok) { for (size_t i = 0; i < m; i++) if (p[i]) compiled_free(p[i]); free(p); return NULL; }
    return p;
}

/* ------------------------------------------------------------------ *
 *  Dense LU with partial pivoting                                     *
 * ------------------------------------------------------------------ */
static bool lu_factor(size_t n, double* A, size_t* piv) {
    double amax = 0.0;
    for (size_t i = 0; i < n * n; i++) if (fabs(A[i]) > amax) amax = fabs(A[i]);
    for (size_t c = 0; c < n; c++) {
        size_t p = c; double mv = fabs(A[c * n + c]);
        for (size_t r = c + 1; r < n; r++) if (fabs(A[r * n + c]) > mv) { mv = fabs(A[r * n + c]); p = r; }
        piv[c] = p;
        if (!(mv > 1e-13 * amax) || mv == 0.0) return false;
        if (p != c) for (size_t j = 0; j < n; j++) { double t = A[c*n+j]; A[c*n+j] = A[p*n+j]; A[p*n+j] = t; }
        for (size_t r = c + 1; r < n; r++) {
            double m = A[r * n + c] / A[c * n + c];
            A[r * n + c] = m;
            if (m != 0.0) for (size_t j = c + 1; j < n; j++) A[r * n + j] -= m * A[c * n + j];
        }
    }
    return true;
}

static void lu_solve(size_t n, const double* LU, const size_t* piv, double* b) {
    /* the row interchanges first (the multipliers were swapped with their
     * rows, so they are in the final order), then L y = P b */
    for (size_t c = 0; c < n; c++)
        if (piv[c] != c) { double t = b[c]; b[c] = b[piv[c]]; b[piv[c]] = t; }
    for (size_t c = 0; c < n; c++)
        for (size_t r = c + 1; r < n; r++) b[r] -= LU[r * n + c] * b[c];
    for (size_t i = n; i-- > 0; ) {
        double s = b[i];
        for (size_t j = i + 1; j < n; j++) s -= LU[i * n + j] * b[j];
        b[i] = s / LU[i * n + i];
    }
}

/* ------------------------------------------------------------------ *
 *  Norms                                                              *
 * ------------------------------------------------------------------ */
/* Error weights 1/(rtol |y_i| + atol), the scale floored at 64 ulps of the
 * state's largest entry: an absolute goal near the rounding (the machine
 * default AccuracyGoal -> MachinePrecision is 1e-16) is below what a Newton
 * iteration can resolve, and the step size collapsed at t0. */
static double dae_floor(size_t n, const double* Y) {
    double m = 0.0;
    for (size_t i = 0; i < n; i++) m = fmax(m, fabs(Y[i]));
    return 64.0 * DBL_EPSILON * m + 1e-300;
}
static void dae_weights(size_t n, const double* Y, NdTol tol, double* w) {
    double fl = dae_floor(n, Y);
    for (size_t i = 0; i < n; i++) {
        double s = tol.rtol * fabs(Y[i]) + tol.atol;
        w[i] = 1.0 / (s > fl ? s : fl);
    }
}
static double wnorm(size_t n, const double* v, const double* w) {
    double s = 0.0;
    for (size_t i = 0; i < n; i++) { double r = v[i] * w[i]; s += r * r; }
    return sqrt(s / (double)(n ? n : 1));
}

/* ------------------------------------------------------------------ *
 *  Consistent initial values (YA_YDP_INIT)                            *
 * ------------------------------------------------------------------ */
/* The unknowns are Y_i of the algebraic components and Y'_i of the
 * differential ones; F(t0, Y, Y') = 0 is solved for them by damped Newton
 * with a forward-difference Jacobian.  Returns 0 ok, 1 singular, 2 failed. */
static int dae_init(DaeEval* E, const bool* alg, double t0, double* Y, double* Yp) {
    size_t n = E->n;
    double* F = malloc(sizeof(double) * n);
    double* F2 = malloc(sizeof(double) * n);
    double* J = malloc(sizeof(double) * n * n);
    double* dx = malloc(sizeof(double) * n);
    double* Yt = malloc(sizeof(double) * n);
    double* Ypt = malloc(sizeof(double) * n);
    size_t* piv = malloc(sizeof(size_t) * n);
    int rc = 2;
    if (!dae_res(E, t0, Y, Yp, F)) goto done;
    double fn = 0.0;
    for (size_t i = 0; i < n; i++) fn += F[i] * F[i];
    for (int it = 0; it < 60; it++) {
        double fscale = 0.0;
        for (size_t i = 0; i < n; i++) fscale = fmax(fscale, fabs(F[i]));
        if (fscale <= 1e-14) { rc = 0; break; }
        for (size_t j = 0; j < n; j++) {
            double* v = alg[j] ? &Y[j] : &Yp[j];
            double save = *v, h = 1.4901161193847656e-08 * fmax(1.0, fabs(save));
            *v = save + h;
            bool ok = dae_res(E, t0, Y, Yp, F2);
            *v = save;
            if (!ok) goto done;
            for (size_t i = 0; i < n; i++) J[i * n + j] = (F2[i] - F[i]) / h;
        }
        if (!lu_factor(n, J, piv)) { rc = 1; goto done; }
        for (size_t i = 0; i < n; i++) dx[i] = -F[i];
        lu_solve(n, J, piv, dx);
        double lam = 1.0;
        bool moved = false;
        for (int ls = 0; ls < 30; ls++) {
            memcpy(Yt, Y, sizeof(double) * n); memcpy(Ypt, Yp, sizeof(double) * n);
            for (size_t j = 0; j < n; j++) { if (alg[j]) Yt[j] += lam * dx[j]; else Ypt[j] += lam * dx[j]; }
            if (dae_res(E, t0, Yt, Ypt, F2)) {
                double f2 = 0.0;
                for (size_t i = 0; i < n; i++) f2 += F2[i] * F2[i];
                if (f2 < fn || f2 <= 1e-28) {
                    memcpy(Y, Yt, sizeof(double) * n); memcpy(Yp, Ypt, sizeof(double) * n);
                    memcpy(F, F2, sizeof(double) * n); fn = f2; moved = true;
                    break;
                }
            }
            lam *= 0.5;
        }
        if (!moved) {
            double fs = 0.0;
            for (size_t i = 0; i < n; i++) fs = fmax(fs, fabs(F[i]));
            rc = fs <= 1e-10 ? 0 : 2;
            break;
        }
    }
    if (rc == 2) {
        double fs = 0.0;
        for (size_t i = 0; i < n; i++) fs = fmax(fs, fabs(F[i]));
        if (fs <= 1e-10) rc = 0;
    }
done:
    free(F); free(F2); free(J); free(dx); free(Yt); free(Ypt); free(piv);
    return rc;
}

/* ------------------------------------------------------------------ *
 *  Projection onto the invariants G(t, Y) = 0 (index reduction)       *
 * ------------------------------------------------------------------ */
static bool dae_project(DaeEval* E, double t, double* Y) {
    size_t n = E->n, m = E->ng;
    if (m == 0) return true;
    double* G = malloc(sizeof(double) * m);
    double* G2 = malloc(sizeof(double) * m);
    double* J = malloc(sizeof(double) * m * n);
    double* M = malloc(sizeof(double) * m * m);
    size_t* piv = malloc(sizeof(size_t) * m);
    bool ok = true;
    for (int it = 0; it < 4 && ok; it++) {
        if (!dae_inv(E, t, Y, G)) { ok = false; break; }
        double gm = 0.0;
        for (size_t i = 0; i < m; i++) gm = fmax(gm, fabs(G[i]));
        if (gm <= 1e-15) break;
        for (size_t j = 0; j < n; j++) {
            double save = Y[j], h = 1.4901161193847656e-08 * fmax(1.0, fabs(save));
            Y[j] = save + h;
            bool okj = dae_inv(E, t, Y, G2);
            Y[j] = save;
            if (!okj) { ok = false; break; }
            for (size_t i = 0; i < m; i++) J[i * n + j] = (G2[i] - G[i]) / h;
        }
        if (!ok) break;
        for (size_t a = 0; a < m; a++)
            for (size_t b = 0; b < m; b++) {
                double s = 0.0;
                for (size_t j = 0; j < n; j++) s += J[a * n + j] * J[b * n + j];
                M[a * m + b] = s;
            }
        if (!lu_factor(m, M, piv)) { ok = false; break; }
        lu_solve(m, M, piv, G);                    /* (J J^T)^{-1} G */
        for (size_t j = 0; j < n; j++) {
            double s = 0.0;
            for (size_t i = 0; i < m; i++) s += J[i * n + j] * G[i];
            Y[j] -= s;
        }
    }
    free(G); free(G2); free(J); free(M); free(piv);
    return ok;
}

/* ------------------------------------------------------------------ *
 *  BDF coefficients on a nonuniform mesh                              *
 * ------------------------------------------------------------------ */
/* x[0] = t_{n+1}, x[1..k] = t_n, ..., t_{n+1-k}: the derivative weights
 * a[j] = l_j'(x[0]) of the Lagrange basis through x[0..k]. */
static void bdf_weights(int k, const double* x, double* a) {
    a[0] = 0.0;
    for (int m = 1; m <= k; m++) a[0] += 1.0 / (x[0] - x[m]);
    for (int j = 1; j <= k; j++) {
        double num = 1.0, den = 1.0;
        for (int m = 1; m <= k; m++) if (m != j) num *= (x[0] - x[m]);
        for (int m = 0; m <= k; m++) if (m != j) den *= (x[j] - x[m]);
        a[j] = num / den;
    }
}

/* Lagrange extrapolation weights at s through x[0..k] (k+1 points). */
static void lagrange_weights(int k, const double* x, double s, double* L) {
    for (int j = 0; j <= k; j++) {
        double v = 1.0;
        for (int m = 0; m <= k; m++) if (m != j) v *= (s - x[m]) / (x[j] - x[m]);
        L[j] = v;
    }
}

/* Scaled backward difference of order q at the newest point:
 * Y[x0..xq] prod_{i=1..q} (x0 - xi) (q! h^q Y[...] = the q-th backward difference
 * on a uniform mesh), with Y the values at x (x[0] newest). */
static void scaled_diff(size_t n, int q, const double* x, double* const* Yh, double* out) {
    /* divided differences in place on a scratch copy */
    double* dd = malloc(sizeof(double) * n * (size_t)(q + 1));
    for (int j = 0; j <= q; j++) memcpy(dd + (size_t)j * n, Yh[j], sizeof(double) * n);
    for (int lvl = 1; lvl <= q; lvl++)
        for (int j = q; j >= lvl; j--)
            for (size_t i = 0; i < n; i++)
                dd[(size_t)j * n + i] = (dd[(size_t)(j - 1) * n + i] - dd[(size_t)j * n + i])
                                      / (x[j - lvl] - x[j]);
    double sc = 1.0;
    for (int i = 1; i <= q; i++) sc *= (x[0] - x[i]);
    for (size_t i = 0; i < n; i++) out[i] = dd[(size_t)q * n + i] * sc;
    free(dd);
}

/* ------------------------------------------------------------------ *
 *  Driver                                                             *
 * ------------------------------------------------------------------ */
typedef struct {
    int     cnt;                         /* history points stored           */
    double  t[DAE_MAXORD + 3];           /* t[0] newest                     */
    double* Y[DAE_MAXORD + 3];
} DaeHist;

static void hist_push(DaeHist* H, size_t n, double t, const double* Y) {
    int cap = DAE_MAXORD + 3;
    double* last = H->Y[cap - 1];
    for (int j = cap - 1; j > 0; j--) { H->t[j] = H->t[j - 1]; H->Y[j] = H->Y[j - 1]; }
    H->Y[0] = last;
    H->t[0] = t;
    memcpy(H->Y[0], Y, sizeof(double) * n);
    if (H->cnt < cap) H->cnt++;
}

static NdDaeStatus dae_run(DaeEval* E, NdDaeProblem* D, const NdOpts* o, NdTol tol,
                           double t0, const double* Y0, const double* Yp0, double tend,
                           NdSolution* sol, double* tlast) {
    size_t n = D->n;
    double dir = tend >= t0 ? 1.0 : -1.0;
    double span = fabs(D->tmax - D->tmin);
    int64_t max_steps = o->max_steps > 0 ? o->max_steps : ND_AUTO_MAX_STEPS;
    *tlast = t0;
    if (fabs(tend - t0) <= 16.0 * DBL_EPSILON * (fabs(t0) + span)) return ND_DAE_OK;

    DaeHist H; memset(&H, 0, sizeof(H));
    for (int j = 0; j < DAE_MAXORD + 3; j++) H.Y[j] = malloc(sizeof(double) * n);
    double* w = malloc(sizeof(double) * n);
    double* Yn = malloc(sizeof(double) * n);      /* current corrector iterate */
    double* Ypn = malloc(sizeof(double) * n);
    double* Ypred = malloc(sizeof(double) * n);
    double* beta = malloc(sizeof(double) * n);
    double* Fv = malloc(sizeof(double) * n);
    double* F2 = malloc(sizeof(double) * n);
    double* dY = malloc(sizeof(double) * n);
    double* J = malloc(sizeof(double) * n * n);
    double* Ypcur = malloc(sizeof(double) * n);
    double* tmp = malloc(sizeof(double) * n);
    size_t* piv = malloc(sizeof(size_t) * n);
    NdDaeStatus st = ND_DAE_OK;

    hist_push(&H, n, t0, Y0);
    memcpy(Ypcur, Yp0, sizeof(double) * n);

    /* initial step: at most 1e-3 of the span, and a first change h Y'0 of at
     * most 5% of the state's size (IDA bounds ||h Y'0|| in its error weights,
     * which at a tight absolute goal and a zero initial value collapses h to
     * ~1e-16; the error test below shrinks a step that is still too long) */
    double ymax = 1.0, ypmax = 0.0;
    for (size_t i = 0; i < n; i++) { ymax = fmax(ymax, fabs(Y0[i])); ypmax = fmax(ypmax, fabs(Yp0[i])); }
    double h = 1e-3 * fabs(tend - t0);
    if (ypmax * h > 0.05 * ymax) h = 0.05 * ymax / ypmax;
    if (o->starting_step > 0.0) h = o->starting_step;
    double hcap = o->max_step_size > 0.0 ? o->max_step_size : HUGE_VAL;
    if (o->max_step_fraction > 0.0) hcap = fmin(hcap, o->max_step_fraction * span);
    if (h > hcap) h = hcap;
    h *= dir;

    int k = 1;                 /* current order                              */
    int nconst = 0;            /* steps taken at the current order and step  */
    double alpha_j = 0.0;      /* alpha0 the factored matrix was built at    */
    bool have_J = false;
    int nfail = 0;
    int64_t steps = 0;
    double t = t0;

    while ((tend - t) * dir > 16.0 * DBL_EPSILON * (fabs(t) + 1.0)) {
        if (fabs(h) > hcap) h = dir * hcap;
        if ((t + h - tend) * dir > 0.0) h = tend - t;
        if (fabs(h) < 64.0 * DBL_EPSILON * fmax(fabs(t), 1.0)) { st = ND_DAE_STEPSIZE; break; }
        if (++steps > max_steps) { st = ND_DAE_MAXSTEPS; break; }
        double tn1 = t + h;
        int kk = k < H.cnt ? k : H.cnt;          /* corrector order available */
        if (kk < 1) kk = 1;
        double x[DAE_MAXORD + 2], a[DAE_MAXORD + 2], L[DAE_MAXORD + 3];
        x[0] = tn1;
        for (int j = 1; j <= kk; j++) x[j] = H.t[j - 1];
        bdf_weights(kk, x, a);
        double alpha0 = a[0];
        for (size_t i = 0; i < n; i++) {
            double s = 0.0;
            for (int j = 1; j <= kk; j++) s += a[j] * H.Y[j - 1][i];
            beta[i] = s;
        }
        /* predictor: the polynomial through kk+1 past points (the first step
         * uses the consistent initial derivative instead) */
        int kp = kk < H.cnt - 1 ? kk : H.cnt - 1;
        if (kp < 1) {
            for (size_t i = 0; i < n; i++) Ypred[i] = H.Y[0][i] + h * Ypcur[i];
        } else {
            lagrange_weights(kp, H.t, tn1, L);
            for (size_t i = 0; i < n; i++) {
                double s = 0.0;
                for (int j = 0; j <= kp; j++) s += L[j] * H.Y[j][i];
                Ypred[i] = s;
            }
        }
        memcpy(Yn, Ypred, sizeof(double) * n);
        dae_weights(n, H.Y[0], tol, w);

        /* modified Newton */
        bool conv = false, sample_fail = false;
        for (int attempt = 0; attempt < 2 && !conv; attempt++) {
            if (attempt == 1) { memcpy(Yn, Ypred, sizeof(double) * n); have_J = false; }
            if (!have_J || fabs(alpha0 / alpha_j - 1.0) > 0.3) {
                /* iteration matrix dF/dY + alpha0 dF/dY' at the predictor */
                for (size_t i = 0; i < n; i++) Ypn[i] = alpha0 * Yn[i] + beta[i];
                if (!dae_res(E, tn1, Yn, Ypn, Fv)) { sample_fail = true; break; }
                bool okj = true;
                bool exact = E->jac_exact && dae_exact_jacobian(E, tn1, Yn, Ypn, alpha0, J);
                for (size_t j = 0; j < n && okj && !exact; j++) {
                    double sv = Yn[j];
                    /* IDA's increment sqrt(eps) max(|y|, |h y'|, 1/w), with a
                     * floor: at a tight absolute goal 1/w is ~1e-16 and the
                     * shift alpha0 del of Y' was lost in its rounding */
                    double del = 1.4901161193847656e-08 * fmax(fmax(fmax(fabs(sv), fabs(h * Ypcur[j])),
                                                                    fmax(fabs(h * Ypn[j]), 1.0 / w[j])), 1e-8);
                    Yn[j] = sv + del;
                    Ypn[j] += alpha0 * del;
                    okj = dae_res(E, tn1, Yn, Ypn, F2);
                    Yn[j] = sv;
                    Ypn[j] -= alpha0 * del;
                    for (size_t i = 0; i < n && okj; i++) J[i * n + j] = (F2[i] - Fv[i]) / del;
                }
                if (!okj) { sample_fail = true; break; }
                if (!lu_factor(n, J, piv)) {
                    have_J = false;
                    if (steps == 1 && H.cnt == 1) { st = ND_DAE_SINGULAR; goto out; }
                    break;
                }
                have_J = true; alpha_j = alpha0;
            }
            double scale = 2.0 / (1.0 + alpha0 / alpha_j);   /* stale-alpha correction */
            double oldnrm = 0.0, rate = 1.0;
            for (int it = 0; it < 4; it++) {
                for (size_t i = 0; i < n; i++) Ypn[i] = alpha0 * Yn[i] + beta[i];
                if (!dae_res(E, tn1, Yn, Ypn, Fv)) { sample_fail = true; break; }
                for (size_t i = 0; i < n; i++) dY[i] = -Fv[i];
                lu_solve(n, J, piv, dY);
                for (size_t i = 0; i < n; i++) { dY[i] *= scale; Yn[i] += dY[i]; }
                double nrm = wnorm(n, dY, w);
                /* converged when the remaining error, estimated from the
                 * contraction rate, is below DAE_EPSNEWT of the tolerance.
                 * (IDA's 0.33 leaves Newton noise of that size in every
                 * value, and the scaled differences of order k+2 that decide
                 * an order increase are 2^(k+2) times the noise: the order
                 * stayed at 3 on the pendulum.) */
                if (it == 0) {
                    if (nrm <= 1e-4) { conv = true; break; }
                    oldnrm = nrm;
                } else {
                    rate = pow(nrm / oldnrm, 1.0 / it);
                    if (rate > 0.9) break;
                    if (rate / (1.0 - rate) * nrm <= DAE_EPSNEWT) { conv = true; break; }
                }
            }
            if (sample_fail || eval_unwind_pending()) break;
        }
        if (eval_unwind_pending()) { st = ND_DAE_UNWIND; break; }
        if (!conv) {
            nfail++;
            have_J = false;
            h *= 0.25;
            if (nfail > (steps <= 1 ? 40 : 12)) { st = sample_fail ? ND_DAE_SAMPLE : ND_DAE_STEPSIZE; break; }
            if (nfail >= 3) k = 1;
            nconst = 0;
            continue;
        }

        /* local error: predictor-corrector difference times the error
         * constant h / (t_{n+1} - t_{n-k}) (1/(k+1) on a uniform mesh) */
        double wfl = dae_floor(n, Yn);
        for (size_t i = 0; i < n; i++) {
            tmp[i] = Yn[i] - Ypred[i];
            /* the error weights see the larger of the old and new values */
            double sc = tol.rtol * fmax(fabs(H.Y[0][i]), fabs(Yn[i])) + tol.atol;
            w[i] = 1.0 / (sc > wfl ? sc : wfl);
        }
        double ck = (kp >= 1) ? fabs(h) / fabs(tn1 - H.t[kp < H.cnt ? kp : H.cnt - 1]) : 0.5;
        double err = ck * wnorm(n, tmp, w);
        if (err > 1.0) {
            nfail++;
            double r = nfail == 1 ? 0.9 * pow(2.0 * err, -1.0 / (kk + 1)) : 0.25;
            if (r < 0.25) r = 0.25;
            if (r > 0.9) r = 0.9;
            if (nfail >= 3) k = 1;
            h *= r; nconst = 0;
            if (nfail > (H.cnt <= 1 ? 40 : 12)) { st = ND_DAE_STEPSIZE; break; }
            continue;
        }

        /* accepted */
        nfail = 0;
        for (size_t i = 0; i < n; i++) Ypn[i] = alpha0 * Yn[i] + beta[i];
        if (D->ng) dae_project(E, tn1, Yn);
        t = tn1;
        hist_push(&H, n, t, Yn);
        memcpy(Ypcur, Ypn, sizeof(double) * n);
        nd_solution_push(sol, t, Yn, Ypn);
        *tlast = t;
        if (o->step_monitor) {
            dae_bind(E, t, Yn, Ypn);
            nd_fire_monitor(o->step_monitor);
            if (eval_unwind_pending()) { st = ND_DAE_UNWIND; break; }
        }
        nconst++;

        /* order and step selection from the scaled differences */
        double Ek = err;
        int knew = kk;
        double Enew = Ek;
        if (nconst >= kk + 1 && H.cnt >= kk + 2) {
            double xx[DAE_MAXORD + 3];
            for (int j = 0; j < H.cnt; j++) xx[j] = H.t[j];
            if (kk > 1) {
                scaled_diff(n, kk, xx, H.Y, tmp);
                double Em = wnorm(n, tmp, w) / (double)kk;
                if (Em <= Ek) { knew = kk - 1; Enew = Em; }
            }
            if (knew == kk && kk < DAE_MAXORD && H.cnt >= kk + 3) {
                scaled_diff(n, kk + 2, xx, H.Y, tmp);
                double Ep = wnorm(n, tmp, w) / (double)(kk + 2);
                if (Ep < Ek) { knew = kk + 1; Enew = Ep; }
            }
        }
        double r = pow(2.0 * Enew + 1e-10, -1.0 / (knew + 1));
        if (knew != kk) nconst = 0;
        k = knew;
        /* nconst counts the steps at the current order: the divided
         * differences above are exact on the variable mesh, so a change of
         * step does not restart it */
        if (r >= 2.0) h *= 2.0;
        else if (r <= 1.0) { r = fmax(0.5, fmin(0.9, r)); h *= r; }
    }
out:
    for (int j = 0; j < DAE_MAXORD + 3; j++) free(H.Y[j]);
    free(w); free(Yn); free(Ypn); free(Ypred); free(beta); free(Fv); free(F2); free(dY);
    free(J); free(Ypcur); free(tmp); free(piv);
    return st;
}

void nd_dae_problem_free(NdDaeProblem* D) {
    if (!D) return;
    for (size_t i = 0; i < D->n; i++) {
        if (D->F) expr_free(D->F[i]);
        if (D->ysym) expr_free(D->ysym[i]);
        if (D->ypsym) expr_free(D->ypsym[i]);
    }
    for (size_t i = 0; i < D->ng; i++) expr_free(D->G[i]);
    free(D->F); free(D->ysym); free(D->ypsym); free(D->G);
    free(D->Y0); free(D->y0_given); free(D->Yp0);
}

Expr* nd_dae_solve(NdDaeProblem* D, const NdOpts* o, const char* head) {
    size_t n = D->n;
    DaeEval E; memset(&E, 0, sizeof(E));
    E.n = n; E.ng = D->ng; E.D = D;
    E.args = malloc(sizeof(double) * (2 * n + 1));
    E.sh.d = n; E.sh.spec = numeric_machine_spec(); E.sh.tvar = D->tvar;
    E.sh.ysym = D->ysym;
    E.sh.eval_monitor = o->eval_monitor;
    E.sh.bind_y = malloc(sizeof(NdBind) * n);
    E.bp = malloc(sizeof(NdBind) * n);
    nd_bind_snapshot(&E.sh.bind_t, D->tvar);
    for (size_t i = 0; i < n; i++) {
        nd_bind_snapshot(&E.sh.bind_y[i], D->ysym[i]->data.symbol.name);
        nd_bind_snapshot(&E.bp[i], D->ypsym[i]->data.symbol.name);
    }
    if (!o->eval_monitor) {
        E.prog = dae_compile(D->F, n, D);
        if (D->ng) E.gprog = dae_compile(D->G, D->ng, D);
        dae_build_jacobian(&E);
    }

    /* algebraic components: no derivative of theirs in any residual */
    bool* alg = calloc(n, sizeof(bool));
    for (size_t i = 0; i < n; i++) {
        bool seen = false;
        const char* nm = D->ypsym[i]->data.symbol.name;
        Expr* s = expr_new_symbol(nm);
        for (size_t r = 0; r < n && !seen; r++) {
            Expr* fq = eval_and_free(nd_call2(SYM_FreeQ, expr_copy(D->F[r]), expr_copy(s)));
            seen = !(fq && fq->type == EXPR_SYMBOL && fq->data.symbol.name == SYM_True);
            expr_free(fq);
        }
        expr_free(s);
        alg[i] = !seen;
    }

    Expr* result = NULL;
    NdTol tol = nd_resolve_tol(o);
    double* Y = malloc(sizeof(double) * n);
    double* Yp = malloc(sizeof(double) * n);
    memcpy(Y, D->Y0, sizeof(double) * n);
    memcpy(Yp, D->Yp0, sizeof(double) * n);
    bool missing = false;
    for (size_t i = 0; i < n; i++) if (!alg[i] && !D->y0_given[i]) missing = true;
    NdSolution sol; nd_solution_init(&sol, n);
    if (missing) {
        mth_message(head, "underdet", "insufficient initial conditions to determine the solution "
                    "of the differential-algebraic system");
        goto done;
    }
    if (D->ng) dae_project(&E, D->t0, Y);
    int rc = dae_init(&E, alg, D->t0, Y, Yp);
    if (rc != 0) {
        /* a derivative guess of 0 can sit on a singular Jacobian of a fully
         * implicit equation (y'^2 + y^2 == 1): retry from 1 */
        memcpy(Y, D->Y0, sizeof(double) * n);
        for (size_t i = 0; i < n; i++) Yp[i] = alg[i] ? 0.0 : 1.0;
        if (D->ng) dae_project(&E, D->t0, Y);
        rc = dae_init(&E, alg, D->t0, Y, Yp);
    }
    if (eval_unwind_pending()) goto done;
    if (rc == 1) {
        mth_message(head, "ndsdtc", "The differential-algebraic system has index greater than 1 "
                    "(its iteration matrix is singular at the initial point); use Method -> "
                    "{\"IndexReduction\" -> Automatic}.");
        goto done;
    }
    if (rc != 0) {
        mth_message(head, "ivcon", "The given initial conditions were not consistent with the "
                    "differential-algebraic equations, and no consistent values were found.");
        goto done;
    }
    {
        bool adj = false;
        for (size_t i = 0; i < n; i++)
            if (D->y0_given[i] && fabs(Y[i] - D->Y0[i]) > 1e-8 * (1.0 + fabs(D->Y0[i]))) adj = true;
        if (adj)
            mth_message(head, "ivres", "NDSolve has computed initial values that give a zero "
                        "residual for the differential-algebraic system, but some components are "
                        "different from those specified.");
    }
    nd_solution_push(&sol, D->t0, Y, Yp);
    NdDaeStatus st = ND_DAE_OK;
    double tl1 = D->t0, tl2 = D->t0;
    if (D->tmax > D->t0)
        st = dae_run(&E, D, o, tol, D->t0, Y, Yp, D->tmax, &sol, &tl1);
    if (st == ND_DAE_OK && D->tmin < D->t0)
        st = dae_run(&E, D, o, tol, D->t0, Y, Yp, D->tmin, &sol, &tl2);
    if (st == ND_DAE_UNWIND || eval_unwind_pending()) goto done;
    double tl = (D->tmax > D->t0) ? tl1 : tl2;
    if (st == ND_DAE_MAXSTEPS)
        mth_message(head, "mxst", "Maximum number of %lld steps reached at the point %s == %.17g.",
                    (long long)(o->max_steps > 0 ? o->max_steps : ND_AUTO_MAX_STEPS), D->tvar, tl);
    else if (st == ND_DAE_STEPSIZE)
        mth_message(head, "ndsz", "At %s == %.17g, step size is effectively zero; "
                    "singularity or stiff system suspected.", D->tvar, tl);
    else if (st == ND_DAE_SAMPLE)
        mth_message(head, "ndnum", "Encountered non-numerical value for a residual at %s == %.17g.",
                    D->tvar, tl);
    else if (st == ND_DAE_SINGULAR)
        mth_message(head, "ndsdtc", "The differential-algebraic system has index greater than 1; "
                    "use Method -> {\"IndexReduction\" -> Automatic}.");
    if (st == ND_DAE_SINGULAR) goto done;
    {
        /* ascending order (a backward branch was appended after the forward one) */
        size_t m = sol.n;
        for (size_t i = 1; i < m; i++) {
            size_t j = i;
            while (j > 0 && sol.ts[j - 1] > sol.ts[j]) {
                double tt = sol.ts[j]; sol.ts[j] = sol.ts[j - 1]; sol.ts[j - 1] = tt;
                for (size_t c = 0; c < n; c++) {
                    double a1 = sol.Ys[j * n + c]; sol.Ys[j * n + c] = sol.Ys[(j - 1) * n + c]; sol.Ys[(j - 1) * n + c] = a1;
                    double b1 = sol.dYs[j * n + c]; sol.dYs[j * n + c] = sol.dYs[(j - 1) * n + c]; sol.dYs[(j - 1) * n + c] = b1;
                }
                j--;
            }
        }
        NdProblem R; memset(&R, 0, sizeof(R));
        R.d = n; R.tvar = D->tvar; R.nfun = D->nfun; R.fun_names = D->fun_names;
        R.fun_state0 = D->fun_state0; R.fun_applied = D->fun_applied;
        NdOpts oc = *o; oc.interp_order = 3;
        result = nd_build_result(&R, &oc, &sol);
    }
done:
    nd_solution_free(&sol);
    free(Y); free(Yp); free(alg);
    nd_bind_restore(&E.sh.bind_t);
    for (size_t i = 0; i < n; i++) { nd_bind_restore(&E.sh.bind_y[i]); nd_bind_restore(&E.bp[i]); }
    free(E.sh.bind_y); free(E.bp); free(E.args);
    if (E.prog) { for (size_t i = 0; i < n; i++) compiled_free(E.prog[i]); free(E.prog); }
    if (E.gprog) { for (size_t i = 0; i < D->ng; i++) compiled_free(E.gprog[i]); free(E.gprog); }
    if (E.jy) {
        for (size_t q = 0; q < n * n; q++) {
            if (E.jy[q]) compiled_free(E.jy[q]);
            if (E.jp[q]) compiled_free(E.jp[q]);
        }
        free(E.jy); free(E.jp);
    }
    return result;
}
