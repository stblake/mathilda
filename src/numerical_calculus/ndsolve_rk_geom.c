/* Mathilda — NDSolve one-step wrappers and geometric integrators (see
 * ndsolve_rk.h):
 *
 *   DoubleStep                      Richardson step doubling of a fixed-step map
 *   Projection                      orthogonal projection onto invariants
 *   OrthogonalProjection            the nearest orthonormal matrix (polar factor)
 *   SymplecticPartitionedRungeKutta separable Hamiltonians, constant step
 *   Composition                     products of sub-method steps
 *   Splitting                       vector-field splitting, one sub-method a piece
 *   LocallyExact                    the exact flow of the linearised system
 */
#include "ndsolve_rk.h"
#include "ndsolve_compile.h"
#include "../compile/compile.h"
#include "../sym_names.h"
#include "../eval.h"
#include "../common.h"
#include "../print.h"
#include "message.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ------------------------------------------------------------------ *
 *  A scalar function of the reduced state, compiled when possible     *
 * ------------------------------------------------------------------ */
typedef struct { Expr* e; CompiledProgram* prog; } NdSfun;

static void sfun_init(NdSfun* F, NdProblem* P, Expr* e /* consumed */) {
    F->e = e; F->prog = NULL;
    size_t d = P->d;
    const char** names = malloc(sizeof(char*) * (d + 1));
    CompileType* types = malloc(sizeof(CompileType) * (d + 1));
    bool ok = names && types && P->ysym && !P->eval_monitor;
    for (size_t k = 0; ok && k < d; k++) {
        if (!P->ysym[k] || P->ysym[k]->type != EXPR_SYMBOL) ok = false;
        else { names[k] = P->ysym[k]->data.symbol.name; types[k] = CT_REAL; }
    }
    if (ok) {
        names[d] = P->tvar; types[d] = CT_REAL;
        F->prog = compile_expr(e, names, types, d + 1);
        if (F->prog && compiled_result_type(F->prog) != CT_REAL) { compiled_free(F->prog); F->prog = NULL; }
    }
    free(names); free(types);
}

static bool sfun_eval(NdSfun* F, NdProblem* P, double t, const double* Y, double* args, double* out) {
    if (F->prog) {
        memcpy(args, Y, sizeof(double) * P->d);
        args[P->d] = t;
        return compiled_eval_real(F->prog, args, out) && isfinite(*out);
    }
    nd_bind_point(P, t, Y);
    return nd_eval_bound(P, F->e, out);
}

static void sfun_free(NdSfun* F) {
    if (F->prog) compiled_free(F->prog);
    expr_free(F->e);
    F->prog = NULL; F->e = NULL;
}

/* The sub-method of a wrapper: Method -> spec, or `dflt` when absent. */
static NdOsm* nd_sub_build(NdProblem* P, const NdOpts* o, const Expr* subopts, const char* dflt,
                           bool required, const char* who) {
    const Expr* mv = nd_subopt(subopts, "Method");
    if (!mv || nd_is_automatic(mv) || (mv->type == EXPR_SYMBOL && mv->data.symbol.name == SYM_None)) {
        if (required) {
            mth_message(nd_rk_head(), "nosubmtd", "The method %s requires that a submethod be specified "
                        "using the Method option.", who);
            return NULL;
        }
        return nd_osm_build(P, o, NULL, dflt);
    }
    return nd_osm_build(P, o, mv, NULL);
}

/* ------------------------------------------------------------------ *
 *  DoubleStep                                                         *
 * ------------------------------------------------------------------ */
typedef struct {
    NdOsm base; NdOsm* sub; size_t d; bool lex;
    double *y1, *ym, *fm, *y2;
} NdDouble;

static bool ds_sub(NdDouble* M, NdProblem* P, double t, const double* Y, const double* f,
                   double h, double* out) {
    double err = 0.0, hn = 0.0;
    long before = M->sub->nfev;
    bool ok = M->sub->step(M->sub, P, t, Y, f, h, out, NULL, &err, &hn);
    M->base.nfev += M->sub->nfev - before;
    M->sub->nfev = before;
    return ok;
}

static bool ds_step(NdOsm* Mb, NdProblem* P, double t, const double* Y, const double* f0,
                    double h, double* Ynew, double* fnew, double* err, double* h_next) {
    (void)fnew; (void)h_next;
    NdDouble* M = (NdDouble*)Mb;
    size_t d = M->d;
    if (!ds_sub(M, P, t, Y, f0, h, M->y1)) return false;
    if (!ds_sub(M, P, t, Y, f0, 0.5 * h, M->ym)) return false;
    if (!nd_osm_rhs(Mb, P, t + 0.5 * h, M->ym, M->fm)) return false;
    if (!ds_sub(M, P, t + 0.5 * h, M->ym, M->fm, 0.5 * h, M->y2)) return false;
    double den = ldexp(1.0, M->sub->order) - 1.0;
    double sum = 0.0;
    for (size_t i = 0; i < d; i++) {
        double e = (M->y2[i] - M->y1[i]) / den;
        Ynew[i] = M->lex ? M->y2[i] + e : M->y2[i];
        double ay = fabs(Y[i]), an = fabs(Ynew[i]);
        double sc = P->tol.atol + P->tol.rtol * (ay > an ? ay : an);
        if (sc <= 0.0) sc = 1e-300;
        sum += (e / sc) * (e / sc);
    }
    *err = sqrt(sum / (double)d);
    return true;
}

static void ds_free(NdOsm* Mb) {
    NdDouble* M = (NdDouble*)Mb;
    nd_osm_free(M->sub);
    free(M->y1); free(M->ym); free(M->fm); free(M->y2);
    free(M);
}

NdOsm* nd_osm_doublestep_wrap(NdProblem* P, NdOsm* sub, bool lex) {
    if (!sub) return NULL;
    NdDouble* M = calloc(1, sizeof(NdDouble));
    if (!M) { nd_osm_free(sub); return NULL; }
    nd_osm_defaults(&M->base);
    size_t d = P->d;
    M->sub = sub; M->d = d; M->lex = lex;
    M->base.name = "DoubleStep";
    M->base.order = sub->order + (lex ? 1 : 0);
    M->base.q = sub->order;
    M->base.step = ds_step;
    M->base.free_fn = ds_free;
    M->base.rmin = 0.2; M->base.rmax = 5.0;
    M->y1 = malloc(sizeof(double) * d); M->ym = malloc(sizeof(double) * d);
    M->fm = malloc(sizeof(double) * d); M->y2 = malloc(sizeof(double) * d);
    if (!M->y1 || !M->ym || !M->fm || !M->y2) { ds_free(&M->base); return NULL; }
    return &M->base;
}

NdOsm* nd_osm_doublestep_from_opts(NdProblem* P, const NdOpts* o, const Expr* subopts) {
    static const char* const allowed[] = { "LocalExtrapolation", "Method", "StepSizeRatioBounds",
                                           "StepSizeSafetyFactors", "StiffnessTest", NULL };
    if (!nd_subopts_check(subopts, "DoubleStep", allowed)) return NULL;
    NdOsm* sub = nd_sub_build(P, o, subopts, NULL, true, "DoubleStep");
    if (!sub) return NULL;
    if (sub->q != 0) {
        mth_message(nd_rk_head(), "dssub", "The DoubleStep sub-method %s has its own error estimate; "
                    "DoubleStep needs a fixed-step method such as ExplicitEuler.", sub->name);
        nd_osm_free(sub);
        return NULL;
    }
    const Expr* le = nd_subopt(subopts, "LocalExtrapolation");
    bool lex = !(le && le->type == EXPR_SYMBOL && le->data.symbol.name == SYM_False);
    NdOsm* M = nd_osm_doublestep_wrap(P, sub, lex);
    double pr[2];
    const Expr* v;
    if (M && (v = nd_subopt(subopts, "StepSizeRatioBounds")) && nd_expr_pair(v, pr) && pr[0] > 0 && pr[1] > 1) {
        M->rmin = pr[0]; M->rmax = pr[1];
    }
    return M;
}

/* ------------------------------------------------------------------ *
 *  Generic wrapper base: delegate step/dense to the sub-method        *
 * ------------------------------------------------------------------ */
typedef struct {
    NdOsm base; NdOsm* sub; size_t d;
    /* Projection */
    size_t m;                 /* invariants                               */
    NdSfun* g;                /* m                                        */
    NdSfun* dg;               /* m*d gradients                            */
    double* g0;               /* m                                        */
    double *G, *GG, *lam, *dl, *r, *Yt, *args;
    int maxit;
    /* OrthogonalProjection */
    size_t n, p;
    double *X, *XtX, *Xn;
} NdWrap;

static bool wrap_step(NdOsm* Mb, NdProblem* P, double t, const double* Y, const double* f0,
                      double h, double* Ynew, double* fnew, double* err, double* h_next) {
    NdWrap* M = (NdWrap*)Mb;
    long before = M->sub->nfev;
    bool ok = M->sub->step(M->sub, P, t, Y, f0, h, Ynew, fnew, err, h_next);
    M->base.nfev += M->sub->nfev - before;
    M->sub->nfev = before;
    return ok;
}

static bool wrap_dense(NdOsm* Mb, NdProblem* P, double theta, double* out) {
    NdWrap* M = (NdWrap*)Mb;
    return M->sub->dense ? M->sub->dense(M->sub, P, theta, out) : false;
}

static void wrap_free(NdOsm* Mb) {
    NdWrap* M = (NdWrap*)Mb;
    nd_osm_free(M->sub);
    for (size_t i = 0; M->g && i < M->m; i++) sfun_free(&M->g[i]);
    for (size_t i = 0; M->dg && i < M->m * M->d; i++) sfun_free(&M->dg[i]);
    free(M->g); free(M->dg); free(M->g0); free(M->G); free(M->GG); free(M->lam); free(M->dl);
    free(M->r); free(M->Yt); free(M->args); free(M->X); free(M->XtX); free(M->Xn);
    free(M);
}

static NdWrap* wrap_new(NdProblem* P, NdOsm* sub, const char* name) {
    NdWrap* M = calloc(1, sizeof(NdWrap));
    if (!M) { nd_osm_free(sub); return NULL; }
    M->base = *sub;            /* inherit order, q, controller, flags */
    M->base.name = name;
    M->base.nfev = 0;
    M->base.stop = false;
    M->base.step = wrap_step;
    M->base.dense = sub->dense ? wrap_dense : NULL;
    M->base.free_fn = wrap_free;
    M->sub = sub; M->d = P->d;
    return M;
}

/* ------------------------------------------------------------------ *
 *  Projection: Y <- Y + G^T lambda with g(Y + G^T lambda) = g(Y0),    *
 *  G = dg/dY at the unprojected Y (simplified Newton, HNW-GNI IV.4)  *
 * ------------------------------------------------------------------ */
static bool proj_post(NdOsm* Mb, NdProblem* P, double t, double* Y) {
    NdWrap* M = (NdWrap*)Mb;
    size_t d = M->d, m = M->m;
    /* the sub-method's own post hook (stiffness test, extrapolation order) */
    if (M->sub->post) { M->sub->post(M->sub, P, t, Y); if (M->sub->stop) Mb->stop = true; }
    for (size_t i = 0; i < m; i++)
        for (size_t j = 0; j < d; j++)
            if (!sfun_eval(&M->dg[i*d + j], P, t, Y, M->args, &M->G[i*d + j])) return false;
    memset(M->lam, 0, sizeof(double) * m);
    memcpy(M->Yt, Y, sizeof(double) * d);
    bool moved = false;
    for (int it = 0; it < M->maxit; it++) {
        double rn = 0.0, gn = 0.0;
        for (size_t i = 0; i < m; i++) {
            double gi;
            if (!sfun_eval(&M->g[i], P, t, M->Yt, M->args, &gi)) return moved;
            M->r[i] = -(gi - M->g0[i]);
            rn = fmax(rn, fabs(M->r[i]));
            gn = fmax(gn, fabs(M->g0[i]));
        }
        if (rn <= 4.0 * 2.2e-16 * (gn + 1.0)) break;
        for (size_t a = 0; a < m; a++)
            for (size_t b = 0; b < m; b++) {
                double acc = 0.0;
                for (size_t j = 0; j < d; j++) acc += M->G[a*d + j] * M->G[b*d + j];
                M->GG[a*m + b] = acc;
            }
        memcpy(M->dl, M->r, sizeof(double) * m);
        if (!nd_dense_solve(m, M->GG, M->dl)) break;
        double dn = 0.0;
        for (size_t i = 0; i < m; i++) { M->lam[i] += M->dl[i]; dn = fmax(dn, fabs(M->dl[i])); }
        for (size_t j = 0; j < d; j++) {
            double acc = 0.0;
            for (size_t i = 0; i < m; i++) acc += M->G[i*d + j] * M->lam[i];
            M->Yt[j] = Y[j] + acc;
        }
        moved = true;
        if (dn == 0.0) break;
    }
    if (moved) memcpy(Y, M->Yt, sizeof(double) * d);
    return moved;
}

NdOsm* nd_osm_projection_from_opts(NdProblem* P, const NdOpts* o, const Expr* subopts) {
    static const char* const allowed[] = { "AccuracyGoal", "Invariants", "IterationSafetyFactor",
        "LinearSolveMethod", "MaxIterations", "Method", "PrecisionGoal", NULL };
    if (!nd_subopts_check(subopts, "Projection", allowed)) return NULL;
    const Expr* inv = nd_subopt(subopts, "Invariants");
    if (!inv || (inv->type == EXPR_SYMBOL && inv->data.symbol.name == SYM_None)) {
        mth_message(nd_rk_head(), "noinv", "The method Projection requires a list of invariants "
                    "given by the Invariants option.");
        return NULL;
    }
    NdOsm* sub = nd_sub_build(P, o, subopts, "ExplicitRungeKutta", false, "Projection");
    if (sub && sub->q == 0 && !sub->needs_fixed && o->starting_step <= 0.0)
        sub = nd_osm_doublestep_wrap(P, sub, true);
    if (!sub) return NULL;
    NdWrap* M = wrap_new(P, sub, "Projection");
    if (!M) return NULL;
    size_t d = P->d;
    size_t m = head_is(inv, SYM_List) ? inv->data.function.arg_count : 1;
    M->m = m;
    M->g = calloc(m, sizeof(NdSfun));
    M->dg = calloc(m * d, sizeof(NdSfun));
    M->g0 = malloc(sizeof(double) * m);
    M->G = malloc(sizeof(double) * m * d);
    M->GG = malloc(sizeof(double) * m * m);
    M->lam = malloc(sizeof(double) * m); M->dl = malloc(sizeof(double) * m);
    M->r = malloc(sizeof(double) * m);
    M->Yt = malloc(sizeof(double) * d); M->args = malloc(sizeof(double) * (d + 1));
    M->maxit = 10;
    int mi;
    const Expr* v = nd_subopt(subopts, "MaxIterations");
    if (v && nd_expr_int(v, &mi) && mi > 0) M->maxit = mi;
    bool ok = true;
    for (size_t i = 0; i < m && ok; i++) {
        const Expr* gi = head_is(inv, SYM_List) ? inv->data.function.args[i] : inv;
        Expr* red = eval_and_free(nd_rk_to_reduced(P, gi));
        for (size_t j = 0; j < d; j++) {
            Expr* a[2] = { expr_copy(red), expr_copy(P->ysym[j]) };
            Expr* dgij = eval_and_free(expr_new_function(expr_new_symbol(SYM_D), a, 2));
            sfun_init(&M->dg[i*d + j], P, dgij);
        }
        sfun_init(&M->g[i], P, red);
        if (!sfun_eval(&M->g[i], P, P->t0, P->Y0, M->args, &M->g0[i])) ok = false;
    }
    if (!ok) {
        mth_message(nd_rk_head(), "ninv", "The invariants of the method Projection did not evaluate "
                    "to real numbers at the initial condition.");
        wrap_free(&M->base);
        return NULL;
    }
    M->base.post = proj_post;
    return &M->base;
}

/* ------------------------------------------------------------------ *
 *  OrthogonalProjection: X <- X (3I - X^T X)/2 (Newton-Schulz) to the *
 *  polar factor, the nearest matrix with orthonormal columns          *
 * ------------------------------------------------------------------ */
static bool oproj_post(NdOsm* Mb, NdProblem* P, double t, double* Y) {
    NdWrap* M = (NdWrap*)Mb;
    if (M->sub->post) { M->sub->post(M->sub, P, t, Y); if (M->sub->stop) Mb->stop = true; }
    size_t n = M->n, p = M->p;
    double* X = Y;
    for (int it = 0; it < M->maxit; it++) {
        double dev = 0.0;
        for (size_t a = 0; a < p; a++)
            for (size_t b = 0; b < p; b++) {
                double acc = 0.0;
                for (size_t i = 0; i < n; i++) acc += X[i*p + a] * X[i*p + b];
                M->XtX[a*p + b] = acc;
                dev = fmax(dev, fabs(acc - (a == b ? 1.0 : 0.0)));
            }
        if (dev <= 4.0 * 2.2e-16 * (double)p) break;
        if (dev >= 1.0) return it > 0;     /* too far from orthonormal: Newton-Schulz diverges */
        for (size_t i = 0; i < n; i++)
            for (size_t b = 0; b < p; b++) {
                double acc = 0.0;
                for (size_t a = 0; a < p; a++)
                    acc += X[i*p + a] * ((a == b ? 3.0 : 0.0) - M->XtX[a*p + b]);
                M->Xn[i*p + b] = 0.5 * acc;
            }
        memcpy(X, M->Xn, sizeof(double) * n * p);
    }
    return true;
}

NdOsm* nd_osm_orthoproj_from_opts(NdProblem* P, const NdOpts* o, const Expr* subopts) {
    static const char* const allowed[] = { "Dimensions", "IterationSafetyFactor", "MaxIterations",
                                           "Method", NULL };
    if (!nd_subopts_check(subopts, "OrthogonalProjection", allowed)) return NULL;
    const Expr* dv = nd_subopt(subopts, "Dimensions");
    double np[2];
    size_t n = 0, p = 0;
    if (dv && nd_expr_pair(dv, np) && np[0] >= 1 && np[1] >= 1) { n = (size_t)np[0]; p = (size_t)np[1]; }
    else if (!dv || (head_is(dv, SYM_List) && dv->data.function.arg_count == 0)) {
        /* a square state: n = p = sqrt(d) */
        size_t r = (size_t)llround(sqrt((double)P->d));
        if (r * r == P->d) { n = p = r; }
    }
    if (n == 0 || n * p != P->d || p > n) {
        mth_message(nd_rk_head(), "opdim", "OrthogonalProjection needs \"Dimensions\" -> {n, p} with "
                    "p <= n and n p equal to the number of solution components (%zu).", P->d);
        return NULL;
    }
    NdOsm* sub = nd_sub_build(P, o, subopts, "ExplicitRungeKutta", false, "OrthogonalProjection");
    if (sub && sub->q == 0 && !sub->needs_fixed && o->starting_step <= 0.0)
        sub = nd_osm_doublestep_wrap(P, sub, true);
    if (!sub) return NULL;
    NdWrap* M = wrap_new(P, sub, "OrthogonalProjection");
    if (!M) return NULL;
    M->n = n; M->p = p;
    M->maxit = 20;
    int mi;
    const Expr* v = nd_subopt(subopts, "MaxIterations");
    if (v && nd_expr_int(v, &mi) && mi > 0) M->maxit = mi;
    M->XtX = malloc(sizeof(double) * p * p);
    M->Xn = malloc(sizeof(double) * n * p);
    M->base.post = oproj_post;
    return &M->base;
}

/* ------------------------------------------------------------------ *
 *  Composition coefficients                                           *
 * ------------------------------------------------------------------ */
/* Symmetric composition of a symmetric order-2 base raising it to order p
 * (even): the triple jump gamma = (g, 1 - 2g, g), g = 1/(2 - 2^(1/(k+1))),
 * applied recursively (Yoshida, Suzuki).  Writes n = 3^(p/2 - 1) step
 * fractions; returns 0 for an unsupported order. */
static int nd_triple_jump(int p, double* g, int cap) {
    if (p <= 2) { if (cap < 1) return 0; g[0] = 1.0; return 1; }
    if (p % 2) return 0;
    int n = nd_triple_jump(p - 2, g, cap);
    if (n == 0 || 3 * n > cap) return 0;
    double a = 1.0 / (2.0 - pow(2.0, 1.0 / (p - 1)));
    double b = 1.0 - 2.0 * a;
    double* tmp = malloc(sizeof(double) * (size_t)n);
    memcpy(tmp, g, sizeof(double) * (size_t)n);
    for (int i = 0; i < n; i++) { g[i] = a * tmp[i]; g[n + i] = b * tmp[i]; g[2*n + i] = a * tmp[i]; }
    free(tmp);
    return 3 * n;
}

/* The step fractions of the reference's symmetric compositions of a
 * symmetric second-order method (the drift coefficients of its
 * SymplecticPartitionedRungeKuttaCoefficients, 25 digits): orders 6, 8 and 10
 * with 11, 19 and 35 stages -- far smaller error constants than the triple
 * jump's 9, 27 and 81. */
static const double SCOMP6[11] = { 0.2137558394587825455551807, 0.1832938140742571391138597, 0.1769281947309894379489881, -0.4432908268117021584962283, 0.1172856043286593538540359, 0.5040547484380273640483278, 0.1172856043286593538540359, -0.4432908268117021584962283, 0.1769281947309894379489881, 0.1832938140742571391138597, 0.2137558394587825455551807 };
static const double SCOMP8[19] = { 0.1023699769191967721794723, 0.1519371954212415004212252, -0.2575850079880041971467535, 0.2220728090735962774528732, 0.1442807910927285716940998, 0.4590241279145425304473899, -0.3508798103500934625590384, 0.1263296938892367436015782, 0.1495114356872198860224908, -0.494122423319329244226675, 0.1495114356872198860224908, 0.1263296938892367436015782, -0.3508798103500934625590384, 0.4590241279145425304473899, 0.1442807910927285716940998, 0.2220728090735962774528732, -0.2575850079880041971467535, 0.1519371954212415004212252, 0.1023699769191967721794723 };
static const double SCOMP10[35] = { 0.07879572252168641926390768, 0.3130961034151085277648125, 0.02791838323507806610952027, -0.2295928415939070941512134, 0.1309620610771648631746569, -0.2697334056545107143446097, 0.07497334315589143566613711, 0.1119934239998102048895751, 0.3661334495462267511931481, -0.3991056301360358978786298, 0.1030873985274710773158028, 0.4114308739558902378207041, -0.004866360583135261762195659, -0.3920333537086399064480819, 0.0519425029624496470371829, 0.05066509075992449633587434, 0.0496743706397298790545688, 0.04931773575959453791768001, 0.0496743706397298790545688, 0.05066509075992449633587434, 0.0519425029624496470371829, -0.3920333537086399064480819, -0.004866360583135261762195659, 0.4114308739558902378207041, 0.1030873985274710773158028, -0.3991056301360358978786298, 0.3661334495462267511931481, 0.1119934239998102048895751, 0.07497334315589143566613711, -0.2697334056545107143446097, 0.1309620610771648631746569, -0.2295928415939070941512134, 0.02791838323507806610952027, 0.3130961034151085277648125, 0.07879572252168641926390768 };

/* Step fractions of a symmetric composition of order p (even) of a symmetric
 * order-2 map: 2 -> {1}; 4 -> Suzuki's five-stage fractal (g, g, 1 - 4g, g, g),
 * g = 1/(4 - 4^(1/3)); 6, 8, 10 -> the tables above; others -> the triple jump.
 * Returns the count (0 = unsupported). */
static int nd_symmetric_composition(int p, double* g, int cap) {
    const double* tab = NULL; int n = 0;
    if (p == 4) {
        if (cap < 5) return 0;
        double a = 1.0 / (4.0 - cbrt(4.0));
        g[0] = g[1] = g[3] = g[4] = a; g[2] = 1.0 - 4.0 * a;
        return 5;
    }
    if (p == 6) { tab = SCOMP6; n = 11; }
    if (p == 8) { tab = SCOMP8; n = 19; }
    if (p == 10) { tab = SCOMP10; n = 35; }
    if (tab) { if (n > cap) return 0; memcpy(g, tab, sizeof(double) * (size_t)n); return n; }
    return nd_triple_jump(p, g, cap);
}

/* ------------------------------------------------------------------ *
 *  SymplecticPartitionedRungeKutta                                    *
 * ------------------------------------------------------------------ */
typedef struct {
    NdOsm base; size_t d;
    bool* isq;                  /* reduced component is a position            */
    /* stage i: the kick p += a_i h dp/dt(q), then the drift q += b_i h dq/dt(p)
     * -- the reference's coefficient layout {{a_1, ...}, {b_1, ...}} */
    int ns; double *a, *b;
    double *Yw, *fw;
} NdSprk;

static bool sprk_step(NdOsm* Mb, NdProblem* P, double t, const double* Y, const double* f0,
                      double h, double* Ynew, double* fnew, double* err, double* h_next) {
    (void)f0; (void)fnew; (void)err; (void)h_next;
    NdSprk* M = (NdSprk*)Mb;
    size_t d = M->d;
    memcpy(M->Yw, Y, sizeof(double) * d);
    double tq = t;
    for (int i = 0; i < M->ns; i++) {
        if (M->a[i] != 0.0) {
            if (!nd_osm_rhs(Mb, P, tq, M->Yw, M->fw)) return false;
            for (size_t c = 0; c < d; c++) if (!M->isq[c]) M->Yw[c] += M->a[i] * h * M->fw[c];
        }
        if (M->b[i] != 0.0) {
            if (!nd_osm_rhs(Mb, P, tq, M->Yw, M->fw)) return false;
            for (size_t c = 0; c < d; c++) if (M->isq[c]) M->Yw[c] += M->b[i] * h * M->fw[c];
            tq += M->b[i] * h;
        }
    }
    memcpy(Ynew, M->Yw, sizeof(double) * d);
    return true;
}

static void sprk_free(NdOsm* Mb) {
    NdSprk* M = (NdSprk*)Mb;
    free(M->isq); free(M->a); free(M->b); free(M->Yw); free(M->fw);
    free(M);
}

/* Order 3: Ruth's method, the reference's SymplecticPartitionedRungeKutta-
 * Coefficients (algebraic numbers, 20 digits). */
static const double SPRK3_A[3] = { 0.26833009578175992496, -0.18799161879915978201, 0.91966152301739985705 };
static const double SPRK3_B[3] = { 0.91966152301739985705, -0.18799161879915978201, 0.26833009578175992496 };
NdOsm* nd_osm_sprk_from_opts(NdProblem* P, const NdOpts* o, const Expr* subopts) {
    (void)o;
    static const char* const allowed[] = { "Coefficients", "DifferenceOrder", "PositionVariables", NULL };
    if (!nd_subopts_check(subopts, "SymplecticPartitionedRungeKutta", allowed)) return NULL;
    size_t d = P->d;
    bool* isq = calloc(d, sizeof(bool));
    const Expr* pv = nd_subopt(subopts, "PositionVariables");
    size_t npos = 0;
    if (pv && head_is(pv, SYM_List)) {
        for (size_t i = 0; i < pv->data.function.arg_count; i++) {
            Expr* r = nd_rk_to_reduced(P, pv->data.function.args[i]);
            bool found = false;
            for (size_t c = 0; c < d && !found; c++)
                if (r && P->ysym[c] && expr_eq(r, P->ysym[c])) { isq[c] = true; found = true; npos++; }
            expr_free(r);
            if (!found) {
                char* s = nd_rk_str(pv->data.function.args[i]);
                mth_message(nd_rk_head(), "pvar", "Position variable %s is not a dependent variable of "
                            "the system.", s ? s : "?");
                free(s); free(isq);
                return NULL;
            }
        }
    }
    if (npos == 0) {
        /* second-order equations u'' == F(u): u is the position, u' the momentum */
        if (d % 2) {
            mth_message(nd_rk_head(), "pvar", "SymplecticPartitionedRungeKutta needs \"PositionVariables\" "
                        "-> {q1[t], ...} for this system.");
            free(isq);
            return NULL;
        }
        for (size_t k = 0; k < P->nfun; k++) isq[P->fun_state0[k]] = true;
        for (size_t c = 0; c < d; c++) if (isq[c]) npos++;
        if (2 * npos != d) {
            mth_message(nd_rk_head(), "pvar", "SymplecticPartitionedRungeKutta needs \"PositionVariables\" "
                        "-> {q1[t], ...} for this system.");
            free(isq);
            return NULL;
        }
    }
    /* Automatic: from the precision goal, as the reference (order 2 at
     * PrecisionGoal 4, order 8 at the default 8) */
    double pg = P->tol.rtol > 0.0 ? -log10(P->tol.rtol) : 16.0;
    int p = pg < 5.0 ? 2 : pg < 6.5 ? 6 : pg < 9.5 ? 8 : 10;
    const Expr* dv = nd_subopt(subopts, "DifferenceOrder");
    if (!nd_is_automatic(dv) && (!nd_expr_int(dv, &p) || !(p == 1 || p == 2 || p == 3 || p == 4
                                                           || p == 6 || p == 8 || p == 10))) {
        mth_message(nd_rk_head(), "sprkord", "SymplecticPartitionedRungeKutta has DifferenceOrder 1, 2, 3, 4, "
                    "6, 8 or 10.");
        free(isq);
        return NULL;
    }
    NdSprk* M = calloc(1, sizeof(NdSprk));
    nd_osm_defaults(&M->base);
    M->d = d; M->isq = isq;
    M->base.name = "SymplecticPartitionedRungeKutta";
    M->base.order = p;
    M->base.q = 0;
    M->base.needs_fixed = true;
    M->base.symmetric = (p % 2 == 0);
    M->base.step = sprk_step;
    M->base.free_fn = sprk_free;
    M->Yw = malloc(sizeof(double) * d); M->fw = malloc(sizeof(double) * d);
    if (p == 1) {
        M->ns = 1; M->a = malloc(sizeof(double)); M->b = malloc(sizeof(double));
        M->a[0] = 1.0; M->b[0] = 1.0;
    } else if (p == 3) {
        M->ns = 3;
        M->a = malloc(sizeof(double) * 3); M->b = malloc(sizeof(double) * 3);
        memcpy(M->a, SPRK3_A, sizeof(double) * 3);
        memcpy(M->b, SPRK3_B, sizeof(double) * 3);
    } else {
        /* Stormer-Verlet (kick h/2, drift h, kick h/2: the reference's order 2),
         * composed to orders 4..10 (nd_symmetric_composition); adjacent kicks
         * merge.  This reproduces the reference's coefficient tables. */
        double g[81];
        int n = nd_symmetric_composition(p, g, 81);
        M->a = malloc(sizeof(double) * (size_t)(n + 1));
        M->b = malloc(sizeof(double) * (size_t)(n + 1));
        int ns = 0;
        double pending = 0.0;
        for (int i = 0; i < n; i++) {
            M->a[ns] = pending + 0.5 * g[i];
            M->b[ns] = g[i];
            ns++;
            pending = 0.5 * g[i];
        }
        M->a[ns] = pending; M->b[ns] = 0.0; ns++;
        M->ns = ns;
    }
    return &M->base;
}

/* ------------------------------------------------------------------ *
 *  Composition: Y <- Phi_{g_s h} o ... o Phi_{g_1 h} (Y)              *
 * ------------------------------------------------------------------ */
typedef struct {
    NdOsm base; size_t d;
    int ns; NdOsm** sub; double* g;   /* stage i uses sub[i] with g[i] h (borrowed) */
    int nown; NdOsm** own;            /* the distinct submethods (owned)            */
    double *Yw, *fw, *Yo;
} NdComp;

static bool comp_step(NdOsm* Mb, NdProblem* P, double t, const double* Y, const double* f0,
                      double h, double* Ynew, double* fnew, double* err, double* h_next) {
    (void)fnew; (void)err; (void)h_next;
    NdComp* M = (NdComp*)Mb;
    size_t d = M->d;
    memcpy(M->Yw, Y, sizeof(double) * d);
    double tt = t;
    for (int i = 0; i < M->ns; i++) {
        if (i == 0) memcpy(M->fw, f0, sizeof(double) * d);
        else if (!nd_osm_rhs(Mb, P, tt, M->Yw, M->fw)) return false;
        double e = 0.0, hn = 0.0;
        NdOsm* S = M->sub[i];
        long before = S->nfev;
        if (!S->step(S, P, tt, M->Yw, M->fw, M->g[i] * h, M->Yo, NULL, &e, &hn)) return false;
        Mb->nfev += S->nfev - before; S->nfev = before;
        memcpy(M->Yw, M->Yo, sizeof(double) * d);
        tt += M->g[i] * h;
    }
    memcpy(Ynew, M->Yw, sizeof(double) * d);
    return true;
}

static void comp_free(NdOsm* Mb) {
    NdComp* M = (NdComp*)Mb;
    for (int i = 0; i < M->nown; i++) nd_osm_free(M->own[i]);
    free(M->own); free(M->sub); free(M->g); free(M->Yw); free(M->fw); free(M->Yo);
    free(M);
}

NdOsm* nd_osm_composition_from_opts(NdProblem* P, const NdOpts* o, const Expr* subopts) {
    static const char* const allowed[] = { "Coefficients", "DifferenceOrder", "Method", NULL };
    if (!nd_subopts_check(subopts, "Composition", allowed)) return NULL;
    const Expr* mv = nd_subopt(subopts, "Method");
    if (!mv || !head_is(mv, SYM_List) || mv->data.function.arg_count == 0) {
        char* s = nd_rk_str(mv);
        mth_message(nd_rk_head(), "submtds", "%s is not a valid list of submethods of the method Composition.",
                    s ? s : "None");
        free(s);
        return NULL;
    }
    size_t nm = mv->data.function.arg_count;
    NdComp* M = calloc(1, sizeof(NdComp));
    nd_osm_defaults(&M->base);
    size_t d = P->d;
    M->d = d;
    M->base.name = "Composition";
    M->base.q = 0;
    M->base.needs_fixed = true;
    M->base.step = comp_step;
    M->base.free_fn = comp_free;
    M->Yw = malloc(sizeof(double) * d); M->fw = malloc(sizeof(double) * d); M->Yo = malloc(sizeof(double) * d);
    NdOsm** subs = calloc(nm, sizeof(NdOsm*));
    for (size_t i = 0; i < nm; i++) {
        subs[i] = nd_osm_build(P, o, mv->data.function.args[i], NULL);
        if (!subs[i]) { for (size_t j = 0; j < i; j++) nd_osm_free(subs[j]); free(subs); comp_free(&M->base); return NULL; }
    }
    const Expr* cf = nd_subopt(subopts, "Coefficients");
    double gbuf[81];
    int ng = 0;
    int p = 4;
    const Expr* dv = nd_subopt(subopts, "DifferenceOrder");
    if (!nd_is_automatic(dv)) nd_expr_int(dv, &p);
    if (cf && !nd_is_automatic(cf)) {
        Expr* cv = cf->type == EXPR_SYMBOL
            ? eval_and_free(expr_new_function(expr_copy((Expr*)cf),
                  (Expr*[]){ expr_new_integer(p), expr_new_symbol(SYM_MachinePrecision) }, 2))
            : expr_copy((Expr*)cf);
        Expr* nv = cv ? numericalize(cv, numeric_machine_spec()) : NULL;
        expr_free(cv);
        if (nv && head_is(nv, SYM_List) && nv->data.function.arg_count >= 1 && nv->data.function.arg_count <= 81) {
            ng = (int)nv->data.function.arg_count;
            for (int i = 0; i < ng; i++) if (!nd_to_double(nv->data.function.args[i], &gbuf[i])) ng = 0;
        }
        expr_free(nv);
        if (ng == 0 || (nm > 1 && (size_t)ng != nm)) {
            char* s = nd_rk_str(cf);
            mth_message(nd_rk_head(), "ccoef", "Coefficients -> %s of the method Composition must give a "
                        "list of step fractions, one per submethod.", s ? s : "?");
            free(s);
            for (size_t j = 0; j < nm; j++) nd_osm_free(subs[j]);
            free(subs); comp_free(&M->base);
            return NULL;
        }
    } else {
        if (nm > 1) {
            /* one submethod each, equal fractions summing to 1 */
            ng = (int)nm;
            for (int i = 0; i < ng; i++) gbuf[i] = 1.0 / ng;
        } else {
            ng = nd_symmetric_composition(p, gbuf, 81);
            if (ng == 0 || subs[0]->order != 2 || !subs[0]->symmetric) {
                mth_message(nd_rk_head(), "cord", "Composition to DifferenceOrder -> %d needs a symmetric "
                            "second-order submethod (such as {\"SymplecticPartitionedRungeKutta\", "
                            "\"DifferenceOrder\" -> 2}) and an even order; or give \"Coefficients\".", p);
                for (size_t j = 0; j < nm; j++) nd_osm_free(subs[j]);
                free(subs); comp_free(&M->base);
                return NULL;
            }
        }
    }
    M->ns = ng;
    M->g = malloc(sizeof(double) * (size_t)ng);
    memcpy(M->g, gbuf, sizeof(double) * (size_t)ng);
    M->sub = malloc(sizeof(NdOsm*) * (size_t)ng);
    for (int i = 0; i < ng; i++) M->sub[i] = subs[nm > 1 ? (size_t)i : 0];
    M->own = subs; M->nown = (int)nm;
    M->base.order = (nm == 1 && !(cf && !nd_is_automatic(cf))) ? p : subs[0]->order;
    M->base.symmetric = true;
    return &M->base;
}

/* ------------------------------------------------------------------ *
 *  Splitting                                                          *
 * ------------------------------------------------------------------ */
typedef struct {
    NdOsm base; size_t d;
    int npieces;
    NdProblem* Pk;          /* npieces sub-problems (f replaced)        */
    NdOsm** sub;            /* npieces                                  */
    int ns; int* piece; double* g;
    double *Yw, *fw, *Yo;
} NdSplit;

static bool split_step(NdOsm* Mb, NdProblem* P, double t, const double* Y, const double* f0,
                       double h, double* Ynew, double* fnew, double* err, double* h_next) {
    (void)P; (void)f0; (void)fnew; (void)err; (void)h_next;
    NdSplit* M = (NdSplit*)Mb;
    size_t d = M->d;
    memcpy(M->Yw, Y, sizeof(double) * d);
    for (int i = 0; i < M->ns; i++) {
        int k = M->piece[i];
        NdProblem* Q = &M->Pk[k];
        Q->tol = P->tol;
        if (!nd_osm_rhs(Mb, Q, t, M->Yw, M->fw)) return false;
        double e = 0.0, hn = 0.0;
        NdOsm* S = M->sub[k];
        long before = S->nfev;
        if (!S->step(S, Q, t, M->Yw, M->fw, M->g[i] * h, M->Yo, NULL, &e, &hn)) return false;
        Mb->nfev += S->nfev - before; S->nfev = before;
        memcpy(M->Yw, M->Yo, sizeof(double) * d);
    }
    memcpy(Ynew, M->Yw, sizeof(double) * d);
    return true;
}

static void split_free(NdOsm* Mb) {
    NdSplit* M = (NdSplit*)Mb;
    for (int k = 0; k < M->npieces; k++) {
        nd_osm_free(M->sub ? M->sub[k] : NULL);
        if (M->Pk) {
            NdProblem* Q = &M->Pk[k];
            if (Q->f) { for (size_t i = 0; i < M->d; i++) expr_free(Q->f[i]); free(Q->f); }
            if (Q->compiled) nd_compiled_free(Q->compiled);
            if (Q->jac) {
                for (size_t i = 0; i < M->d; i++) {
                    for (size_t j = 0; j < M->d; j++) expr_free(Q->jac[i][j]);
                    free(Q->jac[i]);
                }
                free(Q->jac);
            }
        }
    }
    free(M->Pk); free(M->sub); free(M->piece); free(M->g); free(M->Yw); free(M->fw); free(M->Yo);
    free(M);
}

NdOsm* nd_osm_splitting_from_opts(NdProblem* P, const NdOpts* o, const Expr* subopts) {
    static const char* const allowed[] = { "Coefficients", "DifferenceOrder", "Equations", "Method", NULL };
    if (!nd_subopts_check(subopts, "Splitting", allowed)) return NULL;
    const Expr* ev = nd_subopt(subopts, "Equations");
    const Expr* mv = nd_subopt(subopts, "Method");
    if (!ev || !head_is(ev, SYM_List) || ev->data.function.arg_count < 2
        || !mv || !head_is(mv, SYM_List) || mv->data.function.arg_count != ev->data.function.arg_count) {
        mth_message(nd_rk_head(), "ndspe", "Splitting needs \"Equations\" -> {eqs1, eqs2, ...} and "
                    "Method -> {m1, m2, ...}, one method per piece.");
        return NULL;
    }
    size_t d = P->d;
    int np = (int)ev->data.function.arg_count;
    NdSplit* M = calloc(1, sizeof(NdSplit));
    nd_osm_defaults(&M->base);
    M->d = d;
    M->base.name = "Splitting";
    M->base.q = 0;
    M->base.needs_fixed = true;
    M->base.step = split_step;
    M->base.free_fn = split_free;
    M->npieces = np;
    M->Pk = calloc((size_t)np, sizeof(NdProblem));
    M->sub = calloc((size_t)np, sizeof(NdOsm*));
    M->Yw = malloc(sizeof(double) * d); M->fw = malloc(sizeof(double) * d); M->Yo = malloc(sizeof(double) * d);
    bool ok = true;
    for (int k = 0; k < np && ok; k++) {
        NdProblem* Q = &M->Pk[k];
        *Q = *P;
        Q->compiled = NULL; Q->compile_failed = false; Q->op = NULL; Q->events = NULL;
        Q->jac = NULL; Q->jac_built = false; Q->ac_prec = NULL; Q->ac_prec_tried = false;
        Q->f = calloc(d, sizeof(Expr*));
        const Expr* eqs = ev->data.function.args[k];
        size_t ne = head_is(eqs, SYM_List) ? eqs->data.function.arg_count : 1;
        for (size_t e = 0; e < ne && ok; e++) {
            const Expr* eq = head_is(eqs, SYM_List) ? eqs->data.function.args[e] : eqs;
            if (!head_is(eq, SYM_Equal) || eq->data.function.arg_count != 2) { ok = false; break; }
            /* lhs u^(m)[t], m >= 1: sets the component of u^(m-1) */
            const Expr* lhs = eq->data.function.args[0];
            size_t comp = d;
            if (!nd_rk_deriv_component(P, lhs, &comp)) comp = d;
            if (comp == d) { ok = false; break; }
            expr_free(Q->f[comp]);
            Q->f[comp] = eval_and_free(nd_rk_to_reduced(P, eq->data.function.args[1]));
        }
        for (size_t c = 0; c < d; c++) if (!Q->f[c]) Q->f[c] = expr_new_integer(0);
        if (ok) {
            M->sub[k] = nd_osm_build(Q, o, mv->data.function.args[k], NULL);
            if (!M->sub[k]) ok = false;
        }
    }
    if (!ok) {
        mth_message(nd_rk_head(), "ndspe", "Unable to process the equations of the method Splitting: each "
                    "piece must be a list of equations u'[t] == rhs for the dependent variables.");
        split_free(&M->base);
        return NULL;
    }
    /* coefficients: given, or Lie (2 pieces) / Strang (3 pieces, A B A) */
    const Expr* cf = nd_subopt(subopts, "Coefficients");
    int p = np == 2 ? 1 : 2;
    const Expr* dv = nd_subopt(subopts, "DifferenceOrder");
    if (!nd_is_automatic(dv)) nd_expr_int(dv, &p);
    if (cf && head_is(cf, SYM_List) && (int)cf->data.function.arg_count == np) {
        M->ns = np;
        M->piece = malloc(sizeof(int) * (size_t)np); M->g = malloc(sizeof(double) * (size_t)np);
        for (int i = 0; i < np; i++) { M->piece[i] = i; if (!nd_expr_real(cf->data.function.args[i], &M->g[i])) M->g[i] = 0; }
        M->base.order = p;
    } else if (np == 2 || (np == 3 && p <= 2)) {
        M->ns = np;
        M->piece = malloc(sizeof(int) * (size_t)np); M->g = malloc(sizeof(double) * (size_t)np);
        for (int i = 0; i < np; i++) M->piece[i] = i;
        if (np == 2) { M->g[0] = 1.0; M->g[1] = 1.0; M->base.order = 1; }
        else { M->g[0] = 0.5; M->g[1] = 1.0; M->g[2] = 0.5; M->base.order = 2; }
    } else if (np == 3 && p >= 4 && p % 2 == 0) {
        /* Strang (A B A, symmetric order 2) composed by the triple jump */
        double gj[81];
        int nj = nd_symmetric_composition(p, gj, 27);
        M->ns = 3 * nj;
        M->piece = malloc(sizeof(int) * (size_t)M->ns); M->g = malloc(sizeof(double) * (size_t)M->ns);
        for (int j = 0; j < nj; j++) {
            M->piece[3*j] = 0; M->g[3*j] = 0.5 * gj[j];
            M->piece[3*j + 1] = 1; M->g[3*j + 1] = gj[j];
            M->piece[3*j + 2] = 2; M->g[3*j + 2] = 0.5 * gj[j];
        }
        M->base.order = p;
    } else {
        mth_message(nd_rk_head(), "ndspe", "Splitting with %d pieces needs \"Coefficients\" -> a list of %d "
                    "step fractions.", np, np);
        split_free(&M->base);
        return NULL;
    }
    return &M->base;
}

/* ------------------------------------------------------------------ *
 *  LocallyExact: Y <- Y + h phi1(h J) f, by exp of [[hJ, hf], [0, 0]] *
 * ------------------------------------------------------------------ */
typedef struct {
    NdOsm base; size_t d;
    double *J, *E, *T1, *T2, *Acc, *args;
    NdSfun* jac;            /* d*d exact derivatives (NULL: nd_jacobian_real) */
} NdLocEx;

/* E = exp(A), A n x n, by scaling and squaring with a degree-18 Taylor sum. */
static void nd_expm(size_t n, const double* A, double* E, double* T1, double* T2) {
    double nrm = 0.0;
    for (size_t i = 0; i < n; i++) {
        double rs = 0.0;
        for (size_t j = 0; j < n; j++) rs += fabs(A[i*n + j]);
        if (rs > nrm) nrm = rs;
    }
    int sq = 0;
    while (nrm > 0.5 && sq < 60) { nrm *= 0.5; sq++; }
    double sc = ldexp(1.0, -sq);
    /* T1 = A sc; E = I + T1 + T1^2/2 + ... (Horner) */
    for (size_t i = 0; i < n * n; i++) T1[i] = A[i] * sc;
    for (size_t i = 0; i < n * n; i++) E[i] = 0.0;
    for (size_t i = 0; i < n; i++) E[i*n + i] = 1.0;
    for (int k = 18; k >= 1; k--) {
        /* E = I + T1 E / k */
        for (size_t i = 0; i < n; i++)
            for (size_t j = 0; j < n; j++) {
                double acc = 0.0;
                for (size_t l = 0; l < n; l++) acc += T1[i*n + l] * E[l*n + j];
                T2[i*n + j] = (i == j ? 1.0 : 0.0) + acc / k;
            }
        memcpy(E, T2, sizeof(double) * n * n);
    }
    for (int s = 0; s < sq; s++) {
        for (size_t i = 0; i < n; i++)
            for (size_t j = 0; j < n; j++) {
                double acc = 0.0;
                for (size_t l = 0; l < n; l++) acc += E[i*n + l] * E[l*n + j];
                T2[i*n + j] = acc;
            }
        memcpy(E, T2, sizeof(double) * n * n);
    }
}

static bool le_step(NdOsm* Mb, NdProblem* P, double t, const double* Y, const double* f0,
                    double h, double* Ynew, double* fnew, double* err, double* h_next) {
    (void)fnew; (void)err; (void)h_next;
    NdLocEx* M = (NdLocEx*)Mb;
    size_t d = M->d, n = d + 1;
    if (M->jac) {
        for (size_t i = 0; i < d * d; i++)
            if (!sfun_eval(&M->jac[i], P, t, Y, M->args, &M->J[i])) return false;
    } else if (!nd_jacobian_real(P, t, Y, M->J)) return false;
    for (size_t i = 0; i < n * n; i++) M->Acc[i] = 0.0;
    for (size_t i = 0; i < d; i++) {
        for (size_t j = 0; j < d; j++) M->Acc[i*n + j] = h * M->J[i*d + j];
        M->Acc[i*n + d] = h * f0[i];
    }
    nd_expm(n, M->Acc, M->E, M->T1, M->T2);
    for (size_t i = 0; i < d; i++) Ynew[i] = Y[i] + M->E[i*n + d];
    return true;
}

static void le_free(NdOsm* Mb) {
    NdLocEx* M = (NdLocEx*)Mb;
    for (size_t i = 0; M->jac && i < M->d * M->d; i++) sfun_free(&M->jac[i]);
    free(M->jac); free(M->args);
    free(M->J); free(M->E); free(M->T1); free(M->T2); free(M->Acc);
    free(M);
}

NdOsm* nd_osm_locallyexact_new(NdProblem* P) {
    NdLocEx* M = calloc(1, sizeof(NdLocEx));
    nd_osm_defaults(&M->base);
    size_t d = P->d, n = d + 1;
    M->d = d;
    M->base.name = "LocallyExact";
    M->base.order = 1;
    M->base.q = 0;
    M->base.step = le_step;
    M->base.free_fn = le_free;
    M->J = malloc(sizeof(double) * d * d);
    M->E = malloc(sizeof(double) * n * n); M->T1 = malloc(sizeof(double) * n * n);
    M->T2 = malloc(sizeof(double) * n * n); M->Acc = malloc(sizeof(double) * n * n);
    M->args = malloc(sizeof(double) * (d + 1));
    /* the exact Jacobian (a finite-difference one would cost the method its
     * exactness on linear systems: ~1e-9 relative); small systems only */
    if (P->f && P->ysym && d <= 64) {
        M->jac = calloc(d * d, sizeof(NdSfun));
        for (size_t i = 0; i < d; i++)
            for (size_t j = 0; j < d; j++) {
                Expr* a[2] = { expr_copy(P->f[i]), expr_copy(P->ysym[j]) };
                sfun_init(&M->jac[i*d + j], P, eval_and_free(expr_new_function(expr_new_symbol(SYM_D), a, 2)));
            }
    }
    return &M->base;
}
