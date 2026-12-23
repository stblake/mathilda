/* Mathilda — NDSolve arbitrary-precision integrator.
 *
 * A genuine MPFR path: the state vector Y, the independent variable t and the
 * step size h are all carried as mpfr_t at a guard-padded working precision, so
 * non-autonomous right-hand sides f(t, Y) are evaluated at full precision.  The
 * adaptive step-size control (a scalar error ratio) is done in double, which is
 * ample for step selection.  Reuses the same tableaux as the machine path
 * (ndsolve_tableau.h).  Only the explicit methods are provided here; a
 * high-precision request for an implicit/multistep method uses the adaptive
 * DOPRI5 integrator (a note is emitted by the front-end). */
#include "ndsolve_common.h"
#include "ndsolve_mpfr_internal.h"
#include "../sym_names.h"
#include "../eval.h"
#include "../common.h"
#include "../arithmetic.h"
#include "../compile/autocompile.h"   /* autocompile_new_prec / autocompiled_eval_mpfr */
#include "../sym_intern.h"            /* expr_new_symbol for the independent variable */
#include "../interp.h"                /* INTERP_MAX_SUPPLIED */
#include "ndsolve_taylor.h"
#include "ndsolve_events.h"
#include "../message.h"                /* mth_message: Quiet/Check funnel */
#include <math.h>
#include <float.h>
#include <stdlib.h>

/* nd_ac_prec_free frees the (optional) MPFR RHS autocompiled fast path on an
 * NdProblem. It is declared unconditionally in ndsolve_common.h and called from
 * every teardown site (ndsolve.c + MoL), all compiled in every config, so it
 * must be defined unconditionally too: the ac_prec field and autocompiled_free()
 * both exist without MPFR, where it is simply a null-checked no-op. It used to
 * live inside the file-wide #ifdef USE_MPFR below, leaving it undefined on the
 * no-MPFR build — a link error that surfaced only once that build compiled. */
void nd_ac_prec_free(NdProblem* P) {
    if (!P || !P->ac_prec) return;
    for (size_t i = 0; i < P->d; i++)
        if (P->ac_prec[i]) autocompiled_free(P->ac_prec[i]);
    free(P->ac_prec);
    P->ac_prec = NULL;
}

#ifdef USE_MPFR

/* ---- mpfr vector helpers ---- */
mpfr_t* mp_vec(size_t n, long bits) {
    mpfr_t* v = malloc(sizeof(mpfr_t) * n);
    for (size_t i = 0; i < n; i++) mpfr_init2(v[i], bits);
    return v;
}
void mp_vec_free(mpfr_t* v, size_t n) {
    if (!v) return;
    for (size_t i = 0; i < n; i++) mpfr_clear(v[i]);
    free(v);
}

/* One-shot lazy compile of the reduced RHS in MPFR: one program per component as
 * a function of {y_0, ..., y_{d-1}, t}.  All components must compile (a partial
 * compile is discarded), and — matching the machine path — nothing is compiled
 * when an EvaluationMonitor is attached.  Compiled at `bits` (the guard-padded
 * working precision), so the compiled result carries the same guard digits the
 * interpreter path produces and the two agree before the final truncation. */
static void nd_rhs_mpfr_compile(NdProblem* P, long bits) {
    P->ac_prec_ok = false;
    if (P->eval_monitor) return;
    size_t d = P->d;
    struct AutoCompiled** acs = calloc(d ? d : 1, sizeof *acs);
    const Expr** vars = malloc((d + 1) * sizeof *vars);
    if (!acs || !vars) { free(acs); free(vars); return; }
    for (size_t i = 0; i < d; i++) vars[i] = P->ysym[i];   /* borrowed EXPR_SYMBOLs */
    Expr* tsym = expr_new_symbol(P->tvar);
    vars[d] = tsym;
    bool all = true;
    for (size_t i = 0; i < d; i++) {
        acs[i] = autocompile_new_prec(P->f[i], vars, d + 1, bits);
        if (!acs[i]) { all = false; break; }
    }
    expr_free(tsym);
    free(vars);
    if (!all) {
        for (size_t i = 0; i < d; i++) if (acs[i]) autocompiled_free(acs[i]);
        free(acs);
        return;
    }
    P->ac_prec = acs;
    P->ac_prec_ok = true;
}

/* Evaluate the reduced RHS at (t, Y) in MPFR: out[i] = f_i(t, Y). */
bool nd_rhs_mpfr(NdProblem* P, const mpfr_t t, mpfr_t* Y, mpfr_t* out, long bits) {
    size_t d = P->d;

    if (!P->ac_prec_tried) { P->ac_prec_tried = true; nd_rhs_mpfr_compile(P, bits); }

    /* Compiled fast path: every component compiled (implies no EvaluationMonitor).
     * The RHS state (t, Y) is wrapped into EXPR_MPFR sample points — the same
     * wrap the interpreter path does for binding — and each component's compiled
     * program returns f_i at the working precision.  A component that returns NULL
     * (the interpreter would go complex / hit a pole there) drops the whole call
     * to the interpreter below, which supplies that value. */
    if (P->ac_prec_ok) {
        Expr** xs = malloc((d + 1) * sizeof *xs);
        if (xs) {
            for (size_t i = 0; i < d; i++) xs[i] = expr_new_mpfr_copy(Y[i]);
            xs[d] = expr_new_mpfr_copy(t);
            mpfr_t im; mpfr_init2(im, bits);
            bool ok = true;
            for (size_t i = 0; i < d && ok; i++) {
                Expr* r = autocompiled_eval_mpfr(P->ac_prec[i], (const Expr* const*)xs);
                bool inexact;
                if (!r || !get_approx_mpfr(r, out[i], im, &inexact) || !mpfr_number_p(out[i]))
                    ok = false;
                expr_free(r);
            }
            mpfr_clear(im);
            for (size_t i = 0; i <= d; i++) expr_free(xs[i]);
            free(xs);
            if (ok) return true;   /* else fall through to the interpreter */
        }
    }

    nd_bind_set(&P->bind_t, expr_new_mpfr_copy(t));
    for (size_t i = 0; i < d; i++) nd_bind_set(&P->bind_y[i], expr_new_mpfr_copy(Y[i]));
    eval_clock_bump();
    if (P->eval_monitor) { Expr* m = eval_and_free(expr_copy(P->eval_monitor)); expr_free(m); }
    mpfr_t im; mpfr_init2(im, bits);
    bool ok = true;
    for (size_t i = 0; i < d && ok; i++) {
        arith_warnings_mute_push();
        Expr* raw = eval_and_free(expr_copy(P->f[i]));
        arith_warnings_mute_pop();
        if (!raw) { ok = false; break; }
        Expr* num = numericalize(raw, P->spec);
        expr_free(raw);
        bool inexact;
        if (!num || !get_approx_mpfr(num, out[i], im, &inexact) || !mpfr_number_p(out[i]))
            ok = false;
        expr_free(num);
    }
    mpfr_clear(im);
    return ok;
}

/* The precision at which a step size is "effectively zero": the precision the
 * solution's abscissae are returned at (the working bits less the 64 guard
 * bits nd_solve_mpfr adds), not the guard-padded one.  A step below a few
 * hundred ulps of t at the returned precision would give nodes that round to
 * the same abscissa -- toward a singular point the steps shrink geometrically
 * and the integrator went on 16 digits past the returned precision, where
 * the nodes collapsed onto the endpoint with derivatives of order 10^1000. */
long mp_resolution_bits(long bits) {
    long r = bits > 64 + 53 ? bits - 64 : 53;
    return r > 1000 ? 1000 : r;
}

/* The Dormand-Prince 5(4) tableau as exact rationals, rounded once to the
 * working precision.  The double tableau (ndsolve_tableau.h) is exact only to
 * ~1e-17, so a step built from it satisfies the order conditions only to that
 * level: the method's own truncation error then floors near 1e-17 however far
 * the step and the working precision are pushed. */
typedef struct { long bits; mpfr_t c[7], a[7][6], b[7], e[7]; } MpDopri;

static const long DPQ_C[7][2] = { {0,1}, {1,5}, {3,10}, {4,5}, {8,9}, {1,1}, {1,1} };
static const long DPQ_A[7][6][2] = {
    { {0,1} },
    { {1,5} },
    { {3,40}, {9,40} },
    { {44,45}, {-56,15}, {32,9} },
    { {19372,6561}, {-25360,2187}, {64448,6561}, {-212,729} },
    { {9017,3168}, {-355,33}, {46732,5247}, {49,176}, {-5103,18656} },
    { {35,384}, {0,1}, {500,1113}, {125,192}, {-2187,6784}, {11,84} }
};
static const long DPQ_B[7][2] = { {35,384}, {0,1}, {500,1113}, {125,192},
                                  {-2187,6784}, {11,84}, {0,1} };
static const long DPQ_E[7][2] = { {71,57600}, {0,1}, {-71,16695}, {71,1920},
                                  {-17253,339200}, {22,525}, {-1,40} };

static void mpq_set_ratio(mpfr_t out, const long q[2]) {
    mpfr_set_si(out, q[0], MPFR_RNDN);
    mpfr_div_si(out, out, q[1], MPFR_RNDN);
}
static void mp_dopri_init(MpDopri* T, long bits) {
    T->bits = bits;
    for (int s = 0; s < 7; s++) {
        mpfr_init2(T->c[s], bits); mpq_set_ratio(T->c[s], DPQ_C[s]);
        mpfr_init2(T->b[s], bits); mpq_set_ratio(T->b[s], DPQ_B[s]);
        mpfr_init2(T->e[s], bits); mpq_set_ratio(T->e[s], DPQ_E[s]);
        for (int j = 0; j < 6; j++) {
            mpfr_init2(T->a[s][j], bits);
            if (j < s) mpq_set_ratio(T->a[s][j], DPQ_A[s][j]);
            else mpfr_set_zero(T->a[s][j], 1);
        }
    }
}
static void mp_dopri_clear(MpDopri* T) {
    for (int s = 0; s < 7; s++) {
        mpfr_clear(T->c[s]); mpfr_clear(T->b[s]); mpfr_clear(T->e[s]);
        for (int j = 0; j < 6; j++) mpfr_clear(T->a[s][j]);
    }
}

/* One DOPRI5 step in MPFR from (t, Y) by h.  Writes Ynew, and (adaptive) the
 * error estimate into Yerr.  k must hold 7*d mpfr slots. */
static bool dopri5_mpfr(NdProblem* P, const MpDopri* T, const mpfr_t t, mpfr_t* Y,
                        const mpfr_t h, mpfr_t* Ynew, mpfr_t* Yerr, mpfr_t* k, long bits) {
    size_t d = P->d;
    mpfr_t* tmp = mp_vec(d, bits);
    mpfr_t ts, acc, err;
    mpfr_init2(ts, bits); mpfr_init2(acc, bits); mpfr_init2(err, bits);
    bool ok = nd_rhs_mpfr(P, t, Y, &k[0], bits);
    for (int s = 1; s < 7 && ok; s++) {
        for (size_t i = 0; i < d; i++) {
            mpfr_set_zero(acc, 1);
            for (int j = 0; j < s; j++)
                if (!mpfr_zero_p(T->a[s][j])) mpfr_fma(acc, k[j*d + i], T->a[s][j], acc, MPFR_RNDN);
            mpfr_fma(tmp[i], acc, h, Y[i], MPFR_RNDN);    /* Y + h sum a_sj k_j */
        }
        mpfr_fma(ts, h, T->c[s], t, MPFR_RNDN);
        ok = nd_rhs_mpfr(P, ts, tmp, &k[s*d], bits);
    }
    if (ok) {
        for (size_t i = 0; i < d; i++) {
            mpfr_set_zero(acc, 1); mpfr_set_zero(err, 1);
            for (int s = 0; s < 7; s++) {
                if (!mpfr_zero_p(T->b[s])) mpfr_fma(acc, k[s*d + i], T->b[s], acc, MPFR_RNDN);
                if (!mpfr_zero_p(T->e[s])) mpfr_fma(err, k[s*d + i], T->e[s], err, MPFR_RNDN);
            }
            mpfr_fma(Ynew[i], acc, h, Y[i], MPFR_RNDN);
            if (Yerr) mpfr_mul(Yerr[i], err, h, MPFR_RNDN);
        }
    }
    mp_vec_free(tmp, d);
    mpfr_clear(ts); mpfr_clear(acc); mpfr_clear(err);
    return ok;
}

/* ---- mpfr solution store ----
 * Each node carries t, Y and Y'; a node produced by the Taylor integrator also
 * carries the higher derivatives Y'', ..., Y^(K) (hd, K - 1 per component),
 * which the result hands to Interpolation as a degree-(2K+1) Hermite table. */
void mpsol_init(MpSol* s, size_t d, long bits) { s->n=s->cap=0; s->d=d; s->bits=bits; s->K=1; s->t=NULL; s->Y=NULL; s->dY=NULL; s->hd=NULL; }
static size_t mpsol_nhd(const MpSol* s) { return s->K > 1 ? (size_t)(s->K - 1) * s->d : 0; }
void mpsol_free(MpSol* s) {
    size_t nh = mpsol_nhd(s);
    for (size_t i = 0; i < s->n; i++) mpfr_clear(s->t[i]);
    for (size_t i = 0; i < s->n * s->d; i++) { mpfr_clear(s->Y[i]); mpfr_clear(s->dY[i]); }
    for (size_t i = 0; i < s->n * nh; i++) mpfr_clear(s->hd[i]);
    free(s->t); free(s->Y); free(s->dY); free(s->hd);
}
static void mpsol_grow(MpSol* s) {
    if (s->n < s->cap) return;
    size_t nc = s->cap ? s->cap*2 : 64;
    s->t  = realloc(s->t,  sizeof(mpfr_t) * nc);
    s->Y  = realloc(s->Y,  sizeof(mpfr_t) * nc * s->d);
    s->dY = realloc(s->dY, sizeof(mpfr_t) * nc * s->d);
    if (mpsol_nhd(s)) s->hd = realloc(s->hd, sizeof(mpfr_t) * nc * mpsol_nhd(s));
    s->cap = nc;
}
void mpsol_push(MpSol* s, const mpfr_t t, mpfr_t* Y, mpfr_t* dY) {
    mpsol_grow(s);
    mpfr_init2(s->t[s->n], s->bits); mpfr_set(s->t[s->n], t, MPFR_RNDN);
    for (size_t i = 0; i < s->d; i++) {
        mpfr_init2(s->Y[s->n*s->d + i],  s->bits); mpfr_set(s->Y[s->n*s->d + i],  Y[i],  MPFR_RNDN);
        mpfr_init2(s->dY[s->n*s->d + i], s->bits); mpfr_set(s->dY[s->n*s->d + i], dY[i], MPFR_RNDN);
    }
    s->n++;
}
/* Push a node from its Taylor coefficients C[k*d + i] (k = 0..K): the
 * derivatives are Y^(k) = k! C_k. */
void mpsol_push_taylor(MpSol* s, const mpfr_t t, mpfr_t* C) {
    mpsol_grow(s);
    size_t d = s->d, nh = mpsol_nhd(s), n = s->n;
    mpfr_init2(s->t[n], s->bits); mpfr_set(s->t[n], t, MPFR_RNDN);
    mpfr_t fact; mpfr_init2(fact, s->bits);
    for (size_t i = 0; i < d; i++) {
        mpfr_init2(s->Y[n*d + i],  s->bits); mpfr_set(s->Y[n*d + i],  C[i],     MPFR_RNDN);
        mpfr_init2(s->dY[n*d + i], s->bits); mpfr_set(s->dY[n*d + i], C[d + i], MPFR_RNDN);
        mpfr_set_ui(fact, 1, MPFR_RNDN);
        for (int k = 2; k <= s->K; k++) {
            mpfr_mul_ui(fact, fact, (unsigned long)k, MPFR_RNDN);
            mpfr_ptr dst = s->hd[n*nh + i*(size_t)(s->K - 1) + (size_t)(k - 2)];
            mpfr_init2(dst, s->bits);
            mpfr_mul(dst, C[(size_t)k*d + i], fact, MPFR_RNDN);
        }
    }
    mpfr_clear(fact);
    s->n++;
}
/* After pushing the post-event node of a state reset (same abscissa as the
 * node before it): integrating backward it belongs before that node. */
void mpsol_order_jump(MpSol* s, int dir) {
    if (dir >= 0 || s->n < 2) return;
    size_t d = s->d, nh = mpsol_nhd(s), a = s->n - 2, b = s->n - 1;
    for (size_t c = 0; c < d; c++) { mpfr_swap(s->Y[a*d+c], s->Y[b*d+c]); mpfr_swap(s->dY[a*d+c], s->dY[b*d+c]); }
    for (size_t c = 0; c < nh; c++) mpfr_swap(s->hd[a*nh+c], s->hd[b*nh+c]);
}
/* insertion sort by ascending t (stable: a repeated event abscissa keeps its
 * left-value, right-value order) */
static void mpsol_sort(MpSol* s) {
    size_t d = s->d, nh = mpsol_nhd(s);
    for (size_t i = 1; i < s->n; i++) {
        for (size_t j = i; j > 0 && mpfr_cmp(s->t[j-1], s->t[j]) > 0; j--) {
            mpfr_swap(s->t[j-1], s->t[j]);
            for (size_t c = 0; c < d; c++) { mpfr_swap(s->Y[(j-1)*d+c], s->Y[j*d+c]); mpfr_swap(s->dY[(j-1)*d+c], s->dY[j*d+c]); }
            for (size_t c = 0; c < nh; c++) mpfr_swap(s->hd[(j-1)*nh+c], s->hd[j*nh+c]);
        }
    }
}

/* ================================================================= *
 *  MPFR implicit (stiff) BDF — variable step, variable order 1-5     *
 * ================================================================= *
 *
 * The state, node times and BDF coefficients are carried in MPFR (accuracy-
 * critical, since the coefficients scale the state into the theta-method base);
 * the predictor, error estimate, order and step control are done in double
 * (heuristics).  The Newton residual and update are MPFR, but the iteration
 * matrix I - coef*J reuses the DOUBLE Jacobian (nd_jacobian_real) and double
 * dense solve: an inexact Jacobian only changes Newton's convergence rate, not
 * the root, which the MPFR residual drives to full working precision.  This is
 * what lets stiff problems (where the explicit MPFR integrator would need an
 * impractically tiny step) run at arbitrary precision. */
#define MP_QMAX 5

static double mp_grow_cap(int q) {
    switch (q) { case 1: case 2: return 5.0; case 3: return 4.0; case 4: return 3.0; default: return 2.0; }
}

/* BDF-q coefficients c[0..q] in MPFR from node times: x0=t1 (unknown),
 * x_{1..q}=th[0..q-1].  c_j = L_j'(t1). */
static void mp_bdf_coeffs(const mpfr_t t1, mpfr_t* th, int q, mpfr_t* c, long bits) {
    mpfr_t x[MP_QMAX + 1], diff, num, den;
    for (int j = 0; j <= q; j++) mpfr_init2(x[j], bits);
    mpfr_init2(diff, bits); mpfr_init2(num, bits); mpfr_init2(den, bits);
    mpfr_set(x[0], t1, MPFR_RNDN);
    for (int j = 1; j <= q; j++) mpfr_set(x[j], th[j - 1], MPFR_RNDN);
    mpfr_set_zero(c[0], 1);
    for (int m = 1; m <= q; m++) { mpfr_sub(diff, x[0], x[m], MPFR_RNDN);
        mpfr_ui_div(diff, 1, diff, MPFR_RNDN); mpfr_add(c[0], c[0], diff, MPFR_RNDN); }
    for (int j = 1; j <= q; j++) {
        mpfr_set_ui(num, 1, MPFR_RNDN); mpfr_set_ui(den, 1, MPFR_RNDN);
        for (int m = 0; m <= q; m++) {
            if (m == j) continue;
            mpfr_sub(diff, x[j], x[m], MPFR_RNDN); mpfr_mul(den, den, diff, MPFR_RNDN);
            if (m == 0) continue;
            mpfr_sub(diff, x[0], x[m], MPFR_RNDN); mpfr_mul(num, num, diff, MPFR_RNDN);
        }
        mpfr_div(c[j], num, den, MPFR_RNDN);
    }
    for (int j = 0; j <= q; j++) mpfr_clear(x[j]);
    mpfr_clear(diff); mpfr_clear(num); mpfr_clear(den);
}

/* Degree-q polynomial predictor in MPFR through (th[0..q], yh rows), evaluated at
 * t1.  MPFR is required: for tight tolerances the corrector-predictor difference
 * (the local-error estimate) is far below double roundoff of the O(1) states, so
 * a double predictor would drown the estimate in cancellation noise. */
static void mp_predict(const mpfr_t t1, mpfr_t* th, mpfr_t* yh, int q, size_t d,
                       mpfr_t* pred, long bits) {
    mpfr_t w[MP_QMAX + 1], nu, de, diff, term;
    for (int j = 0; j <= q; j++) mpfr_init2(w[j], bits);
    mpfr_init2(nu, bits); mpfr_init2(de, bits); mpfr_init2(diff, bits); mpfr_init2(term, bits);
    for (int j = 0; j <= q; j++) {
        mpfr_set_ui(nu, 1, MPFR_RNDN); mpfr_set_ui(de, 1, MPFR_RNDN);
        for (int mm = 0; mm <= q; mm++) {
            if (mm == j) continue;
            mpfr_sub(diff, t1, th[mm], MPFR_RNDN); mpfr_mul(nu, nu, diff, MPFR_RNDN);
            mpfr_sub(diff, th[j], th[mm], MPFR_RNDN); mpfr_mul(de, de, diff, MPFR_RNDN);
        }
        mpfr_div(w[j], nu, de, MPFR_RNDN);
    }
    for (size_t i = 0; i < d; i++) {
        mpfr_set_zero(pred[i], 1);
        for (int j = 0; j <= q; j++) { mpfr_mul(term, w[j], yh[(size_t)j * d + i], MPFR_RNDN);
            mpfr_add(pred[i], pred[i], term, MPFR_RNDN); }
    }
    for (int j = 0; j <= q; j++) mpfr_clear(w[j]);
    mpfr_clear(nu); mpfr_clear(de); mpfr_clear(diff); mpfr_clear(term);
}

/* MPFR Newton for  Z = Ybase + coef * f(t1, Z)  (coef = 1/c0).  The Jacobian
 * is the MPFR one (symbolic, through the tape / compiled programs) and the
 * iteration matrix I - coef J is factored in MPFR.  Both are kept across steps
 * (a simplified Newton iteration, as in the machine BDF): J is refreshed every
 * 20 steps or when an iteration fails to converge, and I - coef J is
 * refactored when coef has moved by more than 30%. */
typedef struct { MpLU F; mpfr_t* J; mpfr_t coef; bool jvalid, fvalid; int age; } MpBdfNewton;

static void mp_bdfn_init(MpBdfNewton* N, size_t d, long bits) {
    mp_lu_init(&N->F, d, bits);
    N->J = mp_vec(d * d, bits);
    mpfr_init2(N->coef, bits);
    N->jvalid = N->fvalid = false; N->age = 0;
}
static void mp_bdfn_clear(MpBdfNewton* N, size_t d) {
    mp_lu_clear(&N->F); mp_vec_free(N->J, d * d); mpfr_clear(N->coef);
}

static bool mp_newton_bdf(MpCtx* C, MpBdfNewton* N, const mpfr_t t1, mpfr_t* Ybase, const mpfr_t coef,
                          mpfr_t* guess, mpfr_t* Ynew) {
    size_t d = C->d;
    long bits = C->bits;
    mpfr_t* Z = mp_vec(d, bits);
    mpfr_t* f = mp_vec(d, bits);
    mpfr_t* G = mp_vec(d, bits);
    mpfr_t  tmp; mpfr_init2(tmp, bits);
    bool conv = false;
    if (N->age++ >= 20) N->jvalid = false;
    if (N->fvalid) {
        double r = mpfr_get_d(coef, MPFR_RNDN) / mpfr_get_d(N->coef, MPFR_RNDN);
        if (!(r > 0.7 && r < 1.3)) N->fvalid = false;
    }
    for (int attempt = 0; attempt < 2 && !conv; attempt++) {
        bool fresh = false;
        for (size_t i = 0; i < d; i++) mpfr_set(Z[i], guess[i], MPFR_RNDN);
        double prev = 0.0;
        for (int it = 0; it < 8; it++) {
            if (!mpc_rhs(C, t1, Z, f)) break;
            if (!N->jvalid) {
                if (!mpc_jac(C, t1, Z, f, N->J, NULL)) break;
                N->jvalid = true; N->fvalid = false; N->age = 0; fresh = true;
            }
            if (!N->fvalid) {
                for (size_t i = 0; i < d; i++)
                    for (size_t j = 0; j < d; j++) {
                        mpfr_mul(N->F.a[i*d + j], coef, N->J[i*d + j], MPFR_RNDN);
                        mpfr_neg(N->F.a[i*d + j], N->F.a[i*d + j], MPFR_RNDN);
                        if (i == j) mpfr_add_ui(N->F.a[i*d + j], N->F.a[i*d + j], 1, MPFR_RNDN);
                    }
                C->nlu++;
                if (!mp_lu_factor(&N->F)) { N->jvalid = false; break; }
                mpfr_set(N->coef, coef, MPFR_RNDN);
                N->fvalid = true;
            }
            for (size_t i = 0; i < d; i++) {             /* G = Z - Ybase - coef f  */
                mpfr_mul(tmp, coef, f[i], MPFR_RNDN);
                mpfr_sub(tmp, Z[i], tmp, MPFR_RNDN);
                mpfr_sub(G[i], tmp, Ybase[i], MPFR_RNDN);
            }
            mp_lu_solve(&N->F, G);                         /* G := dZ                */
            for (size_t i = 0; i < d; i++) mpfr_sub(Z[i], Z[i], G[i], MPFR_RNDN);
            double nrm = mpc_err(C, G, Z, NULL);
            if (nrm <= 1e-3) { conv = true; break; }
            if (it > 0 && prev > 0.0) {
                double th = nrm / prev;
                if (th >= 0.9) break;                      /* too slow: a fresh J */
                if (nrm * th / (1.0 - th) <= 1e-3) { conv = true; break; }
            }
            prev = nrm;
        }
        if (!conv) { if (fresh) break; N->jvalid = false; }
    }
    if (conv) for (size_t i = 0; i < d; i++) mpfr_set(Ynew[i], Z[i], MPFR_RNDN);
    mp_vec_free(Z, d); mp_vec_free(f, d); mp_vec_free(G, d);
    mpfr_clear(tmp);
    return conv;
}

/* Event advance for the MPFR BDF: the corrector polynomial through the new
 * node and the q history nodes it used (the method's dense output). */
typedef struct { mpfr_t* th2; mpfr_t* yh2; int q; size_t d; long bits; } MpBdfEvAdv;
static bool mp_bdf_ev_advance(void* ctx, const mpfr_t s, mpfr_t* Ys) {
    MpBdfEvAdv* c = (MpBdfEvAdv*)ctx;
    mp_predict(s, c->th2, c->yh2, c->q, c->d, Ys, c->bits);
    return true;
}

/* Variable-step variable-order MPFR BDF in one direction (mirrors the machine
 * bdf_dir: MPFR state + double control). */
static NdStatus mpfr_bdf_dir(MpCtx* C, MpSol* sol,
                             const mpfr_t t0m, mpfr_t* Y0, const mpfr_t targetm,
                             int64_t* budget) {
    NdProblem* P = C->P;
    const NdOpts* o = C->o;
    long bits = C->bits;
    size_t d = P->d;
    int cmp0 = mpfr_cmp(targetm, t0m);
    if (cmp0 == 0) return ND_OK;
    double dir = (cmp0 > 0) ? 1.0 : -1.0;
    double span = fabs(P->tmax - P->tmin);
    const int CAP = MP_QMAX + 1;

    mpfr_t* yh   = mp_vec((size_t)CAP * d, bits);   /* history states (row 0 = newest) */
    mpfr_t* th   = mp_vec((size_t)CAP, bits);       /* history node times              */
    mpfr_t* cc   = mp_vec(MP_QMAX + 1, bits);
    mpfr_t* base = mp_vec(d, bits);
    mpfr_t* ynext= mp_vec(d, bits);
    mpfr_t* fnext= mp_vec(d, bits);
    mpfr_t* predm= mp_vec(d, bits);            /* order-q predictor (Newton guess) */
    mpfr_t* predm2=mp_vec(d, bits);            /* order-(q-1) predictor (down-check)*/
    mpfr_t* diffm= mp_vec(d, bits);            /* corrector - predictor (MPFR)     */
    MpBdfNewton NW; mp_bdfn_init(&NW, d, bits);
    mpfr_t  t, t1m, coef, acc, tmp;
    mpfr_init2(t, bits); mpfr_init2(t1m, bits); mpfr_init2(coef, bits);
    mpfr_init2(acc, bits); mpfr_init2(tmp, bits);
    double* y0d    = malloc(sizeof(double) * d);
    mpfr_t* fcurm = mp_vec(d, bits);               /* f at the history's start (BE predictor) */
    long ubits = mp_resolution_bits(bits);
    MpBdfEvAdv eva; eva.d = d; eva.bits = bits; eva.q = 1;
    eva.th2 = P->events ? mp_vec((size_t)CAP + 1, bits) : NULL;
    eva.yh2 = P->events ? mp_vec((size_t)(CAP + 1) * d, bits) : NULL;
    mpfr_t* Ye = P->events ? mp_vec(d, bits) : NULL;
    mpfr_t* Yr = P->events ? mp_vec(d, bits) : NULL;
    mpfr_t te; mpfr_init2(te, bits);
    if (P->events) nd_events_begin_mp(P, t0m, Y0, bits);

    mpfr_set(t, t0m, MPFR_RNDN);
    mpfr_set(th[0], t, MPFR_RNDN);
    for (size_t i = 0; i < d; i++) { mpfr_set(yh[i], Y0[i], MPFR_RNDN); y0d[i] = mpfr_get_d(Y0[i], MPFR_RNDN); }
    int m = 1;
    NdStatus st = ND_OK;
    if (!mpc_rhs(C, t0m, Y0, fcurm)) { st = ND_ERR_SAMPLE; goto done; }

    double h = dir * mpc_initial_step(C, t0m, Y0, fcurm, 1, span);
    if (h == 0.0) h = dir * span / 100.0;
    int qtarget = 1, hold = 0;
    bool no_grow = false;
    double h_cap = (o->max_step_size > 0.0) ? o->max_step_size : HUGE_VAL;
    double frac_cap = (o->max_step_fraction > 0.0) ? o->max_step_fraction * span : HUGE_VAL;

    for (;;) {
        /* remaining distance at the working precision; the last step lands on
         * the target exactly */
        mpfr_sub(t1m, targetm, t, MPFR_RNDN);
        double remd = mpfr_get_d(t1m, MPFR_RNDN);
        if (mpfr_zero_p(t1m) || dir * remd <= 0.0) break;
        double td = mpfr_get_d(t, MPFR_RNDN);
        double hmag = fabs(h);
        if (hmag > h_cap) hmag = h_cap;
        if (hmag > frac_cap) hmag = frac_cap;
        double hs = dir * hmag;
        bool last = (hmag >= fabs(remd));
        if (last) hs = remd;
        else if (!(fabs(hs) > (fabs(td) + span) * ldexp(1.0, -(int)ubits + 8))) { st = ND_ERR_STEPSIZE; break; }  /* not 1e-14: a 50-digit goal starts far below it */
        if (--(*budget) < 0) { st = ND_ERR_MAXSTEPS; break; }
        if (last) mpfr_set(t1m, targetm, MPFR_RNDN);
        else      mpfr_add_d(t1m, t, hs, MPFR_RNDN);

        int q;
        bool ok;
        if (m == 1) {
            q = 1;                                           /* backward Euler start */
            mpfr_set_d(tmp, hs, MPFR_RNDN);
            for (size_t i = 0; i < d; i++) mpfr_fma(predm[i], tmp, fcurm[i], yh[i], MPFR_RNDN);
            mpfr_set_d(coef, hs, MPFR_RNDN);                 /* c0=1/hs -> coef=hs */
            for (size_t i = 0; i < d; i++) mpfr_set(base[i], yh[i], MPFR_RNDN);
            ok = mp_newton_bdf(C, &NW, t1m, base, coef, predm, ynext);
        } else {
            q = qtarget; if (q > m - 1) q = m - 1; if (q > MP_QMAX) q = MP_QMAX; if (q < 1) q = 1;
            mp_bdf_coeffs(t1m, th, q, cc, bits);
            for (size_t i = 0; i < d; i++) {                 /* base = -(1/c0) sum c_j y_{n+1-j} */
                mpfr_set_zero(acc, 1);
                for (int j = 1; j <= q; j++) { mpfr_mul(tmp, cc[j], yh[(size_t)(j-1)*d + i], MPFR_RNDN); mpfr_add(acc, acc, tmp, MPFR_RNDN); }
                mpfr_div(acc, acc, cc[0], MPFR_RNDN); mpfr_neg(base[i], acc, MPFR_RNDN);
            }
            mpfr_ui_div(coef, 1, cc[0], MPFR_RNDN);          /* coef = 1/c0        */
            mp_predict(t1m, th, yh, q, d, predm, bits);
            ok = mp_newton_bdf(C, &NW, t1m, base, coef, predm, ynext);
        }

        if (!ok) { no_grow = true; if (qtarget > 1) qtarget--; h = 0.5 * hs;
                   if (!(fabs(h) > (fabs(td) + span) * ldexp(1.0, -(int)ubits + 8))) { st = ND_ERR_NONCONV; break; } continue; }

        /* MPFR local-error estimate: corrector - predictor (no cancellation). */
        for (size_t i = 0; i < d; i++) mpfr_sub(diffm[i], ynext[i], predm[i], MPFR_RNDN);
        double err = mpc_err(C, diffm, yh, ynext);
        double qexp = (double)q + 1.0;

        if (err <= 1.0) {
            int ev = -1;
            if (P->events) {
                eva.q = q; mpfr_set(eva.th2[0], t1m, MPFR_RNDN);
                for (size_t i = 0; i < d; i++) mpfr_set(eva.yh2[i], ynext[i], MPFR_RNDN);
                for (int j = 0; j < q; j++) {
                    mpfr_set(eva.th2[j + 1], th[j], MPFR_RNDN);
                    for (size_t i = 0; i < d; i++)
                        mpfr_set(eva.yh2[(size_t)(j + 1) * d + i], yh[(size_t)j * d + i], MPFR_RNDN);
                }
                ev = nd_events_locate_mp(P, t, yh, t1m, ynext, mp_bdf_ev_advance, &eva, te, Ye, bits, ubits);
                if (ev >= 0) {
                    mpfr_set(t1m, te, MPFR_RNDN);
                    for (size_t i = 0; i < d; i++) mpfr_set(ynext[i], Ye[i], MPFR_RNDN);
                }
            }
            mpfr_set(t, t1m, MPFR_RNDN);
            if (!mpc_rhs(C, t, ynext, fnext) || !mpc_push(C, sol, t, ynext, fnext)) { st = ND_ERR_SAMPLE; break; }
            mpc_step_monitor(C, t, ynext);
            if (ev >= 0) {
                unsigned fl = nd_events_fire_mp(P, ev, t, ynext, Yr, bits);
                if (fl & ND_EVF_STOP) break;
                if (fl & ND_EVF_RESET) {
                    for (size_t i = 0; i < d; i++) mpfr_set(ynext[i], Yr[i], MPFR_RNDN);
                    if (!mpc_rhs(C, t, ynext, fnext) || !mpc_push(C, sol, t, ynext, fnext)) { st = ND_ERR_SAMPLE; break; }
                    mpsol_order_jump(sol, (int)dir);
                }
                /* restart the history at the event (order 1, fresh step) */
                mpfr_set(th[0], t, MPFR_RNDN);
                for (size_t i = 0; i < d; i++) { mpfr_set(yh[i], ynext[i], MPFR_RNDN); y0d[i] = mpfr_get_d(ynext[i], MPFR_RNDN); }
                if (!mpc_rhs(C, t, ynext, fcurm)) { st = ND_ERR_SAMPLE; break; }
                m = 1; qtarget = 1; hold = 0; no_grow = false;
                h = dir * mpc_initial_step(C, t, ynext, fcurm, 1, span);
                continue;
            }
            int qnew = q; double fac = 1.0;
            if (no_grow) { fac = 1.0; hold = q + 1; }
            else if (hold > 0) { fac = 1.0; hold--; }
            else {
                double fac_same = pow(1.0 / (err > 1e-300 ? err : 1e-300), 1.0 / qexp);
                if (q > 1) {
                    mp_predict(t1m, th, yh, q - 1, d, predm2, bits);
                    for (size_t i = 0; i < d; i++) mpfr_sub(diffm[i], ynext[i], predm2[i], MPFR_RNDN);
                    double err_dn = mpc_err(C, diffm, yh, ynext);
                    double fac_dn = pow(1.0 / (err_dn > 1e-300 ? err_dn : 1e-300), 1.0 / (double)q);
                    if (fac_dn > 1.5 * fac_same) qnew = q - 1;
                }
                if (qnew == q && q < MP_QMAX && q <= m - 1) qnew = q + 1;
                fac = 0.9 * fac_same;
                double cap = mp_grow_cap(qnew);
                if (fac < 0.2) fac = 0.2;
                if (fac > cap) fac = cap;
                hold = qnew + 1;
            }
            /* shift history ring */
            int keep = (m < CAP) ? m : CAP - 1;
            for (int j = keep; j >= 1; j--) {
                mpfr_set(th[j], th[j-1], MPFR_RNDN);
                for (size_t i = 0; i < d; i++) mpfr_set(yh[(size_t)j*d+i], yh[(size_t)(j-1)*d+i], MPFR_RNDN);
            }
            mpfr_set(th[0], t, MPFR_RNDN);
            for (size_t i = 0; i < d; i++) mpfr_set(yh[i], ynext[i], MPFR_RNDN);
            if (m < CAP) m++;
            qtarget = qnew; no_grow = false;
            h = dir * fabs(hs) * fac;
        } else {
            no_grow = true; hold = 0;
            if (qtarget > 1) qtarget--;
            double fac = 0.9 * pow(1.0 / err, 1.0 / qexp);
            if (fac < 0.2) fac = 0.2;
            if (fac > 1.0) fac = 1.0;
            h = dir * fabs(hs) * fac;
        }
    }
done:
    mp_bdfn_clear(&NW, d);
    mp_vec_free(yh, (size_t)CAP * d); mp_vec_free(th, (size_t)CAP); mp_vec_free(cc, MP_QMAX + 1);
    mp_vec_free(base, d); mp_vec_free(ynext, d); mp_vec_free(fnext, d);
    mp_vec_free(predm, d); mp_vec_free(predm2, d); mp_vec_free(diffm, d);
    mpfr_clear(t); mpfr_clear(t1m); mpfr_clear(coef); mpfr_clear(acc); mpfr_clear(tmp);
    free(y0d); mp_vec_free(fcurm, d);
    if (eva.th2) mp_vec_free(eva.th2, (size_t)CAP + 1);
    if (eva.yh2) mp_vec_free(eva.yh2, (size_t)(CAP + 1) * d);
    if (Ye) mp_vec_free(Ye, d);
    if (Yr) mp_vec_free(Yr, d);
    mpfr_clear(te);
    return st;
}

/* Event advance for the explicit MPFR methods: one step of the method from
 * the accepted step's start, of length s - ta. */
typedef struct { NdProblem* P; const MpDopri* T; mpfr_ptr ta; mpfr_t* Ya; mpfr_t* k;
                 bool adaptive; long bits; } MpRkEvAdv;
static bool mp_rk_ev_advance(void* ctx, const mpfr_t s, mpfr_t* Ys) {
    MpRkEvAdv* c = (MpRkEvAdv*)ctx;
    mpfr_t h; mpfr_init2(h, c->bits);
    mpfr_sub(h, s, c->ta, MPFR_RNDN);
    bool ok;
    if (mpfr_zero_p(h)) { for (size_t i = 0; i < c->P->d; i++) mpfr_set(Ys[i], c->Ya[i], MPFR_RNDN); ok = true; }
    else ok = dopri5_mpfr(c->P, c->T, c->ta, c->Ya, h, Ys, NULL, c->k, c->bits);
    mpfr_clear(h);
    return ok;
}

/* Build the mpfr InterpolatingFunction rule list from the node store. */
static Expr* mpfr_build_result(NdProblem* P, const MpSol* sol, long out_bits) {
    if (sol->n < 2) return NULL;
    size_t n = sol->n, d = sol->d;
    Expr** rules = malloc(sizeof(Expr*) * P->nfun);
    size_t nr = 0;
    for (size_t kf = 0; kf < P->nfun; kf++) {
        size_t comp = P->fun_state0[kf];
        Expr** entries = malloc(sizeof(Expr*) * n);
        int K = sol->K > 1 ? sol->K : 1;
        size_t nh = mpsol_nhd(sol);
        Expr** row = malloc(sizeof(Expr*) * (size_t)(K + 2));
        mpfr_t rv; mpfr_init2(rv, out_bits);
        for (size_t i = 0; i < n; i++) {
            /* {{t}, y, y', y'', ..., y^(K)}: a Hermite table of degree 2K+1 */
            mpfr_set(rv, sol->t[i], MPFR_RNDN);
            Expr* coord_el = expr_new_mpfr_copy(rv);
            row[0] = expr_new_function(expr_new_symbol(SYM_List), &coord_el, 1);
            mpfr_set(rv, sol->Y[i*d + comp], MPFR_RNDN);  row[1] = expr_new_mpfr_copy(rv);
            mpfr_set(rv, sol->dY[i*d + comp], MPFR_RNDN); row[2] = expr_new_mpfr_copy(rv);
            for (int k = 2; k <= K; k++) {
                mpfr_set(rv, sol->hd[i*nh + comp*(size_t)(K - 1) + (size_t)(k - 2)], MPFR_RNDN);
                row[k + 1] = expr_new_mpfr_copy(rv);
            }
            entries[i] = expr_new_function(expr_new_symbol(SYM_List), row, (size_t)(K + 2));
        }
        mpfr_clear(rv);
        free(row);
        Expr* data = expr_new_function(expr_new_symbol(SYM_List), entries, n);
        free(entries);
        Expr* ifun = eval_and_free(expr_new_function(expr_new_symbol(SYM_Interpolation), &data, 1));
        if (!head_is(ifun, SYM_InterpolatingFunction)) {
            expr_free(ifun);
            for (size_t q = 0; q < nr; q++) expr_free(rules[q]);
            free(rules); return NULL;
        }
        Expr* lhs;
        if (P->fun_applied) {
            Expr* xa[1] = { expr_new_symbol(P->tvar) };
            lhs = expr_new_function(expr_new_symbol(P->fun_names[kf]), xa, 1);
            Expr* xa2[1] = { expr_new_symbol(P->tvar) };
            ifun = expr_new_function(ifun, xa2, 1);
        } else lhs = expr_new_symbol(P->fun_names[kf]);
        Expr* rargs[2] = { lhs, ifun };
        rules[nr++] = expr_new_function(expr_new_symbol(SYM_Rule), rargs, 2);
    }
    Expr* inner = expr_new_function(expr_new_symbol(SYM_List), rules, nr);
    free(rules);
    Expr* outer = expr_new_function(expr_new_symbol(SYM_List), &inner, 1);
    return outer;
}

/* Evaluate a (bound) boundary expression to mpfr at the current binding. */
static bool mp_eval_expr(NdProblem* P, Expr* e, mpfr_t out, long bits) {
    arith_warnings_mute_push();
    Expr* raw = eval_and_free(expr_copy(e));
    arith_warnings_mute_pop();
    if (!raw) return false;
    Expr* num = numericalize(raw, P->spec);
    expr_free(raw);
    mpfr_t im; mpfr_init2(im, bits);
    bool inexact;
    bool ok = num && get_approx_mpfr(num, out, im, &inexact) && mpfr_number_p(out);
    mpfr_clear(im);
    expr_free(num);
    return ok;
}

/* Value of a stored problem expression (an initial condition, an interval
 * end) at `bits`; `fallback` (the double the front-end already parsed) when
 * the expression is absent or does not evaluate to that real number. */
static void mp_from_expr(Expr* e, double fallback, mpfr_t out, long bits) {
    if (e) {
        NumericSpec spec; spec.mode = NUMERIC_MODE_MPFR; spec.bits = bits;
        Expr* num = numericalize(e, spec);
        mpfr_t im; mpfr_init2(im, bits);
        bool inexact = false;
        bool ok = num && get_approx_mpfr(num, out, im, &inexact)
                  && mpfr_number_p(out) && mpfr_zero_p(im)
                  && fabs(mpfr_get_d(out, MPFR_RNDN) - fallback)
                         <= 1e-12 * (fabs(fallback) + 1.0);
        mpfr_clear(im);
        expr_free(num);
        if (ok) return;
    }
    mpfr_set_d(out, fallback, MPFR_RNDN);
}

/* ------------------------------------------------------------------ *
 *  Taylor-series integrator (MPFR)                                    *
 * ------------------------------------------------------------------ *
 * At each node the solution's Taylor coefficients C_0..C_p are computed by
 * automatic differentiation of the RHS (ndsolve_taylor.c).  The step is the
 * radius at which the last two terms fall below the tolerance,
 *     h = 0.9 min_{k = p-1, p} (1 / max_i (|C_k,i| / sc_i))^(1/k),
 *     sc_i = atol + rtol |Y_i|,
 * and the order p ~ ln(1/tol)/2 balances the O(p^2) work per step against the
 * step length (the usual optimum for a Taylor method; 60 at 50 digits).
 * Every node keeps its exact derivatives up to order K = min((p+1)/2, 15),
 * so the two-point Hermite interpolant of degree 2K+1 between consecutive
 * nodes is as accurate as the step itself (with interior nodes from the
 * step's series when p > 31): the high-order dense output a minimisation or
 * root search over the resulting InterpolatingFunction needs. */
/* The Taylor integrator's tolerances as natural logarithms (-inf for a zero
 * goal): 10^-350 is not a double, and a goal past 10^-308 used to underflow
 * to the 1e-300 floor, quietly capping Automatic at 300 digits. */
typedef struct { double lr, la; } MpLTol;

static double mp_ln_mpfr(mpfr_srcptr x) {
    if (mpfr_zero_p(x)) return -HUGE_VAL;
    long ex;
    double m = mpfr_get_d_2exp(&ex, x, MPFR_RNDN);
    return log(fabs(m)) + (double)ex * log(2.0);
}

/* ln(atol + rtol |y|) */
static double mp_ln_scale(MpLTol tol, double lny) {
    double a = tol.la, b = tol.lr + lny;
    double hi = a > b ? a : b, lo = a > b ? b : a;
    if (hi == -HUGE_VAL) return -700.0 * log(10.0);
    return hi + log1p(exp(lo - hi));
}

/* The work-optimal order of a Taylor method for D goal digits: minimising
 * p^2 tol^(-1/p) gives p = ln(1/tol)/2.  Orders above the 31 a degree-31
 * Hermite node pair can hold get interior dense-output nodes (below). */
static int mp_taylor_order(double digits) {
    int p = (int)ceil(digits * log(10.0) / 2.0) + 2;
    if (p < 6) p = 6;
    if (p > 160) p = 160;
    return p;
}

/* ln max_i (|C_k,i| / sc_i), -HUGE_VAL when every coefficient is zero. */
static double mp_taylor_lnorm(size_t d, mpfr_t* C, int k, mpfr_t* Y, MpLTol tol) {
    double best = -HUGE_VAL;
    for (size_t i = 0; i < d; i++) {
        mpfr_ptr c = C[(size_t)k * d + i];
        if (mpfr_zero_p(c)) continue;
        double v = mp_ln_mpfr(c) - mp_ln_scale(tol, mp_ln_mpfr(Y[i]));
        if (v > best) best = v;
    }
    return best;
}

/* WRMS of e against atol + rtol max(|y|, |yn|), in logs. */
static double mp_wrms_l(size_t d, mpfr_t* e, mpfr_t* y, mpfr_t* yn, MpLTol tol) {
    double sum = 0.0;
    for (size_t i = 0; i < d; i++) {
        double ly = mp_ln_mpfr(y[i]), ln = mp_ln_mpfr(yn[i]);
        double le = mp_ln_mpfr(e[i]);
        if (le == -HUGE_VAL) continue;
        double r = exp(le - mp_ln_scale(tol, ly > ln ? ly : ln));
        sum += r * r;
    }
    return sqrt(sum / (double)(d ? d : 1));
}

/* The Taylor step h (from the two trailing terms), before the caps. */
static double mp_taylor_step(size_t d, mpfr_t* C, int p, mpfr_t* Y, MpLTol tol) {
    double hm = HUGE_VAL;
    for (int k = p - 1; k <= p; k++) {
        double ln = mp_taylor_lnorm(d, C, k, Y, tol);
        if (ln == -HUGE_VAL) continue;
        double hk = exp(-ln / (double)k);
        if (hk < hm) hm = hk;
    }
    return 0.9 * hm;
}

/* Value at h of the polynomial sum_{k<=deg} c(k) h^k of Abs argument j. */
static void mp_kink_poly(NdTaylorTape* TT, int j, int deg, const mpfr_t h, mpfr_t out) {
    mpfr_set(out, nd_taylor_kink_coeff(TT, j, deg), MPFR_RNDN);
    for (int k = deg - 1; k >= 0; k--)
        mpfr_fma(out, out, h, nd_taylor_kink_coeff(TT, j, k), MPFR_RNDN);
}

/* The first zero in (0, |h|] (signed like h) of the Abs arguments' series,
 * where an argument leaves the branch the step was expanded on.  Returns the
 * index of the argument whose zero comes first and writes it to *root, or -1.
 * The search samples the step, then bisects the first bracket to the working
 * precision: Abs[a] = s a is exact up to that point and wrong after it, so a
 * step must end there, as at an event. */
static int mp_first_kink(NdTaylorTape* TT, int p, const mpfr_t h, mpfr_t root, long bits) {
    int nk = nd_taylor_kink_count(TT);
    if (nk == 0) return -1;
    const int NS = 8;
    int best = -1;
    mpfr_t lo, hi, mid, v, cut;
    mpfr_inits2(bits, lo, hi, mid, v, cut, (mpfr_ptr)0);
    mpfr_set(cut, h, MPFR_RNDN);
    for (int j = 0; j < nk; j++) {
        int sg = nd_taylor_kink_sign(TT, j);
        if (sg == 0) continue;
        int deg = p - 1;
        bool found = false;
        mpfr_set_zero(lo, 1);
        for (int i = 1; i <= NS && !found; i++) {
            mpfr_mul_si(hi, cut, i, MPFR_RNDN); mpfr_div_si(hi, hi, NS, MPFR_RNDN);
            mp_kink_poly(TT, j, deg, hi, v);
            if (mpfr_sgn(v) * sg < 0) found = true;
            else mpfr_set(lo, hi, MPFR_RNDN);
        }
        if (!found) continue;
        /* bisect [lo, hi]: the argument has sign sg at lo, -sg at hi */
        for (int it = 0; it < (int)bits + 8; it++) {
            mpfr_add(mid, lo, hi, MPFR_RNDN); mpfr_div_2ui(mid, mid, 1, MPFR_RNDN);
            if (mpfr_equal_p(mid, lo) || mpfr_equal_p(mid, hi)) break;
            mp_kink_poly(TT, j, deg, mid, v);
            if (mpfr_sgn(v) * sg > 0) mpfr_set(lo, mid, MPFR_RNDN);
            else mpfr_set(hi, mid, MPFR_RNDN);
        }
        mpfr_set(cut, hi, MPFR_RNDN);   /* later arguments must come before it */
        best = j;
    }
    if (best >= 0) mpfr_set(root, cut, MPFR_RNDN);
    mpfr_clears(lo, hi, mid, v, cut, (mpfr_ptr)0);
    return best;
}

/* Cross a point where the series does not exist (a fractional power of an
 * Abs argument at its zero) with adaptive DOPRI5 steps, keeping each node's
 * series data (the series exists again off the zero), until the series step
 * at the current point is at least as long as the Runge-Kutta step.  On
 * return (t, Y) is the point to resume the series from; it has not been
 * pushed.  *done is set when the target was reached (and pushed). */
static NdStatus mp_cross_singular(NdProblem* P, const NdOpts* o, NdTaylorTape* TT,
                                  MpSol* sol, MpLTol tol, int p, mpfr_t t, mpfr_t* Y,
                                  mpfr_t* C, const mpfr_t target, double hstart,
                                  long bits, int64_t* budget, bool* done) {
    size_t d = P->d;
    int dir = mpfr_cmp(target, t) > 0 ? 1 : -1;
    double span = fabs(P->tmax - P->tmin);
    long ubits = mp_resolution_bits(bits);
    MpDopri T;
    mp_dopri_init(&T, bits);
    mpfr_t h, rem, tn;
    mpfr_inits2(bits, h, rem, tn, (mpfr_ptr)0);
    mpfr_t* Yn = mp_vec(d, bits);
    mpfr_t* Ye = mp_vec(d, bits);
    mpfr_t* k = mp_vec(7 * d, bits);
    double hcur = hstart;
    NdStatus st = ND_OK;
    *done = false;
    for (;;) {
        mpfr_sub(rem, target, t, MPFR_RNDN);
        double remd = fabs(mpfr_get_d(rem, MPFR_RNDN));
        double tscale = fabs(mpfr_get_d(t, MPFR_RNDN)) + span;
        if (!(hcur > tscale * ldexp(1.0, -(int)ubits + 8))) { st = ND_ERR_STEPSIZE; break; }
        bool last = (hcur >= remd);
        if (last) mpfr_set(h, rem, MPFR_RNDN);
        else mpfr_set_d(h, dir * hcur, MPFR_RNDN);
        if (--(*budget) < 0) { st = ND_ERR_MAXSTEPS; break; }
        if (!dopri5_mpfr(P, &T, t, Y, h, Yn, Ye, k, bits)) { hcur *= 0.5; continue; }
        double err = mp_wrms_l(d, Ye, Y, Yn, tol);
        double hd = fabs(mpfr_get_d(h, MPFR_RNDN));
        double fac = err > 0.0 ? 0.9 * pow(1.0 / err, 0.2) : 5.0;
        if (err > 1.0) { hcur = hd * (fac < 0.2 ? 0.2 : fac); continue; }
        if (last) mpfr_set(tn, target, MPFR_RNDN); else mpfr_add(tn, t, h, MPFR_RNDN);
        if (fac > 5.0) fac = 5.0;
        if (fac < 0.2) fac = 0.2;
        hcur = hd * fac;
        if (P->events) {
            /* an event inside the Runge-Kutta crossing step ends it there */
            MpRkEvAdv ac = { P, &T, t, Y, k, true, bits };
            mpfr_t te; mpfr_init2(te, bits);
            mpfr_t* Yev = mp_vec(d, bits);
            int ev = nd_events_locate_mp(P, t, Y, tn, Yn, mp_rk_ev_advance, &ac, te, Yev, bits, ubits);
            if (ev >= 0) {
                mpfr_set(t, te, MPFR_RNDN);
                for (size_t i = 0; i < d; i++) mpfr_set(Y[i], Yev[i], MPFR_RNDN);
                unsigned fl = nd_events_fire_mp(P, ev, t, Y, Yev, bits);
                bool fail = !nd_taylor_coeffs(TT, t, Y, p, C);
                if (!fail) mpsol_push_taylor(sol, t, C);
                if (!fail && (fl & ND_EVF_RESET)) {
                    for (size_t i = 0; i < d; i++) mpfr_set(Y[i], Yev[i], MPFR_RNDN);
                    fail = !nd_taylor_coeffs(TT, t, Y, p, C);
                    if (!fail) { mpsol_push_taylor(sol, t, C); mpsol_order_jump(sol, dir); }
                }
                mpfr_clear(te); mp_vec_free(Yev, d);
                if (fail) { st = ND_ERR_SAMPLE; break; }
                if (fl & ND_EVF_STOP) { *done = true; break; }
                mp_step_monitor(P, o, t, Y);
                continue;
            }
            mpfr_clear(te); mp_vec_free(Yev, d);
        }
        mpfr_set(t, tn, MPFR_RNDN);
        for (size_t i = 0; i < d; i++) mpfr_set(Y[i], Yn[i], MPFR_RNDN);
        if (!nd_taylor_coeffs(TT, t, Y, p, C)) { st = ND_ERR_SAMPLE; break; }
        if (last) {
            mpsol_push_taylor(sol, t, C);
            *done = true;
            break;
        }
        if (!nd_taylor_singular(TT) && mp_taylor_step(d, C, p, Y, tol) >= hd) break;
        mpsol_push_taylor(sol, t, C);
        mp_step_monitor(P, o, t, Y);
    }
    mp_dopri_clear(&T);
    mp_vec_free(Yn, d); mp_vec_free(Ye, d); mp_vec_free(k, 7 * d);
    mpfr_clears(h, rem, tn, (mpfr_ptr)0);
    return st;
}

/* Event advance for the Taylor integrator: the step's own series about its
 * start, Y(s) = sum_k C_k (s - ta)^k. */
typedef struct { mpfr_ptr ta; mpfr_t* C; int p; size_t d; long bits; } MpTaylorEvAdv;
static bool mp_taylor_ev_advance(void* ctx, const mpfr_t s, mpfr_t* Ys) {
    MpTaylorEvAdv* c = (MpTaylorEvAdv*)ctx;
    mpfr_t h; mpfr_init2(h, c->bits);
    mpfr_sub(h, s, c->ta, MPFR_RNDN);
    bool ok = true;
    for (size_t i = 0; i < c->d; i++) {
        mpfr_set(Ys[i], c->C[(size_t)c->p * c->d + i], MPFR_RNDN);
        for (int k = c->p - 1; k >= 0; k--)
            mpfr_fma(Ys[i], Ys[i], h, c->C[(size_t)k * c->d + i], MPFR_RNDN);
        if (!mpfr_number_p(Ys[i])) ok = false;
    }
    mpfr_clear(h);
    return ok;
}

/* Interior dense-output nodes for a series step of order p above the
 * degree-(2K+1) Hermite pair a node holds: between nodes delta apart that
 * interpolant errs by about |C_(2K+2)| (delta/2)^(2K+2), so the step (t, t+hs)
 * gets m - 1 equally spaced interior nodes, each with its derivatives from
 * the step's own series (a Taylor shift, O(p^2) per component, no new
 * right-hand side evaluations). */
static void mp_taylor_interior(MpSol* sol, int p, mpfr_t* C, size_t d, const mpfr_t t,
                               const mpfr_t hs, mpfr_t* Y, MpLTol tol, long bits) {
    int K = sol->K, q = 2 * K + 2;
    if (p < q) return;
    double ln = mp_taylor_lnorm(d, C, q, Y, tol);
    if (ln == -HUGE_VAL) return;
    double delta = 2.0 * 0.8 * exp(-ln / (double)q);
    double H = fabs(mpfr_get_d(hs, MPFR_RNDN));
    if (!(delta > 0.0) || delta >= H) return;
    int m = (int)ceil(H / delta);
    if (m > 64) m = 64;
    mpfr_t* a = mp_vec((size_t)(p + 1), bits);
    mpfr_t* Cs = mp_vec((size_t)(K + 1) * d, bits);
    mpfr_t sj, tj; mpfr_init2(sj, bits); mpfr_init2(tj, bits);
    for (int j = 1; j < m; j++) {
        mpfr_mul_si(sj, hs, j, MPFR_RNDN);
        mpfr_div_si(sj, sj, m, MPFR_RNDN);
        for (size_t i = 0; i < d; i++) {
            for (int k = 0; k <= p; k++) mpfr_set(a[k], C[(size_t)k * d + i], MPFR_RNDN);
            for (int r = 0; r <= K; r++)          /* shifted coefficients b_0..b_K */
                for (int k = p - 1; k >= r; k--)
                    mpfr_fma(a[k], a[k + 1], sj, a[k], MPFR_RNDN);
            for (int r = 0; r <= K; r++) mpfr_set(Cs[(size_t)r * d + i], a[r], MPFR_RNDN);
        }
        mpfr_add(tj, t, sj, MPFR_RNDN);
        mpsol_push_taylor(sol, tj, Cs);
    }
    mpfr_clear(sj); mpfr_clear(tj);
    mp_vec_free(a, (size_t)(p + 1));
    mp_vec_free(Cs, (size_t)(K + 1) * d);
}

/* Integrate from (t0, Y0) to `target` (either direction), pushing a node with
 * its Taylor data at every step (and at t0 itself when push_first).  A step
 * ends on the first zero of an Abs argument within it (where Abs[a] changes
 * branch); a point where the series does not exist is crossed by
 * mp_cross_singular. */
static NdStatus mpfr_taylor_dir(NdProblem* P, const NdOpts* o, NdTaylorTape* TT,
                                MpSol* sol, MpLTol tol, int p,
                                const mpfr_t t0, mpfr_t* Y0, const mpfr_t target,
                                bool push_first, long bits, int64_t* budget,
                                MpCtx* X, mpfr_t tsw, mpfr_t* Ysw, bool* switched) {
    size_t d = P->d;
    int cmp0 = mpfr_cmp(target, t0);
    if (cmp0 == 0) return ND_OK;
    double dir = (cmp0 > 0) ? 1.0 : -1.0;
    nd_taylor_set_direction(TT, (int)dir);
    double span = fabs(P->tmax - P->tmin);
    double h_cap = (o->max_step_size > 0.0) ? o->max_step_size : HUGE_VAL;
    double frac_cap = (o->max_step_fraction > 0.0) ? o->max_step_fraction * span : HUGE_VAL;
    double first = (o->starting_step > 0.0) ? o->starting_step : HUGE_VAL;
    long ubits = mp_resolution_bits(bits);

    mpfr_t t, h, rem, root;
    mpfr_inits2(bits, t, h, rem, root, (mpfr_ptr)0);
    mpfr_set(t, t0, MPFR_RNDN);
    mpfr_t* Y = mp_vec(d, bits);
    mpfr_t* C = mp_vec((size_t)(p + 1) * d, bits);
    /* At a kink the node carries the series of the step that ended there,
     * re-expanded about its end (the branch behind it), so the interval
     * before the kink is interpolated from one branch.  Cl holds that. */
    mpfr_t* Cl = mp_vec((size_t)(p + 1) * d, bits);
    bool at_kink = false;
    for (size_t i = 0; i < d; i++) mpfr_set(Y[i], Y0[i], MPFR_RNDN);
    mpfr_t* Ye = P->events ? mp_vec(d, bits) : NULL;
    mpfr_t* Yr = P->events ? mp_vec(d, bits) : NULL;
    mpfr_t te, tb; mpfr_inits2(bits, te, tb, (mpfr_ptr)0);
    if (P->events) nd_events_begin_mp(P, t0, Y0, bits);

    NdStatus st = ND_OK;
    bool first_node = true;
    double hprev = 0.0;
    long ntaylor = 0, nextcheck = 200;
    if (switched) *switched = false;
    for (;;) {
        if (!nd_taylor_coeffs(TT, t, Y, p, C)) { st = ND_ERR_SAMPLE; break; }
        if (!first_node || push_first) {
            mpsol_push_taylor(sol, t, at_kink ? Cl : C);
            mp_step_monitor(P, o, t, Y);
        }
        mpfr_sub(rem, target, t, MPFR_RNDN);
        double remd = mpfr_get_d(rem, MPFR_RNDN);
        if (mpfr_zero_p(rem) || dir * remd <= 0.0) break;
        remd = fabs(remd);

        if (nd_taylor_singular(TT)) {
            /* the node above holds the regular part; cross by Runge-Kutta */
            bool done = false;
            double hs = hprev > 0.0 ? 1e-3 * hprev : 1e-6 * span;
            at_kink = false;
            st = mp_cross_singular(P, o, TT, sol, tol, p, t, Y, C, target, hs, bits, budget, &done);
            if (st != ND_OK || done) break;
            first_node = false;
            continue;
        }

        /* Stiffness (the Automatic method only): every 200 steps, would one
         * Radau IIA step a hundred times longer than the series' last step
         * meet the tolerance?  Then the series' step is limited by stability,
         * not accuracy -- Robertson's took 669049 series steps to t = 1000,
         * the implicit method takes 34 -- and the rest of the interval is
         * integrated by Radau IIA from this node.  Only for small systems:
         * the Radau IIA iteration matrix is (s d) x (s d) (a method-of-lines
         * system is stiff by construction and stays on the series). */
        if (X && !P->events && ++ntaylor >= nextcheck && hprev > 0.0
            && (size_t)mp_irk_default_stages(MPI_RADAU_IIA, X->tol.digits) * d <= 64) {
            nextcheck = ntaylor + 200;
            double Ht = 100.0 * hprev;
            if (Ht > remd) Ht = remd;
            if (Ht > 2.0 * hprev
                && mp_irk_trial(X, MPI_RADAU_IIA, mp_irk_default_stages(MPI_RADAU_IIA, X->tol.digits),
                                t, Y, dir * Ht)) {
                mpfr_set(tsw, t, MPFR_RNDN);
                for (size_t i = 0; i < d; i++) mpfr_set(Ysw[i], Y[i], MPFR_RNDN);
                *switched = true;
                break;
            }
        }

        double hm = mp_taylor_step(d, C, p, Y, tol);
        if (hm > h_cap) hm = h_cap;
        if (hm > frac_cap) hm = frac_cap;
        if (first_node && hm > first) hm = first;
        first_node = false;
        if (at_kink) {
            /* The interval after the kink is interpolated with the node's
             * other-branch derivatives at its start: keep it short enough that
             * the jump in the node data, |C_j - Cl_j| h^j, stays below the
             * tolerance.  The step after it is a full one on the new branch. */
            for (size_t q = 0; q < (size_t)(p + 1) * d; q++) mpfr_sub(Cl[q], C[q], Cl[q], MPFR_RNDN);
            for (int j = 1; j <= sol->K && j <= p; j++) {
                double ln = mp_taylor_lnorm(d, Cl, j, Y, tol);
                if (ln == -HUGE_VAL) continue;
                double hj = 0.5 * exp(-ln / (double)j);
                if (hj < hm) hm = hj;
            }
            at_kink = false;
        }
        /* step-size underflow: the solution is running into a singularity */
        double tscale = fabs(mpfr_get_d(t, MPFR_RNDN)) + span;
        if (!(hm > tscale * ldexp(1.0, -(int)ubits + 8))) { st = ND_ERR_STEPSIZE; break; }
        if (--(*budget) < 0) { st = ND_ERR_MAXSTEPS; break; }
        bool last = (hm >= remd);
        if (last) mpfr_set(h, rem, MPFR_RNDN);
        else      mpfr_set_d(h, dir * hm, MPFR_RNDN);
        /* end the step on the first zero of an Abs argument inside it */
        int kink = mp_first_kink(TT, p, h, root, bits);
        if (kink >= 0) { mpfr_set(h, root, MPFR_RNDN); last = false; }

        /* Y(t + h) = sum_k C_k h^k  (Horner) */
        for (size_t i = 0; i < d && st == ND_OK; i++) {
            mpfr_set(Y[i], C[(size_t)p * d + i], MPFR_RNDN);
            for (int k = p - 1; k >= 0; k--)
                mpfr_fma(Y[i], Y[i], h, C[(size_t)k * d + i], MPFR_RNDN);
            if (!mpfr_number_p(Y[i])) st = ND_ERR_SAMPLE;
        }
        if (st != ND_OK) break;
        if (P->events) {
            /* the first event inside the step ends it there (located on the
             * step's own series, so to the full working precision) */
            if (last) mpfr_set(tb, target, MPFR_RNDN); else mpfr_add(tb, t, h, MPFR_RNDN);
            MpTaylorEvAdv ac = { t, C, p, d, bits };
            int ev = nd_events_locate_mp(P, t, C, tb, Y, mp_taylor_ev_advance, &ac, te, Ye, bits, ubits);
            if (ev >= 0) {
                mpfr_sub(h, te, t, MPFR_RNDN);
                mp_taylor_interior(sol, p, C, d, t, h, Y, tol, bits);
                mpfr_set(t, te, MPFR_RNDN);
                for (size_t i = 0; i < d; i++) mpfr_set(Y[i], Ye[i], MPFR_RNDN);
                unsigned fl = nd_events_fire_mp(P, ev, t, Y, Yr, bits);
                at_kink = false;
                hprev = fabs(mpfr_get_d(h, MPFR_RNDN));
                if (fl & (ND_EVF_STOP | ND_EVF_RESET)) {
                    /* the event node, on the series it was reached by */
                    if (!nd_taylor_coeffs(TT, t, Y, p, C)) { st = ND_ERR_SAMPLE; break; }
                    mpsol_push_taylor(sol, t, C);
                    mp_step_monitor(P, o, t, Y);
                    if (fl & ND_EVF_STOP) break;
                    /* the reset state is pushed (a repeated abscissa) at the top */
                    for (size_t i = 0; i < d; i++) mpfr_set(Y[i], Yr[i], MPFR_RNDN);
                    if (!nd_taylor_coeffs(TT, t, Y, p, C)) { st = ND_ERR_SAMPLE; break; }
                    mpsol_push_taylor(sol, t, C);
                    mpsol_order_jump(sol, (int)dir);
                    first_node = true; push_first = false;
                }
                continue;
            }
        }
        if (kink >= 0) {
            /* Taylor shift of the step's series to its end, Cl_j = sum_k C_k
             * binom(k, j) h^(k - j): the data of the branch behind the kink */
            for (size_t i = 0; i < d; i++) {
                for (int k = 0; k <= p; k++) mpfr_set(Cl[(size_t)k * d + i], C[(size_t)k * d + i], MPFR_RNDN);
                for (int j = 0; j < p; j++)
                    for (int k = p - 1; k >= j; k--)
                        mpfr_fma(Cl[(size_t)k * d + i], Cl[(size_t)(k + 1) * d + i], h,
                                 Cl[(size_t)k * d + i], MPFR_RNDN);
            }
            at_kink = true;
        }
        hprev = fabs(mpfr_get_d(h, MPFR_RNDN));
        mp_taylor_interior(sol, p, C, d, t, h, Y, tol, bits);
        if (last) mpfr_set(t, target, MPFR_RNDN);
        else      mpfr_add(t, t, h, MPFR_RNDN);
        if (kink >= 0) nd_taylor_force_kink_zero(TT, kink);
    }
    mp_vec_free(Y, d); mp_vec_free(C, (size_t)(p + 1) * d); mp_vec_free(Cl, (size_t)(p + 1) * d);
    if (Ye) mp_vec_free(Ye, d);
    if (Yr) mp_vec_free(Yr, d);
    mpfr_clears(t, h, rem, root, te, tb, (mpfr_ptr)0);
    return st;
}

/* ------------------------------------------------------------------ *
 *  Method selection at arbitrary precision                            *
 * ------------------------------------------------------------------ *
 * The driver dispatches on the Method name (and its sub-options) itself;
 * every name below runs at the working precision with exact coefficients:
 *
 *   Automatic                  Taylor series (elementary RHS), else Extrapolation
 *   "Taylor"                   the Taylor-series integrator
 *   "ExplicitRungeKutta"       exact pairs by "DifferenceOrder" (Automatic: 8)
 *   "ExplicitEuler" "ExplicitMidpoint" "ExplicitModifiedMidpoint" "RK4"
 *   "RungeKutta" "RK23" "RK45" "Dopri5" "DOP853" "Dop853"      (tableaux)
 *   "Extrapolation"            with Method -> "ExplicitModifiedMidpoint" (default),
 *                              "ExplicitMidpoint", "ExplicitEuler",
 *                              "LinearlyImplicitEuler", "LinearlyImplicitMidpoint",
 *                              "LinearlyImplicitModifiedMidpoint"; "MaxDifferenceOrder"
 *   "LinearlyImplicit*"        that base, extrapolated
 *   "ImplicitRungeKutta"       "Coefficients" -> Gauss | RadauIA | RadauIIA |
 *                              LobattoIIIA | LobattoIIIB | LobattoIIIC, any
 *                              "DifferenceOrder" (Automatic: by the precision)
 *   "BackwardEuler" "ImplicitMidpoint" "ImplicitTrapezoid" "Radau"   (IRK)
 *   "BDF" "NDF" "IDA"          variable-order MPFR BDF, MPFR Newton
 *   "StiffnessSwitching" "LSODA" "VODE"   the Automatic driver (Taylor, switching to
 *                              Radau IIA when stiff); Radau IIA without the tape
 *   "Adams"                    variable-step, variable-order (1-12) Adams PECE
 *   "EventLocator" "DoubleStep" "FixedStep" "MethodOfLines"
 *                              their "Method" sub-method (Automatic without one)
 *
 *   "SymplecticPartitionedRungeKutta"  triple-jump Stormer-Verlet, any even
 *                              "DifferenceOrder", "PositionVariables"; fixed step
 *
 * The rest (Projection, OrthogonalProjection,
 * Splitting, Composition, LocallyExact, Shooting, Chasing, Collocation,
 * FiniteElement, IndexReduction, ZVODE) is declined with NDSolve::mpmeth and
 * the call stays unevaluated. */
/* Counters of the last arbitrary-precision integration (f evaluations,
 * Jacobians, LU factorisations, steps, rejected steps), for the tests. */
static long g_mp_stats[5];
void nd_mpfr_last_stats(long out[5]) { for (int i = 0; i < 5; i++) out[i] = g_mp_stats[i]; }

typedef enum { MK_AUTO, MK_TAYLOR, MK_ERK, MK_EXTRAP, MK_IRK, MK_BDF, MK_ADAMS, MK_SPRK, MK_DECLINE } MpKind;
typedef struct {
    MpKind kind;
    const MpErkTableau* tab;
    MpExtrapBase xb;
    int kmax;
    MpIrkFamily fam;
    int stages;
    int order;            /* SPRK */
    bool stiffsw;         /* StiffnessSwitching: Radau IIA when there is no tape */
    Expr* posvars;        /* SPRK "PositionVariables" (owned) */
    const char* name;
} MpPlan;

static bool str_is(const char* a, const char* b) { return a && b && strcmp(a, b) == 0; }

/* The value (evaluated, owned) of sub-option `key` of a Method list
 * {"Name", key -> v, ...}, or NULL. */
static Expr* mp_subopt(const Expr* list, const char* key) {
    if (!list || !head_is((Expr*)list, SYM_List)) return NULL;
    for (size_t i = 1; i < list->data.function.arg_count; i++) {
        const Expr* r = list->data.function.args[i];
        if (!(head_is((Expr*)r, SYM_Rule) || head_is((Expr*)r, SYM_RuleDelayed))
            || r->data.function.arg_count != 2) continue;
        const Expr* k = r->data.function.args[0];
        const char* kn = k->type == EXPR_STRING ? k->data.string
                       : k->type == EXPR_SYMBOL ? k->data.symbol.name : NULL;
        if (str_is(kn, key)) return eval_and_free(expr_copy(r->data.function.args[1]));
    }
    return NULL;
}

/* A sub-option holding a method: its name and (if a list) the list itself. */
static const char* mp_submethod(const Expr* list, Expr** sublist) {
    *sublist = mp_subopt(list, "Method");
    Expr* v = *sublist;
    if (!v) return NULL;
    if (v->type == EXPR_STRING) return intern_symbol(v->data.string);
    if (v->type == EXPR_SYMBOL) return v->data.symbol.name;
    if (head_is(v, SYM_List) && v->data.function.arg_count >= 1) {
        const Expr* h = v->data.function.args[0];
        if (h->type == EXPR_STRING) return intern_symbol(h->data.string);
        if (h->type == EXPR_SYMBOL) return h->data.symbol.name;
    }
    return NULL;
}

static int mp_subopt_int(const Expr* list, const char* key, int dflt) {
    Expr* v = mp_subopt(list, key);
    int r = dflt;
    double x;
    if (v && v->type == EXPR_INTEGER) r = (int)v->data.integer;
    else if (v && nd_to_double(v, &x) && x >= 1.0 && x < 1e6) r = (int)x;
    expr_free(v);
    return r;
}

static const char* const MP_DECLINED[] = {
    "Projection", "OrthogonalProjection", "Splitting",
    "Composition", "LocallyExact", "Shooting", "Chasing", "Collocation", "FiniteElement",
    "IndexReduction", "ZVODE", NULL
};

static bool mp_plan_name(const char* nm, const Expr* sub, double digits, MpPlan* pl, int depth) {
    pl->name = nm;
    if (!nm || str_is(nm, "Automatic")) { pl->kind = MK_AUTO; return true; }
    if (str_is(nm, "Taylor")) { pl->kind = MK_TAYLOR; return true; }
    if (str_is(nm, "ExplicitRungeKutta")) {
        int ord = mp_subopt_int(sub, "DifferenceOrder", 8);
        pl->kind = MK_ERK; pl->tab = mp_erk_lookup(NULL, ord);
        if (pl->tab->order != ord && ord > 1)
            mth_message("NDSolve", "mpord",
                        "\"DifferenceOrder\" -> %d has no exact pair at WorkingPrecision > MachinePrecision; "
                        "the order-%d pair is used.", ord, pl->tab->order);
        return true;
    }
    if (str_is(nm, "ExplicitModifiedMidpoint")) nm = "ExplicitMidpoint";
    const MpErkTableau* tb = NULL;
    if (str_is(nm, "ExplicitEuler") || str_is(nm, "ExplicitMidpoint") || str_is(nm, "RK4")
        || str_is(nm, "RungeKutta") || str_is(nm, "RK23") || str_is(nm, "RK45")
        || str_is(nm, "Dopri5") || str_is(nm, "DOPRI5") || str_is(nm, "DOP853") || str_is(nm, "Dop853"))
        tb = mp_erk_lookup(nm, 0);
    if (tb) { pl->kind = MK_ERK; pl->tab = tb; return true; }
    if (str_is(nm, "Extrapolation")) {
        Expr* sl = NULL;
        const char* b = mp_submethod(sub, &sl);
        expr_free(sl);
        pl->kind = MK_EXTRAP; pl->xb = MPX_MIDPOINT;
        if (str_is(b, "ExplicitEuler")) pl->xb = MPX_EULER;
        else if (str_is(b, "LinearlyImplicitEuler")) pl->xb = MPX_LI_EULER;
        else if (str_is(b, "LinearlyImplicitMidpoint") || str_is(b, "LinearlyImplicitModifiedMidpoint"))
            pl->xb = MPX_LI_MIDPOINT;
        int mdo = mp_subopt_int(sub, "MaxDifferenceOrder", 0);
        pl->kmax = mdo > 0 ? (pl->xb == MPX_MIDPOINT || pl->xb == MPX_LI_MIDPOINT ? (mdo + 1) / 2 : mdo) : 0;
        return true;
    }
    if (str_is(nm, "LinearlyImplicitEuler")) { pl->kind = MK_EXTRAP; pl->xb = MPX_LI_EULER; return true; }
    if (str_is(nm, "LinearlyImplicitMidpoint") || str_is(nm, "LinearlyImplicitModifiedMidpoint")) {
        pl->kind = MK_EXTRAP; pl->xb = MPX_LI_MIDPOINT; return true;
    }
    if (str_is(nm, "BackwardEuler")) { pl->kind = MK_IRK; pl->fam = MPI_RADAU_IIA; pl->stages = 1; return true; }
    if (str_is(nm, "ImplicitMidpoint")) { pl->kind = MK_IRK; pl->fam = MPI_GAUSS; pl->stages = 1; return true; }
    if (str_is(nm, "ImplicitTrapezoid")) { pl->kind = MK_IRK; pl->fam = MPI_LOBATTO_IIIA; pl->stages = 2; return true; }
    if (str_is(nm, "Radau")) { pl->kind = MK_IRK; pl->fam = MPI_RADAU_IIA; pl->stages = 3; return true; }
    if (str_is(nm, "ImplicitRungeKutta")) {
        pl->kind = MK_IRK; pl->fam = MPI_GAUSS;
        Expr* cf = mp_subopt(sub, "Coefficients");
        const char* cn = cf && cf->type == EXPR_STRING ? cf->data.string
                       : cf && cf->type == EXPR_SYMBOL ? cf->data.symbol.name : NULL;
        if (cn) {
            if (strstr(cn, "RadauIIA")) pl->fam = MPI_RADAU_IIA;
            else if (strstr(cn, "RadauIA")) pl->fam = MPI_RADAU_IA;
            else if (strstr(cn, "LobattoIIIA")) pl->fam = MPI_LOBATTO_IIIA;
            else if (strstr(cn, "LobattoIIIB")) pl->fam = MPI_LOBATTO_IIIB;
            else if (strstr(cn, "LobattoIIIC")) pl->fam = MPI_LOBATTO_IIIC;
        }
        expr_free(cf);
        int ord = mp_subopt_int(sub, "DifferenceOrder", 0);
        if (ord <= 0) pl->stages = mp_irk_default_stages(pl->fam, digits);   /* Automatic */
        else if (pl->fam == MPI_GAUSS) pl->stages = (ord + 1) / 2;
        else if (pl->fam == MPI_RADAU_IIA || pl->fam == MPI_RADAU_IA) pl->stages = (ord + 2) / 2;
        else pl->stages = (ord + 3) / 2;
        if (pl->stages > 30) pl->stages = 30;
        return true;
    }
    if (str_is(nm, "BDF") || str_is(nm, "NDF") || str_is(nm, "IDA")) { pl->kind = MK_BDF; return true; }
    if (str_is(nm, "StiffnessSwitching") || str_is(nm, "LSODA") || str_is(nm, "VODE")) {
        /* the automatic driver already switches (Taylor series, then Radau
         * IIA once the series is stability-limited); without the tape, Radau
         * IIA throughout */
        pl->kind = MK_AUTO; pl->stiffsw = true; return true;
    }
    if (str_is(nm, "Adams")) { pl->kind = MK_ADAMS; return true; }
    if (str_is(nm, "SymplecticPartitionedRungeKutta")) {
        int dflt = 2 * (int)lround(0.25 * digits);       /* Automatic: by the goal digits */
        if (dflt < 4) dflt = 4;
        pl->kind = MK_SPRK;
        pl->order = mp_subopt_int(sub, "DifferenceOrder", dflt);
        if (pl->order > 40) pl->order = 40;
        pl->posvars = mp_subopt(sub, "PositionVariables");
        return true;
    }
    if (str_is(nm, "EventLocator") || str_is(nm, "DoubleStep") || str_is(nm, "FixedStep")
        || str_is(nm, "MethodOfLines")) {
        if (depth > 4) { pl->kind = MK_AUTO; return true; }
        Expr* sl = NULL;
        const char* b = mp_submethod(sub, &sl);
        if (!b) { expr_free(sl); pl->kind = MK_AUTO; pl->name = nm; return true; }
        bool r = mp_plan_name(b, sl && head_is(sl, SYM_List) ? sl : NULL, digits, pl, depth + 1);
        expr_free(sl);
        return r;
    }
    for (int i = 0; MP_DECLINED[i]; i++)
        if (str_is(nm, MP_DECLINED[i])) { pl->kind = MK_DECLINE; return true; }
    return false;
}

bool nd_mpfr_knows_method(const char* name) {
    MpPlan pl; memset(&pl, 0, sizeof pl);
    bool r = mp_plan_name(name, NULL, 15.0, &pl, 0);
    expr_free(pl.posvars);
    return r;
}

/* Integrate both directions with the planned method into sol. */
static NdStatus mpfr_integrate_plan(MpCtx* C, const MpPlan* pl, MpSol* sol,
                                    const mpfr_t t0m, mpfr_t* Y0, bool* declined) {
    NdProblem* P = C->P;
    const NdOpts* o = C->o;
    long bits = C->bits;
    int64_t budget = (o->max_steps > 0) ? o->max_steps : ND_AUTO_MAX_STEPS;
    int ord;
    switch (pl->kind) {
    case MK_ERK:    ord = pl->tab->order; break;
    case MK_EXTRAP: ord = (int)((pl->xb == MPX_MIDPOINT || pl->xb == MPX_LI_MIDPOINT ? 1.15 : 1.0)
                                * (C->tol.digits > 4.0 ? C->tol.digits : 4.0)); break;
    case MK_IRK:    ord = mp_irk_order(pl->fam, pl->stages); break;
    case MK_ADAMS:  ord = 12; break;
    case MK_SPRK:   ord = pl->order; break;
    default:        ord = 5; break;
    }
    mpc_set_dense(C, sol, ord);
    if (!mpc_push(C, sol, t0m, Y0, NULL)) return ND_ERR_SAMPLE;
    NdStatus st = ND_OK;
    mpfr_t tend; mpfr_init2(tend, bits);
    for (int pass = 0; pass < 2; pass++) {
        if (pass == 0 && !(P->tmax > P->t0)) continue;
        if (pass == 1 && !(P->tmin < P->t0)) continue;
        if (pass == 0) mp_from_expr(P->tmax_expr, P->tmax, tend, bits);
        else mp_from_expr(P->tmin_expr, P->tmin, tend, bits);
        NdStatus s2;
        switch (pl->kind) {
        case MK_ERK:    s2 = mp_erk_dir(C, sol, pl->tab, t0m, Y0, tend, &budget); break;
        case MK_EXTRAP: s2 = mp_extrap_dir(C, sol, pl->xb, pl->kmax, t0m, Y0, tend, &budget); break;
        case MK_IRK:    s2 = mp_irk_dir(C, sol, pl->fam, pl->stages, t0m, Y0, tend, &budget); break;
        case MK_ADAMS:  s2 = mp_adams_dir(C, sol, t0m, Y0, tend, &budget); break;
        case MK_SPRK:   s2 = mp_sprk_dir(C, sol, pl->order, pl->posvars, t0m, Y0, tend, &budget, declined); break;
        default:        s2 = mpfr_bdf_dir(C, sol, t0m, Y0, tend, &budget); break;
        }
        if (st == ND_OK) st = s2;
    }
    mpfr_clear(tend);
    return st;
}

/* Run the shared mpfr integration of P into `sol`; returns the status
 * (ND_ERR_NONCONV with *declined set: the method is not available). */
static NdStatus mpfr_integrate(NdProblem* P, const NdOpts* o, const NdStepper* S,
                               MpSol* sol, long bits, bool allow_taylor, bool* declined) {
    (void)S;
    *declined = false;
    MpCtx C; mpc_init(&C, P, o, bits);
    MpPlan pl; memset(&pl, 0, sizeof pl);
    if (!mp_plan_name(o->method, o->method_subopts, C.tol.digits, &pl, 0)) pl.kind = MK_AUTO;
    if (pl.kind == MK_DECLINE) {
        mth_message("NDSolve", "mpmeth",
                    "Method -> \"%s\" is not available at WorkingPrecision > MachinePrecision.",
                    pl.name ? pl.name : "?");
        mpc_clear(&C);
        expr_free(pl.posvars);
        *declined = true;
        return ND_ERR_NONCONV;
    }
    mpfr_t t0m; mpfr_init2(t0m, bits);
    mp_from_expr(P->t0_expr, P->t0, t0m, bits);
    mpfr_t* Y0 = mp_vec(P->d, bits);
    for (size_t i = 0; i < P->d; i++)
        mp_from_expr(P->Y0_expr && i < P->y0_expr_n ? P->Y0_expr[i] : NULL,
                     P->Y0[i], Y0[i], bits);
    NdStatus st = ND_OK;
    /* Automatic at arbitrary precision: the Taylor-series integrator when the
     * RHS is in its vocabulary (high order, exact node derivatives), else
     * Gragg-Bulirsch-Stoer extrapolation. */
    NdTaylorTape* TT = NULL;
    if ((pl.kind == MK_AUTO || pl.kind == MK_TAYLOR) && allow_taylor && !P->eval_monitor)
        TT = nd_taylor_build(P->f, P->d, P->ysym, P->tvar, bits);
    if (pl.kind == MK_TAYLOR && !TT)
        mth_message("NDSolve", "mptaylor",
                    "The right-hand side is outside the Taylor-series vocabulary; using \"Extrapolation\".");
    if (TT) {
        int p = mp_taylor_order(C.tol.digits);
        MpLTol ltol = { mp_ln_mpfr(C.tol.rtol), mp_ln_mpfr(C.tol.atol) };
        sol->K = (p + 1) / 2;
        if (sol->K > INTERP_MAX_SUPPLIED) sol->K = INTERP_MAX_SUPPLIED;
        int64_t budget = (o->max_steps > 0) ? o->max_steps : ND_AUTO_MAX_STEPS;
        mpfr_t tend, tsw; mpfr_init2(tend, bits); mpfr_init2(tsw, bits);
        mpfr_t* Ysw = mp_vec(P->d, bits);
        MpCtx* X = (pl.kind == MK_AUTO) ? &C : NULL;   /* stiffness switching */
        bool pushed = false;
        for (int pass = 0; pass < 2; pass++) {
            if (pass == 0 && !(P->tmax > P->t0)) continue;
            if (pass == 1 && !(P->tmin < P->t0)) continue;
            if (pass == 0) mp_from_expr(P->tmax_expr, P->tmax, tend, bits);
            else mp_from_expr(P->tmin_expr, P->tmin, tend, bits);
            bool sw = false;
            NdStatus s2 = mpfr_taylor_dir(P, o, TT, sol, ltol, p, t0m, Y0, tend, !pushed, bits, &budget,
                                          X, tsw, Ysw, &sw);
            pushed = true;
            if (sw && s2 == ND_OK) {
                mpc_adopt_dense(&C, sol);
                s2 = mp_irk_dir(&C, sol, MPI_RADAU_IIA, mp_irk_default_stages(MPI_RADAU_IIA, C.tol.digits),
                                tsw, Ysw, tend, &budget);
            }
            if (st == ND_OK) st = s2;
        }
        mp_vec_free(Ysw, P->d);
        mpfr_clear(tend); mpfr_clear(tsw);
        nd_taylor_free(TT);
    } else {
        if (pl.kind == MK_AUTO && pl.stiffsw) {
            pl.kind = MK_IRK; pl.fam = MPI_RADAU_IIA;
            pl.stages = mp_irk_default_stages(MPI_RADAU_IIA, C.tol.digits);
        } else if (pl.kind == MK_AUTO || pl.kind == MK_TAYLOR) { pl.kind = MK_EXTRAP; pl.xb = MPX_MIDPOINT; }
        st = mpfr_integrate_plan(&C, &pl, sol, t0m, Y0, declined);
    }
    expr_free(pl.posvars);
    g_mp_stats[0] = C.nfev; g_mp_stats[1] = C.njev; g_mp_stats[2] = C.nlu;
    g_mp_stats[3] = C.nsteps; g_mp_stats[4] = C.nrej;
    mpc_clear(&C);
    mp_vec_free(Y0, P->d); mpfr_clear(t0m);
    mpsol_sort(sol);
    return st;
}

Expr* nd_solve_mpfr_mol(NdProblem* P, const NdOpts* o, const NdStepper* S,
                        const NdMolGrid* g) {
    long out_bits = o->wp_bits > 53 ? o->wp_bits : 53;
    long bits = out_bits + 64;
    MpSol sol; mpsol_init(&sol, P->d, bits);
    /* The Automatic method is the Taylor-series integrator when the semi-
     * discrete right-hand side is in its vocabulary (it is for polynomial
     * and elementary nonlinearities): its step is limited by the stiff
     * diffusion spectrum only through the series' radius.  The MPFR BDF it
     * replaces as the default here ran for minutes at WorkingPrecision 30 and
     * returned nothing at 50 or more (its step control is in double). */
    bool declined = false;
    NdStatus st = mpfr_integrate(P, o, S, &sol, bits, true, &declined);
    if (declined) { mpsol_free(&sol); return NULL; }
    if (st == ND_ERR_STEPSIZE)
        mth_message("NDSolve", "ndsz", "step size effectively zero; singularity or stiffness suspected");
    else if (st == ND_ERR_MAXSTEPS)
        mth_message("NDSolve", "mxst", "maximum number of steps reached; returning partial solution");
    size_t n = sol.n, d = sol.d, nx = g->nx;
    Expr* result = NULL;
    if (n >= 2) {
        size_t npts = n * nx;
        Expr** entries = malloc(sizeof(Expr*) * npts);
        size_t p = 0;
        mpfr_t xg, val, hb; mpfr_init2(xg, out_bits); mpfr_init2(val, out_bits); mpfr_init2(hb, out_bits);
        /* the exact spacing (xmax - xmin) / (nx - 1), not the rounded double h,
         * so the last node is xmax itself */
        mpfr_set_d(hb, g->xmax, MPFR_RNDN);
        mpfr_sub_d(hb, hb, g->xmin, MPFR_RNDN);
        mpfr_div_ui(hb, hb, (unsigned long)(nx - 1), MPFR_RNDN);
        for (size_t i = 0; i < n; i++) {
            /* bind t and all states for boundary-value evaluation */
            nd_bind_set(&P->bind_t, expr_new_mpfr_copy(sol.t[i]));
            for (size_t k = 0; k < d; k++) nd_bind_set(&P->bind_y[k], expr_new_mpfr_copy(sol.Y[i*d + k]));
            for (size_t gi = 0; gi < nx; gi++) {
                mpfr_mul_ui(xg, hb, (unsigned long)gi, MPFR_RNDN);
                mpfr_add_d(xg, xg, g->xmin, MPFR_RNDN);
                if (g->periodic) {
                    size_t gg = (gi == nx - 1) ? 0 : gi;
                    mpfr_set(val, sol.Y[i*d + gg * (size_t)g->torder + 0], MPFR_RNDN);
                } else if (gi == 0) {
                    if (!mp_eval_expr(P, g->bc_left, val, bits)) mpfr_set_zero(val, 1);
                } else if (gi == nx - 1) {
                    if (!mp_eval_expr(P, g->bc_right, val, bits)) mpfr_set_zero(val, 1);
                } else {
                    mpfr_set(val, sol.Y[i*d + (gi - 1) * (size_t)g->torder + 0], MPFR_RNDN);
                }
                Expr* coord[2] = { expr_new_mpfr_copy(sol.t[i]), expr_new_mpfr_copy(xg) };
                Expr* coordL = nd_mol_coord(coord, 2);
                Expr* pair[2] = { coordL, expr_new_mpfr_copy(val) };
                entries[p++] = expr_new_function(expr_new_symbol(SYM_List), pair, 2);
            }
        }
        mpfr_clear(xg); mpfr_clear(val); mpfr_clear(hb);
        Expr* data = expr_new_function(expr_new_symbol(SYM_List), entries, npts);
        free(entries);
        Expr* ifun = eval_and_free(expr_new_function(expr_new_symbol(SYM_Interpolation), &data, 1));
        if (head_is(ifun, SYM_InterpolatingFunction)) {
            Expr* lhs;
            if (g->applied) {
                Expr* ar[2] = { expr_new_symbol(g->tvar), expr_new_symbol(g->xvar) };
                lhs = expr_new_function(expr_new_symbol(g->fname), ar, 2);
                Expr* ar2[2] = { expr_new_symbol(g->tvar), expr_new_symbol(g->xvar) };
                ifun = expr_new_function(ifun, ar2, 2);
            } else lhs = expr_new_symbol(g->fname);
            Expr* rule = expr_new_function(expr_new_symbol(SYM_Rule),
                                           (Expr*[]){ lhs, ifun }, 2);
            Expr* inner = expr_new_function(expr_new_symbol(SYM_List), &rule, 1);
            result = expr_new_function(expr_new_symbol(SYM_List), &inner, 1);
        } else expr_free(ifun);
    }
    mpsol_free(&sol);
    return result;
}

Expr* nd_solve_mpfr(NdProblem* P, const NdOpts* o, const NdStepper* S) {
    long out_bits = o->wp_bits > 53 ? o->wp_bits : 53;
    long bits = out_bits + 64;               /* guard digits */
    MpSol sol; mpsol_init(&sol, P->d, bits);
    bool declined = false;
    NdStatus st = mpfr_integrate(P, o, S, &sol, bits, true, &declined);
    if (declined) { mpsol_free(&sol); return NULL; }
    /* The solution is returned up to where the integration reached either
     * way; say why it ends short (its "Domain" shows where), as the machine
     * driver does. */
    if (st == ND_ERR_STEPSIZE)
        mth_message("NDSolve", "ndsz", "step size effectively zero; singularity or stiffness suspected");
    else if (st == ND_ERR_MAXSTEPS)
        mth_message("NDSolve", "mxst", "maximum number of steps reached; returning partial solution");
    else if (st == ND_ERR_SAMPLE && sol.n >= 2)
        mth_message("NDSolve", "nrnum", "right-hand side did not evaluate to a number");
    Expr* result = mpfr_build_result(P, &sol, out_bits);
    mpsol_free(&sol);
    return result;
}

#else
Expr* nd_solve_mpfr(NdProblem* P, const NdOpts* o, const NdStepper* S) {
    (void)P; (void)o; (void)S; return NULL;
}
#endif
