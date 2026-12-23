/* Mathilda — NDSolve at WorkingPrecision > MachinePrecision: the evaluation
 * context shared by the arbitrary-precision integrators (see
 * ndsolve_mpfr_internal.h).
 *
 * Right-hand side.  Three tiers, fastest first:
 *   1. the Taylor tape (ndsolve_taylor.c) evaluated at order 0: one pass over
 *      a flattened, common-subexpression-shared operation list in MPFR, no
 *      allocation -- for the elementary vocabulary (+, *, powers, Exp, Log,
 *      trigonometric and hyperbolic functions, ArcTan, Abs, Max, Min);
 *   2. one compiled arbitrary-precision program per component
 *      (autocompile_new_prec, via nd_rhs_mpfr) -- the wider compilable subset;
 *   3. the interpreter, bound at the working precision.
 * An EvaluationMonitor forces tier 3 (it must see every evaluation).
 *
 * Jacobian.  D[f_i, y_j] and D[f_i, t] are taken symbolically once and
 * evaluated in MPFR through the same tiers (a tape over all (d+1) d entries,
 * else compiled programs, else the interpreter); a right-hand side D cannot
 * differentiate falls back to MPFR forward differences with step
 * 2^(-bits/2), which is ample for a Newton iteration matrix.  Nothing in the
 * stiff integrators' Newton iterations is a double.
 *
 * Tolerances.  rtol = 10^-PrecisionGoal and atol = 10^-AccuracyGoal are MPFR
 * numbers (a goal of 400 digits is not representable as a double), and the
 * error norm divides in MPFR; only the O(1) quotients are doubles. */
#include "ndsolve_mpfr_internal.h"

#ifdef USE_MPFR
#include "../sym_names.h"
#include "../eval.h"
#include "../arithmetic.h"
#include "../compile/autocompile.h"
#include "../sym_intern.h"
#include "../interp.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ---------------------------------------------------------------- LU */
void mp_lu_init(MpLU* F, size_t n, long bits) {
    F->n = n; F->bits = bits;
    F->a = mp_vec(n > 0 ? n * n : 1, bits);
    F->piv = malloc(sizeof(size_t) * (n ? n : 1));
}
void mp_lu_clear(MpLU* F) {
    mp_vec_free(F->a, F->n > 0 ? F->n * F->n : 1);
    free(F->piv);
    F->a = NULL; F->piv = NULL;
}
bool mp_lu_factor(MpLU* F) {
    size_t n = F->n;
    mpfr_t* a = F->a;
    mpfr_t f, t; mpfr_init2(f, F->bits); mpfr_init2(t, F->bits);
    bool ok = true;
    for (size_t k = 0; k < n; k++) {
        size_t p = k;
        for (size_t r = k + 1; r < n; r++)
            if (mpfr_cmpabs(a[r*n + k], a[p*n + k]) > 0) p = r;
        F->piv[k] = p;
        if (mpfr_zero_p(a[p*n + k])) { ok = false; break; }
        if (p != k) for (size_t j = 0; j < n; j++) mpfr_swap(a[k*n + j], a[p*n + j]);
        for (size_t r = k + 1; r < n; r++) {
            if (mpfr_zero_p(a[r*n + k])) continue;
            mpfr_div(f, a[r*n + k], a[k*n + k], MPFR_RNDN);
            mpfr_set(a[r*n + k], f, MPFR_RNDN);          /* L multiplier */
            for (size_t j = k + 1; j < n; j++) {
                if (mpfr_zero_p(a[k*n + j])) continue;
                mpfr_mul(t, f, a[k*n + j], MPFR_RNDN);
                mpfr_sub(a[r*n + j], a[r*n + j], t, MPFR_RNDN);
            }
        }
    }
    mpfr_clear(f); mpfr_clear(t);
    return ok;
}
void mp_lu_solve(const MpLU* F, mpfr_t* b) {
    size_t n = F->n;
    mpfr_t* a = F->a;
    mpfr_t t; mpfr_init2(t, F->bits);
    /* P A = L U: the row interchanges first (a later pivot also moved the
     * stored multipliers of earlier columns), then L and U */
    for (size_t k = 0; k < n; k++)
        if (F->piv[k] != k) mpfr_swap(b[k], b[F->piv[k]]);
    for (size_t k = 0; k < n; k++) {
        for (size_t r = k + 1; r < n; r++) {
            if (mpfr_zero_p(a[r*n + k])) continue;
            mpfr_mul(t, a[r*n + k], b[k], MPFR_RNDN);
            mpfr_sub(b[r], b[r], t, MPFR_RNDN);
        }
    }
    for (size_t i = n; i-- > 0; ) {
        for (size_t j = i + 1; j < n; j++) {
            if (mpfr_zero_p(a[i*n + j])) continue;
            mpfr_mul(t, a[i*n + j], b[j], MPFR_RNDN);
            mpfr_sub(b[i], b[i], t, MPFR_RNDN);
        }
        mpfr_div(b[i], b[i], a[i*n + i], MPFR_RNDN);
    }
    mpfr_clear(t);
}

/* ---------------------------------------------------------- tolerances */
static void mp_goal(double goal, double wp_digits, mpfr_t out, double* dig) {
    if (goal < 0.0) goal = 0.5 * wp_digits;           /* Automatic */
    if (goal >= HUGE_VAL) { mpfr_set_zero(out, 1); return; }
    mpfr_set_d(out, -goal, MPFR_RNDN);
    mpfr_exp10(out, out, MPFR_RNDN);
    if (goal < *dig) *dig = goal;
}

void mpc_init(MpCtx* C, NdProblem* P, const NdOpts* o, long bits) {
    memset(C, 0, sizeof *C);
    C->P = P; C->o = o; C->d = P->d; C->bits = bits;
    C->ubits = mp_resolution_bits(bits);
    double wp = numeric_bits_to_digits(o->wp_bits > 53 ? o->wp_bits : 53);
    mpfr_init2(C->tol.rtol, bits); mpfr_init2(C->tol.atol, bits);
    C->tol.digits = HUGE_VAL;
    mp_goal(o->prec_goal, wp, C->tol.rtol, &C->tol.digits);
    mp_goal(o->acc_goal, wp, C->tol.atol, &C->tol.digits);
    if (mpfr_zero_p(C->tol.rtol) && mpfr_zero_p(C->tol.atol)) {
        /* both goals Infinity: the working precision itself */
        mpfr_set_ui_2exp(C->tol.atol, 1, -(mpfr_exp_t)(bits - 64), MPFR_RNDN);
        C->tol.digits = wp;
    }
    if (!(C->tol.digits < HUGE_VAL)) C->tol.digits = 0.5 * wp;
    C->K = 1;
    /* the double tolerances the shared layers (event location) read */
    NdTol t = nd_resolve_tol(o);
    P->tol.rtol = t.rtol; P->tol.atol = t.atol;
}

void mpc_clear(MpCtx* C) {
    mpfr_clear(C->tol.rtol); mpfr_clear(C->tol.atol);
    if (C->tape) nd_taylor_free(C->tape);
    if (C->jtape) nd_taylor_free(C->jtape);
    size_t nj = (C->d + 1) * C->d;
    if (C->jac_ac) {
        for (size_t i = 0; i < nj; i++) if (C->jac_ac[i]) autocompiled_free(C->jac_ac[i]);
        free(C->jac_ac);
    }
    if (C->jexpr) { for (size_t i = 0; i < nj; i++) expr_free(C->jexpr[i]); free(C->jexpr); }
    if (C->Cbuf) mp_vec_free(C->Cbuf, (size_t)(C->K + 1) * C->d);
    if (C->fbuf) mp_vec_free(C->fbuf, C->d);
    memset(C, 0, sizeof *C);
}

/* ------------------------------------------------------- right-hand side */
static void mpc_tape(MpCtx* C) {
    if (C->tape_tried) return;
    C->tape_tried = true;
    if (C->P->eval_monitor) return;
    C->tape = nd_taylor_build(C->P->f, C->d, C->P->ysym, C->P->tvar, C->bits);
}

bool mpc_rhs(MpCtx* C, const mpfr_t t, mpfr_t* Y, mpfr_t* out) {
    mpc_tape(C);
    C->nfev++;
    if (C->tape && nd_taylor_eval(C->tape, t, Y, out)) return true;
    return nd_rhs_mpfr(C->P, t, Y, out, C->bits);
}

/* ------------------------------------------------------------- Jacobian */
static bool has_head(const Expr* e, const char* h) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL && e->data.function.head->data.symbol.name == h)
        return true;
    if (has_head(e->data.function.head, h)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_head(e->data.function.args[i], h)) return true;
    return false;
}

/* A structural copy of e with the symbols named from[k] renamed to[k]. */
static Expr* mp_rename(const Expr* e, const char** from, const char** to, size_t n) {
    if (e->type == EXPR_SYMBOL) {
        for (size_t k = 0; k < n; k++)
            if (e->data.symbol.name == from[k]) return expr_new_symbol(to[k]);
        return expr_copy((Expr*)e);
    }
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    size_t na = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (na ? na : 1));
    for (size_t i = 0; i < na; i++) a[i] = mp_rename(e->data.function.args[i], from, to, n);
    Expr* r = expr_new_function(mp_rename(e->data.function.head, from, to, n), a, na);
    free(a);
    return r;
}

/* D[f, v] for v a state symbol or t, evaluated on renamed symbols: during an
 * integration the state symbols are bound to numbers (the interpreter path of
 * the right-hand side), and D[f, y] would then see a number for y. */
Expr* mpc_derivative(NdProblem* P, const Expr* f, const Expr* v) {
    size_t d = P->d, n = d + 1;
    const char** from = malloc(sizeof(char*) * n);
    const char** to = malloc(sizeof(char*) * n);
    char buf[64];
    for (size_t i = 0; i < d; i++) {
        from[i] = P->ysym[i]->data.symbol.name;
        snprintf(buf, sizeof buf, "NDSolveMPFR$y%zu", i);
        to[i] = intern_symbol(buf);
    }
    from[d] = P->tvar; to[d] = intern_symbol("NDSolveMPFR$t");
    Expr* fr = mp_rename(f, from, to, n);
    Expr* vr = mp_rename(v, from, to, n);
    Expr* args[2] = { fr, vr };
    Expr* dr = eval_and_free(expr_new_function(expr_new_symbol(SYM_D), args, 2));
    Expr* r = dr ? mp_rename(dr, to, from, n) : NULL;
    expr_free(dr);
    free(from); free(to);
    return r;
}

static void mpc_jac_build(MpCtx* C) {
    if (C->jac_tried) return;
    C->jac_tried = true;
    NdProblem* P = C->P;
    size_t d = C->d, nj = (d + 1) * d;
    C->jexpr = calloc(nj, sizeof(Expr*));
    if (!C->jexpr) return;
    Expr* tsym = expr_new_symbol(P->tvar);
    bool ok = true;
    for (size_t k = 0; k < nj && ok; k++) {
        size_t i = k < d * d ? k / d : k - d * d;
        Expr* v = k < d * d ? P->ysym[k % d] : tsym;
        C->jexpr[k] = mpc_derivative(P, P->f[i], v);
        if (!C->jexpr[k] || has_head(C->jexpr[k], SYM_D) || has_head(C->jexpr[k], SYM_Derivative))
            ok = false;
    }
    if (!ok) { expr_free(tsym); C->jac_mode = 0; return; }   /* finite differences */
    if (!P->eval_monitor) {
        C->jtape = nd_taylor_build_n(C->jexpr, nj, P->ysym, d, P->tvar, C->bits);
        if (C->jtape) { C->jac_mode = 1; expr_free(tsym); return; }
        const Expr** vars = malloc((d + 1) * sizeof *vars);
        C->jac_ac = calloc(nj, sizeof *C->jac_ac);
        bool all = vars && C->jac_ac;
        if (all) {
            for (size_t i = 0; i < d; i++) vars[i] = P->ysym[i];
            vars[d] = tsym;
        }
        for (size_t k = 0; k < nj && all; k++) {
            C->jac_ac[k] = autocompile_new_prec(C->jexpr[k], vars, d + 1, C->bits);
            if (!C->jac_ac[k]) all = false;
        }
        free(vars);
        if (all) { C->jac_mode = 2; expr_free(tsym); return; }
        if (C->jac_ac) {
            for (size_t k = 0; k < nj; k++) if (C->jac_ac[k]) autocompiled_free(C->jac_ac[k]);
            free(C->jac_ac); C->jac_ac = NULL;
        }
    }
    expr_free(tsym);
    C->jac_mode = 3;
}

static bool mp_num(const Expr* e, mpfr_t out, NumericSpec spec, long bits) {
    if (!e) return false;
    Expr* num = numericalize(e, spec);
    if (!num) return false;
    mpfr_t im; mpfr_init2(im, bits);
    bool inexact;
    bool ok = get_approx_mpfr(num, out, im, &inexact) && mpfr_number_p(out);
    mpfr_clear(im);
    expr_free(num);
    return ok;
}

static bool mpc_jac_fd(MpCtx* C, const mpfr_t t, mpfr_t* Y, mpfr_t* f0, mpfr_t* J, mpfr_t* ft) {
    size_t d = C->d;
    mpfr_t* Yp = mp_vec(d, C->bits);
    mpfr_t* fp = mp_vec(d, C->bits);
    mpfr_t h, tp; mpfr_init2(h, C->bits); mpfr_init2(tp, C->bits);
    bool ok = true;
    for (size_t i = 0; i < d; i++) mpfr_set(Yp[i], Y[i], MPFR_RNDN);
    for (size_t j = 0; j <= d && ok; j++) {
        if (j == d && !ft) break;
        const mpfr_ptr base = j < d ? Y[j] : (mpfr_ptr)t;
        mpfr_abs(h, base, MPFR_RNDN);
        mpfr_add_ui(h, h, 1, MPFR_RNDN);
        mpfr_mul_2si(h, h, -(long)(C->bits / 2), MPFR_RNDN);
        if (j < d) {
            mpfr_add(Yp[j], Y[j], h, MPFR_RNDN);
            mpfr_sub(h, Yp[j], Y[j], MPFR_RNDN);          /* the step actually taken */
            ok = mpc_rhs(C, t, Yp, fp);
            mpfr_set(Yp[j], Y[j], MPFR_RNDN);
        } else {
            mpfr_add(tp, t, h, MPFR_RNDN);
            mpfr_sub(h, tp, t, MPFR_RNDN);
            ok = mpc_rhs(C, tp, Y, fp);
        }
        for (size_t i = 0; i < d && ok; i++) {
            mpfr_ptr dst = j < d ? J[i*d + j] : ft[i];
            mpfr_sub(dst, fp[i], f0[i], MPFR_RNDN);
            mpfr_div(dst, dst, h, MPFR_RNDN);
        }
    }
    mp_vec_free(Yp, d); mp_vec_free(fp, d);
    mpfr_clear(h); mpfr_clear(tp);
    return ok;
}

bool mpc_jac(MpCtx* C, const mpfr_t t, mpfr_t* Y, mpfr_t* f0, mpfr_t* J, mpfr_t* ft) {
    mpc_jac_build(C);
    C->njev++;
    size_t d = C->d, nj = (d + 1) * d, nneed = ft ? nj : d * d;
    if (C->jac_mode == 1) {
        mpfr_t* out = mp_vec(nj, C->bits);
        bool ok = nd_taylor_eval(C->jtape, t, Y, out);
        if (ok) {
            for (size_t k = 0; k < d * d; k++) mpfr_swap(J[k], out[k]);
            if (ft) for (size_t i = 0; i < d; i++) mpfr_swap(ft[i], out[d*d + i]);
        }
        mp_vec_free(out, nj);
        if (ok) return true;
    } else if (C->jac_mode == 2) {
        Expr** xs = malloc((d + 1) * sizeof *xs);
        bool ok = xs != NULL;
        if (ok) {
            for (size_t i = 0; i < d; i++) xs[i] = expr_new_mpfr_copy(Y[i]);
            xs[d] = expr_new_mpfr_copy(t);
            mpfr_t im; mpfr_init2(im, C->bits);
            for (size_t k = 0; k < nneed && ok; k++) {
                Expr* r = autocompiled_eval_mpfr(C->jac_ac[k], (const Expr* const*)xs);
                bool inexact;
                mpfr_ptr dst = k < d * d ? J[k] : ft[k - d * d];
                if (!r || !get_approx_mpfr(r, dst, im, &inexact) || !mpfr_number_p(dst)) ok = false;
                expr_free(r);
            }
            mpfr_clear(im);
            for (size_t i = 0; i <= d; i++) expr_free(xs[i]);
            free(xs);
        }
        if (ok) return true;
    }
    if (C->jac_mode >= 1) {
        /* interpreted, at the working precision */
        NdProblem* P = C->P;
        nd_bind_set(&P->bind_t, expr_new_mpfr_copy(t));
        for (size_t i = 0; i < d; i++) nd_bind_set(&P->bind_y[i], expr_new_mpfr_copy(Y[i]));
        eval_clock_bump();
        bool ok = true;
        for (size_t k = 0; k < nneed && ok; k++) {
            arith_warnings_mute_push();
            Expr* raw = eval_and_free(expr_copy(C->jexpr[k]));
            arith_warnings_mute_pop();
            mpfr_ptr dst = k < d * d ? J[k] : ft[k - d * d];
            ok = mp_num(raw, dst, P->spec, C->bits);
            expr_free(raw);
        }
        if (ok) return true;
    }
    return mpc_jac_fd(C, t, Y, f0, J, ft);
}

/* ---------------------------------------------------------------- norms */
double mpc_err(const MpCtx* C, mpfr_t* e, mpfr_t* y, mpfr_t* yn) {
    size_t d = C->d;
    mpfr_t sc, r; mpfr_init2(sc, 64); mpfr_init2(r, 64);
    double sum = 0.0;
    for (size_t i = 0; i < d; i++) {
        if (yn && mpfr_cmpabs(yn[i], y[i]) > 0) mpfr_abs(sc, yn[i], MPFR_RNDN);
        else mpfr_abs(sc, y[i], MPFR_RNDN);
        mpfr_mul(sc, sc, C->tol.rtol, MPFR_RNDN);
        mpfr_add(sc, sc, C->tol.atol, MPFR_RNDN);
        if (mpfr_zero_p(sc)) mpfr_set_ui_2exp(sc, 1, -(mpfr_exp_t)C->bits, MPFR_RNDN);
        mpfr_div(r, e[i], sc, MPFR_RNDN);
        double q = mpfr_get_d(r, MPFR_RNDN);
        if (!isfinite(q)) q = 1e300;
        sum += q * q;
    }
    mpfr_clear(sc); mpfr_clear(r);
    double v = sqrt(sum / (double)(d ? d : 1));
    return isfinite(v) ? v : 1e300;
}

double mpc_err_diff(const MpCtx* C, mpfr_t* a, mpfr_t* b, mpfr_t* y) {
    size_t d = C->d;
    mpfr_t* e = mp_vec(d, C->bits);
    for (size_t i = 0; i < d; i++) mpfr_sub(e[i], a[i], b[i], MPFR_RNDN);
    double r = mpc_err(C, e, y, a);
    mp_vec_free(e, d);
    return r;
}

/* --------------------------------------------------------- dense output */
void mpc_set_dense(MpCtx* C, MpSol* sol, int p) {
    mpc_tape(C);
    int K = 1;
    if (C->tape) {
        /* two-point Hermite of degree 2K+1 >= p + 1 between nodes a step of
         * an order-p method apart is as accurate as the step */
        K = (p + 2) / 2;
        if (K < 2) K = 2;
        if (K > INTERP_MAX_SUPPLIED) K = INTERP_MAX_SUPPLIED;
    }
    if (C->Cbuf) mp_vec_free(C->Cbuf, (size_t)(C->K + 1) * C->d);
    C->K = K;
    C->Cbuf = mp_vec((size_t)(K + 1) * C->d, C->bits);
    if (!C->fbuf) C->fbuf = mp_vec(C->d, C->bits);
    sol->K = K;
}

void mpc_adopt_dense(MpCtx* C, MpSol* sol) {
    mpc_tape(C);
    if (C->Cbuf) mp_vec_free(C->Cbuf, (size_t)(C->K + 1) * C->d);
    C->K = sol->K;
    C->Cbuf = mp_vec((size_t)(C->K + 1) * C->d, C->bits);
    if (!C->fbuf) C->fbuf = mp_vec(C->d, C->bits);
}

bool mpc_push(MpCtx* C, MpSol* sol, const mpfr_t t, mpfr_t* Y, mpfr_t* f) {
    size_t d = C->d;
    if (sol->K > 1 && C->tape && C->Cbuf && C->K == sol->K) {
        if (nd_taylor_coeffs(C->tape, t, Y, sol->K, C->Cbuf)) {
            mpsol_push_taylor(sol, t, C->Cbuf);
            return true;
        }
        /* the series does not exist at this node: Y, Y' and zero above */
        if (!f) { if (!mpc_rhs(C, t, Y, C->fbuf)) return false; f = C->fbuf; }
        for (size_t i = 0; i < d; i++) {
            mpfr_set(C->Cbuf[i], Y[i], MPFR_RNDN);
            mpfr_set(C->Cbuf[d + i], f[i], MPFR_RNDN);
        }
        for (size_t q = 2 * d; q < (size_t)(sol->K + 1) * d; q++) mpfr_set_zero(C->Cbuf[q], 1);
        mpsol_push_taylor(sol, t, C->Cbuf);
        return true;
    }
    if (!f) {
        if (!C->fbuf) C->fbuf = mp_vec(d, C->bits);
        if (!mpc_rhs(C, t, Y, C->fbuf)) return false;
        f = C->fbuf;
    }
    mpsol_push(sol, t, Y, f);
    return true;
}

void mp_step_monitor(NdProblem* P, const NdOpts* o, const mpfr_t t, mpfr_t* Y) {
    if (!o->step_monitor) return;
    /* the monitor sees the accepted node (the tape and compiled right-hand
     * sides bind nothing, and the interpreter's binding is a stage point) */
    nd_bind_set(&P->bind_t, expr_new_mpfr_copy(t));
    for (size_t i = 0; i < P->d; i++) nd_bind_set(&P->bind_y[i], expr_new_mpfr_copy(Y[i]));
    eval_clock_bump();
    Expr* m = eval_and_free(expr_copy(o->step_monitor));
    expr_free(m);
}

void mpc_step_monitor(MpCtx* C, const mpfr_t t, mpfr_t* Y) {
    C->nsteps++;
    mp_step_monitor(C->P, C->o, t, Y);
}

double mpc_step_cap(const MpCtx* C) {
    double span = fabs(C->P->tmax - C->P->tmin);
    double cap = (C->o->max_step_size > 0.0) ? C->o->max_step_size : HUGE_VAL;
    double fc = (C->o->max_step_fraction > 0.0) ? C->o->max_step_fraction * span : HUGE_VAL;
    return cap < fc ? cap : fc;
}

/* Hairer's starting step (HNW I, II.4), with MPFR norms. */
double mpc_initial_step(MpCtx* C, const mpfr_t t0, mpfr_t* Y0, mpfr_t* f0, int order,
                        double span) {
    if (C->o->starting_step > 0.0) return C->o->starting_step;
    size_t d = C->d;
    mpfr_t* z = mp_vec(d, C->bits);
    double d0 = mpc_err(C, Y0, Y0, NULL), d1 = mpc_err(C, f0, Y0, NULL);
    double h0 = (d0 < 1e-5 || d1 < 1e-5) ? 1e-6 : 0.01 * d0 / d1;
    if (span > 0.0 && h0 > span) h0 = span;
    mpfr_t* y1 = mp_vec(d, C->bits);
    mpfr_t* f1 = mp_vec(d, C->bits);
    mpfr_t t1, hh; mpfr_init2(t1, C->bits); mpfr_init2(hh, C->bits);
    int dir = (C->P->tmax > C->P->t0) ? 1 : -1;
    (void)dir;
    mpfr_set_d(hh, h0, MPFR_RNDN);
    for (size_t i = 0; i < d; i++) mpfr_fma(y1[i], hh, f0[i], Y0[i], MPFR_RNDN);
    mpfr_add(t1, t0, hh, MPFR_RNDN);
    double h = h0;
    if (mpc_rhs(C, t1, y1, f1)) {
        for (size_t i = 0; i < d; i++) mpfr_sub(z[i], f1[i], f0[i], MPFR_RNDN);
        double d2 = mpc_err(C, z, Y0, NULL) / h0;
        double m = d1 > d2 ? d1 : d2;
        double h1 = (m <= 1e-15) ? fmax(1e-6, h0 * 1e-3) : pow(0.01 / m, 1.0 / (order + 1));
        h = fmin(100.0 * h0, h1);
    }
    mp_vec_free(z, d); mp_vec_free(y1, d); mp_vec_free(f1, d);
    mpfr_clear(t1); mpfr_clear(hh);
    if (span > 0.0 && h > span) h = span;
    return h;
}

#endif /* USE_MPFR */
