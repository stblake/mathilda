/* Mathilda — NDSolve at WorkingPrecision > MachinePrecision: symplectic
 * partitioned Runge-Kutta for separable systems
 *     q' = F(t, p),   p' = G(t, q)
 * (q the "PositionVariables", p the rest).
 *
 * The base step is Stormer-Verlet (drift h/2, kick h, drift h/2; order 2),
 * and order 2k + 2 is the symmetric triple-jump composition of the order-2k
 * step,
 *     S(g1 h) S(g0 h) S(g1 h),  g1 = 1/(2 - 2^(1/(2k+1))),  g0 = 1 - 2 g1,
 * so every even "DifferenceOrder" is available, with coefficients that are
 * algebraic numbers computed at the working precision (a coefficient set
 * typed in decimals would make the method neither of its order nor exactly
 * symplectic beyond those digits).  An odd order is rounded up.
 *
 * As in the reference, the method takes fixed steps: StartingStepSize, or a
 * step chosen from the start so that the order-p local error is within the
 * goal, rounded so the steps end on the interval's end.  A system that is not
 * separable (some dq/dq or dp/dp is not identically zero), or whose position
 * variables cannot be identified, is declined with NDSolve::mpsprk. */
#include "ndsolve_mpfr_internal.h"

#ifdef USE_MPFR
#include "ndsolve_events.h"
#include "../sym_names.h"
#include "../eval.h"
#include "../message.h"
#include "../common.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    MpCtx* C;
    bool* isq;           /* component i is a position */
    mpfr_t* coef;        /* drift/kick fractions of the composed step: ns entries */
    int ns;              /* number of Stormer-Verlet substeps */
    mpfr_t* f;
    mpfr_t ts, hs, tmp;
} Sprk;

/* Substep weights of the order-`ord` composition (ord even), ns = 3^(ord/2-1). */
static int sprk_weights(int ord, long bits, mpfr_t** out) {
    int ns = 1;
    for (int o = 2; o < ord; o += 2) ns *= 3;
    mpfr_t* w = mp_vec((size_t)ns, bits);
    mpfr_set_ui(w[0], 1, MPFR_RNDN);
    int cur = 1;
    mpfr_t g1, g0, r; mpfr_inits2(bits, g1, g0, r, (mpfr_ptr)0);
    for (int o = 2; o < ord; o += 2) {
        /* g1 = 1/(2 - 2^(1/(o+1))), g0 = 1 - 2 g1 */
        mpfr_set_ui(r, 2, MPFR_RNDN);
        mpfr_rootn_ui(r, r, (unsigned long)(o + 1), MPFR_RNDN);
        mpfr_ui_sub(g1, 2, r, MPFR_RNDN);
        mpfr_ui_div(g1, 1, g1, MPFR_RNDN);
        mpfr_mul_2ui(g0, g1, 1, MPFR_RNDN);
        mpfr_ui_sub(g0, 1, g0, MPFR_RNDN);
        mpfr_t* nw = mp_vec((size_t)cur * 3, bits);
        for (int j = 0; j < cur; j++) {
            mpfr_mul(nw[j], w[j], g1, MPFR_RNDN);
            mpfr_mul(nw[cur + j], w[j], g0, MPFR_RNDN);
            mpfr_mul(nw[2 * cur + j], w[j], g1, MPFR_RNDN);
        }
        mp_vec_free(w, (size_t)ns);
        w = mp_vec((size_t)ns, bits);
        for (int j = 0; j < 3 * cur; j++) mpfr_set(w[j], nw[j], MPFR_RNDN);
        mp_vec_free(nw, (size_t)cur * 3);
        cur *= 3;
    }
    mpfr_clears(g1, g0, r, (mpfr_ptr)0);
    *out = w;
    return ns;
}

/* y <- y + a f_c(t, y) over the components c with isq[c] == pos */
static bool sprk_half(Sprk* S, const mpfr_t t, mpfr_t* Y, const mpfr_t a, bool pos) {
    MpCtx* C = S->C;
    if (!mpc_rhs(C, t, Y, S->f)) return false;
    for (size_t i = 0; i < C->d; i++)
        if (S->isq[i] == pos) mpfr_fma(Y[i], a, S->f[i], Y[i], MPFR_RNDN);
    return true;
}

/* One composed step (t, Y) -> Yn by h. */
static bool sprk_step(Sprk* S, const mpfr_t t, mpfr_t* Y, const mpfr_t h, mpfr_t* Yn) {
    size_t d = S->C->d;
    for (size_t i = 0; i < d; i++) mpfr_set(Yn[i], Y[i], MPFR_RNDN);
    mpfr_set(S->ts, t, MPFR_RNDN);
    for (int j = 0; j < S->ns; j++) {
        mpfr_mul(S->hs, S->coef[j], h, MPFR_RNDN);
        mpfr_div_2ui(S->tmp, S->hs, 1, MPFR_RNDN);
        if (!sprk_half(S, S->ts, Yn, S->tmp, true)) return false;     /* drift h/2 */
        mpfr_add(S->ts, S->ts, S->tmp, MPFR_RNDN);
        if (!sprk_half(S, S->ts, Yn, S->hs, false)) return false;     /* kick h    */
        if (!sprk_half(S, S->ts, Yn, S->tmp, true)) return false;     /* drift h/2 */
        mpfr_add(S->ts, S->ts, S->tmp, MPFR_RNDN);
    }
    for (size_t i = 0; i < d; i++) if (!mpfr_number_p(Yn[i])) return false;
    return true;
}

typedef struct { Sprk* S; mpfr_ptr ta; mpfr_t* Ya; mpfr_ptr h; } SprkAdv;
static bool sprk_advance(void* ctx, const mpfr_t s, mpfr_t* Ys) {
    SprkAdv* a = (SprkAdv*)ctx;
    mpfr_sub(a->h, s, a->ta, MPFR_RNDN);
    if (mpfr_zero_p(a->h)) { for (size_t i = 0; i < a->S->C->d; i++) mpfr_set(Ys[i], a->Ya[i], MPFR_RNDN); return true; }
    return sprk_step(a->S, a->ta, a->Ya, a->h, Ys);
}

static bool is_zero_expr(const Expr* e) {
    return e && ((e->type == EXPR_INTEGER && e->data.integer == 0)
              || (e->type == EXPR_REAL && e->data.real == 0.0));
}

/* Positions: the named PositionVariables (u[t] or u), else, for second-order
 * unknowns, the unknowns themselves (their derivatives are the momenta). */
static bool sprk_positions(MpCtx* C, const Expr* posvars, bool* isq) {
    NdProblem* P = C->P;
    size_t d = C->d;
    for (size_t i = 0; i < d; i++) isq[i] = false;
    if (posvars) {
        const Expr* L = posvars;
        size_t n = head_is((Expr*)L, SYM_List) ? L->data.function.arg_count : 1;
        for (size_t a = 0; a < n; a++) {
            const Expr* v = head_is((Expr*)L, SYM_List) ? L->data.function.args[a] : L;
            const char* nm = v->type == EXPR_SYMBOL ? v->data.symbol.name
                           : (v->type == EXPR_FUNCTION && v->data.function.head->type == EXPR_SYMBOL)
                             ? v->data.function.head->data.symbol.name : NULL;
            bool hit = false;
            for (size_t k = 0; k < P->nfun && nm; k++)
                if (P->fun_names[k] == nm) { isq[P->fun_state0[k]] = true; hit = true; }
            if (!hit) return false;
        }
    } else {
        /* second-order unknowns: state0 is the position, state0+1 its velocity */
        for (size_t k = 0; k < P->nfun; k++) {
            size_t s0 = P->fun_state0[k];
            size_t next = (k + 1 < P->nfun) ? P->fun_state0[k + 1] : d;
            for (size_t j = 0; j < P->nfun; j++)
                if (P->fun_state0[j] > s0 && P->fun_state0[j] < next) next = P->fun_state0[j];
            if (next - s0 != 2) return false;
            isq[s0] = true;
        }
    }
    bool anyq = false, anyp = false;
    for (size_t i = 0; i < d; i++) { if (isq[i]) anyq = true; else anyp = true; }
    return anyq && anyp;
}

/* Separable: dF/dq = 0 and dG/dp = 0 identically. */
static bool sprk_separable(MpCtx* C, const bool* isq) {
    NdProblem* P = C->P;
    size_t d = C->d;
    for (size_t i = 0; i < d; i++)
        for (size_t j = 0; j < d; j++) {
            if (isq[i] != isq[j]) continue;
            Expr* args[2] = { expr_copy(P->f[i]), expr_copy(P->ysym[j]) };
            Expr* dij = eval_and_free(expr_new_function(expr_new_symbol(SYM_D), args, 2));
            bool z = is_zero_expr(dij);
            expr_free(dij);
            if (!z) return false;
        }
    return true;
}

NdStatus mp_sprk_dir(MpCtx* C, MpSol* sol, int order, const Expr* posvars,
                     const mpfr_t t0, mpfr_t* Y0, const mpfr_t target, int64_t* budget,
                     bool* declined) {
    NdProblem* P = C->P;
    size_t d = C->d;
    long bits = C->bits;
    *declined = false;
    int cmp0 = mpfr_cmp(target, t0);
    if (cmp0 == 0) return ND_OK;
    double dir = cmp0 > 0 ? 1.0 : -1.0;
    Sprk S; memset(&S, 0, sizeof S);
    S.C = C;
    S.isq = malloc(sizeof(bool) * d);
    if (!sprk_positions(C, posvars, S.isq) || !sprk_separable(C, S.isq)) {
        mth_message("NDSolve", "mpsprk",
                    "SymplecticPartitionedRungeKutta needs a separable system q' = F(t, p), p' = G(t, q); "
                    "give the positions as \"PositionVariables\".");
        free(S.isq);
        *declined = true;
        return ND_ERR_SAMPLE;
    }
    if (order < 2) order = 2;
    if (order & 1) order++;
    S.ns = sprk_weights(order, bits, &S.coef);
    S.f = mp_vec(d, bits);
    mpfr_inits2(bits, S.ts, S.hs, S.tmp, (mpfr_ptr)0);
    mpfr_t* Y = mp_vec(d, bits); mpfr_t* Yn = mp_vec(d, bits);
    mpfr_t* Yev = mp_vec(d, bits); mpfr_t* Yr = mp_vec(d, bits); mpfr_t* f0 = mp_vec(d, bits);
    mpfr_t t, h, len, te, tb, hev;
    mpfr_inits2(bits, t, h, len, te, tb, hev, (mpfr_ptr)0);
    mpfr_set(t, t0, MPFR_RNDN);
    for (size_t i = 0; i < d; i++) mpfr_set(Y[i], Y0[i], MPFR_RNDN);
    NdStatus st = ND_OK;
    /* the fixed step: StartingStepSize, else from the order-p error at the
     * start; n steps of exactly (target - t0)/n */
    mpfr_sub(len, target, t0, MPFR_RNDN);
    double L = fabs(mpfr_get_d(len, MPFR_RNDN));
    double h0 = C->o->starting_step;
    if (!(h0 > 0.0)) {
        if (!mpc_rhs(C, t, Y, f0)) { st = ND_ERR_SAMPLE; goto out; }
        h0 = mpc_initial_step(C, t, Y, f0, order, L);
    }
    double cap = mpc_step_cap(C);
    if (h0 > cap) h0 = cap;
    double nd = ceil(L / h0 - 1e-9);
    if (nd < 1.0) nd = 1.0;
    if (nd > 1e15) { st = ND_ERR_MAXSTEPS; goto out; }
    unsigned long nsteps = (unsigned long)nd, n = 0;
    double hfix = L / nd;                /* the step length, kept after an event */
    mpfr_t seg; mpfr_init2(seg, bits);   /* start of the current fixed-step segment */
    mpfr_set(seg, t0, MPFR_RNDN);
    mpfr_div_ui(h, len, nsteps, MPFR_RNDN);
    if (P->events) nd_events_begin_mp(P, t0, Y0, bits);
    while (n < nsteps) {
        if (--(*budget) < 0) { st = ND_ERR_MAXSTEPS; break; }
        if (!sprk_step(&S, t, Y, h, Yn)) { st = ND_ERR_SAMPLE; break; }
        n++;
        if (n == nsteps) mpfr_set(tb, target, MPFR_RNDN);
        else { mpfr_mul_ui(tb, h, n, MPFR_RNDN); mpfr_add(tb, tb, seg, MPFR_RNDN); }
        int ev = -1;
        if (P->events) {
            SprkAdv a = { &S, t, Y, hev };
            ev = nd_events_locate_mp(P, t, Y, tb, Yn, sprk_advance, &a, te, Yev, bits, C->ubits);
            if (ev >= 0) { mpfr_set(tb, te, MPFR_RNDN); for (size_t i = 0; i < d; i++) mpfr_set(Yn[i], Yev[i], MPFR_RNDN); }
        }
        mpfr_set(t, tb, MPFR_RNDN);
        for (size_t i = 0; i < d; i++) mpfr_set(Y[i], Yn[i], MPFR_RNDN);
        if (!mpc_push(C, sol, t, Y, NULL)) { st = ND_ERR_SAMPLE; break; }
        mpc_step_monitor(C);
        if (ev >= 0) {
            unsigned fl = nd_events_fire_mp(P, ev, t, Y, Yr, bits);
            if (fl & ND_EVF_STOP) break;
            if (fl & ND_EVF_RESET) {
                for (size_t i = 0; i < d; i++) mpfr_set(Y[i], Yr[i], MPFR_RNDN);
                if (!mpc_push(C, sol, t, Y, NULL)) { st = ND_ERR_SAMPLE; break; }
                mpsol_order_jump(sol, (int)dir);
            }
            /* a new segment from the event, with the same step length */
            mpfr_sub(len, target, t, MPFR_RNDN);
            if (mpfr_zero_p(len)) break;
            double nr = ceil(fabs(mpfr_get_d(len, MPFR_RNDN)) / hfix - 1e-9);
            nsteps = nr < 1.0 ? 1 : (unsigned long)nr; n = 0;
            mpfr_set(seg, t, MPFR_RNDN);
            mpfr_div_ui(h, len, nsteps, MPFR_RNDN);
        }
    }
    mpfr_clear(seg);
out:
    mp_vec_free(S.coef, (size_t)S.ns); mp_vec_free(S.f, d);
    mpfr_clears(S.ts, S.hs, S.tmp, (mpfr_ptr)0);
    free(S.isq);
    mp_vec_free(Y, d); mp_vec_free(Yn, d); mp_vec_free(Yev, d); mp_vec_free(Yr, d); mp_vec_free(f0, d);
    mpfr_clears(t, h, len, te, tb, hev, (mpfr_ptr)0);
    return st;
}

#endif /* USE_MPFR */
