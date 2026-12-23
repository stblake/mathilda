/* Mathilda — NDSolve explicit one-step methods: the shared driver, the method
 * factory, and the ExplicitRungeKutta embedded pairs (see ndsolve_rk.h).
 *
 * ExplicitRungeKutta runs any NdErkTableau: Heun-Euler 2(1), Bogacki-Shampine
 * 3(2) (scipy RK23), a 4(3) pair, Dormand-Prince 5(4) (scipy RK45, the ode
 * class's dopri5), Verner 6(5), 7(6), 8(7) and 9(8) pairs, and Hairer's DOP853
 * 8(5,3) (scipy DOP853, the ode class's dop853).  Each step evaluates the
 * stages over the sparse strictly-lower A, reuses the first-same-as-last stage,
 * forms the embedded error estimate (DOP853: Hairer's 5th/3rd-order blend), and
 * keeps what the pair's continuous extension needs, so WhenEvent and
 * InterpolationOrder -> All read the pair's own dense output.  The step size
 * follows a PI controller on the WRMS error (StepSizeControlParameters
 * {k1, k2}; {1, 0} is the elementary controller), clamped by
 * StepSizeRatioBounds; StiffnessTest -> True runs Hairer's test (the ratio of
 * the last two stages at c = 1 estimates h|lambda|; 15 consecutive steps past
 * the stability boundary on the negative axis stop the integration with
 * NDSolve::ndstf).
 */
#include "ndsolve_rk.h"
#include "ndsolve_events.h"
#include "ndsolve_taylor.h"
#include "ndsolve_stiff.h"   /* the Automatic stiffness watchdog */
#include "../sym_names.h"
#include "../sym_intern.h"
#include "../eval.h"
#include "../parse.h"
#include "../symtab.h"
#include "../attr.h"
#include "../common.h"
#include "../numeric.h"
#include "../print.h"
#include "message.h"
#include <math.h>
#include <float.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

NdRkStats nd_rk_last_stats;

/* Taylor node derivatives a node in the result of a method of order >= 6
 * (NdProblem.node_k; the default is 3, a degree-7 Hermite piece). */
#define ND_HIGH_ORDER_NODE_K 5

const char* nd_rk_head(void) { return "NDSolve"; }

/* ------------------------------------------------------------------ *
 *  Sub-option helpers                                                 *
 * ------------------------------------------------------------------ */
static const char* nd_key_name(const Expr* k) {
    if (!k) return NULL;
    if (k->type == EXPR_STRING) return k->data.string;
    if (k->type == EXPR_SYMBOL) {
        const char* n = k->data.symbol.name;
        const char* tick = strrchr(n, '`');
        return tick ? tick + 1 : n;
    }
    return NULL;
}

static bool nd_is_rule(const Expr* e) {
    return e && e->type == EXPR_FUNCTION && e->data.function.arg_count == 2
        && (head_is(e, SYM_Rule) || head_is(e, SYM_RuleDelayed));
}

const Expr* nd_subopt(const Expr* subopts, const char* name) {
    if (!subopts || !head_is(subopts, SYM_List)) return NULL;
    for (size_t i = 1; i < subopts->data.function.arg_count; i++) {
        const Expr* r = subopts->data.function.args[i];
        if (!nd_is_rule(r)) continue;
        const char* k = nd_key_name(r->data.function.args[0]);
        if (k && strcmp(k, name) == 0) return r->data.function.args[1];
    }
    return NULL;
}

bool nd_subopts_check(const Expr* subopts, const char* method, const char* const* allowed) {
    if (!subopts || !head_is(subopts, SYM_List)) return true;
    for (size_t i = 1; i < subopts->data.function.arg_count; i++) {
        const Expr* r = subopts->data.function.args[i];
        const char* k = nd_is_rule(r) ? nd_key_name(r->data.function.args[0]) : NULL;
        bool ok = false;
        for (size_t j = 0; k && allowed[j]; j++) if (strcmp(k, allowed[j]) == 0) ok = true;
        if (!ok) {
            char* s = nd_rk_str(r);
            char lst[512]; size_t n = 0; lst[0] = 0;
            for (size_t j = 0; allowed[j] && n + 40 < sizeof(lst); j++)
                n += (size_t)snprintf(lst + n, sizeof(lst) - n, "%s%s", j ? ", " : "", allowed[j]);
            mth_message(nd_rk_head(), "moptx", "Method option %s in %s is not one of {%s}.",
                        s ? s : "?", method, lst);
            free(s);
            return false;
        }
    }
    return true;
}

bool nd_is_automatic(const Expr* v) {
    return !v || (v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_Automatic);
}

bool nd_expr_int(const Expr* v, int* out) {
    if (!v) return false;
    if (v->type == EXPR_INTEGER) { *out = (int)v->data.integer; return true; }
    double d;
    if (nd_to_double(v, &d) && d == floor(d) && fabs(d) < 1e6) { *out = (int)d; return true; }
    return false;
}

bool nd_expr_real(const Expr* v, double* out) {
    if (!v) return false;
    if (nd_to_double(v, out)) return true;
    Expr* n = numericalize(v, numeric_machine_spec());
    bool ok = n && nd_to_double(n, out);
    expr_free(n);
    return ok;
}

bool nd_expr_pair(const Expr* v, double out[2]) {
    return v && head_is(v, SYM_List) && v->data.function.arg_count == 2
        && nd_expr_real(v->data.function.args[0], &out[0])
        && nd_expr_real(v->data.function.args[1], &out[1]);
}

/* ------------------------------------------------------------------ *
 *  Dependent-variable forms -> reduced state symbols                  *
 * ------------------------------------------------------------------ */
/* The order (block length) of function k in the reduced state. */
static size_t nd_fun_order(const NdProblem* P, size_t k, size_t nall) {
    size_t b = P->fun_state0[k], next = P->d;
    for (size_t j = 0; j < nall; j++)
        if (P->fun_state0[j] > b && P->fun_state0[j] < next) next = P->fun_state0[j];
    return next - b;
}

static Expr* nd_rk_map(NdProblem* P, const Expr* e, size_t nall) {
    if (!e) return NULL;
    if (e->type == EXPR_FUNCTION && e->data.function.arg_count == 1
        && e->data.function.args[0]->type == EXPR_SYMBOL
        && e->data.function.args[0]->data.symbol.name == P->tvar) {
        const Expr* h = e->data.function.head;
        const char* fn = NULL; int m = 0;
        if (h->type == EXPR_SYMBOL) { fn = h->data.symbol.name; m = 0; }
        else if (h->type == EXPR_FUNCTION && h->data.function.arg_count == 1
                 && h->data.function.args[0]->type == EXPR_SYMBOL
                 && head_is(h->data.function.head, SYM_Derivative)
                 && h->data.function.head->data.function.arg_count == 1
                 && h->data.function.head->data.function.args[0]->type == EXPR_INTEGER) {
            fn = h->data.function.args[0]->data.symbol.name;
            m = (int)h->data.function.head->data.function.args[0]->data.integer;
        }
        for (size_t k = 0; fn && k < nall; k++) {
            if (P->fun_names[k] != fn) continue;
            size_t ord = nd_fun_order(P, k, nall);
            size_t gi = P->fun_state0[k] + (size_t)m;
            if ((size_t)m < ord) return expr_copy(P->ysym[gi]);
            if ((size_t)m == ord) return expr_copy(P->f[P->fun_state0[k] + ord - 1]);
        }
    }
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = nd_rk_map(P, e->data.function.args[i], nall);
    Expr* r = expr_new_function(nd_rk_map(P, e->data.function.head, nall), a, n);
    free(a);
    return r;
}

bool nd_rk_deriv_component(NdProblem* P, const Expr* lhs, size_t* comp) {
    size_t nall = P->nfun_all > P->nfun ? P->nfun_all : P->nfun;
    if (!lhs || lhs->type != EXPR_FUNCTION || lhs->data.function.arg_count != 1) return false;
    const Expr* h = lhs->data.function.head;
    if (h->type != EXPR_FUNCTION || h->data.function.arg_count != 1
        || h->data.function.args[0]->type != EXPR_SYMBOL
        || !head_is(h->data.function.head, SYM_Derivative)
        || h->data.function.head->data.function.arg_count != 1
        || h->data.function.head->data.function.args[0]->type != EXPR_INTEGER) return false;
    const char* fn = h->data.function.args[0]->data.symbol.name;
    int64_t m = h->data.function.head->data.function.args[0]->data.integer;
    for (size_t k = 0; k < nall; k++) {
        if (P->fun_names[k] != fn) continue;
        size_t ord = nd_fun_order(P, k, nall);
        if (m < 1 || (size_t)m > ord) return false;
        *comp = P->fun_state0[k] + (size_t)m - 1;
        return true;
    }
    return false;
}

Expr* nd_rk_to_reduced(NdProblem* P, const Expr* e) {
    size_t nall = P->nfun_all > P->nfun ? P->nfun_all : P->nfun;
    return nd_rk_map(P, e, nall);
}

/* ------------------------------------------------------------------ *
 *  Fast literal substitution (the hash path behind nd_replace_all)    *
 * ------------------------------------------------------------------ *
 * body /. {lit_i -> sub_i} for literal left sides (no patterns, no Flat or
 * Orderless heads, so a match is structural equality of a whole
 * subexpression): one top-down walk with the memoized structural hash and a
 * hash table of the left sides, O(size) instead of O(size * n) rule
 * matching.  The NDSolve front-end substitutes the reduced state symbols for
 * u[t], u'[t], ... in every equation this way; with 1000 equations the rule
 * matching was 93% of the run.  Returns NULL when a left side is not of the
 * literal kind (the caller then uses ReplaceAll). */
static bool nd_lit_ok(const Expr* e, int depth) {
    if (depth > 64) return false;
    if (e->type != EXPR_FUNCTION) return true;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL) {
        const char* n = h->data.symbol.name;
        if (n == SYM_Pattern || n == SYM_Blank || n == SYM_BlankSequence || n == SYM_BlankNullSequence
            || n == SYM_Alternatives || n == SYM_Condition || n == SYM_PatternTest || n == SYM_Optional
            || n == SYM_Repeated || n == SYM_RepeatedNull || n == SYM_Except || n == SYM_HoldPattern
            || n == SYM_Verbatim || n == SYM_OptionsPattern || n == SYM_Literal)
            return false;
        if (get_attributes(n) & (ATTR_FLAT | ATTR_ORDERLESS | ATTR_ONEIDENTITY)) return false;
    } else if (!nd_lit_ok(h, depth + 1)) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!nd_lit_ok(e->data.function.args[i], depth + 1)) return false;
    return true;
}

typedef struct { uint64_t* h; int* idx; size_t cap; Expr** lits; Expr** subs; } NdLitTab;

static Expr* nd_lit_walk(const NdLitTab* T, const Expr* e) {
    uint64_t hv = expr_hash(e);
    for (size_t j = (size_t)(hv % T->cap); T->idx[j] >= 0; j = (j + 1) % T->cap)
        if (T->h[j] == hv && expr_eq(e, T->lits[T->idx[j]])) return expr_copy(T->subs[T->idx[j]]);
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = nd_lit_walk(T, e->data.function.args[i]);
    Expr* r = expr_new_function(nd_lit_walk(T, e->data.function.head), a, n);
    free(a);
    return r;
}

Expr* nd_replace_literal_fast(Expr* body, Expr** lits, Expr** subs, size_t n) {
    if (n < 8) return NULL;              /* ReplaceAll is as fast for a few rules */
    for (size_t i = 0; i < n; i++) if (!lits[i] || !subs[i] || !nd_lit_ok(lits[i], 0)) return NULL;
    NdLitTab T;
    T.cap = 2 * n + 1;
    T.h = malloc(sizeof(uint64_t) * T.cap);
    T.idx = malloc(sizeof(int) * T.cap);
    T.lits = lits; T.subs = subs;
    for (size_t j = 0; j < T.cap; j++) T.idx[j] = -1;
    for (size_t i = 0; i < n; i++) {
        uint64_t hv = expr_hash(lits[i]);
        size_t j = (size_t)(hv % T.cap);
        bool dup = false;
        while (T.idx[j] >= 0) {
            if (T.h[j] == hv && expr_eq(lits[T.idx[j]], lits[i])) { dup = true; break; }  /* first rule wins */
            j = (j + 1) % T.cap;
        }
        if (!dup) { T.h[j] = hv; T.idx[j] = (int)i; }
    }
    Expr* ev = eval_and_free(body);       /* ReplaceAll evaluates its first argument */
    Expr* r = nd_lit_walk(&T, ev);
    expr_free(ev);
    free(T.h); free(T.idx);
    return eval_and_free(r);
}

/* ------------------------------------------------------------------ *
 *  Linear constant-coefficient systems -> a compiled operator         *
 * ------------------------------------------------------------------ *
 * dY/dt = A Y + s(t) with constant A is evaluated by one (banded) BLAS
 * matrix-vector product instead of d compiled programs: a 1000-equation
 * system cost ~1 us per component per evaluation through the VM.  Every
 * coefficient D[f_i, y_j] must be structurally free of t and of the state
 * (it is then a number), and the forcing f_i(Y = 0) free of the state. */
typedef struct { const char** name; size_t cap; } NdSymIdx;

static long nd_symidx_find(const NdSymIdx* H, const char* nm) {
    size_t j = ((uintptr_t)nm >> 4) % H->cap;
    while (H->name[j]) {
        if (H->name[j] == nm) return (long)j;
        j = (j + 1) % H->cap;
    }
    return -1;
}

/* Mark the reduced states referenced by e; false if t occurs and !allow_t. */
static bool nd_lin_scan(const Expr* e, const NdSymIdx* H, const size_t* slot_state, const char* tvar,
                        bool* seen, size_t* list, size_t* nl, bool allow_t) {
    if (e->type == EXPR_SYMBOL) {
        const char* nm = e->data.symbol.name;
        if (nm == tvar) return allow_t;
        long j = nd_symidx_find(H, nm);
        if (j >= 0) {
            size_t k = slot_state[j];
            if (!seen[k]) { seen[k] = true; list[(*nl)++] = k; }
        }
        return true;
    }
    if (e->type != EXPR_FUNCTION) return true;
    if (!nd_lin_scan(e->data.function.head, H, slot_state, tvar, seen, list, nl, allow_t)) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!nd_lin_scan(e->data.function.args[i], H, slot_state, tvar, seen, list, nl, allow_t)) return false;
    return true;
}

static bool nd_mentions(const Expr* e, const char* sym) {
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == sym;
    if (e->type != EXPR_FUNCTION) return false;
    if (nd_mentions(e->data.function.head, sym)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (nd_mentions(e->data.function.args[i], sym)) return true;
    return false;
}

static NdOperator* nd_rk_try_linear(NdProblem* P) {
    size_t d = P->d;
    if (d < 32 || !P->f || !P->ysym || P->op) return NULL;
    /* delayed terms and a hooked right-hand side bypass P->op in nd_rhs_real */
    if (P->delay || P->nextra || P->rhs_hook) return NULL;
    /* D and the forcing are evaluated symbolically: t and the states must be
     * unbound (a value would fold into a "constant" coefficient) */
    if (!P->tvar || symtab_get_def(P->tvar)->own_values) return NULL;
    for (size_t k = 0; k < d; k++)
        if (P->ysym[k] && P->ysym[k]->type == EXPR_SYMBOL
            && symtab_get_def(P->ysym[k]->data.symbol.name)->own_values) return NULL;
    NdSymIdx H; H.cap = 2 * d + 1;
    H.name = calloc(H.cap, sizeof(char*));
    size_t* slot_state = malloc(sizeof(size_t) * H.cap);
    bool* seen = calloc(d, sizeof(bool));
    size_t* list = malloc(sizeof(size_t) * d);
    double* A = calloc(d * d, sizeof(double));
    Expr** st = calloc(d, sizeof(Expr*));
    bool ok = H.name && slot_state && seen && list && A && st;
    for (size_t k = 0; ok && k < d; k++) {
        if (!P->ysym[k] || P->ysym[k]->type != EXPR_SYMBOL) { ok = false; break; }
        const char* nm = P->ysym[k]->data.symbol.name;
        size_t j = ((uintptr_t)nm >> 4) % H.cap;
        while (H.name[j]) j = (j + 1) % H.cap;
        H.name[j] = nm; slot_state[j] = k;
    }
    size_t total = 0;
    for (size_t i = 0; ok && i < d; i++) {
        size_t nl = 0;
        if (!nd_lin_scan(P->f[i], &H, slot_state, P->tvar, seen, list, &nl, true)) ok = false;
        total += nl;
        /* a dense coupling would need d^2 symbolic derivatives: not worth it */
        if (total > 16 * d) ok = false;
        Expr** lit = malloc(sizeof(Expr*) * (nl ? nl : 1));
        Expr** zer = malloc(sizeof(Expr*) * (nl ? nl : 1));
        for (size_t q = 0; ok && q < nl; q++) {
            size_t j = list[q];
            Expr* a[2] = { expr_copy(P->f[i]), expr_copy(P->ysym[j]) };
            Expr* dc = eval_and_free(expr_new_function(expr_new_symbol(SYM_D), a, 2));
            size_t nl2 = 0;
            bool* seen2 = calloc(d, sizeof(bool));
            size_t* list2 = malloc(sizeof(size_t) * d);
            double v;
            ok = dc && nd_lin_scan(dc, &H, slot_state, P->tvar, seen2, list2, &nl2, false) && nl2 == 0
                 && nd_eval_to_double(dc, numeric_machine_spec(), &v) && isfinite(v);
            if (ok) A[i * d + j] = v;
            free(seen2); free(list2);
            expr_free(dc);
        }
        for (size_t q = 0; q < nl; q++) { lit[q] = P->ysym[list[q]]; zer[q] = NULL; }
        if (ok) {
            Expr* zero = expr_new_integer(0);
            for (size_t q = 0; q < nl; q++) zer[q] = zero;
            Expr* si = nl ? nd_replace_all(expr_copy(P->f[i]), lit, zer, nl) : eval_and_free(expr_copy(P->f[i]));
            expr_free(zero);
            size_t nl3 = 0;
            bool* seen3 = calloc(d, sizeof(bool));
            size_t* list3 = malloc(sizeof(size_t) * d);
            if (!si || !nd_lin_scan(si, &H, slot_state, P->tvar, seen3, list3, &nl3, true) || nl3 != 0) ok = false;
            free(seen3); free(list3);
            st[i] = si;
        }
        free(lit); free(zer);
        for (size_t q = 0; q < nl; q++) seen[list[q]] = false;
    }
    free(H.name); free(slot_state); free(seen); free(list);
    if (!ok) {
        free(A);
        if (st) { for (size_t i = 0; i < d; i++) expr_free(st[i]); free(st); }
        return NULL;
    }
    int kl = 0, ku = 0;
    for (size_t i = 0; i < d; i++)
        for (size_t j = 0; j < d; j++)
            if (A[i * d + j] != 0.0) {
                long dd = (long)i - (long)j;
                if (dd > kl) kl = (int)dd;
                if (-dd > ku) ku = (int)(-dd);
            }
    NdOperator* op = calloc(1, sizeof(NdOperator));
    op->n = d; op->A = A; op->kl = kl; op->ku = ku;
    op->banded = ((size_t)(kl + ku + 1) <= d / 2 + 2);
#ifdef USE_LAPACK
    if (op->banded) {
        int ldab = kl + ku + 1;
        double* AB = calloc((size_t)ldab * d, sizeof(double));
        if (AB) {
            for (size_t j = 0; j < d; j++) {
                size_t i0 = (j > (size_t)ku) ? j - (size_t)ku : 0;
                size_t i1 = (j + (size_t)kl < d - 1) ? j + (size_t)kl : d - 1;
                for (size_t i = i0; i <= i1; i++)
                    AB[(size_t)(ku + (long)i - (long)j) + j * (size_t)ldab] = A[i * d + j];
            }
            op->AB = AB;
        }
    }
#endif
    /* a constant forcing folds to s0 (a zero vector stays NULL) */
    double* s0 = malloc(sizeof(double) * d);
    bool cf = true, anynz = false;
    for (size_t i = 0; i < d && cf; i++) {
        cf = !nd_mentions(st[i], P->tvar) && nd_eval_to_double(st[i], numeric_machine_spec(), &s0[i]);
        if (cf && s0[i] != 0.0) anynz = true;
    }
    if (cf) {
        for (size_t i = 0; i < d; i++) expr_free(st[i]);
        free(st);
        if (anynz) op->s0 = s0; else free(s0);
    } else {
        free(s0);
        op->st = st; op->time_forcing = true;
    }
    return op;
}

/* ------------------------------------------------------------------ *
 *  Method object basics                                               *
 * ------------------------------------------------------------------ */
bool nd_osm_rhs(NdOsm* M, NdProblem* P, double t, const double* Y, double* out) {
    M->nfev++;
    return nd_rhs_real(P, t, Y, out);
}

void nd_osm_free(NdOsm* M) {
    if (!M) return;
    if (M->free_fn) M->free_fn(M); else free(M);
}

void nd_osm_defaults(NdOsm* M) {
    M->k1 = 1.0; M->k2 = 0.0;
    M->rmin = 1.0 / 8.0; M->rmax = 4.0;
    M->safety = 0.9;
    M->reject_cap = true;
}

/* scipy's solve_ivp controller (RK23 / RK45 / DOP853): factors in [0.2, 10] */
static NdOsm* nd_osm_scipy_ctrl(NdOsm* M) {
    if (M) { M->rmin = 0.2; M->rmax = 10.0; }
    return M;
}

/* The historical Automatic (DOPRI5) controller: factors in [0.2, 5], growth
 * allowed right after a rejection -- kept so the default method's answers
 * are unchanged to the last bit. */
static NdOsm* nd_osm_legacy_ctrl(NdOsm* M) {
    if (M) { M->rmin = 0.2; M->rmax = 5.0; M->reject_cap = false; }
    return M;
}

/* ------------------------------------------------------------------ *
 *  The ExplicitRungeKutta engine                                      *
 * ------------------------------------------------------------------ */
typedef struct {
    NdOsm base;
    NdErkTableau T;           /* by value; arrays borrowed or owned below   */
    double* owned[8];         /* user Coefficients arrays (owned)          */
    size_t d;
    int s, stot;
    double* K;                /* stot*d stage derivatives                  */
    double* Ys;               /* stage state                                */
    double* Ystiff;           /* state of stage s-2 (stiffness test)       */
    int *nz_off, *nz_col; double* nz_val;   /* sparse rows of A              */
    double* bw;               /* propagated weights (b, or bhat for order 1) */
    double* ew;               /* error weights                              */
    /* the last step, for dense output */
    double t0, h;
    double *y0, *y1;
    bool dense_ready;
    double* Q;                /* dense polynomial data                      */
    /* stiffness test */
    bool stiff_test;
    double stab_bound;
    int iasti, nonsti;
    double hlamb;
    bool hlamb_ok;
    bool have_c1pair;
} NdErk;

/* The real stability boundary: the largest x with |R(-x')| <= 1 on [0, x]. */
static double nd_erk_stab_bound(const NdErkTableau* T) {
    int s = T->s;
    double g[32];
    double last_ok = 0.0;
    for (int it = 1; it <= 3000; it++) {
        double x = 0.01 * it, z = -x;
        double R = 1.0;
        for (int i = 0; i < s; i++) {
            double acc = 0.0;
            for (int j = 0; j < i; j++) acc += T->A[i*s + j] * g[j];
            g[i] = 1.0 + z * acc;
        }
        double sb = 0.0;
        for (int i = 0; i < s; i++) sb += T->b[i] * g[i];
        R = 1.0 + z * sb;
        if (fabs(R) > 1.0 + 1e-12) break;
        last_ok = x;
    }
    return last_ok;
}

static bool erk_step(NdOsm* Mb, NdProblem* P, double t, const double* Y,
                     const double* f0, double h, double* Ynew, double* fnew,
                     double* err, double* h_next) {
    (void)h_next;
    NdErk* M = (NdErk*)Mb;
    const NdErkTableau* T = &M->T;
    size_t d = M->d;
    int s = M->s;
    double* K = M->K;
    memcpy(K, f0, sizeof(double) * d);
    bool fsal = T->fsal && M->base.fsal;
    for (int i = 1; i < s; i++) {
        double* Ys = M->Ys;
        if (fsal && i == s - 1) {
            for (size_t c = 0; c < d; c++) {
                double acc = 0.0;
                for (int j = 0; j < s - 1; j++) acc += M->bw[j] * K[(size_t)j*d + c];
                Ys[c] = Y[c] + h * acc;
            }
        } else {
            int o0 = M->nz_off[i], o1 = M->nz_off[i + 1];
            if (o1 - o0 == 1) {
                int j = M->nz_col[o0]; double a = M->nz_val[o0];
                const double* Kj = K + (size_t)j*d;
                for (size_t c = 0; c < d; c++) Ys[c] = Y[c] + h * (a * Kj[c]);
            } else {
                for (size_t c = 0; c < d; c++) {
                    double acc = 0.0;
                    for (int q = o0; q < o1; q++) acc += M->nz_val[q] * K[(size_t)M->nz_col[q]*d + c];
                    Ys[c] = Y[c] + h * acc;
                }
            }
        }
        if (M->stiff_test && i == s - 2) memcpy(M->Ystiff, Ys, sizeof(double) * d);
        if (!nd_osm_rhs(Mb, P, t + T->c[i] * h, Ys, K + (size_t)i*d)) return false;
    }
    if (fsal) memcpy(Ynew, M->Ys, sizeof(double) * d);
    else {
        for (size_t c = 0; c < d; c++) {
            double acc = 0.0;
            for (int j = 0; j < s; j++) acc += M->bw[j] * K[(size_t)j*d + c];
            Ynew[c] = Y[c] + h * acc;
        }
    }
    if (fsal && fnew) memcpy(fnew, K + (size_t)(s - 1)*d, sizeof(double) * d);
    /* error estimate */
    NdTol tol = { P->tol.rtol, P->tol.atol };
    if (T->e2) {
        /* DOP853: err = |h| e5^2 / sqrt((e5^2 + 0.01 e3^2) d) (scaled norms) */
        double n5 = 0.0, n3 = 0.0;
        for (size_t c = 0; c < d; c++) {
            double a5 = 0.0, a3 = 0.0;
            for (int j = 0; j < s; j++) {
                double k = K[(size_t)j*d + c];
                a5 += M->ew[j] * k; a3 += T->e2[j] * k;
            }
            double ay = fabs(Y[c]), an = fabs(Ynew[c]);
            double sc = tol.atol + tol.rtol * (ay > an ? ay : an);
            if (sc <= 0.0) sc = 1e-300;
            a5 /= sc; a3 /= sc;
            n5 += a5 * a5; n3 += a3 * a3;
        }
        if (n5 == 0.0 && n3 == 0.0) *err = 0.0;
        else *err = fabs(h) * n5 / sqrt((n5 + 0.01 * n3) * (double)d);
    } else {
        double sum = 0.0;
        for (size_t c = 0; c < d; c++) {
            double acc = 0.0;
            for (int j = 0; j < s; j++) acc += M->ew[j] * K[(size_t)j*d + c];
            double ay = fabs(Y[c]), an = fabs(Ynew[c]);
            double sc = tol.atol + tol.rtol * (ay > an ? ay : an);
            if (sc <= 0.0) sc = 1e-300;
            double r = h * acc / sc;
            sum += r * r;
        }
        *err = sqrt(sum / (double)d);
    }
    /* dense-output and stiffness bookkeeping */
    M->t0 = t; M->h = h;
    memcpy(M->y0, Y, sizeof(double) * d);
    memcpy(M->y1, Ynew, sizeof(double) * d);
    M->dense_ready = false;
    M->hlamb_ok = false;
    if (M->stiff_test && M->have_c1pair && fsal) {
        double num = 0.0, den = 0.0;
        const double* ks = K + (size_t)(s - 1)*d; const double* kp = K + (size_t)(s - 2)*d;
        for (size_t c = 0; c < d; c++) {
            double a = ks[c] - kp[c], b = Ynew[c] - M->Ystiff[c];
            num += a * a; den += b * b;
        }
        if (den > 0.0) { M->hlamb = fabs(h) * sqrt(num / den); M->hlamb_ok = true; }
    }
    return true;
}

static bool erk_dense(NdOsm* Mb, NdProblem* P, double theta, double* out) {
    NdErk* M = (NdErk*)Mb;
    const NdErkTableau* T = &M->T;
    size_t d = M->d;
    int s = M->s;
    double h = M->h;
    if (T->dense == ND_ERK_DENSE_POLY) {
        int deg = T->dense_deg;
        if (!M->dense_ready) {
            for (int k = 0; k < deg; k++)
                for (size_t c = 0; c < d; c++) {
                    double acc = 0.0;
                    for (int j = 0; j < s; j++) acc += T->P[j*deg + k] * M->K[(size_t)j*d + c];
                    M->Q[(size_t)k*d + c] = acc;
                }
            M->dense_ready = true;
        }
        for (size_t c = 0; c < d; c++) {
            double acc = 0.0;
            for (int k = deg - 1; k >= 0; k--) acc = (acc + M->Q[(size_t)k*d + c]) * theta;
            out[c] = M->y0[c] + h * acc;
        }
        return true;
    }
    if (T->dense == ND_ERK_DENSE_DOP853) {
        int nx = T->s_extra, ne = s + nx;
        if (!M->dense_ready) {
            for (int m = 0; m < nx; m++) {
                for (size_t c = 0; c < d; c++) {
                    double acc = 0.0;
                    for (int j = 0; j < s + m; j++) acc += T->A_extra[m*ne + j] * M->K[(size_t)j*d + c];
                    M->Ys[c] = M->y0[c] + h * acc;
                }
                if (!nd_osm_rhs(Mb, P, M->t0 + T->c_extra[m] * h, M->Ys, M->K + (size_t)(s + m)*d))
                    return false;
            }
            const double* f0 = M->K;
            const double* f1 = M->K + (size_t)(s - 1)*d;
            double* F = M->Q;
            for (size_t c = 0; c < d; c++) {
                double dy = M->y1[c] - M->y0[c];
                F[c] = dy;
                F[d + c] = h * f0[c] - dy;
                F[2*d + c] = 2.0 * dy - h * (f1[c] + f0[c]);
                for (int r = 0; r < 4; r++) {
                    double acc = 0.0;
                    for (int j = 0; j < ne; j++) acc += T->D[r*ne + j] * M->K[(size_t)j*d + c];
                    F[(size_t)(3 + r)*d + c] = h * acc;
                }
            }
            M->dense_ready = true;
        }
        for (size_t c = 0; c < d; c++) {
            double y = 0.0;
            for (int i = 0; i < 7; i++) {
                y += M->Q[(size_t)(6 - i)*d + c];
                y *= (i % 2 == 0) ? theta : (1.0 - theta);
            }
            out[c] = M->y0[c] + y;
        }
        return true;
    }
    return false;
}

static bool erk_post(NdOsm* Mb, NdProblem* P, double t, double* Y) {
    (void)P; (void)Y;
    NdErk* M = (NdErk*)Mb;
    if (!M->stiff_test || !M->hlamb_ok) return false;
    if (M->hlamb > M->stab_bound) {
        M->nonsti = 0;
        if (++M->iasti >= 15) {
            mth_message(nd_rk_head(), "ndstf", "At %s == %.17g, system appears to be stiff. Methods "
                        "Automatic, BDF, or StiffnessSwitching may be more appropriate.",
                        P->tvar ? P->tvar : "t", t);
            Mb->stop = true;
        }
    } else if (++M->nonsti >= 6) M->iasti = 0;
    return false;
}

static void erk_free(NdOsm* Mb) {
    NdErk* M = (NdErk*)Mb;
    free(M->K); free(M->Ys); free(M->Ystiff); free(M->nz_off); free(M->nz_col);
    free(M->nz_val); free(M->bw); free(M->ew); free(M->y0); free(M->y1); free(M->Q);
    for (int i = 0; i < 8; i++) free(M->owned[i]);
    free(M);
}

NdOsm* nd_osm_erk_new(NdProblem* P, const NdErkTableau* T, bool propagate_embedded,
                      const double ctrl[2], const double ratio[2], double safety,
                      bool stiff_test) {
    NdErk* M = calloc(1, sizeof(NdErk));
    if (!M) return NULL;
    nd_osm_defaults(&M->base);
    M->T = *T;
    size_t d = P->d;
    int s = T->s, stot = s + T->s_extra;
    M->d = d; M->s = s; M->stot = stot;
    M->base.name = "ExplicitRungeKutta";
    M->base.order = propagate_embedded ? T->q : T->p;
    M->base.q = T->q < T->p ? T->q : T->p;
    M->base.fsal = T->fsal && !propagate_embedded;
    M->base.step = erk_step;
    M->base.dense = (T->dense != ND_ERK_DENSE_NONE && !propagate_embedded) ? erk_dense : NULL;
    M->base.post = erk_post;
    M->base.free_fn = erk_free;
    if (ctrl) { M->base.k1 = ctrl[0]; M->base.k2 = ctrl[1]; }
    if (ratio) { M->base.rmin = ratio[0]; M->base.rmax = ratio[1]; }
    if (safety > 0.0) M->base.safety = safety;
    M->K = malloc(sizeof(double) * (size_t)stot * d);
    M->Ys = malloc(sizeof(double) * d);
    M->Ystiff = malloc(sizeof(double) * d);
    M->y0 = malloc(sizeof(double) * d);
    M->y1 = malloc(sizeof(double) * d);
    M->Q = (T->dense != ND_ERK_DENSE_NONE)
         ? malloc(sizeof(double) * d * (size_t)(T->dense == ND_ERK_DENSE_DOP853 ? 7 : T->dense_deg))
         : NULL;
    M->bw = malloc(sizeof(double) * (size_t)s);
    M->ew = malloc(sizeof(double) * (size_t)s);
    for (int j = 0; j < s; j++) {
        M->bw[j] = propagate_embedded ? T->b[j] - T->e[j] : T->b[j];
        M->ew[j] = propagate_embedded ? -T->e[j] : T->e[j];
    }
    M->nz_off = malloc(sizeof(int) * (size_t)(s + 1));
    M->nz_col = malloc(sizeof(int) * (size_t)(s * s + 1));
    M->nz_val = malloc(sizeof(double) * (size_t)(s * s + 1));
    int nz = 0;
    for (int i = 0; i < s; i++) {
        M->nz_off[i] = nz;
        for (int j = 0; j < i; j++)
            if (T->A[i*s + j] != 0.0) { M->nz_col[nz] = j; M->nz_val[nz] = T->A[i*s + j]; nz++; }
    }
    M->nz_off[s] = nz;
    M->stiff_test = stiff_test;
    M->have_c1pair = s >= 2 && T->c[s - 1] == 1.0 && T->c[s - 2] == 1.0;
    M->stab_bound = 0.98 * nd_erk_stab_bound(T);
    if (!M->K || !M->Ys || !M->Ystiff || !M->y0 || !M->y1 || !M->bw || !M->ew
        || !M->nz_off || !M->nz_col || !M->nz_val || (T->dense != ND_ERK_DENSE_NONE && !M->Q)) {
        erk_free(&M->base); return NULL;
    }
    return &M->base;
}

const NdErkTableau* nd_erk_for_order(int p) {
    switch (p) {
    case 2: return &nd_erk_heuneuler21;
    case 3: return &nd_erk_bs32;
    case 4: return &nd_erk_erk43;
    case 5: return &nd_erk_dp54;
    case 6: return &nd_erk_verner65;
    case 7: return &nd_erk_verner76;
    case 8: return &nd_erk_dop853;
    case 9: return &nd_erk_verner98;
    default: return NULL;
    }
}

/* Automatic DifferenceOrder from the precision goal, as the reference chooses:
 * the order whose step count is least at that goal (machine precision). */
static int nd_erk_auto_order(const NdProblem* P) {
    double pg = P->tol.rtol > 0.0 ? -log10(P->tol.rtol) : 16.0;
    /* measured on the reference: order 4 through PrecisionGoal 5, order 7 at
     * 6 and 7, order 9 from the default (7.97) up */
    if (pg < 5.5) return 4;
    if (pg < 7.5) return 7;
    return 9;
}

/* User Coefficients -> fn: fn[p, MachinePrecision] gives {A, b, c, e} in the
 * reference's layout (A rows 2..s lower triangle, c from c2).  Builds an owned
 * tableau into M; false after a message. */
static bool nd_erk_user_tableau(const Expr* fn, int p, NdErkTableau* T, double** owned) {
    Expr* a2[2] = { expr_new_integer(p), expr_new_symbol(SYM_MachinePrecision) };
    Expr* call = expr_new_function(expr_copy((Expr*)fn), a2, 2);
    Expr* v = eval_and_free(call);
    Expr* n = v ? numericalize(v, numeric_machine_spec()) : NULL;
    expr_free(v);
    bool ok = n && head_is(n, SYM_List) && n->data.function.arg_count == 4;
    size_t s = 0;
    const Expr *Ae = NULL, *be = NULL, *ce = NULL, *ee = NULL;
    if (ok) {
        Ae = n->data.function.args[0]; be = n->data.function.args[1];
        ce = n->data.function.args[2]; ee = n->data.function.args[3];
        ok = head_is(Ae, SYM_List) && head_is(be, SYM_List) && head_is(ce, SYM_List) && head_is(ee, SYM_List);
    }
    if (ok) {
        s = be->data.function.arg_count;
        ok = s >= 2 && s <= 30 && Ae->data.function.arg_count == s - 1
          && ce->data.function.arg_count == s - 1 && ee->data.function.arg_count == s;
    }
    double *A = NULL, *b = NULL, *c = NULL, *e = NULL;
    if (ok) {
        A = calloc(s * s, sizeof(double)); b = calloc(s, sizeof(double));
        c = calloc(s, sizeof(double)); e = calloc(s, sizeof(double));
        ok = A && b && c && e;
        for (size_t i = 1; ok && i < s; i++) {
            const Expr* row = Ae->data.function.args[i - 1];
            if (!head_is(row, SYM_List) || row->data.function.arg_count != i) { ok = false; break; }
            double rs = 0.0;
            for (size_t j = 0; j < i && ok; j++) {
                ok = nd_to_double(row->data.function.args[j], &A[i*s + j]);
                rs += A[i*s + j];
            }
            if (ok) ok = nd_to_double(ce->data.function.args[i - 1], &c[i]);
            (void)rs;
        }
        for (size_t j = 0; ok && j < s; j++)
            ok = nd_to_double(be->data.function.args[j], &b[j]) && nd_to_double(ee->data.function.args[j], &e[j]);
    }
    expr_free(n);
    if (!ok) {
        free(A); free(b); free(c); free(e);
        char* fs = nd_rk_str(fn);
        mth_message(nd_rk_head(), "cstruct", "The coefficients %s[%d, MachinePrecision] of %s do not "
                    "have the correct structure.", fs ? fs : "?", p, fs ? fs : "?");
        free(fs);
        return false;
    }
    memset(T, 0, sizeof(*T));
    T->name = "user"; T->s = (int)s; T->p = p; T->q = p - 1;
    T->A = A; T->b = b; T->c = c; T->e = e;
    T->fsal = (c[s - 1] == 1.0 && b[s - 1] == 0.0);
    for (size_t j = 0; T->fsal && j + 1 < s; j++) if (A[(s - 1)*s + j] != b[j]) T->fsal = 0;
    owned[0] = A; owned[1] = b; owned[2] = c; owned[3] = e;
    return true;
}

NdOsm* nd_osm_erk_from_opts(NdProblem* P, const NdOpts* o, const Expr* subopts) {
    (void)o;
    static const char* const allowed[] = { "Coefficients", "DifferenceOrder", "EmbeddedDifferenceOrder",
        "StepSizeControlParameters", "StepSizeRatioBounds", "StepSizeSafetyFactors", "StiffnessTest", NULL };
    if (!nd_subopts_check(subopts, "ExplicitRungeKutta", allowed)) return NULL;
    const Expr* dov = nd_subopt(subopts, "DifferenceOrder");
    int p = 0;
    if (!nd_is_automatic(dov) && (!nd_expr_int(dov, &p) || p < 1 || p > 9)) {
        char* s = nd_rk_str(dov);
        mth_message(nd_rk_head(), "cstruct", "The coefficients NDSolve`EmbeddedExplicitRungeKuttaCoefficients[%s, "
                    "MachinePrecision] of NDSolve`EmbeddedExplicitRungeKuttaCoefficients do not have the "
                    "correct structure.", s ? s : "?");
        free(s);
        return NULL;
    }
    if (p == 0) p = nd_erk_auto_order(P);
    double ctrl[2] = { 1.0, 0.0 }, ratio[2] = { 1.0 / 8.0, 4.0 }, saf[2] = { 0.9, 0.8 };
    const Expr* v;
    if ((v = nd_subopt(subopts, "StepSizeControlParameters")) && !nd_is_automatic(v) && !nd_expr_pair(v, ctrl)) {
        mth_message(nd_rk_head(), "sscp", "StepSizeControlParameters must be Automatic or a pair {k1, k2}.");
        return NULL;
    }
    if ((v = nd_subopt(subopts, "StepSizeRatioBounds")) && !nd_is_automatic(v)
        && (!nd_expr_pair(v, ratio) || !(ratio[0] > 0.0 && ratio[0] < 1.0 && ratio[1] > 1.0))) {
        mth_message(nd_rk_head(), "ssrb", "StepSizeRatioBounds must be Automatic or {rmin, rmax} with 0 < rmin < 1 < rmax.");
        return NULL;
    }
    if ((v = nd_subopt(subopts, "StepSizeSafetyFactors")) && !nd_is_automatic(v)
        && (!nd_expr_pair(v, saf) || !(saf[0] > 0.0 && saf[0] <= 1.0))) {
        mth_message(nd_rk_head(), "sssf", "StepSizeSafetyFactors must be Automatic or a pair {s1, s2} in (0, 1].");
        return NULL;
    }
    bool stiff = false;
    if ((v = nd_subopt(subopts, "StiffnessTest")) && v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_True)
        stiff = true;
    /* Coefficients */
    const Expr* cf = nd_subopt(subopts, "Coefficients");
    const char* cfn = nd_key_name(cf);
    bool builtin_cf = nd_is_automatic(cf) || (cfn && strcmp(cfn, "EmbeddedExplicitRungeKuttaCoefficients") == 0);
    if (!builtin_cf) {
        NdErkTableau T; double* owned[4] = { 0 };
        if (!nd_erk_user_tableau(cf, p, &T, owned)) return NULL;
        NdOsm* M = nd_osm_erk_new(P, &T, false, ctrl, ratio, saf[0], stiff);
        if (!M) { for (int i = 0; i < 4; i++) free(owned[i]); return NULL; }
        for (int i = 0; i < 4; i++) ((NdErk*)M)->owned[i] = owned[i];
        return M;
    }
    const NdErkTableau* T = nd_erk_for_order(p == 1 ? 2 : p);
    /* EmbeddedDifferenceOrder: the pair's own (p - 1; DOP853 also 5) or Automatic. */
    v = nd_subopt(subopts, "EmbeddedDifferenceOrder");
    int q = 0;
    if (!nd_is_automatic(v)) {
        /* the pair's own embedded order (Euler's estimate is Heun's, order 2;
         * DOP853 also has its 5th-order estimator) */
        int own = (p == 1) ? 2 : T->q;
        if (!nd_expr_int(v, &q) || !(q == own || (p == 8 && q == 5))) {
            char* s = nd_rk_str(v);
            mth_message(nd_rk_head(), "edord", "EmbeddedDifferenceOrder -> %s is not available for "
                        "DifferenceOrder -> %d; the order-%d pair embeds order %d.", s ? s : "?", p, p,
                        p == 1 ? 2 : T->q);
            free(s);
            return NULL;
        }
    }
    return nd_osm_erk_new(P, T, p == 1, ctrl, ratio, saf[0], stiff);
}

/* ------------------------------------------------------------------ *
 *  The shared driver                                                  *
 * ------------------------------------------------------------------ */
typedef struct {
    NdOsm* M; NdProblem* P;
    double ta, h; const double* Ya; const double* fa;
    double* scratch;   /* d */
} NdOsmAdv;

static bool nd_osm_advance(void* ctx, double s, double* Ys) {
    NdOsmAdv* c = (NdOsmAdv*)ctx;
    size_t d = c->P->d;
    if (s == c->ta) { memcpy(Ys, c->Ya, sizeof(double) * d); return true; }
    if (c->M->dense && c->h != 0.0)
        return c->M->dense(c->M, c->P, (s - c->ta) / c->h, Ys);
    double err = 0.0, hn = 0.0;
    return c->M->step(c->M, c->P, c->ta, c->Ya, c->fa, s - c->ta, Ys, NULL, &err, &hn);
}

/* One direction of the driver.  The services every one-step driver gives a
 * problem come from ndsolve_common.c, shared with the classic driver: the
 * step limits (MaxStepSize, MaxStepFraction, a delay equation's step cap and
 * breakpoints: nd_limit_step), the TimeConstrained / Ctrl-C poll
 * (nd_poll_stop), StepMonitor with t and the state bound and a Throw or
 * Abort[] unwinding the call (nd_step_monitor), WhenEvent location with the
 * between-node sign check on the step's end slopes, and the Automatic
 * stiffness watchdog on every accepted step (nd_stiff_watch_step). */
static NdStatus nd_osm_dir(NdProblem* P, NdOsm* M, const NdOpts* o, NdSolution* sol,
                           NdTol tol, double start_t, const double* start_Y,
                           const double* start_f, double target, int64_t max_steps,
                           NdRkStats* st, bool taylor_ok) {
    size_t d = P->d;
    double dir = (target > start_t) ? 1.0 : -1.0;
    double span = fabs(P->tmax - P->tmin);
    if (fabs(target - start_t) <= 16.0 * DBL_EPSILON * (span + 1.0)) return ND_OK;
    bool fixed = (M->q == 0);
    double h;
    if (o->starting_step > 0.0) h = dir * o->starting_step;
    else if (fixed) {
        /* a constant-step method (symplectic, composition, splitting): the
         * step whose local error h^(p+1) meets the tolerance, as the reference
         * chooses it (within ~10%) */
        double tl = tol.rtol > 0.0 ? tol.rtol : (tol.atol > 0.0 ? tol.atol : 1e-8);
        h = dir * pow(tl, 1.0 / (M->order + 1));
    } else {
        h = nd_initial_step(P, o, tol, start_t, start_Y, start_f, M->order, dir);
        /* Hairer's estimate scales by the initial state alone, so a component
         * that starts at 0 under a tiny absolute tolerance (AccuracyGoal ->
         * MachinePrecision, the default) can drive it below the rounding
         * floor of t, where the loop would stop at once with NDSolve::ndsz
         * (the Arenstorf orbit at PrecisionGoal 3).  Start from that floor:
         * the controller grows the step by up to 4x a step from there. */
        double hfloor = 64.0 * DBL_EPSILON * (fabs(start_t) + 1.0);
        if (fabs(h) < hfloor) h = dir * hfloor;
    }

    double* Y  = malloc(sizeof(double) * d);
    double* f  = malloc(sizeof(double) * d);
    double* Yn = malloc(sizeof(double) * d);
    double* fn = malloc(sizeof(double) * d);
    double* Ye = malloc(sizeof(double) * d);
    double* Yr = malloc(sizeof(double) * d);
    double* Yd = malloc(sizeof(double) * d);
    double* fd = malloc(sizeof(double) * d);
    double* fb = P->events ? malloc(sizeof(double) * d) : NULL;   /* f at the step's end */
    memcpy(Y, start_Y, sizeof(double) * d);
    memcpy(f, start_f, sizeof(double) * d);
    if (P->events) nd_events_begin(P, start_t, start_Y);
    /* a constant-step method keeps its step: a step cut short (a delay
     * breakpoint, an event) does not shrink the ones after it */
    double h_fixed = fabs(h);
    /* interior nodes from the pair's continuous extension, where the nodes
     * alone do not carry the solution between them: InterpolationOrder ->
     * All, and the cubic Hermite fallback (no Taylor node derivatives) */
    bool dense_nodes = M->dense && (o->interp_order == ND_INTERP_ORDER_ALL
                                    || (o->interp_order < 0 && !taylor_ok));
    double t = start_t, err_prev = 1.0;
    bool after_reject = false;
    int64_t naccept = 0;
    NdStatus status = ND_OK;
    long guard = 0;

    while ((target - t) * dir > 16.0 * DBL_EPSILON * (fabs(t) + 1.0)) {
        if (nd_poll_stop(guard)) break;
        h = nd_limit_step(P, o, t, h, target, dir);
        /* land exactly on the end: an overshoot, or a fixed step that falls a
         * few ulps short of it (t accumulates rounding), takes the remainder */
        if ((t + h - target) * dir > -1e-6 * fabs(h)) h = target - t;
        if (fabs(h) < 16.0 * DBL_EPSILON * (fabs(t) + 1.0)) { status = ND_ERR_STEPSIZE; break; }
        if (++guard > 50 * max_steps + 1000) { status = ND_ERR_MAXSTEPS; break; }

        double err = 0.0, h_next = 0.0;
        bool ok = M->step(M, P, t, Y, f, h, Yn, M->fsal ? fn : NULL, &err, &h_next);
        if (eval_unwind_pending()) { status = ND_ERR_UNWIND; break; }
        if (ok && !(err == err)) ok = false;           /* NaN error: a failed sample */
        if (!ok) {
            st->rejected++;
            h *= 0.5;
            after_reject = true;
            if (fabs(h) < 16.0 * DBL_EPSILON * (fabs(t) + 1.0)) { status = ND_ERR_STEPSIZE; break; }
            continue;
        }
        if (!fixed && err > 1.0) {
            st->rejected++;
            double fac;
            if (h_next != 0.0) { h = h_next; after_reject = true; continue; }
            fac = M->safety * pow(1.0 / err, 1.0 / (M->q + 1));
            if (fac < M->rmin) fac = M->rmin;
            if (fac > 1.0) fac = 1.0;
            h *= fac;
            after_reject = true;
            continue;
        }
        /* accept, truncated at the first event inside the step */
        if (naccept >= max_steps) { status = ND_ERR_MAXSTEPS; break; }
        naccept++;
        st->accepted++;
        int ev = -1; double te = t + h;
        bool have_fb = false;
        if (P->events) {
            /* the step's end slopes for the between-node sign check: the
             * FSAL stage, else f at the end (reused as the node's slope) */
            if (M->fsal) { memcpy(fb, fn, sizeof(double) * d); have_fb = true; }
            else have_fb = nd_osm_rhs(M, P, t + h, Yn, fb);
            if (eval_unwind_pending()) { status = ND_ERR_UNWIND; break; }
            if (have_fb) nd_events_set_step_slopes(P, f, fb);
            NdOsmAdv ac = { M, P, t, h, Y, f, Yd };
            ev = nd_events_locate(P, t, Y, t + h, Yn, nd_osm_advance, &ac, &te, Ye);
            if (eval_unwind_pending()) { status = ND_ERR_UNWIND; break; }
            if (ev >= 0) memcpy(Yn, Ye, sizeof(double) * d);
        }
        /* dense interior node(s) for InterpolationOrder -> All */
        if (dense_nodes && ev < 0) {
            /* with Taylor node derivatives (degree-7 Hermite pieces) one interior
             * node suffices; under the cubic fallback a high-order pair needs
             * more for its interior error to approach its own */
            int m = (taylor_ok || M->order < 7) ? 1 : 3;
            for (int j = 1; j <= m; j++) {
                double th = (double)j / (m + 1), tm = t + th * h;
                if (M->dense(M, P, th, Yd) && nd_osm_rhs(M, P, tm, Yd, fd))
                    nd_solution_push(sol, tm, Yd, fd);
            }
        }
        double hstep = (ev >= 0) ? te - t : h;
        t = (ev >= 0) ? te : t + h;
        memcpy(Y, Yn, sizeof(double) * d);
        bool need_f = !M->fsal || ev >= 0;
        bool projected = M->post && M->post(M, P, t, Y);
        if (projected) need_f = true;
        if (need_f && ev < 0 && !projected && have_fb) {
            memcpy(f, fb, sizeof(double) * d);         /* f(t, Y) already known */
            need_f = false;
        }
        if (need_f) {
            if (!nd_osm_rhs(M, P, t, Y, f)) {
                status = eval_unwind_pending() ? ND_ERR_UNWIND : ND_ERR_SAMPLE;
                break;
            }
        } else if (M->fsal) memcpy(f, fn, sizeof(double) * d);
        nd_solution_push(sol, t, Y, f);
        if (nd_step_monitor(P, o, t, Y)) { status = ND_ERR_UNWIND; break; }
        if (M->stop) break;
        if (ev >= 0) {
            unsigned fl = nd_events_fire(P, ev, t, Y, Yr);
            if (eval_unwind_pending()) { status = ND_ERR_UNWIND; break; }
            if (fl & ND_EVF_STOP) break;
            if (fl & ND_EVF_RESET) {
                memcpy(Y, Yr, sizeof(double) * d);
                if (!nd_osm_rhs(M, P, t, Y, f)) { status = ND_ERR_SAMPLE; break; }
                nd_solution_push_jump(sol, t, Y, f, dir);
            }
        }
        /* Automatic: hand a stiff problem to the stiff family (armed only for
         * the default method; nd_osm_integrate resumes with BDF) */
        if (nd_stiff_watch_step(P, t, Y, f, hstep)) break;
        if (fixed) { h = dir * h_fixed; after_reject = false; continue; }
        if (h_next != 0.0) { h = h_next; after_reject = false; err_prev = err > 1e-4 ? err : 1e-4; continue; }
        double fac;
        if (err <= 0.0) fac = M->rmax;
        else {
            fac = M->safety * pow(1.0 / err, M->k1 / (M->q + 1));
            if (M->k2 != 0.0) fac *= pow(err_prev, M->k2 / (M->q + 1));
        }
        double up = (after_reject && M->reject_cap) ? 1.0 : M->rmax;
        if (fac > up) fac = up;
        if (fac < M->rmin) fac = M->rmin;
        h *= fac;
        err_prev = err > 1e-4 ? err : 1e-4;
        after_reject = false;
    }
    free(Y); free(f); free(Yn); free(fn); free(Ye); free(Yr); free(Yd); free(fd); free(fb);
    return status;
}

NdStatus nd_osm_integrate(NdProblem* P, NdOsm* M, const NdOpts* o, NdSolution* sol) {
    size_t d = P->d;
    NdTol tol = nd_resolve_tol(o);
    P->tol.rtol = tol.rtol; P->tol.atol = tol.atol;
    int64_t max_steps = (o->max_steps > 0) ? o->max_steps : ND_AUTO_MAX_STEPS;
    NdRkStats st = { 0, 0, 0, 0, M->order };
    double* Y0 = malloc(sizeof(double) * d);
    double* f0 = malloc(sizeof(double) * d);
    memcpy(Y0, P->Y0, sizeof(double) * d);
    long fev0 = M->nfev;
    /* a large linear constant-coefficient system: the BLAS operator, built
     * before any evaluation binds t or the state */
    if (!P->op && !P->eval_monitor) P->op = nd_rk_try_linear(P);
    if (!nd_osm_rhs(M, P, P->t0, Y0, f0)) { free(Y0); free(f0); return ND_ERR_SAMPLE; }
    nd_solution_push(sol, P->t0, Y0, f0);
    /* The result is a degree-7 Hermite interpolant when the RHS has a Taylor
     * tape (exact node derivatives), else a cubic one; in the second case a
     * pair with a continuous extension adds its own interior nodes. */
    bool taylor_ok = true;
    /* (a delay equation's delayed terms and a hooked right-hand side are no
     * function of the node state: no Taylor node derivatives) */
#ifdef USE_MPFR
    if (P->nextra || P->rhs_hook) taylor_ok = false;
    else if (M->dense && o->interp_order < 0 && d <= 200 && P->f && P->ysym) {
        NdTaylorTape* TT = nd_taylor_build(P->f, d, P->ysym, P->tvar, 64);
        taylor_ok = TT != NULL;
        nd_taylor_free(TT);
    }
#else
    taylor_ok = false;
#endif
    /* a realified complex system's result is the cubic Hermite pair Re + I Im
     * (nd_build_result_complex): it needs the interior nodes */
    if (P->realified) taylor_ok = false;
    /* A method of order 6 or more takes steps long enough that the degree-7
     * Hermite piece through the nodes misses its accuracy between them (the
     * order-9 pair on y' = y cos t at PrecisionGoal 8: 9.2e-7 between nodes,
     * 1.7e-8 at them): the result carries five Taylor derivatives a node
     * (degree 11, 1.7e-8 everywhere) at no extra evaluation. */
    if (M->order >= 6 && P->node_k == 0) P->node_k = ND_HIGH_ORDER_NODE_K;
    NdStatus s = ND_OK;
    /* the stiffness watchdog (armed by nd_rk_integrate for Automatic) hands
     * the rest of a direction to BDF after nd_osm_dir stops on it */
    if (P->tmax > P->t0) {
        s = nd_osm_dir(P, M, o, sol, tol, P->t0, Y0, f0, P->tmax, max_steps, &st, taylor_ok);
        s = nd_stiff_watch_resume(P, o, sol, P->tmax, s);
    }
    if (P->tmin < P->t0 && !M->stop && s != ND_ERR_UNWIND) {
        NdStatus s2 = nd_osm_dir(P, M, o, sol, tol, P->t0, Y0, f0, P->tmin, max_steps, &st, taylor_ok);
        s2 = nd_stiff_watch_resume(P, o, sol, P->tmin, s2);
        if (s == ND_OK) s = s2;
    }
    st.nfev = M->nfev - fev0;
    st.rhs = P->op ? 2 : P->compiled ? 1 : 0;
    nd_rk_last_stats = st;
    free(Y0); free(f0);
    return s;
}

/* ------------------------------------------------------------------ *
 *  Factory                                                            *
 * ------------------------------------------------------------------ */
static const char* nd_spec_name(const Expr* spec) {
    if (!spec) return NULL;
    if (spec->type == EXPR_STRING || spec->type == EXPR_SYMBOL) return nd_key_name(spec);
    if (head_is(spec, SYM_List) && spec->data.function.arg_count >= 1)
        return nd_key_name(spec->data.function.args[0]);
    return NULL;
}

/* Adapter: a stepper of the common registry (implicit one-step methods) used
 * as a sub-method.  Adaptive steppers give their embedded estimate. */
typedef struct { NdOsm base; const NdStepper* S; double* Yerr; double* Kbuf; } NdOsmAdapt;

static bool adapt_step(NdOsm* Mb, NdProblem* P, double t, const double* Y, const double* f0,
                       double h, double* Ynew, double* fnew, double* err, double* h_next) {
    (void)f0; (void)fnew; (void)h_next;
    NdOsmAdapt* M = (NdOsmAdapt*)Mb;
    bool ok = M->S->single_step(M->S, P, t, Y, h, Ynew, (M->S->flags & ND_ADAPTIVE) ? M->Yerr : NULL, M->Kbuf);
    if (ok && (M->S->flags & ND_ADAPTIVE)) {
        NdTol tol = { P->tol.rtol, P->tol.atol };
        *err = nd_wrms_norm(P->d, M->Yerr, Y, Ynew, tol);
    }
    return ok;
}
static void adapt_free(NdOsm* Mb) { NdOsmAdapt* M = (NdOsmAdapt*)Mb; free(M->Yerr); free(M->Kbuf); free(M); }

static NdOsm* nd_osm_adapter_new(NdProblem* P, const NdStepper* S) {
    NdOsmAdapt* M = calloc(1, sizeof(*M));
    nd_osm_defaults(&M->base);
    M->S = S;
    M->base.name = S->name;
    M->base.order = S->order;
    M->base.q = (S->flags & ND_ADAPTIVE) ? (S->order < S->err_order ? S->order : S->err_order) : 0;
    M->base.step = adapt_step;
    M->base.free_fn = adapt_free;
    M->Yerr = malloc(sizeof(double) * P->d);
    M->Kbuf = S->stages > 0 ? malloc(sizeof(double) * (size_t)S->stages * P->d) : NULL;
    return &M->base;
}

NdOsm* nd_osm_build(NdProblem* P, const NdOpts* o, const Expr* spec, const char* fallback) {
    const char* name = nd_spec_name(spec);
    if (!name) name = fallback ? fallback : "ExplicitRungeKutta";
    const Expr* sub = (spec && head_is(spec, SYM_List)) ? spec : NULL;
    if (strcmp(name, "Automatic") == 0 || strcmp(name, "ExplicitRungeKutta") == 0)
        return nd_osm_erk_from_opts(P, o, sub);
    if (strcmp(name, "RK23") == 0)
        return nd_osm_scipy_ctrl(nd_osm_erk_new(P, &nd_erk_bs32, false, NULL, NULL, 0.0, false));
    if (strcmp(name, "RK45") == 0 || strcmp(name, "Dopri5") == 0)
        return nd_osm_scipy_ctrl(nd_osm_erk_new(P, &nd_erk_dp54, false, NULL, NULL, 0.0, false));
    if (strcmp(name, "DOPRI5") == 0)
        return nd_osm_legacy_ctrl(nd_osm_erk_new(P, &nd_erk_dp54, false, NULL, NULL, 0.0, false));
    if (strcmp(name, "DOP853") == 0 || strcmp(name, "Dop853") == 0)
        return nd_osm_scipy_ctrl(nd_osm_erk_new(P, &nd_erk_dop853, false, NULL, NULL, 0.0, false));
    if (strcmp(name, "ExplicitEuler") == 0) return nd_osm_euler_new(P);
    if (strcmp(name, "ExplicitMidpoint") == 0) return nd_osm_midpoint_new(P);
    if (strcmp(name, "ExplicitModifiedMidpoint") == 0) return nd_osm_modmidpoint_new(P, 2);
    if (strcmp(name, "RK4") == 0 || strcmp(name, "RungeKutta") == 0) return nd_osm_rk4_new(P);
    if (strcmp(name, "Extrapolation") == 0) return nd_osm_extrapolation_from_opts(P, o, sub);
    if (strcmp(name, "DoubleStep") == 0) return nd_osm_doublestep_from_opts(P, o, sub);
    if (strcmp(name, "Projection") == 0) return nd_osm_projection_from_opts(P, o, sub);
    if (strcmp(name, "OrthogonalProjection") == 0) return nd_osm_orthoproj_from_opts(P, o, sub);
    if (strcmp(name, "SymplecticPartitionedRungeKutta") == 0) return nd_osm_sprk_from_opts(P, o, sub);
    if (strcmp(name, "Composition") == 0) return nd_osm_composition_from_opts(P, o, sub);
    if (strcmp(name, "Splitting") == 0) return nd_osm_splitting_from_opts(P, o, sub);
    if (strcmp(name, "LocallyExact") == 0) return nd_osm_locallyexact_new(P);
    /* another registered one-step stepper (an implicit method) */
    const NdStepper* S = nd_lookup_stepper(name);
    if (S && !(S->flags & (ND_MULTISTEP | ND_SELF_DRIVEN)) && S->single_step)
        return nd_osm_adapter_new(P, S);
    mth_message(nd_rk_head(), "submtd", "%s cannot be used as a sub-method of an explicit one-step "
                "method here; use a one-step method such as \"ExplicitRungeKutta\".", name);
    return NULL;
}

/* A fixed-step map used at the top level without StartingStepSize is made
 * adaptive by step doubling (see DoubleStep), so the accuracy goals hold.
 * Geometric integrators keep their constant step. */
static NdOsm* nd_osm_top_wrap(NdProblem* P, const NdOpts* o, NdOsm* M) {
    if (!M || M->q > 0 || M->needs_fixed || o->starting_step > 0.0) return M;
    return nd_osm_doublestep_wrap(P, M, true);
}

/* ------------------------------------------------------------------ *
 *  Method -> Automatic at machine precision                          *
 * ------------------------------------------------------------------ */
/* Automatic is ExplicitRungeKutta with the pair the precision goal calls for,
 * on the method's own controller (ratio bounds {1/8, 4}; safety 0.9, 0.8 for
 * the 9(8) pair), with
 * the stiffness watchdog of nd_rk_integrate.  The pairs and the thresholds are
 * read off the work-precision sweep of benchmarks/ndsolve/rk (README,
 * "Automatic"): for each goal, the pair that needs the fewest evaluations for
 * the error it reaches, over the non-stiff problem set.
 *
 * The solution between the nodes decides which pairs qualify.  Where the
 * result is built from Taylor node derivatives (a right-hand side in the tape
 * vocabulary, the usual case), its pieces are Hermite polynomials through the
 * nodes; with five derivatives a node (degree 11) they carry even the long
 * steps of an order-9 pair at its own accuracy, so no pair needs a continuous
 * extension:
 *   PrecisionGoal <  ND_AUTO_PG_HIGH   Verner 6(5)
 *   PrecisionGoal >= ND_AUTO_PG_HIGH   Verner 9(8)
 * InterpolationOrder -> All asks for interior nodes from the pair's own dense
 * output, so only pairs that have one qualify:
 *   PrecisionGoal <  ND_AUTO_PG_DENSE  Dormand-Prince 5(4), quartic dense output
 *   PrecisionGoal >= ND_AUTO_PG_DENSE  Hairer's DOP853, degree-7 dense output
 * Without Taylor node derivatives (a delay equation, a realified complex
 * system, a right-hand side outside the tape, InterpolationOrder <= 3) the
 * result is a cubic Hermite interpolant, whose pieces must be short whatever
 * the pair: Dormand-Prince 5(4), whose interior nodes cost one evaluation
 * each (DOP853's take three more stages a step and gave a complex
 * oscillator 6-200x the error at PrecisionGoal 8-13).
 * The 3(2) pair is on no envelope: at goals 2-4 the 5(4) and 6(5) pairs take
 * as many evaluations or fewer and are 3-10x more accurate. */
#define ND_AUTO_PG_HIGH  4.0
#define ND_AUTO_PG_DENSE 6.0

static bool nd_rk_is_automatic(const NdStepper* S, const NdOpts* o, const Expr* spec) {
    return S == nd_default_stepper() && !spec
        && (!o->method || strcmp(o->method, "Automatic") == 0);
}

/* Will the result be built from Taylor node derivatives (nd_build_result)? */
static bool nd_rk_taylor_nodes(NdProblem* P, const NdOpts* o) {
#ifdef USE_MPFR
    if (o->interp_order >= 0 && o->interp_order <= 3) return false;
    if (P->nextra || P->rhs_hook || P->realified || !P->f || !P->ysym) return false;
    /* a large system is not probed (as nd_osm_integrate does not): building
     * the tape of 1000 equations twice cost 50 ms, a third of a loose solve */
    if (P->d > 200) return true;
    NdTaylorTape* TT = nd_taylor_build(P->f, P->d, P->ysym, P->tvar, 64);
    bool ok = TT != NULL;
    nd_taylor_free(TT);
    return ok;
#else
    (void)P; (void)o;
    return false;
#endif
}

static NdOsm* nd_osm_auto_new(NdProblem* P, const NdOpts* o) {
    double pg = P->tol.rtol > 0.0 ? -log10(P->tol.rtol) : 16.0;
    const NdErkTableau* T = &nd_erk_dp54;
    if (nd_rk_taylor_nodes(P, o)) {
        if (o->interp_order == ND_INTERP_ORDER_ALL)
            T = (pg >= ND_AUTO_PG_DENSE) ? &nd_erk_dop853 : &nd_erk_dp54;
        else
            T = (pg >= ND_AUTO_PG_HIGH) ? &nd_erk_verner98 : &nd_erk_verner65;
    }
    /* the order-9 pair under safety factor 0.8: 3-8% fewer evaluations than
     * 0.9 at every goal from 4 on (fewer rejected steps; same sweep) */
    NdOsm* M = nd_osm_erk_new(P, T, false, NULL, NULL, T == &nd_erk_verner98 ? 0.8 : 0.0, false);
    if (M) M->name = "Automatic";
    return M;
}

/* Entry point from nd_integrate for an ND_SELF_DRIVEN stepper. */
NdStatus nd_rk_integrate(NdProblem* P, const NdStepper* S, const NdOpts* o, NdSolution* sol) {
    NdTol tol = nd_resolve_tol(o);
    P->tol.rtol = tol.rtol; P->tol.atol = tol.atol;
    const Expr* spec = o->method_subopts;
    const char* sn = nd_spec_name(spec);
    /* the sub-options belong to this stepper only if the Method list names it */
    if (sn) {
        const NdStepper* T = nd_lookup_stepper(sn);
        if (T != S) spec = NULL;
    }
    nd_rk_last_stats.accepted = nd_rk_last_stats.rejected = nd_rk_last_stats.nfev = 0;
    nd_rk_last_stats.rhs = 0; nd_rk_last_stats.order = 0;
    NdOsm* M = nd_rk_is_automatic(S, o, spec) ? nd_osm_auto_new(P, o)
             : nd_osm_build(P, o, spec ? spec : NULL, S->name);
    M = nd_osm_top_wrap(P, o, M);
    if (!M) return ND_ERR_INIT;
    nd_stiff_watch_begin(P, S, o);   /* Automatic: the stiffness watchdog */
    NdStatus st = nd_osm_integrate(P, M, o, sol);
    nd_stiff_watch_end();
    nd_osm_free(M);
    return st;
}

/* ------------------------------------------------------------------ *
 *  Registry steppers (ND_SELF_DRIVEN: nd_integrate calls nd_rk_integrate) *
 * ------------------------------------------------------------------ */
/* single_step for the registry entries: one step of the method object, so an
 * outside caller of the vtable (none at present) still gets a correct step. */
static bool nd_self_driven_step(const NdStepper* S, NdProblem* P, double t, const double* Y,
                                double h, double* Ynew, double* Yerr, double* K) {
    (void)Yerr; (void)K;
    NdOpts o; nd_opts_default(&o);
    NdOsm* M = nd_osm_build(P, &o, NULL, S->name);
    if (!M) return false;
    double* f0 = malloc(sizeof(double) * P->d);
    double err = 0.0, hn = 0.0;
    bool ok = f0 && nd_rhs_real(P, t, Y, f0) && M->step(M, P, t, Y, f0, h, Ynew, NULL, &err, &hn);
    free(f0);
    nd_osm_free(M);
    return ok;
}

#define ND_SD_STEPPER(var, nm, ord, doc) \
    const NdStepper var = { nm, ND_SELF_DRIVEN, ord, 0, 0, nd_self_driven_step, doc }

ND_SD_STEPPER(nd_stepper_erk, "ExplicitRungeKutta", 5,
    "NDSolve`ExplicitRungeKutta[eqns, u, {x, xmin, xmax}]\n"
    "\tadaptive embedded explicit Runge-Kutta pairs of orders 2..9; Method ->\n"
    "\t{\"ExplicitRungeKutta\", \"DifferenceOrder\" -> p, \"StepSizeControlParameters\" ->\n"
    "\t{k1, k2}, \"StepSizeRatioBounds\" -> {rmin, rmax}, \"StiffnessTest\" -> True,\n"
    "\t\"Coefficients\" -> f}.  Order 3 is Bogacki-Shampine (RK23), 5 Dormand-Prince\n"
    "\t(RK45), 8 Hairer's DOP853, 6, 7 and 9 Verner pairs.");
ND_SD_STEPPER(nd_stepper_rk4, "RK4", 4,
    "NDSolve`RK4[eqns, u, {x, xmin, xmax}]\n"
    "\tClassical fourth-order Runge-Kutta method: fixed step with StartingStepSize,\n"
    "\telse made adaptive by step doubling.");
ND_SD_STEPPER(nd_stepper_dopri5, "DOPRI5", 5,
    "NDSolve`DOPRI5[eqns, u, {x, xmin, xmax}]\n"
    "\tDormand-Prince 5(4) adaptive embedded Runge-Kutta pair with its quartic\n"
    "\tdense output (scipy RK45, the ode class's dopri5).");
ND_SD_STEPPER(nd_stepper_rk23, "RK23", 3,
    "NDSolve`RK23[eqns, u, {x, xmin, xmax}]\n"
    "\tBogacki-Shampine 3(2) adaptive pair with cubic dense output (scipy RK23);\n"
    "\tthe same as Method -> {\"ExplicitRungeKutta\", \"DifferenceOrder\" -> 3}.");
ND_SD_STEPPER(nd_stepper_rk45, "RK45", 5,
    "NDSolve`RK45[eqns, u, {x, xmin, xmax}]\n"
    "\tDormand-Prince 5(4) adaptive pair (scipy RK45); also \"Dopri5\".");
ND_SD_STEPPER(nd_stepper_dop853, "DOP853", 8,
    "NDSolve`DOP853[eqns, u, {x, xmin, xmax}]\n"
    "\tHairer's DOP853: order 8 with 5th- and 3rd-order error estimators and a\n"
    "\tdegree-7 dense output (scipy DOP853); also \"Dop853\".  The same as\n"
    "\tMethod -> {\"ExplicitRungeKutta\", \"DifferenceOrder\" -> 8}.");
ND_SD_STEPPER(nd_stepper_extrapolation, "Extrapolation", 8,
    "NDSolve`Extrapolation[eqns, u, {x, xmin, xmax}]\n"
    "\tGragg-Bulirsch-Stoer extrapolation with order and step control; Method ->\n"
    "\t{\"Extrapolation\", Method -> \"ExplicitModifiedMidpoint\" | \"ExplicitEuler\" |\n"
    "\t\"ExplicitMidpoint\", \"ExtrapolationSequence\" -> Automatic | {n1, n2, ...},\n"
    "\t\"MaxDifferenceOrder\" -> p, \"MinDifferenceOrder\" -> p}.");
ND_SD_STEPPER(nd_stepper_doublestep, "DoubleStep", 2,
    "NDSolve`DoubleStep[eqns, u, {x, xmin, xmax}]\n"
    "\tstep-doubling (Richardson) error control of a fixed-step sub-method:\n"
    "\tMethod -> {\"DoubleStep\", Method -> sub, \"LocalExtrapolation\" -> True}.");
ND_SD_STEPPER(nd_stepper_projection, "Projection", 5,
    "NDSolve`Projection[eqns, u, {x, xmin, xmax}]\n"
    "\tinvariant-preserving projection: after every step of the sub-method the\n"
    "\tstate is projected orthogonally onto {g(y) = g(y0)}; Method ->\n"
    "\t{\"Projection\", Method -> sub, \"Invariants\" -> {g1, ...}}.");
ND_SD_STEPPER(nd_stepper_orthoproj, "OrthogonalProjection", 1,
    "NDSolve`OrthogonalProjection[eqns, u, {x, xmin, xmax}]\n"
    "\tkeeps a matrix solution orthonormal: after every step the n x p state is\n"
    "\treplaced by the nearest matrix with orthonormal columns (its polar\n"
    "\tfactor); Method -> {\"OrthogonalProjection\", \"Dimensions\" -> {n, p},\n"
    "\tMethod -> sub}.");
ND_SD_STEPPER(nd_stepper_sprk, "SymplecticPartitionedRungeKutta", 4,
    "NDSolve`SymplecticPartitionedRungeKutta[eqns, u, {x, xmin, xmax}]\n"
    "\tsymplectic partitioned Runge-Kutta methods for separable Hamiltonian\n"
    "\tsystems (orders 1-4, 6, 8, 10; constant step); Method ->\n"
    "\t{\"SymplecticPartitionedRungeKutta\", \"DifferenceOrder\" -> p,\n"
    "\t\"PositionVariables\" -> {q1[t], ...}}.");
ND_SD_STEPPER(nd_stepper_composition, "Composition", 4,
    "NDSolve`Composition[eqns, u, {x, xmin, xmax}]\n"
    "\tcomposition of sub-method steps with step fractions gamma_i; Method ->\n"
    "\t{\"Composition\", Method -> {m1, ...}, \"DifferenceOrder\" -> p,\n"
    "\t\"Coefficients\" -> {gamma1, ...}}.");
ND_SD_STEPPER(nd_stepper_splitting, "Splitting", 2,
    "NDSolve`Splitting[eqns, u, {x, xmin, xmax}]\n"
    "\toperator splitting: the vector field is a sum of pieces, each advanced\n"
    "\tby its own sub-method; Method -> {\"Splitting\", \"DifferenceOrder\" -> 2,\n"
    "\t\"Equations\" -> {eqs1, eqs2, ...}, Method -> {m1, m2, ...}}.");
ND_SD_STEPPER(nd_stepper_locallyexact, "LocallyExact", 1,
    "NDSolve`LocallyExact[eqns, u, {x, xmin, xmax}]\n"
    "\tadvances by the exact flow of the system linearised at the step's start,\n"
    "\ty + h phi1(h J) f (exact for linear constant-coefficient systems).");
ND_SD_STEPPER(nd_stepper_explicit_modified_midpoint, "ExplicitModifiedMidpoint", 2,
    "NDSolve`ExplicitModifiedMidpoint[eqns, u, {x, xmin, xmax}]\n"
    "\tGragg's modified midpoint method with smoothing, order 2 (the base\n"
    "\tmethod of Extrapolation).");

/* ------------------------------------------------------------------ *
 *  Builtins: NDSolve`EmbeddedExplicitRungeKuttaCoefficients[p, prec],     *
 *  NDSolve`ExplicitStatistics[]                                        *
 * ------------------------------------------------------------------ */
static Expr* nd_exact_expr(const NdErkExact* q, int r, bool exact) {
    char buf[1024];
    if (r <= 1 || strcmp(q->b, "0") == 0) snprintf(buf, sizeof(buf), "%s", q->a);
    else snprintf(buf, sizeof(buf), "(%s) + (%s)*Sqrt[%d]", q->a, q->b, r);
    Expr* e = eval_and_free(parse_expression(buf));
    if (!exact && e) { Expr* n = numericalize(e, numeric_machine_spec()); expr_free(e); e = n; }
    return e;
}

static Expr* nd_list(Expr** a, size_t n) {
    Expr* l = expr_new_function(expr_new_symbol(SYM_List), a, n);
    return l;
}

static Expr* builtin_erk_coefficients(Expr* res) {
    if (res->data.function.arg_count != 2) return NULL;
    int p;
    if (!nd_expr_int(res->data.function.args[0], &p)) return NULL;
    const Expr* pr = res->data.function.args[1];
    bool exact = pr->type == EXPR_SYMBOL && strcmp(nd_key_name(pr), "Infinity") == 0;
    bool machine = pr->type == EXPR_SYMBOL && pr->data.symbol.name == SYM_MachinePrecision;
    if (!exact && !machine) {
        double dg;
        if (!nd_expr_real(pr, &dg)) return NULL;
        exact = true;   /* higher precision: exact (the caller rounds with N) */
    }
    const NdErkTableau* T = nd_erk_for_order(p);
    if (!T) return NULL;
    int s = T->s;
    Expr** rows = malloc(sizeof(Expr*) * (size_t)s);
    Expr** tmp = malloc(sizeof(Expr*) * (size_t)s);
    for (int i = 1; i < s; i++) {
        for (int j = 0; j < i; j++)
            tmp[j] = T->Aq ? nd_exact_expr(&T->Aq[i*s + j], T->radicand, exact) : expr_new_real(T->A[i*s + j]);
        rows[i - 1] = nd_list(tmp, (size_t)i);
    }
    Expr* A = nd_list(rows, (size_t)(s - 1));
    for (int j = 0; j < s; j++) tmp[j] = T->bq ? nd_exact_expr(&T->bq[j], T->radicand, exact) : expr_new_real(T->b[j]);
    Expr* b = nd_list(tmp, (size_t)s);
    for (int j = 1; j < s; j++) tmp[j - 1] = T->cq ? nd_exact_expr(&T->cq[j], T->radicand, exact) : expr_new_real(T->c[j]);
    Expr* c = nd_list(tmp, (size_t)(s - 1));
    for (int j = 0; j < s; j++) tmp[j] = T->eq ? nd_exact_expr(&T->eq[j], T->radicand, exact) : expr_new_real(T->e[j]);
    Expr* e = nd_list(tmp, (size_t)s);
    free(rows); free(tmp);
    Expr* all[4] = { A, b, c, e };
    return nd_list(all, 4);
}

static Expr* nd_rule_str(const char* k, long v) {
    Expr* a[2] = { expr_new_string(k), expr_new_integer(v) };
    return expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
}

static Expr* builtin_explicit_statistics(Expr* res) {
    if (res->data.function.arg_count != 0) return NULL;
    static const char* const how[3] = { "Interpreted", "Compiled", "LinearOperator" };
    Expr* ra[2] = { expr_new_string("RightHandSide"), expr_new_string(how[nd_rk_last_stats.rhs]) };
    Expr* r[5] = { nd_rule_str("Steps", nd_rk_last_stats.accepted),
                   nd_rule_str("RejectedSteps", nd_rk_last_stats.rejected),
                   nd_rule_str("FunctionEvaluations", nd_rk_last_stats.nfev),
                   expr_new_function(expr_new_symbol(SYM_Rule), ra, 2),
                   nd_rule_str("DifferenceOrder", nd_rk_last_stats.order) };
    return nd_list(r, 5);
}

void nd_rk_init(void) {
    symtab_add_builtin("NDSolve`EmbeddedExplicitRungeKuttaCoefficients", builtin_erk_coefficients);
    symtab_get_def("NDSolve`EmbeddedExplicitRungeKuttaCoefficients")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("NDSolve`EmbeddedExplicitRungeKuttaCoefficients",
        "NDSolve`EmbeddedExplicitRungeKuttaCoefficients[p, prec]\n"
        "\tthe embedded pair ExplicitRungeKutta uses for DifferenceOrder -> p (2..9)\n"
        "\tas {A, b, c, e} (A by rows 2..s, c from c2, e = b - bhat), exact for\n"
        "\tprec = Infinity, machine numbers for MachinePrecision.  A function of\n"
        "\tthe same form can be given as \"Coefficients\" -> f.");
    symtab_add_builtin("NDSolve`ExplicitStatistics", builtin_explicit_statistics);
    symtab_get_def("NDSolve`ExplicitStatistics")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("NDSolve`ExplicitStatistics",
        "NDSolve`ExplicitStatistics[]\n"
        "\tthe accepted steps, rejected steps and right-hand-side evaluations of the\n"
        "\tlast NDSolve run of an explicit one-step method, how its right-hand\n"
        "\tside was evaluated (\"Compiled\", \"LinearOperator\" or \"Interpreted\"),\n"
        "\tand the order of the solution (\"DifferenceOrder\": the pair Automatic chose).");
}
