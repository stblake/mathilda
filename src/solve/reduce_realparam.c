/*
 * reduce_realparam.c
 *
 * One polynomial equation in one variable with symbolic real parameters,
 * reduced over the Reals.  See reduce_realparam.h for the algorithm.
 *
 * The polynomial arithmetic (Coefficient, Discriminant, CountRoots) and the
 * nested reductions over the parameters go through the evaluator.
 */
#include "reduce_realparam.h"

#include "core.h"            /* tc_register_unwind_counter */
#include "eval.h"
#include "message.h"         /* mth_msg_suppress_push/pop */
#include "simp_internal.h"   /* is_real_constant_symbol */
#include "sym_names.h"
#include "zero_test.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

/* Nesting depth: a nested Reduce over the parameters never needs this engine
 * again more than a few levels down. */
static int g_rp_depth = 0;
#define RP_MAX_DEPTH 4

/* ---- Small helpers --------------------------------------------------------- */

static bool rp_head(const Expr* e, const char* name) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == name;
}

static bool rp_sym(const Expr* e, const char* name) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == name;
}

static Expr* rp_fn1(const char* h, Expr* a) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a }, 1);
}

static Expr* rp_fn2(const char* h, Expr* a, Expr* b) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a, b }, 2);
}

static Expr* rp_fn3(const char* h, Expr* a, Expr* b, Expr* c) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a, b, c }, 3);
}

static Expr* rp_ev(Expr* e) { return eval_and_free(e); }

static bool rp_mentions(const Expr* e, const Expr* x) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == x->data.symbol.name;
    if (e->type != EXPR_FUNCTION) return false;
    if (rp_mentions(e->data.function.head, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (rp_mentions(e->data.function.args[i], x)) return true;
    return false;
}

/* A growable list of owned expressions. */
typedef struct { Expr** e; size_t n, cap; } RpList;

static void rp_push(RpList* L, Expr* e) {
    if (L->n == L->cap) {
        L->cap = L->cap ? 2 * L->cap : 8;
        L->e = (Expr**)realloc(L->e, L->cap * sizeof(Expr*));
    }
    L->e[L->n++] = e;
}

static void rp_list_free(RpList* L) {
    for (size_t i = 0; i < L->n; i++) expr_free(L->e[i]);
    free(L->e);
    L->e = NULL;
    L->n = L->cap = 0;
}

/* The parameters: the free symbols of `e` other than x and the named
 * constants, in first-seen order (owned symbols in S).  *bad on C[k] or any
 * other compound head standing for a quantity. */
static void rp_collect(const Expr* e, const Expr* x, RpList* S, bool* bad) {
    if (!e || *bad) return;
    if (e->type == EXPR_SYMBOL) {
        const char* n = e->data.symbol.name;
        if (n == x->data.symbol.name || is_real_constant_symbol(n) || n == SYM_I
            || n == SYM_True || n == SYM_False || n == SYM_Infinity
            || n == SYM_ComplexInfinity) return;
        for (size_t i = 0; i < S->n; i++) if (S->e[i]->data.symbol.name == n) return;
        rp_push(S, expr_copy((Expr*)e));
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    if (e->data.function.head->type != EXPR_SYMBOL) { *bad = true; return; }
    if (e->data.function.head->data.symbol.name == SYM_C) { *bad = true; return; }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        rp_collect(e->data.function.args[i], x, S, bad);
}

static bool rp_true(Expr* e) {
    bool t = rp_sym(e, SYM_True);
    expr_free(e);
    return t;
}

/* A nonzero number (2, -1/3, Sqrt[2]): a coefficient free of every symbol
 * that the zero test proves non-zero. */
static bool rp_nonzero_number(const Expr* c, const RpList* P) {
    for (size_t i = 0; i < P->n; i++) if (rp_mentions(c, P->e[i])) return false;
    return zero_test_decide(c) == ZERO_TEST_FALSE;
}

/* Does `e` hold a non-real constant (I, Complex[re, im])? */
static bool rp_has_complex(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == SYM_I;
    if (e->type != EXPR_FUNCTION) return false;
    if (rp_head(e, SYM_Complex)) return true;
    if (rp_has_complex(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (rp_has_complex(e->data.function.args[i])) return true;
    return false;
}

/* Does `e` keep a Re / Im / Abs / Arg / Conjugate that ComplexExpand left? */
static bool rp_has_part_head(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (rp_head(e, SYM_Re) || rp_head(e, SYM_Im) || rp_head(e, SYM_Abs)
        || rp_head(e, SYM_Arg) || rp_head(e, SYM_Conjugate)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (rp_has_part_head(e->data.function.args[i])) return true;
    return false;
}

/* ---- Conditions on the parameters ------------------------------------------ */

/* `cond` (owned) reduced over the parameters `plist` and the Reals; the
 * evaluated condition itself when the nested Reduce declines.  *fail on an
 * in-flight abort. */
static Expr* rp_reduce_cond(Expr* cond, const Expr* plist, bool* fail) {
    Expr* c = rp_ev(cond);
    if (rp_sym(c, SYM_True) || rp_sym(c, SYM_False)) return c;
    if (eval_is_inflight_unwind(c)) { *fail = true; return c; }
    mth_msg_suppress_push();
    Expr* r = rp_ev(rp_fn3(SYM_Reduce, expr_copy(c), expr_copy((Expr*)plist),
                           expr_new_symbol(SYM_Reals)));
    mth_msg_suppress_pop();
    if (eval_is_inflight_unwind(r)) { *fail = true; expr_free(c); return r; }
    if (rp_head(r, SYM_Reduce)) { expr_free(r); return c; }
    expr_free(c);
    return r;
}

/* Append `cond && xs` (both owned) to out, dropping a False branch. */
static void rp_branch(RpList* out, Expr* cond, Expr* xs) {
    if (rp_sym(cond, SYM_False) || rp_sym(xs, SYM_False)) {
        expr_free(cond);
        expr_free(xs);
        return;
    }
    if (rp_sym(cond, SYM_True)) { expr_free(cond); rp_push(out, xs); return; }
    if (rp_sym(xs, SYM_True)) { expr_free(xs); rp_push(out, cond); return; }
    /* a parameter pinned by the condition (a == 1/4) is substituted into
     * the roots: x == -1/(2 a) there is x == -2 */
    size_t n = rp_head(cond, SYM_And) ? cond->data.function.arg_count : 1;
    Expr** rs = (Expr**)malloc(n * sizeof(Expr*));
    size_t k = 0;
    for (size_t i = 0; i < n; i++) {
        const Expr* a = rp_head(cond, SYM_And) ? cond->data.function.args[i] : cond;
        if (rp_head(a, SYM_Equal) && a->data.function.arg_count == 2
            && a->data.function.args[0]->type == EXPR_SYMBOL
            && !rp_mentions(a->data.function.args[1], a->data.function.args[0]))
            rs[k++] = rp_fn2(SYM_Rule, expr_copy(a->data.function.args[0]),
                             expr_copy(a->data.function.args[1]));
    }
    if (k > 0) {
        Expr* rl = expr_new_function(expr_new_symbol(SYM_List), rs, k);
        xs = rp_ev(rp_fn2(SYM_ReplaceAll, xs, rl));
    }
    free(rs);
    rp_push(out, rp_fn2(SYM_And, cond, xs));
}

/* The conjunction of the owned conditions in L (emptied), True when none. */
static Expr* rp_and(RpList* L) {
    Expr* out = L->n == 0 ? expr_new_symbol(SYM_True)
              : L->n == 1 ? L->e[0]
              : expr_new_function(expr_new_symbol(SYM_And), L->e, L->n);
    free(L->e);
    L->e = NULL;
    L->n = L->cap = 0;
    return out;
}

/* ---- One parameter, degree >= 3: a cylindrical decomposition --------------- */

/* The exact dyadic rational equal to the double d. */
static Expr* rp_exact_double(double d) {
    int e2 = 0;
    double m = frexp(d, &e2);                       /* d = m 2^e2, 0.5 <= |m| < 1 */
    int64_t mi = (int64_t)ldexp(m, 53);
    e2 -= 53;
    while (mi != 0 && (mi % 2) == 0 && e2 < 0) { mi /= 2; e2++; }
    return rp_ev(rp_fn2(SYM_Times, expr_new_integer(mi),
                        rp_fn2(SYM_Power, expr_new_integer(2), expr_new_integer(e2))));
}

static bool rp_machine(const Expr* r, double* out) {
    Expr* n = rp_ev(rp_fn1(SYM_N, expr_copy((Expr*)r)));
    bool ok = false;
    if (n->type == EXPR_REAL) { *out = n->data.real; ok = isfinite(*out); }
    else if (n->type == EXPR_INTEGER) { *out = (double)n->data.integer; ok = true; }
    expr_free(n);
    return ok;
}

/* Root[p /. x -> #1 &, j] (owned). */
static Expr* rp_root(const Expr* p, const Expr* x, int j) {
    Expr* body = rp_ev(rp_fn2(SYM_ReplaceAll, expr_copy((Expr*)p),
        rp_fn2(SYM_Rule, expr_copy((Expr*)x), rp_fn1(SYM_Slot, expr_new_integer(1)))));
    return rp_ev(rp_fn2(SYM_Root, rp_fn1(SYM_Function, body), expr_new_integer(j)));
}

typedef struct { Expr* r; double v; } RpCrit;

static int rp_crit_cmp(const void* A, const void* B) {
    double a = ((const RpCrit*)A)->v, b = ((const RpCrit*)B)->v;
    return a < b ? -1 : a > b ? 1 : 0;
}

/* The answer for p == 0 (p of degree n >= 3 in x, leading coefficient cn) in
 * the one parameter a, appended to out.  False on decline. */
static bool rp_one_param_cad(const Expr* p, const Expr* cn, const Expr* x,
                             const Expr* a, RpList* out) {
    Expr* disc = rp_ev(rp_fn2(SYM_Discriminant, expr_copy((Expr*)p), expr_copy((Expr*)x)));
    /* Discriminant may come back divided by a power of the leading
     * coefficient; a zero of a denominator is a critical point too. */
    Expr* T = rp_ev(rp_fn1(SYM_Together, rp_fn2(SYM_Times, expr_copy((Expr*)cn), disc)));
    Expr* R = rp_ev(rp_fn1(SYM_Expand, rp_fn2(SYM_Times, rp_fn1(SYM_Numerator, expr_copy(T)),
                                              rp_fn1(SYM_Denominator, T))));
    if (zero_test_decide(R) != ZERO_TEST_FALSE || !rp_true(rp_ev(rp_fn2(SYM_PolynomialQ,
                                                       expr_copy(R), expr_copy((Expr*)a))))) {
        expr_free(R);
        return false;                    /* a repeated factor for every a, or undecided */
    }
    /* the real roots of R, ascending */
    RpCrit* cr = NULL;
    size_t nc = 0;
    bool ok = true;
    if (rp_mentions(R, a)) {
        mth_msg_suppress_push();
        Expr* E = rp_ev(rp_fn3(SYM_Reduce, rp_fn2(SYM_Equal, expr_copy(R), expr_new_integer(0)),
                               expr_copy((Expr*)a), expr_new_symbol(SYM_Reals)));
        mth_msg_suppress_pop();
        if (!rp_sym(E, SYM_False)) {
            size_t n = rp_head(E, SYM_Or) ? E->data.function.arg_count : 1;
            cr = (RpCrit*)calloc(n, sizeof(RpCrit));
            for (size_t i = 0; i < n && ok; i++) {
                const Expr* d = rp_head(E, SYM_Or) ? E->data.function.args[i] : E;
                ok = rp_head(d, SYM_Equal) && d->data.function.arg_count == 2
                  && expr_eq(d->data.function.args[0], (Expr*)a)
                  && !rp_mentions(d->data.function.args[1], a)
                  && rp_machine(d->data.function.args[1], &cr[nc].v);
                if (ok) cr[nc++].r = expr_copy(d->data.function.args[1]);
            }
        }
        expr_free(E);
    }
    expr_free(R);
    if (ok && nc > 1) {
        qsort(cr, nc, sizeof(RpCrit), rp_crit_cmp);
        for (size_t i = 0; i + 1 < nc && ok; i++)
            ok = cr[i + 1].v - cr[i].v > 1e-9 * (1.0 + fabs(cr[i].v));   /* separated */
    }
    RpList br = { NULL, 0, 0 };
    for (size_t i = 0; ok && i <= nc; i++) {
        /* the open interval below cr[i] (above the last one when i == nc) */
        double lo = i > 0 ? cr[i - 1].v : 0.0, hi = i < nc ? cr[i].v : 0.0;
        double sv = nc == 0 ? 0.0 : i == 0 ? floor(hi) - 1.0 : i == nc ? ceil(lo) + 1.0
                  : 0.5 * (lo + hi);
        Expr* s = rp_exact_double(sv);
        if (i > 0 && i < nc) {           /* certify lo < s < hi exactly */
            ok = rp_true(rp_ev(rp_fn2(SYM_Less, expr_copy(cr[i - 1].r), expr_copy(s))))
              && rp_true(rp_ev(rp_fn2(SYM_Less, expr_copy(s), expr_copy(cr[i].r))));
        }
        Expr* ps = ok ? rp_ev(rp_fn2(SYM_ReplaceAll, expr_copy((Expr*)p),
                                     rp_fn2(SYM_Rule, expr_copy((Expr*)a), s)))
                      : (expr_free(s), NULL);
        Expr* cnt = ps ? rp_ev(rp_fn2(SYM_CountRoots, ps, expr_copy((Expr*)x))) : NULL;
        ok = ok && cnt && cnt->type == EXPR_INTEGER && cnt->data.integer >= 0;
        if (ok && cnt->data.integer > 0) {
            int m = (int)cnt->data.integer;
            Expr** xs = (Expr**)malloc((size_t)m * sizeof(Expr*));
            for (int j = 0; j < m; j++)
                xs[j] = rp_fn2(SYM_Equal, expr_copy((Expr*)x), rp_root(p, x, j + 1));
            Expr* X = m == 1 ? xs[0] : expr_new_function(expr_new_symbol(SYM_Or), xs, (size_t)m);
            free(xs);
            Expr* cond = nc == 0 ? expr_new_symbol(SYM_True)
                : i == 0 ? rp_fn2(SYM_Less, expr_copy((Expr*)a), expr_copy(cr[0].r))
                : i == nc ? rp_fn2(SYM_Greater, expr_copy((Expr*)a), expr_copy(cr[nc - 1].r))
                : expr_new_function(expr_new_symbol(SYM_Inequality), (Expr*[]){
                      expr_copy(cr[i - 1].r), expr_new_symbol(SYM_Less), expr_copy((Expr*)a),
                      expr_new_symbol(SYM_Less), expr_copy(cr[i].r) }, 5);
            rp_branch(&br, cond, X);
        }
        expr_free(cnt);
        /* the critical point cr[i]: the equation specialised there */
        if (ok && i < nc) {
            Expr* q = rp_ev(rp_fn2(SYM_ReplaceAll, expr_copy((Expr*)p),
                                   rp_fn2(SYM_Rule, expr_copy((Expr*)a), expr_copy(cr[i].r))));
            mth_msg_suppress_push();
            Expr* X = rp_ev(rp_fn3(SYM_Reduce, rp_fn2(SYM_Equal, q, expr_new_integer(0)),
                                   expr_copy((Expr*)x), expr_new_symbol(SYM_Reals)));
            mth_msg_suppress_pop();
            if (rp_head(X, SYM_Reduce) || eval_is_inflight_unwind(X)) { expr_free(X); ok = false; }
            else rp_branch(&br, rp_fn2(SYM_Equal, expr_copy((Expr*)a), expr_copy(cr[i].r)), X);
        }
    }
    for (size_t i = 0; i < nc; i++) expr_free(cr[i].r);
    free(cr);
    if (!ok) { rp_list_free(&br); return false; }
    for (size_t i = 0; i < br.n; i++) rp_push(out, br.e[i]);
    free(br.e);
    return true;
}

/* ---- One conjunction --------------------------------------------------------- */

/* The answer for the conjunction `c` appended to out; false on decline. */
static bool rp_conj(const RConj* c, const Expr* x, RpList* out) {
    if (c->n != 1 || c->a[0].rel != R_EQ) return false;
    const RAtom* at = &c->a[0];
    if (at->nonconst_denom && (!at->denom || rp_mentions(at->denom, x))) return false;
    const Expr* p = at->poly;
    if (!rp_mentions(p, x)) return false;
    if (!rp_true(rp_ev(rp_fn2(SYM_PolynomialQ, expr_copy((Expr*)p), expr_copy((Expr*)x)))))
        return false;

    /* A non-real constant (x - I a == 0, (x - a - I b)(x - a + I b) == 0): with
     * x and every parameter real, p vanishes exactly where its real and
     * imaginary parts both do.  The case tree below would hand back x == I a
     * as a real solution. */
    if (rp_has_complex(p)) {
        if (at->nonconst_denom) return false;
        Expr* re = rp_ev(rp_fn1(SYM_Expand, rp_fn1(SYM_ComplexExpand,
                                rp_fn1(SYM_Re, expr_copy((Expr*)p)))));
        Expr* im = rp_ev(rp_fn1(SYM_Expand, rp_fn1(SYM_ComplexExpand,
                                rp_fn1(SYM_Im, expr_copy((Expr*)p)))));
        bool ok = !rp_has_complex(re) && !rp_has_complex(im)
               && !rp_has_part_head(re) && !rp_has_part_head(im);
        Expr* X = NULL;
        if (ok) {
            /* the part free of x is a condition on the parameters beside the
             * other part's reduction; otherwise both equations together */
            bool rx = rp_mentions(re, x), ix = rp_mentions(im, x);
            Expr* stmt;
            if (rx && ix)
                stmt = rp_fn2(SYM_And, rp_fn2(SYM_Equal, expr_copy(re), expr_new_integer(0)),
                              rp_fn2(SYM_Equal, expr_copy(im), expr_new_integer(0)));
            else
                stmt = rp_fn2(SYM_Equal, expr_copy(rx ? re : im), expr_new_integer(0));
            mth_msg_suppress_push();
            X = rp_ev(rp_fn3(SYM_Reduce, stmt, expr_copy((Expr*)x), expr_new_symbol(SYM_Reals)));
            mth_msg_suppress_pop();
            if (rp_head(X, SYM_Reduce) || eval_is_inflight_unwind(X)) { expr_free(X); X = NULL; }
            else if (!(rx && ix) && (rx || ix)) {
                const Expr* sp = rx ? im : re;
                RpList S = { NULL, 0, 0 };
                bool sbad = false, fail = false;
                rp_collect(sp, x, &S, &sbad);
                Expr* side = rp_fn2(SYM_Equal, expr_copy((Expr*)sp), expr_new_integer(0));
                if (!sbad && S.n > 0) {
                    Expr* sl = expr_new_function(expr_new_symbol(SYM_List), S.e, S.n);
                    free(S.e);
                    S.e = NULL; S.n = S.cap = 0;
                    side = rp_reduce_cond(side, sl, &fail);
                    expr_free(sl);
                }
                rp_list_free(&S);
                if (fail) { expr_free(side); expr_free(X); X = NULL; }
                else X = rp_ev(rp_fn2(SYM_And, side, X));
            }
        }
        expr_free(re); expr_free(im);
        if (!X) return false;
        rp_push(out, X);
        return true;
    }

    /* A product is zero where a factor is: p = x ((a - 1) x^2 + a) is the
     * union of x == 0 and the quadratic, each reduced on its own. */
    if (!at->nonconst_denom) {
        Expr* fl = rp_ev(rp_fn1(SYM_FactorList, expr_copy((Expr*)p)));
        size_t nfx = 0;
        bool shape = rp_head(fl, SYM_List);
        for (size_t i = 0; shape && i < fl->data.function.arg_count; i++) {
            const Expr* pr = fl->data.function.args[i];
            shape = rp_head(pr, SYM_List) && pr->data.function.arg_count == 2;
            if (shape && rp_mentions(pr->data.function.args[0], x)) nfx++;
        }
        if (shape && nfx >= 2) {
            RpList parts = { NULL, 0, 0 };
            bool ok = true;
            for (size_t i = 0; ok && i < fl->data.function.arg_count; i++) {
                const Expr* f = fl->data.function.args[i]->data.function.args[0];
                /* a numeric factor never vanishes; a parameter factor (a in
                 * a (x - 1) (x - 2)) vanishing makes every x a solution, and
                 * its nested Reduce in x is that condition on the parameters */
                if (!rp_mentions(f, x)) {
                    RpList fs = { NULL, 0, 0 };
                    bool fbad = false;
                    rp_collect(f, x, &fs, &fbad);
                    bool number = !fbad && fs.n == 0 && zero_test_decide(f) == ZERO_TEST_FALSE;
                    rp_list_free(&fs);
                    if (number) continue;
                    rp_push(&parts, rp_ev(rp_fn2(SYM_Equal, expr_copy((Expr*)f), expr_new_integer(0))));
                    continue;
                }
                mth_msg_suppress_push();
                Expr* X = rp_ev(rp_fn3(SYM_Reduce, rp_fn2(SYM_Equal, expr_copy((Expr*)f),
                                                          expr_new_integer(0)),
                                       expr_copy((Expr*)x), expr_new_symbol(SYM_Reals)));
                mth_msg_suppress_pop();
                if (rp_head(X, SYM_Reduce) || eval_is_inflight_unwind(X)) { expr_free(X); ok = false; }
                else rp_push(&parts, X);
            }
            expr_free(fl);
            if (!ok) { rp_list_free(&parts); return false; }
            for (size_t i = 0; i < parts.n; i++) rp_push(out, parts.e[i]);
            free(parts.e);
            return true;
        }
        expr_free(fl);
    }

    RpList P = { NULL, 0, 0 };
    bool bad = false;
    rp_collect(p, x, &P, &bad);
    if (at->nonconst_denom) rp_collect(at->denom, x, &P, &bad);
    if (bad || P.n == 0) { rp_list_free(&P); return false; }
    Expr* plist = expr_new_function(expr_new_symbol(SYM_List), P.e, P.n);
    free(P.e);
    P.e = plist->data.function.args;                 /* borrowed view */
    P.n = plist->data.function.arg_count;

    Expr* deg = rp_ev(rp_fn2(SYM_Exponent, expr_copy((Expr*)p), expr_copy((Expr*)x)));
    int n = deg->type == EXPR_INTEGER ? (int)deg->data.integer : -1;
    expr_free(deg);
    bool ok = n >= 1 && n <= 64;
    Expr** cf = ok ? (Expr**)calloc((size_t)n + 1, sizeof(Expr*)) : NULL;
    for (int k = 0; ok && k <= n; k++) {
        cf[k] = rp_ev(rp_fn3(SYM_Coefficient, expr_copy((Expr*)p), expr_copy((Expr*)x),
                             expr_new_integer(k)));
        ok = !rp_mentions(cf[k], x)
          && rp_true(rp_ev(rp_fn2(SYM_PolynomialQ, expr_copy(cf[k]), expr_copy(plist))));
    }
    /* x/a == 1: a != 0 on every branch */
    Expr* den_cond = ok && at->nonconst_denom
        ? rp_fn2(SYM_Unequal, expr_copy(at->denom), expr_new_integer(0)) : NULL;

    RpList br = { NULL, 0, 0 };
    bool fail = false;
    if (ok && n >= 3) {
        /* degree >= 3: one parameter only, by cylindrical decomposition.  The
         * leading coefficient's zeros are among its critical points. */
        if (P.n != 1 || den_cond) ok = false;
        else ok = rp_one_param_cad(p, cf[n], x, P.e[0], &br);
    } else if (ok) {
        RpList chain = { NULL, 0, 0 };                 /* c_n == ... == c_{k+1} == 0 */
        for (int k = n; k >= 0 && !fail; k--) {
            if (zero_test_decide(cf[k]) == ZERO_TEST_TRUE) continue;
            bool lead_number = rp_nonzero_number(cf[k], &P);
            RpList cl = { NULL, 0, 0 };
            for (size_t i = 0; i < chain.n; i++) rp_push(&cl, expr_copy(chain.e[i]));
            if (den_cond) rp_push(&cl, expr_copy(den_cond));
            if (k == 0) {
                rp_push(&cl, rp_fn2(SYM_Equal, expr_copy(cf[0]), expr_new_integer(0)));
                rp_branch(&br, rp_reduce_cond(rp_and(&cl), plist, &fail), expr_new_symbol(SYM_True));
                break;
            }
            if (!lead_number)
                rp_push(&cl, rp_fn2(SYM_Unequal, expr_copy(cf[k]), expr_new_integer(0)));
            if (k == 1) {
                Expr* r = rp_ev(rp_fn1(SYM_Together, rp_fn2(SYM_Times, expr_new_integer(-1),
                    rp_fn2(SYM_Times, expr_copy(cf[0]),
                           rp_fn2(SYM_Power, expr_copy(cf[1]), expr_new_integer(-1))))));
                rp_branch(&br, rp_reduce_cond(rp_and(&cl), plist, &fail),
                          rp_fn2(SYM_Equal, expr_copy((Expr*)x), r));
            } else {                                   /* k == 2 */
                Expr* D = rp_ev(rp_fn1(SYM_Expand, rp_fn2(SYM_Plus,
                    rp_fn2(SYM_Power, expr_copy(cf[1]), expr_new_integer(2)),
                    rp_fn2(SYM_Times, expr_new_integer(-4),
                           rp_fn2(SYM_Times, expr_copy(cf[2]), expr_copy(cf[0]))))));
                Expr* inv = rp_fn2(SYM_Power, rp_fn2(SYM_Times, expr_new_integer(2), expr_copy(cf[2])),
                                   expr_new_integer(-1));
                Expr* sq = rp_fn1(SYM_Sqrt, expr_copy(D));
                Expr* r1 = rp_ev(rp_fn2(SYM_Times, expr_copy(inv), rp_fn2(SYM_Plus,
                    rp_fn2(SYM_Times, expr_new_integer(-1), expr_copy(cf[1])),
                    rp_fn2(SYM_Times, expr_new_integer(-1), expr_copy(sq)))));
                Expr* r2 = rp_ev(rp_fn2(SYM_Times, expr_copy(inv), rp_fn2(SYM_Plus,
                    rp_fn2(SYM_Times, expr_new_integer(-1), expr_copy(cf[1])), sq)));
                Expr* r0 = rp_ev(rp_fn1(SYM_Together, rp_fn2(SYM_Times, expr_new_integer(-1),
                    rp_fn2(SYM_Times, expr_copy(cf[1]), inv))));
                RpList c2 = { NULL, 0, 0 };
                for (size_t i = 0; i < cl.n; i++) rp_push(&c2, expr_copy(cl.e[i]));
                rp_push(&cl, rp_fn2(SYM_Greater, expr_copy(D), expr_new_integer(0)));
                rp_push(&c2, rp_fn2(SYM_Equal, D, expr_new_integer(0)));
                rp_branch(&br, rp_reduce_cond(rp_and(&cl), plist, &fail),
                          rp_fn2(SYM_Or, rp_fn2(SYM_Equal, expr_copy((Expr*)x), r1),
                                         rp_fn2(SYM_Equal, expr_copy((Expr*)x), r2)));
                if (!fail)
                    rp_branch(&br, rp_reduce_cond(rp_and(&c2), plist, &fail),
                              rp_fn2(SYM_Equal, expr_copy((Expr*)x), r0));
                else { rp_list_free(&c2); expr_free(r0); }
            }
            if (lead_number) break;                    /* no lower-degree case */
            rp_push(&chain, rp_fn2(SYM_Equal, expr_copy(cf[k]), expr_new_integer(0)));
        }
        rp_list_free(&chain);
    }
    if (fail) ok = false;
    for (int k = 0; cf && k <= n; k++) expr_free(cf[k]);
    free(cf);
    expr_free(den_cond);
    expr_free(plist);
    if (!ok) { rp_list_free(&br); return false; }
    for (size_t i = 0; i < br.n; i++) rp_push(out, br.e[i]);
    free(br.e);
    return true;
}

/* ---- Entry ------------------------------------------------------------------- */

Expr* reduce_real_param_eq(const RForm* F, const Expr* x) {
    if (!F || F->is_true || F->n == 0 || !x || x->type != EXPR_SYMBOL) return NULL;
    if (g_rp_depth >= RP_MAX_DEPTH) return NULL;
    g_rp_depth++;
    RpList out = { NULL, 0, 0 };
    bool ok = true;
    for (int i = 0; i < F->n && ok; i++) {
        if (F->c[i]->is_false) continue;
        ok = rp_conj(F->c[i], x, &out);
    }
    g_rp_depth--;
    if (!ok) { rp_list_free(&out); return NULL; }
    Expr* r = out.n == 0 ? expr_new_symbol(SYM_False)
            : out.n == 1 ? out.e[0]
            : expr_new_function(expr_new_symbol(SYM_Or), out.e, out.n);
    free(out.e);
    return rp_ev(r);
}

void reduce_realparam_init(void) {
    tc_register_unwind_counter(&g_rp_depth);
}
