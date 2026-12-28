/*
 * nsolve_bnp.c -- real solutions of elementary-function systems by interval
 * branch-and-prune with the Krawczyk operator.  See nsolve_bnp.h.
 *
 * Layout
 *   1. machine intervals with outward rounding (Iv)
 *   2. the tape: compilation of the residuals from Expr, interval evaluation
 *      with forward-mode interval AD, and point evaluation with gradient
 *   3. small dense linear algebra (inverse, Newton)
 *   4. the Krawczyk test
 *   5. branch-and-prune, clusters, output
 *
 * Rounding.  Every operation is computed in round-to-nearest and its bounds
 * are moved outward by one ulp (two for libm transcendental functions, whose
 * error is below one ulp on every supported platform).  That is portable C99
 * (nextafter) and costs a factor of the bound's width of a few ulps, which is
 * immaterial at the box widths used.
 *
 * Overflow.  The true value of an elementary function on a finite box is
 * finite away from poles, so a lower bound that overflows to +Inf is clamped
 * to DBL_MAX (and an upper bound -Inf to -DBL_MAX): the enclosure stays valid
 * and still excludes 0.  NaN (Inf - Inf, 0 * Inf) widens to the whole line.
 */
#include "nsolve_bnp.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "core.h"        /* tc_deadline_passed, tc_note_deadline */
#include "eval.h"
#include "expr.h"
#include "funcprog.h"    /* abort_protect_push/pop */
#include "sym_names.h"
#ifdef USE_MPFR
#include <mpfr.h>
#endif

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ------------------------------------------------------------------ */
/*  Bounds                                                            */
/* ------------------------------------------------------------------ */

#define BNP_BOX_BOUND     1e15      /* search region [-B, B]^n                  */
#define BNP_MAX_VARS      10
#define BNP_MAX_NODES     20000
#define BNP_MAX_BOXES     300000    /* boxes processed                          */
#define BNP_MAX_ROOTS     5000      /* beyond this: (likely) infinitely many    */
#define BNP_MAX_CLUSTER_BOXES 20000 /* undecided minimal boxes                  */
#define BNP_MIN_WIDTH     1e-10     /* relative minimal box width               */
#define BNP_RESID_TOL     1e-9      /* cluster acceptance (relative residual)   */

/* ------------------------------------------------------------------ */
/*  1. Machine intervals                                              */
/* ------------------------------------------------------------------ */

/* An interval [lo, hi] with two sign certificates.  `pos` says every value
 * is > 0 and `neg` every value < 0, even when the bound itself is 0: E^x on
 * x <= -746 is [0, 0] in doubles but strictly positive, and E^x + E^y there is
 * no zero -- without the certificate the whole quadrant x, y -> -Infinity could
 * never be excluded (the asymptotic "zero at infinity" of a sum of
 * exponentials).  The certificates are set only by functions of known sign and
 * propagated by the sign rules of + - * / below; any other operation clears
 * them (always sound). */
typedef struct { double lo, hi; bool pos, neg; } Iv;

static const Iv IV_EMPTY = { INFINITY, -INFINITY, false, false };
static const Iv IV_ALL   = { -INFINITY, INFINITY, false, false };

static double dn(double x) { return nextafter(x, -INFINITY); }
static double up(double x) { return nextafter(x, INFINITY); }
static double dn2(double x) { return dn(dn(x)); }
static double up2(double x) { return up(up(x)); }

static bool iv_is_empty(Iv a) { return a.lo > a.hi; }
/* strictly positive / negative, non-negative / non-positive */
static bool sp(Iv a) { return a.pos || a.lo > 0.0; }
static bool sn(Iv a) { return a.neg || a.hi < 0.0; }
static bool nn(Iv a) { return sp(a) || a.lo >= 0.0; }
static bool np(Iv a) { return sn(a) || a.hi <= 0.0; }
static bool iv_has0(Iv a) { return a.lo <= 0.0 && 0.0 <= a.hi && !a.pos && !a.neg; }
static Iv with_sign(Iv r, bool pos, bool neg) {
    r.pos = pos; r.neg = neg;
    if (pos && r.lo < 0.0) r.lo = 0.0;
    if (neg && r.hi > 0.0) r.hi = 0.0;
    return r;
}
static double iv_mid(Iv a) {
    if (a.lo == -INFINITY || a.hi == INFINITY) return 0.0;
    double m = 0.5 * a.lo + 0.5 * a.hi;
    return m;
}
static double iv_wid(Iv a) { return a.hi - a.lo; }

/* Clamp overflowed bounds, widen NaN. */
static Iv iv_norm(double lo, double hi) {
    Iv r = IV_ALL;
    if (isnan(lo) || isnan(hi)) return IV_ALL;
    r.lo = lo == INFINITY ? DBL_MAX : lo;
    r.hi = hi == -INFINITY ? -DBL_MAX : hi;
    return r;
}

static Iv iv_pt(double x) { Iv r = { x, x, false, false }; return r; }
static Iv iv_const(double x) { return iv_norm(dn2(x), up2(x)); }

static Iv iv_add(Iv a, Iv b) {
    if (iv_is_empty(a) || iv_is_empty(b)) return IV_EMPTY;
    Iv r = iv_norm(dn(a.lo + b.lo), up(a.hi + b.hi));
    return with_sign(r, (sp(a) && nn(b)) || (nn(a) && sp(b)), (sn(a) && np(b)) || (np(a) && sn(b)));
}
static Iv iv_neg(Iv a) {
    Iv r = { -a.hi, -a.lo, a.neg, a.pos };
    return iv_is_empty(a) ? IV_EMPTY : r;
}
static Iv iv_sub(Iv a, Iv b) { return iv_add(a, iv_neg(b)); }

/* a * b with 0 * Inf = 0 (the endpoint products of interval multiplication) */
static double mulx(double a, double b) { return (a == 0.0 || b == 0.0) ? 0.0 : a * b; }

static Iv iv_mul(Iv a, Iv b) {
    if (iv_is_empty(a) || iv_is_empty(b)) return IV_EMPTY;
    double p1 = mulx(a.lo, b.lo), p2 = mulx(a.lo, b.hi), p3 = mulx(a.hi, b.lo), p4 = mulx(a.hi, b.hi);
    double lo = fmin(fmin(p1, p2), fmin(p3, p4));
    double hi = fmax(fmax(p1, p2), fmax(p3, p4));
    Iv r = iv_norm(lo == 0.0 ? 0.0 : dn(lo), hi == 0.0 ? 0.0 : up(hi));
    return with_sign(r, (sp(a) && sp(b)) || (sn(a) && sn(b)), (sp(a) && sn(b)) || (sn(a) && sp(b)));
}

static Iv iv_recip(Iv b) {
    if (iv_is_empty(b)) return IV_EMPTY;
    if (sp(b)) return with_sign(iv_norm(b.hi == INFINITY ? 0.0 : dn(1.0 / b.hi), b.lo <= 0.0 ? INFINITY : up(1.0 / b.lo)), true, false);
    if (sn(b)) return with_sign(iv_norm(b.hi >= 0.0 ? -INFINITY : dn(1.0 / b.hi), b.lo == -INFINITY ? 0.0 : up(1.0 / b.lo)), false, true);
    if (iv_has0(b)) {
        if (b.lo == 0.0 && b.hi > 0.0) return iv_norm(dn(1.0 / b.hi), INFINITY);
        if (b.hi == 0.0 && b.lo < 0.0) return iv_norm(-INFINITY, up(1.0 / b.lo));
        return IV_ALL;
    }
    return iv_norm(dn(1.0 / b.hi), up(1.0 / b.lo));
}
static Iv iv_div(Iv a, Iv b) { return iv_mul(a, iv_recip(b)); }

static Iv iv_hull(Iv a, Iv b) {
    if (iv_is_empty(a)) return b;
    if (iv_is_empty(b)) return a;
    Iv r = { fmin(a.lo, b.lo), fmax(a.hi, b.hi), sp(a) && sp(b), sn(a) && sn(b) };
    return r;
}
static Iv iv_meet(Iv a, Iv b) {
    Iv r = { fmax(a.lo, b.lo), fmin(a.hi, b.hi), a.pos || b.pos, a.neg || b.neg };
    return r.lo > r.hi ? IV_EMPTY : r;
}

/* x^k, k a non-negative integer */
static double powk(double x, int k) { return k == 0 ? 1.0 : pow(x, (double)k); }

static Iv iv_powi(Iv a, int k) {
    if (iv_is_empty(a)) return IV_EMPTY;
    if (k == 0) return iv_pt(1.0);
    if (k < 0) return iv_recip(iv_powi(a, -k));
    if (k == 1) return a;
    double pl = powk(a.lo, k), ph = powk(a.hi, k);
    if (k % 2 == 1) return with_sign(iv_norm(dn2(pl), up2(ph)), sp(a), sn(a));
    bool nz = sp(a) || sn(a);                  /* an even power of a nonzero value */
    if (a.lo >= 0.0) return with_sign(iv_norm(dn2(pl), up2(ph)), nz, false);
    if (a.hi <= 0.0) return with_sign(iv_norm(dn2(ph), up2(pl)), nz, false);
    return iv_norm(0.0, up2(fmax(pl, ph)));
}

/* x^c for a real non-integer c: x >= 0 */
static Iv iv_powr(Iv a, double c) {
    if (iv_is_empty(a) || a.hi < 0.0) return IV_EMPTY;
    double lo = a.lo < 0.0 ? 0.0 : a.lo;
    if (c > 0.0) return with_sign(iv_norm(lo == 0.0 ? 0.0 : dn2(pow(lo, c)), up2(pow(a.hi, c))), sp(a), false);
    if (a.hi == 0.0) return IV_EMPTY;
    return with_sign(iv_norm(dn2(pow(a.hi, c)), lo == 0.0 ? INFINITY : up2(pow(lo, c))), true, false);
}

static Iv iv_exp(Iv a) {
    if (iv_is_empty(a)) return IV_EMPTY;
    double lo = dn2(exp(a.lo));
    return with_sign(iv_norm(lo < 0.0 ? 0.0 : lo, up2(exp(a.hi))), true, false);
}
static Iv iv_log(Iv a) {
    if (iv_is_empty(a) || a.hi <= 0.0) return IV_EMPTY;
    return iv_norm(a.lo <= 0.0 ? -INFINITY : dn2(log(a.lo)), up2(log(a.hi)));
}
static Iv iv_sqrt(Iv a) {
    if (iv_is_empty(a) || a.hi < 0.0) return IV_EMPTY;
    double lo = a.lo <= 0.0 ? 0.0 : dn(sqrt(a.lo));
    return with_sign(iv_norm(lo < 0.0 ? 0.0 : lo, up(sqrt(a.hi))), sp(a), false);
}

/* Does [lo, hi] (widened slightly) meet c0 + period Z? */
static bool hits_lattice(Iv a, double c0, double period) {
    double eps = 1e-14 * (1.0 + fmax(fabs(a.lo), fabs(a.hi)));
    double k = ceil((a.lo - eps - c0) / period);
    return c0 + period * k <= a.hi + eps;
}

static bool trig_large(Iv a) {
    return iv_wid(a) >= 2.0 * M_PI || fabs(a.lo) > 1e8 || fabs(a.hi) > 1e8;
}

static Iv iv_sin(Iv a) {
    if (iv_is_empty(a)) return IV_EMPTY;
    if (trig_large(a)) { Iv r = { -1.0, 1.0, false, false }; return r; }
    double s1 = sin(a.lo), s2 = sin(a.hi);
    double lo = dn2(fmin(s1, s2)), hi = up2(fmax(s1, s2));
    if (hits_lattice(a, M_PI / 2, 2 * M_PI)) hi = 1.0;
    if (hits_lattice(a, -M_PI / 2, 2 * M_PI)) lo = -1.0;
    Iv r = { fmax(lo, -1.0), fmin(hi, 1.0), false, false };
    return r;
}
static Iv iv_cos(Iv a) {
    if (iv_is_empty(a)) return IV_EMPTY;
    if (trig_large(a)) { Iv r = { -1.0, 1.0, false, false }; return r; }
    double c1 = cos(a.lo), c2 = cos(a.hi);
    double lo = dn2(fmin(c1, c2)), hi = up2(fmax(c1, c2));
    if (hits_lattice(a, 0.0, 2 * M_PI)) hi = 1.0;
    if (hits_lattice(a, M_PI, 2 * M_PI)) lo = -1.0;
    Iv r = { fmax(lo, -1.0), fmin(hi, 1.0), false, false };
    return r;
}
static Iv iv_tan(Iv a) {
    if (iv_is_empty(a)) return IV_EMPTY;
    if (iv_wid(a) >= M_PI || fabs(a.lo) > 1e8 || fabs(a.hi) > 1e8 || hits_lattice(a, M_PI / 2, M_PI))
        return IV_ALL;
    return iv_norm(dn2(tan(a.lo)), up2(tan(a.hi)));
}
static Iv iv_atan(Iv a) {
    if (iv_is_empty(a)) return IV_EMPTY;
    return with_sign(iv_norm(dn2(atan(a.lo)), up2(atan(a.hi))), sp(a), sn(a));
}
static Iv iv_asin(Iv a) {
    if (iv_is_empty(a) || a.hi < -1.0 || a.lo > 1.0) return IV_EMPTY;
    double lo = fmax(a.lo, -1.0), hi = fmin(a.hi, 1.0);
    return iv_norm(dn2(asin(lo)), up2(asin(hi)));
}
static Iv iv_acos(Iv a) {
    if (iv_is_empty(a) || a.hi < -1.0 || a.lo > 1.0) return IV_EMPTY;
    double lo = fmax(a.lo, -1.0), hi = fmin(a.hi, 1.0);
    return iv_norm(dn2(acos(hi)), up2(acos(lo)));
}
static Iv iv_sinh(Iv a) {
    if (iv_is_empty(a)) return IV_EMPTY;
    return with_sign(iv_norm(dn2(sinh(a.lo)), up2(sinh(a.hi))), sp(a), sn(a));
}
static Iv iv_cosh(Iv a) {
    if (iv_is_empty(a)) return IV_EMPTY;
    double c1 = cosh(a.lo), c2 = cosh(a.hi);
    double hi = up2(fmax(c1, c2));
    double lo = iv_has0(a) ? 1.0 : dn2(fmin(c1, c2));
    return with_sign(iv_norm(lo < 1.0 ? 1.0 : lo, hi), true, false);
}
static Iv iv_tanh(Iv a) {
    if (iv_is_empty(a)) return IV_EMPTY;
    Iv r = iv_norm(dn2(tanh(a.lo)), up2(tanh(a.hi)));
    r.lo = fmax(r.lo, -1.0); r.hi = fmin(r.hi, 1.0);
    return with_sign(r, sp(a), sn(a));
}
static Iv iv_abs(Iv a) {
    if (iv_is_empty(a)) return IV_EMPTY;
    if (a.lo >= 0.0) return a;
    if (a.hi <= 0.0) return iv_neg(a);
    Iv r = { 0.0, fmax(-a.lo, a.hi), sp(a) || sn(a), false };
    return r;
}
/* sign(x) as the derivative of Abs */
static Iv iv_sign(Iv a) {
    if (a.lo > 0.0) return iv_pt(1.0);
    if (a.hi < 0.0) return iv_pt(-1.0);
    Iv r = { -1.0, 1.0, false, false };
    return r;
}

/* ------------------------------------------------------------------ */
/*  2. The tape                                                       */
/* ------------------------------------------------------------------ */

typedef enum {
    OP_CONST, OP_VAR, OP_ADD, OP_SUB, OP_MUL, OP_DIV, OP_NEG,
    OP_POWI, OP_POWR, OP_EXP, OP_LOG, OP_SQRT,
    OP_SIN, OP_COS, OP_TAN, OP_ATAN, OP_ASIN, OP_ACOS,
    OP_SINH, OP_COSH, OP_TANH, OP_ABS
} Op;

typedef struct {
    Op     op;
    int    a, b;        /* operand nodes */
    int    k;           /* OP_VAR: variable; OP_POWI: exponent */
    double c;           /* OP_CONST: value; OP_POWR: exponent */
    Iv     cv;          /* OP_CONST: enclosure */
} Node;

typedef struct {
    Node*  nd;
    int    nn, cap;
    int*   out;         /* output node per residual */
    int    m, n;
    /* compilation */
    Expr* const* vars;
    const Expr** key;   /* CSE: compiled subexpression (borrowed) */
    uint64_t* kh;
    int*   knode;
    int    nk, kcap;
    bool   fail;
} Tape;

static int tp_push(Tape* T, Op op, int a, int b, int k, double c) {
    if (T->nn >= BNP_MAX_NODES) { T->fail = true; return 0; }
    if (T->nn == T->cap) {
        T->cap = T->cap ? 2 * T->cap : 64;
        T->nd = realloc(T->nd, (size_t)T->cap * sizeof(Node));
    }
    Node* x = &T->nd[T->nn];
    x->op = op; x->a = a; x->b = b; x->k = k; x->c = c;
    x->cv = op == OP_CONST ? iv_const(c) : IV_ALL;
    return T->nn++;
}

static int tp_const(Tape* T, double c) {
    if (!isfinite(c)) { T->fail = true; return 0; }
    return tp_push(T, OP_CONST, -1, -1, 0, c);
}

static int tp_var_index(const Tape* T, const Expr* e) {
    for (int i = 0; i < T->n; i++) if (expr_eq(T->vars[i], (Expr*)e)) return i;
    return -1;
}

static bool tp_free_of_vars(const Tape* T, const Expr* e) {
    if (tp_var_index(T, e) >= 0) return false;
    if (e->type != EXPR_FUNCTION) return true;
    if (!tp_free_of_vars(T, e->data.function.head)) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!tp_free_of_vars(T, e->data.function.args[i])) return false;
    return true;
}

/* The machine value of a variable-free real expression; false otherwise. */
static bool tp_numeric_value(const Expr* e, double* v) {
    if (e->type == EXPR_INTEGER) { *v = (double)e->data.integer; return true; }
    if (e->type == EXPR_REAL) { *v = e->data.real; return isfinite(*v); }
    Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_N), (Expr*[]){ expr_copy((Expr*)e) }, 1));
    bool ok = false;
    if (r) {
        if (r->type == EXPR_REAL) { *v = r->data.real; ok = true; }
        else if (r->type == EXPR_INTEGER) { *v = (double)r->data.integer; ok = true; }
#ifdef USE_MPFR
        else if (r->type == EXPR_MPFR) { *v = mpfr_get_d(r->data.mpfr, MPFR_RNDN); ok = true; }
#endif
        expr_free(r);
    }
    return ok && isfinite(*v);
}

static int tp_compile(Tape* T, const Expr* e);

static int tp_unary(Tape* T, Op op, const Expr* a) {
    int x = tp_compile(T, a);
    return tp_push(T, op, x, -1, 0, 0.0);
}

static int tp_recip_of(Tape* T, Op op, const Expr* a) {   /* 1/op(a) */
    int x = tp_unary(T, op, a);
    return tp_push(T, OP_DIV, tp_const(T, 1.0), x, 0, 0.0);
}

static int tp_compile_uncached(Tape* T, const Expr* e) {
    int vi = tp_var_index(T, e);
    if (vi >= 0) return tp_push(T, OP_VAR, -1, -1, vi, 0.0);
    if (tp_free_of_vars(T, e)) {
        double v;
        if (!tp_numeric_value(e, &v)) { T->fail = true; return 0; }
        return tp_const(T, v);
    }
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) { T->fail = true; return 0; }
    const char* h = e->data.function.head->data.symbol.name;
    size_t na = e->data.function.arg_count;
    Expr* const* a = e->data.function.args;
    if (h == SYM_Plus || h == SYM_Times) {
        if (na == 0) { T->fail = true; return 0; }
        int acc = tp_compile(T, a[0]);
        for (size_t i = 1; i < na && !T->fail; i++) {
            /* Times[-1, x] reads as a negation */
            int x = tp_compile(T, a[i]);
            acc = tp_push(T, h == SYM_Plus ? OP_ADD : OP_MUL, acc, x, 0, 0.0);
        }
        return acc;
    }
    if (h == SYM_Power && na == 2) {
        const Expr* b = a[0];
        const Expr* x = a[1];
        if (b->type == EXPR_SYMBOL && b->data.symbol.name == SYM_E) return tp_unary(T, OP_EXP, x);
        if (tp_free_of_vars(T, x)) {
            if (x->type == EXPR_INTEGER && x->data.integer >= -100000 && x->data.integer <= 100000) {
                int bb = tp_compile(T, b);
                return tp_push(T, OP_POWI, bb, -1, (int)x->data.integer, 0.0);
            }
            double c;
            if (!tp_numeric_value(x, &c)) { T->fail = true; return 0; }
            int bb = tp_compile(T, b);
            if (c == floor(c) && fabs(c) <= 100000) return tp_push(T, OP_POWI, bb, -1, (int)c, 0.0);
            if (c == 0.5) return tp_push(T, OP_SQRT, bb, -1, 0, 0.0);
            return tp_push(T, OP_POWR, bb, -1, 0, c);
        }
        /* b^x = E^(x Log[b]), b > 0 */
        int lb = tp_unary(T, OP_LOG, b);
        int xx = tp_compile(T, x);
        return tp_push(T, OP_EXP, tp_push(T, OP_MUL, xx, lb, 0, 0.0), -1, 0, 0.0);
    }
    if (na == 1) {
        if (h == SYM_Log) return tp_unary(T, OP_LOG, a[0]);
        if (h == SYM_Exp) return tp_unary(T, OP_EXP, a[0]);
        if (h == SYM_Sqrt) return tp_unary(T, OP_SQRT, a[0]);
        if (h == SYM_Sin) return tp_unary(T, OP_SIN, a[0]);
        if (h == SYM_Cos) return tp_unary(T, OP_COS, a[0]);
        if (h == SYM_Tan) return tp_unary(T, OP_TAN, a[0]);
        if (h == SYM_Cot) return tp_recip_of(T, OP_TAN, a[0]);
        if (h == SYM_Sec) return tp_recip_of(T, OP_COS, a[0]);
        if (h == SYM_Csc) return tp_recip_of(T, OP_SIN, a[0]);
        if (h == SYM_ArcTan) return tp_unary(T, OP_ATAN, a[0]);
        if (h == SYM_ArcSin) return tp_unary(T, OP_ASIN, a[0]);
        if (h == SYM_ArcCos) return tp_unary(T, OP_ACOS, a[0]);
        if (h == SYM_Sinh) return tp_unary(T, OP_SINH, a[0]);
        if (h == SYM_Cosh) return tp_unary(T, OP_COSH, a[0]);
        if (h == SYM_Tanh) return tp_unary(T, OP_TANH, a[0]);
        if (h == SYM_Coth) return tp_recip_of(T, OP_TANH, a[0]);
        if (h == SYM_Sech) return tp_recip_of(T, OP_COSH, a[0]);
        if (h == SYM_Csch) return tp_recip_of(T, OP_SINH, a[0]);
        if (h == SYM_Abs) return tp_unary(T, OP_ABS, a[0]);
    }
    if (h == SYM_Log && na == 2) {                       /* Log[b, x] = Log[x]/Log[b] */
        int lx = tp_unary(T, OP_LOG, a[1]);
        int lb = tp_unary(T, OP_LOG, a[0]);
        return tp_push(T, OP_DIV, lx, lb, 0, 0.0);
    }
    T->fail = true;
    return 0;
}

static int tp_compile(Tape* T, const Expr* e) {
    if (T->fail) return 0;
    uint64_t h = expr_hash(e);
    for (int i = 0; i < T->nk; i++)
        if (T->kh[i] == h && expr_eq((Expr*)T->key[i], (Expr*)e)) return T->knode[i];
    int r = tp_compile_uncached(T, e);
    if (T->fail) return 0;
    if (T->nk == T->kcap) {
        T->kcap = T->kcap ? 2 * T->kcap : 64;
        T->key = realloc(T->key, (size_t)T->kcap * sizeof(Expr*));
        T->kh = realloc(T->kh, (size_t)T->kcap * sizeof(uint64_t));
        T->knode = realloc(T->knode, (size_t)T->kcap * sizeof(int));
    }
    T->key[T->nk] = e; T->kh[T->nk] = h; T->knode[T->nk] = r; T->nk++;
    return r;
}

static void tp_free(Tape* T) {
    free(T->nd); free(T->out); free(T->key); free(T->kh); free(T->knode);
}

/* Interval evaluation over `box`, with the gradient when `g` is non-NULL.
 * v[nn], g[nn * n] are scratch arrays. */
static void tp_eval_iv(const Tape* T, const Iv* box, Iv* v, Iv* g) {
    int n = T->n;
    for (int i = 0; i < T->nn; i++) {
        const Node* x = &T->nd[i];
        Iv A = x->a >= 0 ? v[x->a] : IV_EMPTY;
        Iv B = x->b >= 0 ? v[x->b] : IV_EMPTY;
        Iv* gi = g ? g + (size_t)i * n : NULL;
        Iv* ga = (g && x->a >= 0) ? g + (size_t)x->a * n : NULL;
        Iv* gb = (g && x->b >= 0) ? g + (size_t)x->b * n : NULL;
        Iv r, d = IV_EMPTY;       /* d: derivative of a unary op w.r.t. its operand */
        bool unary = true;
        switch (x->op) {
        case OP_CONST:
            r = x->cv; unary = false;
            if (gi) for (int j = 0; j < n; j++) gi[j] = iv_pt(0.0);
            break;
        case OP_VAR:
            r = box[x->k]; unary = false;
            if (gi) for (int j = 0; j < n; j++) gi[j] = iv_pt(j == x->k ? 1.0 : 0.0);
            break;
        case OP_ADD:
            r = iv_add(A, B); unary = false;
            if (gi) for (int j = 0; j < n; j++) gi[j] = iv_add(ga[j], gb[j]);
            break;
        case OP_SUB:
            r = iv_sub(A, B); unary = false;
            if (gi) for (int j = 0; j < n; j++) gi[j] = iv_sub(ga[j], gb[j]);
            break;
        case OP_MUL:
            r = iv_mul(A, B); unary = false;
            if (gi) for (int j = 0; j < n; j++) gi[j] = iv_add(iv_mul(A, gb[j]), iv_mul(B, ga[j]));
            break;
        case OP_DIV:
            r = iv_div(A, B); unary = false;
            if (gi) {
                Iv rb = iv_recip(B);
                for (int j = 0; j < n; j++) gi[j] = iv_mul(iv_sub(ga[j], iv_mul(r, gb[j])), rb);
            }
            break;
        case OP_NEG: r = iv_neg(A); d = iv_pt(-1.0); break;
        case OP_POWI:
            r = iv_powi(A, x->k);
            if (gi) d = x->k == 0 ? iv_pt(0.0) : iv_mul(iv_pt((double)x->k), iv_powi(A, x->k - 1));
            break;
        case OP_POWR: {
            Iv Ac = A.lo < 0.0 ? iv_meet(A, (Iv){ 0.0, INFINITY, false, false }) : A;
            r = iv_powr(A, x->c);
            if (gi) d = iv_mul(iv_const(x->c), iv_powr(Ac, x->c - 1.0));
            break;
        }
        case OP_EXP: r = iv_exp(A); d = r; break;
        case OP_LOG: {
            r = iv_log(A);
            if (gi) d = iv_recip(iv_meet(A, (Iv){ 0.0, INFINITY, false, false }));
            break;
        }
        case OP_SQRT:
            r = iv_sqrt(A);
            if (gi) d = iv_recip(iv_mul(iv_pt(2.0), r));
            break;
        case OP_SIN: r = iv_sin(A); if (gi) d = iv_cos(A); break;
        case OP_COS: r = iv_cos(A); if (gi) d = iv_neg(iv_sin(A)); break;
        case OP_TAN: r = iv_tan(A); if (gi) d = iv_add(iv_pt(1.0), iv_powi(r, 2)); break;
        case OP_ATAN: r = iv_atan(A); if (gi) d = iv_recip(iv_add(iv_pt(1.0), iv_powi(A, 2))); break;
        case OP_ASIN: case OP_ACOS: {
            r = x->op == OP_ASIN ? iv_asin(A) : iv_acos(A);
            if (gi) {
                Iv Ac = iv_meet(A, (Iv){ -1.0, 1.0, false, false });
                d = iv_recip(iv_sqrt(iv_sub(iv_pt(1.0), iv_powi(Ac, 2))));
                if (x->op == OP_ACOS) d = iv_neg(d);
            }
            break;
        }
        case OP_SINH: r = iv_sinh(A); if (gi) d = iv_cosh(A); break;
        case OP_COSH: r = iv_cosh(A); if (gi) d = iv_sinh(A); break;
        case OP_TANH: r = iv_tanh(A); if (gi) d = iv_sub(iv_pt(1.0), iv_powi(r, 2)); break;
        case OP_ABS: r = iv_abs(A); if (gi) d = iv_sign(A); break;
        default: r = IV_ALL; break;
        }
        v[i] = r;
        if (gi && unary) for (int j = 0; j < n; j++) gi[j] = iv_mul(d, ga[j]);
    }
}

/* Point evaluation with gradient (doubles).  False on a non-finite value. */
static bool tp_eval_pt(const Tape* T, const double* xv, double* v, double* g) {
    int n = T->n;
    for (int i = 0; i < T->nn; i++) {
        const Node* x = &T->nd[i];
        double A = x->a >= 0 ? v[x->a] : 0.0;
        double B = x->b >= 0 ? v[x->b] : 0.0;
        double* gi = g + (size_t)i * n;
        const double* ga = x->a >= 0 ? g + (size_t)x->a * n : NULL;
        const double* gb = x->b >= 0 ? g + (size_t)x->b * n : NULL;
        double r = 0.0, d = 0.0;
        bool unary = true;
        switch (x->op) {
        case OP_CONST: r = x->c; unary = false; for (int j = 0; j < n; j++) gi[j] = 0.0; break;
        case OP_VAR: r = xv[x->k]; unary = false; for (int j = 0; j < n; j++) gi[j] = j == x->k ? 1.0 : 0.0; break;
        case OP_ADD: r = A + B; unary = false; for (int j = 0; j < n; j++) gi[j] = ga[j] + gb[j]; break;
        case OP_SUB: r = A - B; unary = false; for (int j = 0; j < n; j++) gi[j] = ga[j] - gb[j]; break;
        case OP_MUL: r = A * B; unary = false; for (int j = 0; j < n; j++) gi[j] = A * gb[j] + B * ga[j]; break;
        case OP_DIV: r = A / B; unary = false; for (int j = 0; j < n; j++) gi[j] = (ga[j] - r * gb[j]) / B; break;
        case OP_NEG: r = -A; d = -1.0; break;
        case OP_POWI: r = x->k == 0 ? 1.0 : pow(A, (double)x->k); d = x->k == 0 ? 0.0 : x->k * pow(A, (double)(x->k - 1)); break;
        case OP_POWR: r = pow(A, x->c); d = x->c * pow(A, x->c - 1.0); break;
        case OP_EXP: r = exp(A); d = r; break;
        case OP_LOG: r = log(A); d = 1.0 / A; break;
        case OP_SQRT: r = sqrt(A); d = 0.5 / r; break;
        case OP_SIN: r = sin(A); d = cos(A); break;
        case OP_COS: r = cos(A); d = -sin(A); break;
        case OP_TAN: r = tan(A); d = 1.0 + r * r; break;
        case OP_ATAN: r = atan(A); d = 1.0 / (1.0 + A * A); break;
        case OP_ASIN: r = asin(A); d = 1.0 / sqrt(1.0 - A * A); break;
        case OP_ACOS: r = acos(A); d = -1.0 / sqrt(1.0 - A * A); break;
        case OP_SINH: r = sinh(A); d = cosh(A); break;
        case OP_COSH: r = cosh(A); d = sinh(A); break;
        case OP_TANH: r = tanh(A); d = 1.0 - r * r; break;
        case OP_ABS: r = fabs(A); d = A > 0 ? 1.0 : A < 0 ? -1.0 : 0.0; break;
        default: return false;
        }
        v[i] = r;
        if (unary) for (int j = 0; j < n; j++) gi[j] = d * ga[j];
    }
    for (int i = 0; i < T->m; i++) {
        if (!isfinite(v[T->out[i]])) return false;
        for (int j = 0; j < n; j++) if (!isfinite(g[(size_t)T->out[i] * n + j])) return false;
    }
    return true;
}

/* f'(A) of a unary node with operand value A and value r = f(A). */
static double unary_deriv(const Node* x, double A, double r) {
    switch (x->op) {
    case OP_NEG: return -1.0;
    case OP_POWI: return x->k == 0 ? 0.0 : x->k * pow(A, (double)(x->k - 1));
    case OP_POWR: return x->c * pow(A, x->c - 1.0);
    case OP_EXP: return r;
    case OP_LOG: return 1.0 / A;
    case OP_SQRT: return 0.5 / r;
    case OP_SIN: return cos(A);
    case OP_COS: return -sin(A);
    case OP_TAN: return 1.0 + r * r;
    case OP_ATAN: return 1.0 / (1.0 + A * A);
    case OP_ASIN: return 1.0 / sqrt(1.0 - A * A);
    case OP_ACOS: return -1.0 / sqrt(1.0 - A * A);
    case OP_SINH: return cosh(A);
    case OP_COSH: return sinh(A);
    case OP_TANH: return 1.0 - r * r;
    case OP_ABS: return A > 0 ? 1.0 : A < 0 ? -1.0 : 0.0;
    default: return 0.0;
    }
}

/* The running-error magnitude of each output at the point x (after a
 * successful tp_eval_pt into v): the first-order bound on how roundoff in the
 * operands propagates (Higham, Accuracy and Stability, sec. 3.3).  A sum or
 * difference has the sum of its operands' magnitudes, a product the product,
 * a quotient m(a)/|b| + |a/b| m(b)/|b|, and a unary f the value |f(a)| plus
 * |f'(a)| m(a).  A computed |f_i| below a small multiple of eps * mag_i is a
 * zero within the roundoff of the expression's own terms, whatever its scale
 * (E^x - 10^100 y at its root: |f| ~ 1e84, mag ~ 1e100). */
static void tp_eval_mag(const Tape* T, const double* xv, const double* v,
                        double* mg, double* mag_out) {
    for (int i = 0; i < T->nn; i++) {
        const Node* x = &T->nd[i];
        double ma = x->a >= 0 ? mg[x->a] : 0.0, mb = x->b >= 0 ? mg[x->b] : 0.0;
        double A = x->a >= 0 ? v[x->a] : 0.0, B = x->b >= 0 ? v[x->b] : 0.0;
        double r;
        switch (x->op) {
        case OP_CONST: r = fabs(x->c); break;
        case OP_VAR: r = fabs(xv[x->k]); break;
        case OP_ADD: case OP_SUB: r = ma + mb; break;
        case OP_MUL: r = ma * mb; break;
        case OP_DIV: r = (ma + fabs(v[i]) * mb) / fabs(B); break;
        default: r = fabs(v[i]) + fabs(unary_deriv(x, A, v[i])) * ma; break;
        }
        mg[i] = isnan(r) ? INFINITY : r;
    }
    for (int i = 0; i < T->m; i++) mag_out[i] = mg[T->out[i]];
}

/* ------------------------------------------------------------------ */
/*  3. Dense linear algebra                                           */
/* ------------------------------------------------------------------ */

/* Inverse of the n x n matrix A (row-major) into Y; false when singular.
 * Rows are equilibrated first (D A with D = diag(1/max_j |A_ij|), so
 * A^-1 = (D A)^-1 D): the singularity test then reads each row on its own
 * scale -- the Jacobian of E^x - 10^100 y beside y - 1 has rows of size 1e100
 * and 1, and is perfectly conditioned once scaled. */
static bool mat_inverse(const double* A, double* Y, int n) {
    double M[BNP_MAX_VARS * 2 * BNP_MAX_VARS], d[BNP_MAX_VARS];
    int w = 2 * n;
    for (int i = 0; i < n; i++) {
        double r = 0.0;
        for (int j = 0; j < n; j++) r = fmax(r, fabs(A[i * n + j]));
        if (!(r > 0.0) || !isfinite(r)) return false;
        d[i] = 1.0 / r;
    }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < w; j++)
            M[i * w + j] = j < n ? A[i * n + j] * d[i] : (j - n == i ? 1.0 : 0.0);
    for (int c = 0; c < n; c++) {
        int p = c;
        for (int i = c + 1; i < n; i++) if (fabs(M[i * w + c]) > fabs(M[p * w + c])) p = i;
        if (fabs(M[p * w + c]) <= 1e-13) return false;
        if (p != c) for (int j = 0; j < w; j++) { double t = M[c * w + j]; M[c * w + j] = M[p * w + j]; M[p * w + j] = t; }
        double piv = M[c * w + c];
        for (int j = 0; j < w; j++) M[c * w + j] /= piv;
        for (int i = 0; i < n; i++) {
            if (i == c || M[i * w + c] == 0.0) continue;
            double f = M[i * w + c];
            for (int j = 0; j < w; j++) M[i * w + j] -= f * M[c * w + j];
        }
    }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            Y[i * n + j] = M[i * w + n + j] * d[j];
            if (!isfinite(Y[i * n + j])) return false;
        }
    return true;
}

typedef struct {
    const Tape* T;
    int   n, m;
    int*  rows;            /* the square subset of equations (n of m) */
    Iv*   v; Iv* g;        /* interval scratch */
    double* pv; double* pg;/* point scratch */
    double* mg;            /* magnitude scratch */
} Ctx;

/* max_i |f_i(x)| over all m equations; Inf when undefined. */
static double resid_max(Ctx* C, const double* x) {
    if (!tp_eval_pt(C->T, x, C->pv, C->pg)) return INFINITY;
    double r = 0.0;
    for (int i = 0; i < C->m; i++) r = fmax(r, fabs(C->pv[C->T->out[i]]));
    return r;
}

/* max_i |f_i(x)| / mag_i(x): the residual relative to the roundoff scale of
 * each equation's own terms; Inf when undefined. */
static double resid_rel(Ctx* C, const double* x) {
    if (!tp_eval_pt(C->T, x, C->pv, C->pg)) return INFINITY;
    double mag[64];
    tp_eval_mag(C->T, x, C->pv, C->mg, mag);
    double r = 0.0;
    for (int i = 0; i < C->m && i < 64; i++) {
        double f = fabs(C->pv[C->T->out[i]]);
        if (f == 0.0) continue;
        r = fmax(r, mag[i] > 0.0 ? f / mag[i] : INFINITY);
    }
    return r;
}

/* Choose n rows of the m x n Jacobian (point, row-major J[m*n]) by greedy
 * row pivoting: the best-conditioned square subset for Newton / Krawczyk. */
static void pick_rows(const double* J, int m, int n, int* rows) {
    if (m == n) { for (int i = 0; i < n; i++) rows[i] = i; return; }
    double W[64 * BNP_MAX_VARS];
    int mm = m < 64 ? m : 64;
    memcpy(W, J, (size_t)mm * n * sizeof(double));
    bool used[64] = { false };
    for (int c = 0; c < n; c++) {
        int p = -1; double best = -1.0;
        for (int i = 0; i < mm; i++)
            if (!used[i] && fabs(W[i * n + c]) > best) { best = fabs(W[i * n + c]); p = i; }
        if (p < 0) p = c;
        used[p] = true; rows[c] = p;
        if (W[p * n + c] != 0.0)
            for (int i = 0; i < mm; i++) {
                if (used[i]) continue;
                double f = W[i * n + c] / W[p * n + c];
                for (int j = 0; j < n; j++) W[i * n + j] -= f * W[p * n + j];
            }
    }
}

/* Newton (with backtracking) from x, in place.  True when it converged. */
static bool newton(Ctx* C, double* x) {
    int n = C->n;
    double J[BNP_MAX_VARS * BNP_MAX_VARS], Jm[64 * BNP_MAX_VARS], Y[BNP_MAX_VARS * BNP_MAX_VARS];
    double F[BNP_MAX_VARS], step[BNP_MAX_VARS], xt[BNP_MAX_VARS];
    double r = resid_max(C, x);
    if (!isfinite(r)) return false;
    for (int it = 0; it < 60; it++) {
        if (!tp_eval_pt(C->T, x, C->pv, C->pg)) return false;
        int mm = C->m < 64 ? C->m : 64;
        for (int i = 0; i < mm; i++)
            for (int j = 0; j < n; j++) Jm[i * n + j] = C->pg[(size_t)C->T->out[i] * n + j];
        int rows[BNP_MAX_VARS];
        pick_rows(Jm, mm, n, rows);
        for (int i = 0; i < n; i++) {
            F[i] = C->pv[C->T->out[rows[i]]];
            for (int j = 0; j < n; j++) J[i * n + j] = Jm[rows[i] * n + j];
        }
        double smax = 0.0;
        if (mat_inverse(J, Y, n)) {
            for (int i = 0; i < n; i++) {
                step[i] = 0.0;
                for (int j = 0; j < n; j++) step[i] += Y[i * n + j] * F[j];
            }
        } else {
            /* singular Jacobian (a multiple root): Levenberg-Marquardt step
             * (J^T J + lambda I)^-1 J^T F, which still converges to it */
            double N[BNP_MAX_VARS * BNP_MAX_VARS], g[BNP_MAX_VARS], tr = 0.0;
            for (int a = 0; a < n; a++) {
                g[a] = 0.0;
                for (int i = 0; i < n; i++) g[a] += J[i * n + a] * F[i];
                for (int b = 0; b < n; b++) {
                    double t = 0.0;
                    for (int i = 0; i < n; i++) t += J[i * n + a] * J[i * n + b];
                    N[a * n + b] = t;
                }
                tr += N[a * n + a];
            }
            if (!(tr > 0.0)) return r == 0.0;
            for (int a = 0; a < n; a++) N[a * n + a] += 1e-12 * tr / n;
            if (!mat_inverse(N, Y, n)) return r == 0.0;
            for (int i = 0; i < n; i++) {
                step[i] = 0.0;
                for (int j = 0; j < n; j++) step[i] += Y[i * n + j] * g[j];
            }
        }
        for (int i = 0; i < n; i++) smax = fmax(smax, fabs(step[i]) / (1.0 + fabs(x[i])));
        double t = 1.0, rt = INFINITY;
        for (int bt = 0; bt < 30; bt++) {
            for (int i = 0; i < n; i++) xt[i] = x[i] - t * step[i];
            rt = resid_max(C, xt);
            if (rt <= r || rt == 0.0) break;
            t *= 0.5;
        }
        if (!(rt <= r)) return smax < 1e-14;
        memcpy(x, xt, (size_t)n * sizeof(double));
        r = rt;
        if (r == 0.0 || smax * t < 4e-16) return true;
    }
    return true;
}

/* ------------------------------------------------------------------ */
/*  4. Krawczyk                                                       */
/* ------------------------------------------------------------------ */

typedef enum { KR_NONE, KR_UNIQUE, KR_EMPTY, KR_PRUNED } KrResult;

/* With the box's interval Jacobian already in C->g (value pass done),
 * compute K(X) into K.  Rows C->rows. */
static KrResult krawczyk(Ctx* C, const Iv* X, Iv* K) {
    int n = C->n;
    const Tape* T = C->T;
    double mid[BNP_MAX_VARS] = { 0 }, A[BNP_MAX_VARS * BNP_MAX_VARS] = { 0 }, Y[BNP_MAX_VARS * BNP_MAX_VARS];
    Iv JX[BNP_MAX_VARS * BNP_MAX_VARS], Fm[BNP_MAX_VARS], Xc[BNP_MAX_VARS];
    for (int i = 0; i < n; i++) {
        mid[i] = iv_mid(X[i]);
        for (int j = 0; j < n; j++) {
            Iv d = C->g[(size_t)T->out[C->rows[i]] * n + j];
            if (iv_is_empty(d) || !isfinite(d.lo) || !isfinite(d.hi)) return KR_NONE;
            JX[i * n + j] = d;
            A[i * n + j] = iv_mid(d);
        }
    }
    if (!mat_inverse(A, Y, n)) return KR_NONE;
    /* F(m), rigorously: an interval evaluation at the point box */
    Iv Pm[BNP_MAX_VARS] = { { 0.0, 0.0, false, false } };
    for (int j = 0; j < n; j++) Pm[j] = iv_pt(mid[j]);
    tp_eval_iv(T, Pm, C->v, NULL);
    for (int i = 0; i < n; i++) {
        Fm[i] = C->v[T->out[C->rows[i]]];
        if (iv_is_empty(Fm[i]) || !isfinite(Fm[i].lo) || !isfinite(Fm[i].hi)) return KR_NONE;
    }
    for (int j = 0; j < n; j++) Xc[j] = iv_sub(X[j], iv_pt(mid[j]));
    bool inside = true;
    for (int i = 0; i < n; i++) {
        Iv k = iv_pt(mid[i]);
        for (int j = 0; j < n; j++) k = iv_sub(k, iv_mul(iv_pt(Y[i * n + j]), Fm[j]));
        for (int j = 0; j < n; j++) {
            Iv mij = iv_pt(i == j ? 1.0 : 0.0);
            for (int l = 0; l < n; l++) mij = iv_sub(mij, iv_mul(iv_pt(Y[i * n + l]), JX[l * n + j]));
            k = iv_add(k, iv_mul(mij, Xc[j]));
        }
        K[i] = k;
        if (!(k.lo > X[i].lo && k.hi < X[i].hi)) inside = false;
    }
    if (inside) return KR_UNIQUE;
    for (int i = 0; i < n; i++) {
        Iv q = iv_meet(K[i], X[i]);
        if (iv_is_empty(q)) return KR_EMPTY;
        K[i] = q;
    }
    return KR_PRUNED;
}

/* ------------------------------------------------------------------ */
/*  5. Branch-and-prune                                               */
/* ------------------------------------------------------------------ */

typedef struct { double* x; int n, cap, dim; } PtList;

static void pt_push(PtList* L, const double* x) {
    if (L->n == L->cap) {
        L->cap = L->cap ? 2 * L->cap : 16;
        L->x = realloc(L->x, (size_t)L->cap * L->dim * sizeof(double));
    }
    memcpy(L->x + (size_t)L->n * L->dim, x, (size_t)L->dim * sizeof(double));
    L->n++;
}

static bool pt_close(const double* a, const double* b, int n) {
    for (int i = 0; i < n; i++)
        if (fabs(a[i] - b[i]) > 1e-8 * (1.0 + fmax(fabs(a[i]), fabs(b[i])))) return false;
    return true;
}

/* Record root x unless already known.  False when the root cap is passed. */
static bool add_root(PtList* R, const double* x, long cap) {
    for (int i = 0; i < R->n; i++) if (pt_close(R->x + (size_t)i * R->dim, x, R->dim)) return true;
    pt_push(R, x);
    return R->n <= cap;
}

/* asinh-scale bisection point of [lo, hi] */
static double split_point(Iv a) {
    double s = sinh(0.5 * (asinh(a.lo) + asinh(a.hi)));
    if (!(s > a.lo && s < a.hi)) s = iv_mid(a);
    return s;
}

static bool box_minimal(const Iv* X, int n) {
    for (int i = 0; i < n; i++)
        if (iv_wid(X[i]) > BNP_MIN_WIDTH * (1.0 + fabs(iv_mid(X[i])))) return false;
    return true;
}

/* Exclusion: is 0 outside some f_i's enclosure (natural extension met with
 * the mean-value form)?  Uses the value/gradient pass in C->v, C->g; scratch
 * pass at the midpoint goes to `pv`. */
static bool excluded(Ctx* C, const Iv* X, Iv* mvscratch) {
    const Tape* T = C->T;
    int n = C->n;
    for (int i = 0; i < C->m; i++) {
        Iv f = C->v[T->out[i]];
        if (iv_is_empty(f) || !iv_has0(f)) return true;
    }
    /* mean-value form: F(m) + J(X) (X - m) */
    double mid[BNP_MAX_VARS];
    Iv Pm[BNP_MAX_VARS];
    for (int j = 0; j < n; j++) { mid[j] = iv_mid(X[j]); Pm[j] = iv_pt(mid[j]); }
    tp_eval_iv(T, Pm, mvscratch, NULL);
    for (int i = 0; i < C->m; i++) {
        Iv f = mvscratch[T->out[i]];
        if (iv_is_empty(f)) continue;          /* midpoint off the domain: no information */
        for (int j = 0; j < n; j++)
            f = iv_add(f, iv_mul(C->g[(size_t)T->out[i] * n + j], iv_sub(X[j], iv_pt(mid[j]))));
        if (!iv_has0(f)) return true;
    }
    return false;
}

typedef struct { Iv* b; size_t n, cap; int dim; } BoxStack;

static void bs_push(BoxStack* S, const Iv* X) {
    if (S->n == S->cap) {
        S->cap = S->cap ? 2 * S->cap : 256;
        S->b = realloc(S->b, S->cap * (size_t)S->dim * sizeof(Iv));
    }
    memcpy(S->b + S->n * (size_t)S->dim, X, (size_t)S->dim * sizeof(Iv));
    S->n++;
}

static int cmp_dim;
static int pt_cmp(const void* a, const void* b) {
    const double* x = a; const double* y = b;
    for (int i = 0; i < cmp_dim; i++) if (x[i] != y[i]) return x[i] < y[i] ? -1 : 1;
    return 0;
}

/* Epsilon-inflation (Rump): from a small undecided box X, Newton from its
 * midpoint, and the Krawczyk test on the hull of X and a ball around the
 * Newton point.  A root on a face of every box that holds it (a bisection
 * plane through the root) is never interior to one of them; the inflated box
 * holds it in its interior.  True with the root in x when the inflated box
 * holds exactly one root and contains X (X is then resolved).
 *
 * When the test fails, *attracted says whether Newton from the box settled
 * nearby on a zero within roundoff.  That is a singular root (a multiple root,
 * or the cusp-like (0, 0) of Sin[x] == y, Sin[y] == x, where the Jacobian is
 * singular and no box around the root can be proven): the box goes to the
 * cluster stage instead of being subdivided to the minimal width, which near
 * such a root costs (eps^(1/3) / 1e-10)^n boxes. */
static bool try_inflation(Ctx* C, const Iv* X, double* x, bool* attracted) {
    int n = C->n;
    Iv Y[BNP_MAX_VARS], K[BNP_MAX_VARS];
    *attracted = false;
    for (int j = 0; j < n; j++) x[j] = iv_mid(X[j]);
    if (!newton(C, x)) return false;
    /* attracted: Newton from the box settles close by on a zero within
     * roundoff -- the signature of a singular root when inflation fails */
    {
        bool near = true;
        for (int j = 0; j < n; j++)
            if (fabs(x[j] - iv_mid(X[j])) > 8.0 * iv_wid(X[j]) + 1e-5 * (1.0 + fabs(x[j]))) near = false;
        *attracted = near && resid_rel(C, x) <= BNP_RESID_TOL;
    }
    for (int j = 0; j < n; j++) {
        double w = iv_wid(X[j]);
        double d = fmax(0.25 * w, 1e-12 * (1.0 + fabs(x[j])));
        Y[j] = IV_ALL;
        Y[j].lo = fmin(X[j].lo, x[j]) - d;
        Y[j].hi = fmax(X[j].hi, x[j]) + d;
        if (fabs(x[j] - iv_mid(X[j])) > 4.0 * w + 1e-9 * (1.0 + fabs(x[j]))) return false;
    }
    tp_eval_iv(C->T, Y, C->v, C->g);
    double Jm[64 * BNP_MAX_VARS];
    int mm = C->m < 64 ? C->m : 64;
    for (int i = 0; i < mm; i++)
        for (int j = 0; j < n; j++) Jm[i * n + j] = iv_mid(C->g[(size_t)C->T->out[i] * n + j]);
    pick_rows(Jm, mm, n, C->rows);
    return krawczyk(C, Y, K) == KR_UNIQUE;
}

static BnpStatus bnp_search(const Tape* T, long max_roots, PtList* R) {
    int n = T->n, m = T->m;
    Ctx C;
    C.T = T; C.n = n; C.m = m;
    C.rows = malloc((size_t)n * sizeof(int));
    for (int i = 0; i < n; i++) C.rows[i] = i;
    C.v = malloc((size_t)T->nn * sizeof(Iv));
    C.g = malloc((size_t)T->nn * n * sizeof(Iv));
    C.pv = malloc((size_t)T->nn * sizeof(double));
    C.pg = malloc((size_t)T->nn * n * sizeof(double));
    C.mg = malloc((size_t)T->nn * sizeof(double));
    Iv* mvs = malloc((size_t)T->nn * sizeof(Iv));
    long cap = max_roots >= 0 && max_roots < BNP_MAX_ROOTS ? max_roots : BNP_MAX_ROOTS;

    BoxStack S = { NULL, 0, 0, n };
    BoxStack U = { NULL, 0, 0, n };       /* undecided minimal boxes */
    Iv X[BNP_MAX_VARS], K[BNP_MAX_VARS], X1[BNP_MAX_VARS], X2[BNP_MAX_VARS];
    for (int i = 0; i < n; i++) { X[i] = IV_ALL; X[i].lo = -BNP_BOX_BOUND; X[i].hi = BNP_BOX_BOUND; }
    bs_push(&S, X);
    BnpStatus st = BNP_OK;
    long processed = 0;
    bool capped = false;
    double Jm[64 * BNP_MAX_VARS];

    while (S.n > 0 && st == BNP_OK && !capped) {
        S.n--;
        memcpy(X, S.b + S.n * (size_t)n, (size_t)n * sizeof(Iv));
        for (int pass = 0; pass < 8; pass++) {
            if (++processed > BNP_MAX_BOXES) { st = BNP_BUDGET; break; }
            if ((processed & 255) == 0 && tc_deadline_passed()) { st = BNP_TIMEOUT; break; }
            tp_eval_iv(T, X, C.v, C.g);
            if (excluded(&C, X, mvs)) goto next_box;
            /* the square subset, from the midpoint Jacobian */
            {
                int mm = m < 64 ? m : 64;
                for (int i = 0; i < mm; i++)
                    for (int j = 0; j < n; j++) Jm[i * n + j] = iv_mid(C.g[(size_t)T->out[i] * n + j]);
                pick_rows(Jm, mm, n, C.rows);
            }
            KrResult kr = krawczyk(&C, X, K);
            if (kr == KR_EMPTY) goto next_box;
            if (kr == KR_UNIQUE) {
                double x[BNP_MAX_VARS];
                for (int i = 0; i < n; i++) x[i] = iv_mid(K[i]);
                newton(&C, x);
                bool inside = true;
                for (int i = 0; i < n; i++)
                    if (!(x[i] >= K[i].lo - 1e-12 * (1.0 + fabs(K[i].lo)) &&
                          x[i] <= K[i].hi + 1e-12 * (1.0 + fabs(K[i].hi)))) inside = false;
                if (!inside) for (int i = 0; i < n; i++) x[i] = iv_mid(K[i]);
                /* the root of the square subset must satisfy every equation */
                bool all = true;
                if (m > n) all = resid_rel(&C, x) <= BNP_RESID_TOL;
                if (all && !add_root(R, x, cap)) capped = true;
                goto next_box;
            }
            if (kr == KR_PRUNED) {
                bool shrunk = false;
                for (int i = 0; i < n; i++)
                    if (iv_wid(K[i]) < 0.7 * iv_wid(X[i])) shrunk = true;
                memcpy(X, K, (size_t)n * sizeof(Iv));
                if (shrunk) continue;
            }
            break;
        }
        if (st != BNP_OK || capped) break;
        {
            /* small undecided box: certify by inflation, or hand a numerically
             * zero box to the cluster stage */
            bool small = true;
            for (int i = 0; i < n; i++)
                if (iv_wid(X[i]) > 1e-6 * (1.0 + fabs(iv_mid(X[i])))) small = false;
            if (small) {
                double x[BNP_MAX_VARS];
                bool attracted;
                if (try_inflation(&C, X, x, &attracted)) {
                    bool all = m == n || resid_rel(&C, x) <= BNP_RESID_TOL;
                    if (all && !add_root(R, x, cap)) capped = true;
                    if (capped) break;
                    continue;
                }
                if (attracted) {
                    if (U.n >= BNP_MAX_CLUSTER_BOXES) { st = BNP_BUDGET; break; }
                    bs_push(&U, X);
                    continue;
                }
            }
        }
        if (box_minimal(X, n)) {
            if (U.n >= BNP_MAX_CLUSTER_BOXES) { st = BNP_BUDGET; break; }
            bs_push(&U, X);
            continue;
        }
        {
            /* bisect the widest side in asinh scale */
            int dsplit = 0; double best = -1.0;
            for (int i = 0; i < n; i++) {
                double w = asinh(X[i].hi) - asinh(X[i].lo);
                double rel = iv_wid(X[i]) / (1.0 + fabs(iv_mid(X[i])));
                if (rel <= BNP_MIN_WIDTH) continue;
                if (w > best) { best = w; dsplit = i; }
            }
            double s = split_point(X[dsplit]);
            memcpy(X1, X, (size_t)n * sizeof(Iv));
            memcpy(X2, X, (size_t)n * sizeof(Iv));
            X1[dsplit].hi = s; X2[dsplit].lo = s;
            bs_push(&S, X2);
            bs_push(&S, X1);
        }
        continue;
next_box:;
    }

    /* clusters of undecided minimal boxes: merge by overlap, Newton from the
     * centre, accept on a roundoff-level residual */
    if (st == BNP_OK && !capped && U.n > 0) {
        size_t nu = U.n;
        int* lab = malloc(nu * sizeof(int));
        for (size_t i = 0; i < nu; i++) lab[i] = (int)i;
        for (size_t i = 0; i < nu; i++)
            for (size_t j = i + 1; j < nu; j++) {
                const Iv* a = U.b + i * (size_t)n;
                const Iv* b = U.b + j * (size_t)n;
                bool touch = true;
                for (int d = 0; d < n && touch; d++) {
                    double tol = 4 * BNP_MIN_WIDTH * (1.0 + fabs(a[d].lo));
                    if (a[d].hi + tol < b[d].lo || b[d].hi + tol < a[d].lo) touch = false;
                }
                if (touch) {
                    int la = lab[i], lb = lab[j];
                    while (lab[la] != la) la = lab[la];
                    while (lab[lb] != lb) lb = lab[lb];
                    if (la != lb) lab[lb] = la;
                }
            }
        for (size_t i = 0; i < nu && !capped; i++) {
            int r = (int)i;
            while (lab[r] != r) r = lab[r];
            if (r != (int)i) continue;
            Iv hull[BNP_MAX_VARS];
            for (int d = 0; d < n; d++) hull[d] = IV_EMPTY;
            for (size_t j = 0; j < nu; j++) {
                int q = (int)j;
                while (lab[q] != q) q = lab[q];
                if (q != r) continue;
                for (int d = 0; d < n; d++) hull[d] = iv_hull(hull[d], U.b[j * (size_t)n + d]);
            }
            double x[BNP_MAX_VARS];
            for (int d = 0; d < n; d++) x[d] = iv_mid(hull[d]);
            newton(&C, x);
            double res = resid_rel(&C, x);
            bool near = true;
            for (int d = 0; d < n; d++) {
                double tol = 1e-6 * (1.0 + fabs(x[d])) + iv_wid(hull[d]);
                if (x[d] < hull[d].lo - tol || x[d] > hull[d].hi + tol) near = false;
            }
            if (near && res <= BNP_RESID_TOL && !add_root(R, x, cap)) capped = true;
        }
        free(lab);
    }
    if (capped && !(max_roots >= 0 && R->n >= max_roots)) st = BNP_BUDGET;
    if (capped && st == BNP_OK && R->n > max_roots) R->n = (int)max_roots;

    /* tidy the roots: a coordinate within roundoff of 0 is 0 when that does
     * not worsen the residual */
    for (int k = 0; k < R->n && st == BNP_OK; k++) {
        double* x = R->x + (size_t)k * n;
        double r0 = resid_max(&C, x);
        for (int d = 0; d < n; d++) {
            if (x[d] == 0.0 || fabs(x[d]) > 1e-14) continue;
            double keep = x[d];
            x[d] = 0.0;
            if (!(resid_max(&C, x) <= fmax(2.0 * r0, 1e-300))) x[d] = keep;
        }
    }
    free(S.b); free(U.b);
    free(C.rows); free(C.v); free(C.g); free(C.pv); free(C.pg); free(C.mg); free(mvs);
    return st;
}

BnpStatus nsolve_bnp_reals(Expr* const* residuals, size_t m,
                           Expr* const* vars, size_t n,
                           long max_roots, Expr** sols_out) {
    *sols_out = NULL;
    if (n == 0 || n > BNP_MAX_VARS || m < n || m > 64) return BNP_DECLINE;
    Tape T;
    memset(&T, 0, sizeof T);
    T.vars = vars; T.n = (int)n; T.m = (int)m;
    T.out = malloc(m * sizeof(int));
    for (size_t i = 0; i < m && !T.fail; i++) T.out[i] = tp_compile(&T, residuals[i]);
    if (T.fail) { tp_free(&T); return BNP_DECLINE; }
    /* every variable must occur */
    {
        bool* seen = calloc(n, sizeof(bool));
        for (int i = 0; i < T.nn; i++) if (T.nd[i].op == OP_VAR) seen[T.nd[i].k] = true;
        bool all = true;
        for (size_t j = 0; j < n; j++) if (!seen[j]) all = false;
        free(seen);
        if (!all) { tp_free(&T); return BNP_DECLINE; }
    }

    PtList R = { NULL, 0, 0, (int)n };
    abort_protect_push();
    BnpStatus st = bnp_search(&T, max_roots, &R);
    abort_protect_pop();
    if (st == BNP_TIMEOUT) tc_note_deadline();

    if (st == BNP_OK) {
        cmp_dim = (int)n;
        qsort(R.x, (size_t)R.n, n * sizeof(double), pt_cmp);
        Expr** sols = malloc((size_t)(R.n ? R.n : 1) * sizeof(Expr*));
        for (int k = 0; k < R.n; k++) {
            Expr** rules = malloc(n * sizeof(Expr*));
            for (size_t j = 0; j < n; j++)
                rules[j] = expr_new_function(expr_new_symbol(SYM_Rule),
                    (Expr*[]){ expr_copy(vars[j]), expr_new_real(R.x[(size_t)k * n + j] + 0.0) }, 2);
            sols[k] = expr_new_function(expr_new_symbol(SYM_List), rules, n);
            free(rules);
        }
        *sols_out = expr_new_function(expr_new_symbol(SYM_List), sols, (size_t)R.n);
        free(sols);
    }
    free(R.x);
    tp_free(&T);
    return st;
}
