/* means_extra.c -- GeometricMean, HarmonicMean, BinCounts and VectorAngle.
 *
 * GeometricMean and HarmonicMean are written over the existing reductions so
 * every representation follows: an exact list gives the exact mean
 * ((Times @@ list)^(1/n), n / Total[1/list]); an inexact one goes through
 * Exp[Mean[Log[list]]] and n / Total[1/list], whose Log / Power / Mean /
 * Total all run on the machine buffer.  A matrix is treated column by column,
 * as Mean treats it.
 *
 * BinCounts counts machine data straight off the double values (or exact data
 * exactly, in integers or through Floor), so a large data vector is one pass;
 * a packed vector or matrix is read off its buffer (BinCounts is on AWARE). */

#include "expr.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "sym_names.h"
#include "message.h"
#include "arithmetic.h"
#include "ndarray.h"
#include "pack.h"
#include "print.h"
#include "checked_int.h"
#include "linkedlist.h"   /* LinkedList data, read from its slots */
#include <stdlib.h>
#include <string.h>
#include <math.h>

static const char* SYM_GeometricMean = "GeometricMean";
static const char* SYM_HarmonicMean = "HarmonicMean";

static bool mx_is_head(const Expr* e, const char* h) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == h;
}
static bool mx_is_list(const Expr* e) { return mx_is_head(e, SYM_List); }

static Expr* mx_fn1(const char* h, Expr* a) {
    Expr* args[1] = { a };
    return expr_new_function(expr_new_symbol(h), args, 1);
}
static Expr* mx_fn2(const char* h, Expr* a, Expr* b) {
    Expr* args[2] = { a, b };
    return expr_new_function(expr_new_symbol(h), args, 2);
}

/* Data given as a List or a LinkedList, and its length. */
static bool mx_is_seq(const Expr* e) { return mx_is_list(e) || e->type == EXPR_LINKEDLIST; }
static size_t mx_len(const Expr* e) {
    return e->type == EXPR_LINKEDLIST ? (size_t)ll_length(expr_linkedlist(e))
                                      : e->data.function.arg_count;
}

/* Any inexact number among the leaves of e. */
static bool mx_has_inexact(const Expr* e) {
    if (e->type == EXPR_REAL) return true;
    if (e->type == EXPR_LINKEDLIST) {
        LLKind kind = ll_kind(expr_linkedlist(e));
        if (kind != LL_BOXED) return kind == LL_REAL || kind == LL_CPLX;
        LLReader r;
        ll_rd_open(e, &r);
        bool any = false;
        for (size_t i = 0; i < r.n && !any; i++) any = mx_has_inexact(ll_rd_at(&r, i));
        ll_rd_close(&r);
        return any;
    }
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    if (e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (mx_has_inexact(e->data.function.args[i])) return true;
    return false;
}

/* A rectangular matrix: a nonempty List of Lists of one common length. */
static bool mx_is_matrix(const Expr* e) {
    if (e->type == EXPR_LINKEDLIST) {
        LLReader r;
        ll_rd_open(e, &r);
        size_t w = 0;
        bool ok = r.n > 0;
        for (size_t i = 0; ok && i < r.n; i++) {
            const Expr* row = ll_rd_at(&r, i);
            ok = mx_is_seq(row) && (i == 0 || mx_len(row) == w);
            if (ok) w = mx_len(row);
        }
        ll_rd_close(&r);
        return ok && w > 0;
    }
    if (!mx_is_list(e) || e->data.function.arg_count == 0) return false;
    size_t m = 0;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        const Expr* r = e->data.function.args[i];
        if (!mx_is_list(r)) return false;
        if (i == 0) m = r->data.function.arg_count;
        else if (r->data.function.arg_count != m) return false;
    }
    return m > 0;
}

/* Column-wise: Map[head, Transpose[m]]. */
static Expr* mx_columnwise(const char* head, Expr* m) {
    Expr* t = mx_fn1(SYM_Transpose, expr_copy(m));
    return mx_fn2(SYM_Map, expr_new_symbol(head), t);
}

/* GeometricMean[list]: the n-th root of the product of the n elements --
 * (Times @@ list)^(1/n) for exact or symbolic data, Exp[Mean[Log[list]]]
 * for inexact data (no overflow of the product).  A matrix gives the
 * column-wise means. */
Expr* builtin_geometricmean(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* x = res->data.function.args[0];
    if (x->type == EXPR_NDARRAY) {
        /* a float64 vector (packed or visible): the inexact formula keeps it on
         * the buffer through Log and Mean; anything else is materialised. */
        if (x->data.ndarray.dtype == NDT_FLOAT64 && x->data.ndarray.rank == 1)
            return mx_fn1(SYM_Exp, mx_fn1(SYM_Mean, mx_fn1(SYM_Log, expr_copy(x))));
        Expr* l = ndarray_to_nested_list(x);
        if (!l) return NULL;
        return mx_fn1(SYM_GeometricMean, l);
    }
    if (!mx_is_seq(x) || mx_len(x) == 0) return NULL;
    if (mx_is_matrix(x)) return mx_columnwise("GeometricMean", x);
    size_t n = mx_len(x);
    if (mx_has_inexact(x))
        return mx_fn1(SYM_Exp, mx_fn1(SYM_Mean, mx_fn1(SYM_Log, expr_copy(x))));
    Expr* prod = mx_fn2(SYM_Apply, expr_new_symbol(SYM_Times), expr_copy(x));
    return mx_fn2(SYM_Power, prod, make_rational(1, (int64_t)n));
}

/* HarmonicMean[list]: n / Total[1/list], the reciprocal of the mean of the
 * reciprocals.  A matrix gives the column-wise means. */
Expr* builtin_harmonicmean(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* x = res->data.function.args[0];
    if (x->type == EXPR_NDARRAY && !(x->data.ndarray.dtype == NDT_FLOAT64 &&
                                     x->data.ndarray.rank == 1)) {
        Expr* l = ndarray_to_nested_list(x);
        if (!l) return NULL;
        return mx_fn1(SYM_HarmonicMean, l);
    }
    if (x->type == EXPR_NDARRAY) {
        const double* d = (const double*)x->data.ndarray.data;
        for (int64_t i = 0; i < x->data.ndarray.dims[0]; i++)
            if (d[i] == 0.0) return expr_new_integer(0);
    }
    if (x->type == EXPR_NDARRAY)
        return mx_fn2(SYM_Power, mx_fn1(SYM_Mean, mx_fn2(SYM_Power, expr_copy(x),
                                                           expr_new_integer(-1))),
                      expr_new_integer(-1));
    if (!mx_is_seq(x) || mx_len(x) == 0) return NULL;
    if (mx_is_matrix(x)) return mx_columnwise("HarmonicMean", x);
    size_t n = mx_len(x);
    /* A zero element makes the mean 0; two of them would add two infinities. */
    LLReader r;
    ll_rd_open(x, &r);
    bool zero = false;
    for (size_t i = 0; i < n && !zero; i++) zero = expr_is_numeric_zero(ll_rd_at(&r, i));
    ll_rd_close(&r);
    if (zero) return expr_new_integer(0);
    Expr* recips = mx_fn2(SYM_Power, expr_copy(x), expr_new_integer(-1));
    Expr* tot = mx_fn1(SYM_Total, recips);
    return mx_fn2(SYM_Times, expr_new_integer((int64_t)n),
                  mx_fn2(SYM_Power, tot, expr_new_integer(-1)));
}

/* ---- BinCounts ------------------------------------------------------------- */

/* A real number of e as a double (machine, MPFR, exact rational). */
static bool mx_real_value(const Expr* e, double* out) {
    if (e->type == EXPR_INTEGER) { *out = (double)e->data.integer; return true; }
    if (e->type == EXPR_REAL) { *out = e->data.real; return isfinite(*out); }
    if (e->type == EXPR_BIGINT || is_rational_like(e)
#ifdef USE_MPFR
        || e->type == EXPR_MPFR
#endif
        ) {
        Expr* nv = mx_fn1(SYM_N, expr_copy((Expr*)e));
        Expr* v = evaluate(nv);
        expr_free(nv);
        bool ok = v->type == EXPR_REAL && isfinite(v->data.real);
        if (ok) *out = v->data.real;
        expr_free(v);
        return ok;
    }
    return false;
}

static bool mx_is_exact_real(const Expr* e) {
    return e->type == EXPR_INTEGER || e->type == EXPR_BIGINT || is_rational_like(e);
}

/* An exact rational as int64 numerator / positive denominator. */
static bool mx_rat_i64(const Expr* e, int64_t* p, int64_t* q) {
    if (e->type == EXPR_INTEGER) { *p = e->data.integer; *q = 1; return true; }
    if (is_rational_like(e) && e->type == EXPR_FUNCTION &&
        e->data.function.args[0]->type == EXPR_INTEGER &&
        e->data.function.args[1]->type == EXPR_INTEGER &&
        e->data.function.args[1]->data.integer > 0) {
        *p = e->data.function.args[0]->data.integer;
        *q = e->data.function.args[1]->data.integer;
        return true;
    }
    return false;
}

static int64_t mx_floordiv(int64_t a, int64_t b) {        /* b > 0 */
    int64_t q = a / b;
    if ((a % b != 0) && (a < 0)) q--;
    return q;
}

/* evaluate(h[a, b]) as an int64, or false. */
static bool mx_eval_i64(Expr* e, int64_t* out) {
    Expr* v = evaluate(e);
    expr_free(e);
    bool ok = v->type == EXPR_INTEGER;
    if (ok) *out = v->data.integer;
    expr_free(v);
    return ok;
}

/* One binning dimension: explicit increasing edges, or uniform bins
 * [a + k d, a + (k+1) d), k = 0 .. nb-1. */
typedef struct {
    bool edges_mode;
    double* edges; size_t m;            /* edges_mode: m >= 2 edges */
    Expr* a; Expr* d;                   /* uniform: owned exact-or-real a, d > 0 */
    double af, df;                      /* their doubles */
    bool exact;                         /* a, d exact rationals as A/Q, D/Q (int64) */
    int64_t A, D, Q;
    int64_t nb;
} BcDim;

/* The data: a boxed List (of numbers, or of k-tuples), a LinkedList of them, or
 * a packed buffer. */
typedef struct {
    LLReader* ll;                       /* LinkedList data, or NULL */
    const Expr* list;                   /* boxed, or NULL */
    const Expr* nd;                     /* EXPR_NDARRAY, or NULL */
    size_t n;                           /* number of points */
    size_t k;                           /* coordinates per point */
} BcData;

/* Point i of boxed data, borrowed. A typed slot's box lasts until the next call;
 * it is a machine number, which BcVal keeps by value. */
static const Expr* bc_point(const BcData* D, size_t i) {
    return D->ll ? ll_rd_at(D->ll, i) : D->list->data.function.args[i];
}

/* Coordinate j of point i: its Expr (boxed data) or its machine value.
 * Returns false for a non-real coordinate (the point is not counted). */
typedef struct { const Expr* e; bool is_i; int64_t i; double f; } BcVal;
static bool bc_get(const BcData* D, size_t i, size_t j, BcVal* v) {
    v->e = NULL; v->is_i = false;
    if (D->nd) {
        NDType dt = (NDType)D->nd->data.ndarray.dtype;
        size_t idx = i * D->k + j;
        if (dt == NDT_INT64) { v->is_i = true; v->i = ndt_get_i(D->nd->data.ndarray.data, idx, dt);
                               v->f = (double)v->i; return true; }
        double re, im;
        ndt_get(D->nd->data.ndarray.data, idx, dt, &re, &im);
        if (im != 0 || !isfinite(re)) return false;
        v->f = re;
        return true;
    }
    const Expr* p = bc_point(D, i);
    if (p->type == EXPR_LINKEDLIST) {             /* a point held as a LinkedList */
        const LinkedList* pl = p->data.llist;
        if (ll_kind(pl) == LL_I64) {
            v->is_i = true;
            ll_gather(pl, (int64_t)j, 1, &v->i);
            v->f = (double)v->i;
            return true;
        }
        if (ll_kind(pl) == LL_REAL) {
            ll_gather(pl, (int64_t)j, 1, &v->f);
            return isfinite(v->f);
        }
        p = ll_peek_boxed(pl, (int64_t)j);
        if (!p) return false;                     /* complex slots */
    } else if (D->k > 1) p = p->data.function.args[j];
    if (p->type == EXPR_INTEGER) { v->is_i = true; v->i = p->data.integer; v->f = (double)v->i; return true; }
    if (p->type == EXPR_REAL) { v->f = p->data.real; return isfinite(v->f); }
    if (!mx_real_value(p, &v->f)) return false;
    v->e = p;
    return true;
}

/* The length of a point given as a List or a LinkedList, 0 for anything else. */
static size_t bc_point_len(const Expr* p) {
    return p->type == EXPR_LINKEDLIST ? (size_t)ll_length(p->data.llist)
         : mx_is_list(p) ? p->data.function.arg_count : 0;
}

/* Whether point i has the right shape (boxed k-dimensional data). */
static bool bc_point_ok(const BcData* D, size_t i) {
    if (D->nd || D->k == 1) return true;
    return bc_point_len(bc_point(D, i)) == D->k;
}

/* The value as an Expr (owned). */
static Expr* bc_val_expr(const BcVal* v) {
    if (v->e) return expr_copy((Expr*)v->e);
    if (v->is_i) return expr_new_integer(v->i);
    return expr_new_real(v->f);
}

/* Fill the exact (A/Q, D/Q) form of a uniform dimension when a and d are
 * small exact rationals. */
static void bc_dim_exact(BcDim* b) {
    int64_t pa, qa, pd, qd;
    b->exact = false;
    if (!mx_rat_i64(b->a, &pa, &qa) || !mx_rat_i64(b->d, &pd, &qd)) return;
    int64_t Q, A, Dn;
    if (ci_mul_i64(qa, qd, &Q) || ci_mul_i64(pa, qd, &A) || ci_mul_i64(pd, qa, &Dn)) return;
    if (Dn <= 0) return;
    b->Q = Q; b->A = A; b->D = Dn; b->exact = true;
}

/* Bin of value v in dimension b, or -1. */
static int64_t bc_bin(const BcDim* b, const BcVal* v) {
    if (b->edges_mode) {
        double x = v->f;
        if (!(x >= b->edges[0]) || !(x < b->edges[b->m - 1])) return -1;
        size_t lo = 0, hi = b->m - 1;              /* edges[lo] <= x < edges[hi] */
        while (hi - lo > 1) { size_t mid = (lo + hi) / 2; if (x >= b->edges[mid]) lo = mid; else hi = mid; }
        return (int64_t)lo;
    }
    if (b->nb <= 0) return -1;
    if (b->exact && (v->is_i || (v->e && mx_is_exact_real(v->e)))) {
        int64_t k;
        bool done = false;
        if (v->is_i) {
            int64_t xq, num;
            if (!ci_mul_i64(v->i, b->Q, &xq) && !ci_sub_i64(xq, b->A, &num)) {
                k = mx_floordiv(num, b->D);
                done = true;
            }
        } else {
            int64_t p, q, t1, t2, num, den;
            if (mx_rat_i64(v->e, &p, &q) && !ci_mul_i64(p, b->Q, &t1) && !ci_mul_i64(b->A, q, &t2) &&
                !ci_sub_i64(t1, t2, &num) && !ci_mul_i64(q, b->D, &den)) {
                k = mx_floordiv(num, den);
                done = true;
            }
        }
        if (!done) {
            /* Floor[(x - a)/d], exactly, through the evaluator. */
            Expr* q = mx_fn1(SYM_Floor, mx_fn2(SYM_Times,
                         mx_fn2(SYM_Plus, bc_val_expr(v), mx_fn2(SYM_Times, expr_new_integer(-1), expr_copy(b->a))),
                         mx_fn2(SYM_Power, expr_copy(b->d), expr_new_integer(-1))));
            if (!mx_eval_i64(q, &k)) return -1;
        }
        return (k >= 0 && k < b->nb) ? k : -1;
    }
    /* Machine: the bin whose edges a + k d bracket x, so that a value equal
     * to a computed edge lands in the bin that edge opens (0.6 with bins of
     * 0.3 is in [0.6, 0.9), though 0.6/0.3 rounds below 2). */
    double x = v->f;
    double t = floor((x - b->af) / b->df);
    if (!(t > -2) || t > (double)b->nb + 1) return -1;
    int64_t k = (int64_t)t;
    while (k + 1 <= b->nb && b->af + (double)(k + 1) * b->df <= x) k++;
    while (k >= 0 && b->af + (double)k * b->df > x) k--;
    return (k >= 0 && k < b->nb) ? k : -1;
}

static void bc_dim_free(BcDim* b) {
    free(b->edges);
    expr_free(b->a);
    expr_free(b->d);
}

/* The data's numeric range in coordinate j as Exprs (owned), or false when
 * no point is numeric. */
static bool bc_range(const BcData* D, size_t j, Expr** lo, Expr** hi) {
    bool any = false;
    BcVal vlo = { NULL, false, 0, 0 }, vhi = vlo;
    for (size_t i = 0; i < D->n; i++) {
        if (!bc_point_ok(D, i)) continue;
        bool ok = true;
        BcVal v;
        for (size_t c = 0; c < D->k && ok; c++) ok = bc_get(D, i, c, &v);   /* whole point numeric */
        if (!ok) continue;
        bc_get(D, i, j, &v);
        if (!any || v.f < vlo.f) vlo = v;
        if (!any || v.f > vhi.f) vhi = v;
        any = true;
    }
    if (!any) return false;
    *lo = bc_val_expr(&vlo);
    *hi = bc_val_expr(&vhi);
    return true;
}

/* Parse binning spec s for coordinate j into b.  Returns 1 on success, 0 to
 * leave the call unevaluated quietly, -1 after a message. */
static int bc_parse_dim(const Expr* s0, const BcData* D, size_t j, BcDim* b) {
    memset(b, 0, sizeof(*b));
    Expr* s = is_ndarray(s0) ? pack_unpack(s0) : expr_copy((Expr*)s0);
    int rc = 0;
    Expr *mn = NULL, *mxv = NULL, *dx = NULL;
    bool autorange = false;
    if (mx_is_list(s) && s->data.function.arg_count == 1 &&
        (mx_is_list(s->data.function.args[0]) || is_ndarray(s->data.function.args[0]))) {
        /* {{b1, b2, ...}}: explicit edges (+-Infinity allowed at the ends). */
        Expr* e = is_ndarray(s->data.function.args[0]) ? pack_unpack(s->data.function.args[0])
                                                       : expr_copy(s->data.function.args[0]);
        size_t m = e->data.function.arg_count;
        if (m < 2) { expr_free(e); goto out; }
        b->edges = malloc(sizeof(double) * m);
        b->m = m;
        b->edges_mode = true;
        for (size_t i = 0; i < m; i++) {
            Expr* x = e->data.function.args[i];
            double v;
            if (x->type == EXPR_SYMBOL && x->data.symbol.name == SYM_Infinity) v = INFINITY;
            else if (mx_is_head(x, SYM_DirectedInfinity) && x->data.function.arg_count == 1 &&
                     x->data.function.args[0]->type == EXPR_INTEGER)
                v = x->data.function.args[0]->data.integer < 0 ? -INFINITY : INFINITY;
            else if (mx_is_head(x, SYM_Times) && x->data.function.arg_count == 2 &&
                     x->data.function.args[1]->type == EXPR_SYMBOL &&
                     x->data.function.args[1]->data.symbol.name == SYM_Infinity &&
                     mx_real_value(x->data.function.args[0], &v) && v != 0)
                v = v < 0 ? -INFINITY : INFINITY;              /* -Infinity is Times[-1, Infinity] */
            else if (!mx_real_value(x, &v)) { expr_free(e); goto out; }
            if (i && !(v > b->edges[i - 1])) { expr_free(e); goto out; }
            b->edges[i] = v;
        }
        expr_free(e);
        rc = 1;
        goto out;
    }
    if (mx_is_list(s) && (s->data.function.arg_count == 2 || s->data.function.arg_count == 3)) {
        mn = expr_copy(s->data.function.args[0]);
        mxv = expr_copy(s->data.function.args[1]);
        dx = s->data.function.arg_count == 3 ? expr_copy(s->data.function.args[2]) : expr_new_integer(1);
    } else if (s->type == EXPR_SYMBOL && s->data.symbol.name == SYM_Automatic) {
        dx = expr_new_integer(1);
        autorange = true;
    } else if (s->type != EXPR_FUNCTION || is_rational_like(s)) {
        dx = expr_copy(s);
        autorange = true;
    } else {
        char* t = expr_to_string(s);
        mth_message("BinCounts", "bins", "The bin specification %s is not a list of 2 or 3 real values.", t);
        free(t);
        rc = -1;
        goto out;
    }
    double dv;
    if (!mx_real_value(dx, &dv)) {
        char* t = expr_to_string(dx);
        mth_message("BinCounts", "bins", "The bin specification %s is not a list of 2 or 3 real values.", t);
        free(t);
        rc = -1;
        goto out;
    }
    if (!(dv > 0)) {
        char* t = expr_to_string(dx);
        mth_message("BinCounts", "step", "The bin step size %s is expected to be positive.", t);
        free(t);
        rc = -1;
        goto out;
    }
    if (autorange) {
        /* Bins at multiples of dx from dx (Ceiling[min/dx] - 1) to
         * dx (Floor[max/dx] + 1), the reference's automatic range. */
        Expr *lo, *hi;
        if (!bc_range(D, j, &lo, &hi)) {
            b->a = expr_new_integer(0); b->d = expr_copy(dx); b->nb = 0;
            b->af = 0; b->df = dv;
            rc = 1;
            goto out;
        }
        int64_t k0, k1;
        Expr* inv = mx_fn2(SYM_Power, expr_copy(dx), expr_new_integer(-1));
        Expr* qlo = mx_fn1(SYM_Ceiling, mx_fn2(SYM_Times, lo, expr_copy(inv)));
        Expr* qhi = mx_fn1(SYM_Floor, mx_fn2(SYM_Times, hi, expr_copy(inv)));
        bool ok0 = mx_eval_i64(qlo, &k0);                    /* both consume their call */
        bool ok = mx_eval_i64(qhi, &k1) && ok0;
        expr_free(inv);
        if (!ok || k1 - k0 > 100000000) goto out;
        k0 -= 1; k1 += 1;
        { Expr* at = mx_fn2(SYM_Times, expr_new_integer(k0), expr_copy(dx)); b->a = evaluate(at); expr_free(at); }
        b->d = expr_copy(dx);
        b->nb = k1 - k0;
    } else {
        double av, bv;
        if (!mx_real_value(mn, &av) || !mx_real_value(mxv, &bv)) {
            char* t = expr_to_string(s);
            mth_message("BinCounts", "bins", "The bin specification %s is not a list of 2 or 3 real values.", t);
            free(t);
            rc = -1;
            goto out;
        }
        int64_t nb;
        Expr* q = mx_fn1(SYM_Floor, mx_fn2(SYM_Times,
                      mx_fn2(SYM_Plus, expr_copy(mxv), mx_fn2(SYM_Times, expr_new_integer(-1), expr_copy(mn))),
                      mx_fn2(SYM_Power, expr_copy(dx), expr_new_integer(-1))));
        if (!mx_eval_i64(q, &nb) || nb > 100000000) goto out;
        b->a = expr_copy(mn);
        b->d = expr_copy(dx);
        b->nb = nb < 0 ? 0 : nb;
    }
    if (!mx_real_value(b->a, &b->af)) goto out;
    b->df = dv;
    bc_dim_exact(b);
    rc = 1;
out:
    expr_free(mn); expr_free(mxv); expr_free(dx);
    expr_free(s);
    return rc;
}

/* The nested List of counts cnt (row-major over dims nb[0..k)). */
static Expr* bc_nest(const int64_t* cnt, const BcDim* dims, size_t k, size_t level, size_t* pos) {
    int64_t n = dims[level].edges_mode ? (int64_t)dims[level].m - 1 : dims[level].nb;
    Expr** out = malloc(sizeof(Expr*) * (size_t)(n ? n : 1));
    for (int64_t i = 0; i < n; i++)
        out[i] = level + 1 == k ? expr_new_integer(cnt[(*pos)++]) : bc_nest(cnt, dims, k, level + 1, pos);
    Expr* r = expr_new_function(expr_new_symbol(SYM_List), out, (size_t)n);
    free(out);
    return r;
}

/* BinCounts[data, spec1, ..., speck]: counts of the points of data (numbers
 * for k = 1, k-tuples otherwise) in the bins of each spec:
 *   dx                bins of width dx at multiples of dx covering the data
 *                     (from dx (Ceiling[min/dx] - 1) to dx (Floor[max/dx] + 1))
 *   {min, max}        unit bins from min, Floor[max - min] of them
 *   {min, max, dx}    bins [min + j dx, min + (j+1) dx), Floor[(max - min)/dx]
 *   {{b1, b2, ...}}   bins [b_i, b_(i+1)); the ends may be -Infinity/Infinity
 * BinCounts[data] uses unit bins (dx = 1) in every coordinate.  Points with a
 * non-real coordinate, and points outside the bins, are not counted.  A count
 * array of at least 100 cells with at most one in ten nonzero is returned as
 * a SparseArray, as the reference does.  Packed data is read off its buffer. */
static Expr* bincounts_over(Expr* res, LLReader* ll) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 1) return NULL;
    Expr* data = res->data.function.args[0];
    size_t nspec = res->data.function.arg_count - 1;
    BcData D = { ll, NULL, NULL, 0, 1 };
    size_t datadim;                                   /* 1 for a vector, else the tuple length */
    if (is_ndarray(data)) {
        int rank = data->data.ndarray.rank;
        /* a point is a number or a vector; a complex element is read and
         * skipped like any non-real one (bc_get) */
        if (rank > 2) return NULL;
        D.nd = data;
        D.n = (size_t)data->data.ndarray.dims[0];
        datadim = rank == 1 ? 1 : (size_t)data->data.ndarray.dims[1];
        D.k = datadim;
    } else {
        if (!ll && !mx_is_list(data)) return NULL;
        D.list = data;
        D.n = ll ? ll->n : data->data.function.arg_count;
        datadim = 1;
        if (D.n > 0 && mx_is_seq(bc_point(&D, 0))) {
            datadim = bc_point_len(bc_point(&D, 0));
            if (datadim == 0) return NULL;
            for (size_t i = 0; i < D.n; i++)
                if (bc_point_len(bc_point(&D, i)) != datadim) return NULL;
        }
        D.k = datadim;
    }
    if (D.n == 0) return NULL;
    size_t k = nspec ? nspec : datadim;
    if (nspec && nspec != datadim) {
        mth_message("BinCounts", "dims",
                    "The dimension %zu of the first argument is not the same as the number of binning specifications %zu.",
                    datadim, nspec);
        return NULL;
    }
    BcDim* dims = calloc(k, sizeof(BcDim));
    Expr* autospec = expr_new_symbol(SYM_Automatic);
    int64_t cells = 1;
    bool ok = true;
    for (size_t j = 0; j < k && ok; j++) {
        int rc = bc_parse_dim(nspec ? res->data.function.args[j + 1] : autospec, &D, j, &dims[j]);
        if (rc != 1) { ok = false; break; }
        int64_t nb = dims[j].edges_mode ? (int64_t)dims[j].m - 1 : dims[j].nb;
        if (nb > 0 && cells > 100000000 / nb) ok = false;
        else cells *= nb;
    }
    expr_free(autospec);
    if (!ok) {
        for (size_t j = 0; j < k; j++) bc_dim_free(&dims[j]);
        free(dims);
        return NULL;
    }
    int64_t* cnt = calloc((size_t)(cells ? cells : 1), sizeof(int64_t));
    int64_t nnz = 0;
    if (cells > 0) {
        for (size_t i = 0; i < D.n; i++) {
            if (!bc_point_ok(&D, i)) continue;
            int64_t idx = 0;
            bool in = true;
            for (size_t j = 0; j < k && in; j++) {
                BcVal v;
                if (!bc_get(&D, i, j, &v)) { in = false; break; }
                int64_t b = bc_bin(&dims[j], &v);
                if (b < 0) { in = false; break; }
                int64_t nb = dims[j].edges_mode ? (int64_t)dims[j].m - 1 : dims[j].nb;
                idx = idx * nb + b;
            }
            if (in) { if (cnt[idx]++ == 0) nnz++; }
        }
    }
    size_t pos = 0;
    Expr* r = bc_nest(cnt, dims, k, 0, &pos);
    free(cnt);
    for (size_t j = 0; j < k; j++) bc_dim_free(&dims[j]);
    free(dims);
    if (cells >= 100 && nnz * 10 <= cells)
        return mx_fn1(SYM_SparseArray, r);
    return r;
}

Expr* builtin_bincounts(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 1) return NULL;
    if (res->data.function.args[0]->type != EXPR_LINKEDLIST) return bincounts_over(res, NULL);
    LLReader r;
    ll_rd_open(res->data.function.args[0], &r);
    Expr* out = bincounts_over(res, &r);
    ll_rd_close(&r);
    return out;
}

/* ---- VectorAngle ------------------------------------------------------------ */

/* VectorAngle[u, v] = ArcCos[u . v / (Norm[u] Norm[v])], the angle between
 * two nonzero vectors (u . Conjugate[v] for complex vectors).  For machine
 * vectors the cosine is clipped to [-1, 1] so rounding cannot make the angle
 * complex.  A zero vector leaves the call unevaluated. */
Expr* builtin_vectorangle(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    Expr* u = res->data.function.args[0];
    Expr* v = res->data.function.args[1];
    if (!mx_is_seq(u) || !mx_is_seq(v) || mx_len(u) != mx_len(v) || mx_len(u) == 0) return NULL;
    Expr* nu = eval_and_free(mx_fn1(SYM_Norm, expr_copy(u)));
    Expr* nvv = eval_and_free(mx_fn1(SYM_Norm, expr_copy(v)));
    bool zero = expr_is_numeric_zero(nu) || expr_is_numeric_zero(nvv);
    if (zero) { expr_free(nu); expr_free(nvv); return NULL; }
    if (mx_has_inexact(u) || mx_has_inexact(v)) {
        /* 2 ArcTan[|u^ + v^|, |u^ - v^|] with u^ = u/|u|: no cancellation for
         * (anti)parallel vectors, where ArcCos of a rounded cosine loses half
         * the digits (VectorAngle[{1., 2.}, {2., 4.}] is 0., not 2.1*^-8). */
        Expr* uh = mx_fn2(SYM_Times, expr_copy(u), mx_fn2(SYM_Power, expr_copy(nu), expr_new_integer(-1)));
        Expr* vh = mx_fn2(SYM_Times, expr_copy(v), mx_fn2(SYM_Power, expr_copy(nvv), expr_new_integer(-1)));
        Expr* s = mx_fn1(SYM_Norm, mx_fn2(SYM_Plus, expr_copy(uh), expr_copy(vh)));
        Expr* d = mx_fn1(SYM_Norm, mx_fn2(SYM_Plus, uh, mx_fn2(SYM_Times, expr_new_integer(-1), vh)));
        expr_free(nu); expr_free(nvv);
        return mx_fn2(SYM_Times, expr_new_integer(2), mx_fn2(SYM_ArcTan, s, d));
    }
    Expr* dot = mx_fn2(SYM_Dot, expr_copy(u), mx_fn1(SYM_Conjugate, expr_copy(v)));
    Expr* cosv = eval_and_free(mx_fn2(SYM_Times, dot, mx_fn2(SYM_Power,
                     mx_fn2(SYM_Times, nu, nvv), expr_new_integer(-1))));
    if (cosv->type == EXPR_REAL) {
        double c = cosv->data.real;
        if (c > 1) c = 1;
        if (c < -1) c = -1;
        expr_free(cosv);
        return expr_new_real(acos(c));
    }
    return mx_fn1(SYM_ArcCos, cosv);
}

void means_extra_init(void) {
    symtab_add_builtin("GeometricMean", builtin_geometricmean);
    symtab_add_builtin("HarmonicMean", builtin_harmonicmean);
    symtab_add_builtin("BinCounts", builtin_bincounts);
    symtab_add_builtin("VectorAngle", builtin_vectorangle);
    symtab_get_def("GeometricMean")->attributes |= ATTR_PROTECTED;
    symtab_get_def("HarmonicMean")->attributes |= ATTR_PROTECTED;
    symtab_get_def("BinCounts")->attributes |= ATTR_PROTECTED;
    symtab_get_def("VectorAngle")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("GeometricMean",
        "GeometricMean[list]\n\tgives the geometric mean (Times @@ list)^(1/n) of the n elements of list;\n"
        "\tinexact data uses Exp[Mean[Log[list]]]. A matrix gives the column-wise means.");
    symtab_set_docstring("HarmonicMean",
        "HarmonicMean[list]\n\tgives the harmonic mean n / Total[1/list] of the n elements of list.\n"
        "\tA matrix gives the column-wise means.");
    symtab_set_docstring("BinCounts",
        "BinCounts[data]\n\tcounts the elements of data in unit bins [k, k+1) covering the data.\n"
        "BinCounts[data, dx]\n\tuses width-dx bins at multiples of dx covering the data.\n"
        "BinCounts[data, {min, max, dx}]\n\tcounts in the bins [min + k dx, min + (k+1) dx); {min, max} has dx = 1.\n"
        "BinCounts[data, {{b1, b2, ...}}]\n\tuses the bins [b_i, b_{i+1}).\n"
        "BinCounts[{{x1, y1, ...}, ...}, xspec, yspec, ...]\n\tgives the array of counts of multidimensional data.\n"
        "\tElements outside the bins and non-real elements are not counted.");
    symtab_set_docstring("VectorAngle",
        "VectorAngle[u, v]\n\tgives the angle ArcCos[u . v/(Norm[u] Norm[v])] between the nonzero vectors\n"
        "\tu and v.");
}
