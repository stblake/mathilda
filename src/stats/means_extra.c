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
 * exactly, through Floor), so a large data vector is one pass. */

#include "expr.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "sym_names.h"
#include "message.h"
#include "arithmetic.h"
#include "ndarray.h"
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

/* Any inexact number among the leaves of e. */
static bool mx_has_inexact(const Expr* e) {
    if (e->type == EXPR_REAL) return true;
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
    if (!mx_is_list(x) || x->data.function.arg_count == 0) return NULL;
    if (mx_is_matrix(x)) return mx_columnwise("GeometricMean", x);
    size_t n = x->data.function.arg_count;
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
    if (x->type == EXPR_NDARRAY)
        return mx_fn2(SYM_Power, mx_fn1(SYM_Mean, mx_fn2(SYM_Power, expr_copy(x),
                                                           expr_new_integer(-1))),
                      expr_new_integer(-1));
    if (!mx_is_list(x) || x->data.function.arg_count == 0) return NULL;
    if (mx_is_matrix(x)) return mx_columnwise("HarmonicMean", x);
    size_t n = x->data.function.arg_count;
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

/* Index of the bin [edge_k, edge_{k+1}) containing x, for uniform bins
 * {min, max, dx}: exact through Floor[(x - min)/dx] when every quantity is
 * exact, else in doubles.  -1 when x lies outside [min, max). */
static int64_t mx_uniform_bin(Expr* x, Expr* mn, Expr* mxv, Expr* dx, int64_t nbins) {
    if (mx_is_exact_real(x) && mx_is_exact_real(mn) && mx_is_exact_real(dx) &&
        mx_is_exact_real(mxv)) {
        if (x->type == EXPR_INTEGER && mn->type == EXPR_INTEGER && dx->type == EXPR_INTEGER &&
            dx->data.integer > 0) {
            int64_t d = x->data.integer - mn->data.integer;   /* ranges are small in practice */
            if (d < 0) return -1;
            int64_t k = d / dx->data.integer;
            return k < nbins ? k : -1;
        }
        Expr* q = mx_fn1(SYM_Floor, mx_fn2(SYM_Times,
                     mx_fn2(SYM_Plus, expr_copy(x), mx_fn2(SYM_Times, expr_new_integer(-1), expr_copy(mn))),
                     mx_fn2(SYM_Power, expr_copy(dx), expr_new_integer(-1))));
        Expr* v = evaluate(q);
        expr_free(q);
        int64_t k = v->type == EXPR_INTEGER ? v->data.integer : -1;
        expr_free(v);
        return (k >= 0 && k < nbins) ? k : -1;
    }
    double xv, a, d;
    if (!mx_real_value(x, &xv) || !mx_real_value(mn, &a) || !mx_real_value(dx, &d)) return -1;
    double t = floor((xv - a) / d);
    if (!(t >= 0) || t >= (double)nbins) return -1;
    return (int64_t)t;
}

/* BinCounts[data, {min, max, dx}] counts the elements of data in the bins
 * [min + k dx, min + (k + 1) dx), k = 0 .. (max - min)/dx - 1;
 * BinCounts[data, {{b1, b2, ...}}] uses the bins [b_i, b_{i+1});
 * BinCounts[data, dx] uses width-dx bins aligned at multiples of dx and
 * spanning the data.  Elements outside the bins, and non-numeric ones, are
 * not counted. */
Expr* builtin_bincounts(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    Expr* data = res->data.function.args[0];
    Expr* spec = res->data.function.args[1];
    if (!mx_is_list(data)) return NULL;
    size_t n = data->data.function.arg_count;
    Expr** D = data->data.function.args;

    /* Explicit edges {{b1, ..., bm}}. */
    if (mx_is_list(spec) && spec->data.function.arg_count == 1 &&
        mx_is_list(spec->data.function.args[0])) {
        Expr* e = spec->data.function.args[0];
        size_t m = e->data.function.arg_count;
        if (m < 2) return NULL;
        double* edges = malloc(sizeof(double) * m);
        for (size_t i = 0; i < m; i++)
            if (!mx_real_value(e->data.function.args[i], &edges[i]) ||
                (i && !(edges[i] > edges[i - 1]))) { free(edges); return NULL; }
        int64_t* cnt = calloc(m - 1, sizeof(int64_t));
        for (size_t i = 0; i < n; i++) {
            double v;
            if (!mx_real_value(D[i], &v)) continue;
            size_t lo = 0, hi = m - 1;                 /* edges[lo] <= v < edges[hi] */
            if (v < edges[0] || v >= edges[m - 1]) continue;
            while (hi - lo > 1) { size_t mid = (lo + hi) / 2; if (v >= edges[mid]) lo = mid; else hi = mid; }
            cnt[lo]++;
        }
        Expr** out = malloc(sizeof(Expr*) * (m - 1));
        for (size_t k = 0; k + 1 < m; k++) out[k] = expr_new_integer(cnt[k]);
        Expr* r = expr_new_function(expr_new_symbol(SYM_List), out, m - 1);
        free(out); free(cnt); free(edges);
        return r;
    }

    Expr *mn = NULL, *mxv = NULL, *dx = NULL;
    Expr* owned_mn = NULL, *owned_mx = NULL;
    if (mx_is_list(spec) && spec->data.function.arg_count == 3) {
        mn = spec->data.function.args[0];
        mxv = spec->data.function.args[1];
        dx = spec->data.function.args[2];
    } else if (spec->type != EXPR_FUNCTION || is_rational_like(spec)) {
        /* BinCounts[data, dx]: align at multiples of dx spanning the data. */
        dx = spec;
        double d, lo = INFINITY, hi = -INFINITY;
        if (!mx_real_value(dx, &d) || !(d > 0)) return NULL;
        for (size_t i = 0; i < n; i++) {
            double v;
            if (!mx_real_value(D[i], &v)) continue;
            if (v < lo) lo = v;
            if (v > hi) hi = v;
        }
        if (!(lo <= hi)) return expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
        Expr* fl = mx_fn2(SYM_Times, mx_fn1(SYM_Floor, mx_fn2(SYM_Times,
                    mx_fn1(SYM_Min, expr_copy(data)), mx_fn2(SYM_Power, expr_copy(dx), expr_new_integer(-1)))),
                    expr_copy(dx));
        Expr* cl = mx_fn2(SYM_Times, mx_fn2(SYM_Plus, mx_fn1(SYM_Floor, mx_fn2(SYM_Times,
                    mx_fn1(SYM_Max, expr_copy(data)), mx_fn2(SYM_Power, expr_copy(dx), expr_new_integer(-1)))),
                    expr_new_integer(1)), expr_copy(dx));
        owned_mn = evaluate(fl); expr_free(fl);
        owned_mx = evaluate(cl); expr_free(cl);
        mn = owned_mn; mxv = owned_mx;
    } else {
        return NULL;
    }
    double a, b, d;
    if (!mx_real_value(mn, &a) || !mx_real_value(mxv, &b) || !mx_real_value(dx, &d) ||
        !(d > 0) || !(b >= a)) {
        expr_free(owned_mn); expr_free(owned_mx);
        return NULL;
    }
    double nb = ceil((b - a) / d - 1e-12);
    if (!(nb >= 0) || nb > 1e8) { expr_free(owned_mn); expr_free(owned_mx); return NULL; }
    int64_t nbins = (int64_t)nb;
    int64_t* cnt = calloc((size_t)(nbins ? nbins : 1), sizeof(int64_t));
    for (size_t i = 0; i < n; i++) {
        int64_t k = mx_uniform_bin(D[i], mn, mxv, dx, nbins);
        if (k >= 0) cnt[k]++;
    }
    Expr** out = malloc(sizeof(Expr*) * (size_t)(nbins ? nbins : 1));
    for (int64_t k = 0; k < nbins; k++) out[k] = expr_new_integer(cnt[k]);
    Expr* r = expr_new_function(expr_new_symbol(SYM_List), out, (size_t)nbins);
    free(out); free(cnt);
    expr_free(owned_mn); expr_free(owned_mx);
    return r;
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
    if (!mx_is_list(u) || !mx_is_list(v) ||
        u->data.function.arg_count != v->data.function.arg_count ||
        u->data.function.arg_count == 0) return NULL;
    Expr* nu = evaluate(mx_fn1(SYM_Norm, expr_copy(u)));
    Expr* nvv = evaluate(mx_fn1(SYM_Norm, expr_copy(v)));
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
    Expr* cosv = evaluate(mx_fn2(SYM_Times, dot, mx_fn2(SYM_Power,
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
        "BinCounts[data, {min, max, dx}]\n\tcounts the elements of data in the bins [min + k dx, min + (k+1) dx).\n"
        "BinCounts[data, {{b1, b2, ...}}]\n\tuses the bins [b_i, b_{i+1}).\n"
        "BinCounts[data, dx]\n\tuses width-dx bins at multiples of dx spanning the data.\n"
        "\tElements outside the bins and non-numeric elements are not counted.");
    symtab_set_docstring("VectorAngle",
        "VectorAngle[u, v]\n\tgives the angle ArcCos[u . v/(Norm[u] Norm[v])] between the nonzero vectors\n"
        "\tu and v.");
}
