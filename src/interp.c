/*
 * interp.c
 *
 * InterpolatingFunction --- piecewise-polynomial interpolation of tabulated
 * data on a regular (tensor-product) grid, plus the Interpolation[] builder.
 * Modelled on Mathematica's InterpolatingFunction object.
 *
 *   InterpolatingFunction[domain, table]
 *   InterpolatingFunction[domain, table, ders]
 *   InterpolatingFunction[domain, table, ders, orders]
 *   InterpolatingFunction[domain, table, ders, orders, method]
 *
 *     domain = {{x1min, x1max}, ...}   -- one interval per dimension; the
 *              number of intervals m is the dimensionality.
 *     table  = {{coord, val}, ...}                     -- value-only data, or
 *              {{coord, val, grad, hess, ...}, ...}     -- derivative-supplied.
 *              coord is a scalar (1-D value-only) or an {x1,...,xm} list.
 *              grad = D[f,{vars,1}] (length-m vector), hess = D[f,{vars,2}]
 *              (m x m matrix), etc.
 *     ders   = {d1, ..., dm}   -- (optional) derivative-of-interpolant orders.
 *     orders = {o1, ..., om}   -- (optional) interpolation order per dimension.
 *     method = "Spline" | "Hermite"   -- (optional) interpolation method.
 *
 * Methods (all evaluate the ders-th mixed derivative so D[ifun[..],..] composes):
 *   default  : sliding-window Newton divided-difference (order min(3,n-1) or the
 *              requested InterpolationOrder), per dimension, tensor product.
 *   "Spline" : natural cubic spline (C2; second derivative 0 at the ends),
 *              tensor product over the full grid.
 *   "Hermite": tensor-product piecewise cubic Hermite with node slopes estimated
 *              by 3-point finite differences.
 *   supplied : derivative-annotated data is interpolated by tensor-product
 *              Hermite of per-dimension order k = max(K,1) where K is the highest
 *              supplied derivative order.  Mixed partials that are not supplied
 *              are filled by central finite differences across the grid.
 *
 * Precision: machine (double) by default; if the data/argument carry MPFR
 * arbitrary precision the MPFR kernels (interp_mpfr.c) are used instead and an
 * EXPR_MPFR is returned.
 *
 * Builtin ownership: interp_apply / the Interpolation builtin return a fresh
 * Expr* (or NULL to stay unevaluated); inputs are borrowed.
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdbool.h>
#include <string.h>
#include <math.h>
#include <float.h>       /* DBL_EPSILON: stencil tie tolerance */

#include "interp.h"
#include "linkedlist.h"
#include "fem.h"          /* finite element mesh functions */
#include "expr.h"
#include "ndarray.h"
#include "symtab.h"
#include "attr.h"
#include "arithmetic.h"
#include "sym_names.h"
#include "eval.h"         /* eval_and_free */
#include "zero_test.h"    /* zero_test_decide (Engine B consistency) */
#include "common.h"       /* builtin_arg_error */
#include "print.h"        /* expr_to_string (::poised message) */
#include <gmp.h>          /* Modulus path: exact modular linear solve */
#include "message.h"   /* mth_message: Quiet/Check funnel */
#include "numeric.h"     /* numericalize, numeric_machine_spec (every build) */
#include "comparisons.h" /* expr_sameq: periodic end values */

/* Interpolation methods. */
enum { METHOD_DEFAULT = 0, METHOD_SPLINE = 1, METHOD_HERMITE = 2 };

/* --- small numeric / structural helpers ------------------------------- */

/* True when `e` is List[...] (head is the List symbol). */
static bool interp_is_list(const Expr* e) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List;
}

/*
 * node_to_double:
 *   Coerce a real-valued atom to a double.  Handles Integer, Real, BigInt,
 *   MPFR (when enabled) and exact Rational[n, d].  Returns false for anything
 *   non-real, leaving *out untouched.
 */
static bool node_to_double(const Expr* e, double* out) {
    if (!e) return false;
    switch (e->type) {
        case EXPR_INTEGER: *out = (double)e->data.integer; return true;
        case EXPR_REAL:    *out = e->data.real;            return true;
        case EXPR_BIGINT:  *out = numeric_mpz_to_double(e->data.bigint); return true;
#ifdef USE_MPFR
        case EXPR_MPFR:    *out = mpfr_get_d(e->data.mpfr, MPFR_RNDN); return true;
#endif
        default: break;
    }

    int64_t n, d;
    if (is_rational(e, &n, &d)) {
        *out = (double)n / (double)d;
        return true;
    }
    if (e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Rational
        && e->data.function.arg_count == 2
        && expr_is_integer_like(e->data.function.args[0])
        && expr_is_integer_like(e->data.function.args[1])) {
        mpz_t num, den;
        expr_to_mpz(e->data.function.args[0], num);
        expr_to_mpz(e->data.function.args[1], den);
        if (mpz_sgn(den) == 0) { mpz_clears(num, den, NULL); return false; }
        *out = numeric_mpz_ratio_to_double(num, den);
        mpz_clears(num, den, NULL);
        return true;
    }
    /* An exact real numeric quantity (Sqrt[10], Pi, 2 Pi/3, Log[2]) as a datum,
     * a coordinate or an argument: its machine value (issue #263 --
     * Interpolation[{{0, 0}, {10, Sqrt[10]}}][5.] stayed unevaluated).  The
     * table keeps the exact datum; an arbitrary-precision evaluation
     * numericalizes the table at its own precision. */
    if ((e->type == EXPR_FUNCTION || e->type == EXPR_SYMBOL) && expr_is_numeric_quantity(e)) {
        Expr* r = numericalize(e, numeric_machine_spec());
        bool ok = r && r->type == EXPR_REAL && isfinite(r->data.real);
        if (ok) *out = r->data.real;
        if (r) expr_free(r);
        return ok;
    }
    return false;
}

/* True for an exact (non-floating) real atom: Integer, BigInt or Rational. */
static bool is_exact_real(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT) return true;
    return is_rational_like(e);
}

/* True for a scalar real atom (Integer/Real/BigInt/MPFR/Rational). */
static bool is_scalar_real(const Expr* e) { double t; return node_to_double(e, &t); }

/* True for an exact or machine complex atom Complex[re, im] with real parts. */
static bool is_complex_atom(const Expr* e) {
    double t;
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Complex
        && e->data.function.arg_count == 2
        && node_to_double(e->data.function.args[0], &t)
        && node_to_double(e->data.function.args[1], &t);
}

/* True for a scalar data VALUE: a real atom or a complex atom.  Complex values
 * are interpolated as re + I im (interp_complex_apply): interpolation is linear
 * in the values, so the two real interpolants give the complex one exactly. */
static bool is_scalar_value(const Expr* e) { return is_scalar_real(e) || is_complex_atom(e); }

/* A coordinate the construction can read: a real atom, or an exact numeric
 * quantity (Pi, Sqrt[2]) that interp_numeric_coord takes to a machine real. */
static bool is_coord_like(const Expr* e) {
    return is_scalar_real(e) || (e && expr_is_numeric_quantity(e) && !is_complex_atom(e));
}

/* The machine-real value of an exact numeric coordinate that is not a real
 * atom (Pi, 2 Pi, Sqrt[2]) -- audit Interpolation#2 / ListInterpolation#1: the
 * abscissae are positions, so they are taken at machine precision, as the
 * reference does (its domain prints {0., 3.14159}).  NULL when e is already a
 * real atom or does not evaluate to a real number. */
static Expr* interp_numeric_coord(const Expr* e) {
    if (!e || e->type == EXPR_INTEGER || e->type == EXPR_REAL || e->type == EXPR_BIGINT
#ifdef USE_MPFR
        || e->type == EXPR_MPFR
#endif
        || is_rational_like(e) || !expr_is_numeric_quantity(e)) return NULL;
    Expr* r = numericalize(e, numeric_machine_spec());
    if (r && is_scalar_real(r)) return r;
    if (r) expr_free(r);
    return NULL;
}

/* A copy of the data point `entry` ({coord, value, ...} or {{x1, ..., xm},
 * value, ...}) with every exact non-rational numeric coordinate replaced by
 * its machine value; NULL when no coordinate needs it. */
static Expr* interp_entry_numeric_coords(Expr* entry, size_t m) {
    if (!interp_is_list(entry) || entry->data.function.arg_count < 2) return NULL;
    Expr* point = entry->data.function.args[0];
    Expr* newpt = NULL;
    if (interp_is_list(point) && point->data.function.arg_count == m) {
        Expr** cs = NULL;
        for (size_t k = 0; k < m; k++) {
            Expr* nk = interp_numeric_coord(point->data.function.args[k]);
            if (!nk) continue;
            if (!cs) {
                cs = malloc(sizeof(Expr*) * m);
                if (!cs) { expr_free(nk); return NULL; }
                for (size_t j = 0; j < m; j++) cs[j] = NULL;
            }
            cs[k] = nk;
        }
        if (!cs) return NULL;
        for (size_t k = 0; k < m; k++)
            if (!cs[k]) cs[k] = expr_copy(point->data.function.args[k]);
        newpt = expr_new_function(expr_new_symbol(SYM_List), cs, m);
        free(cs);
    } else if (m == 1) {
        newpt = interp_numeric_coord(point);
        if (!newpt) return NULL;
    } else return NULL;
    size_t L = entry->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * L);
    if (!a) { expr_free(newpt); return NULL; }
    a[0] = newpt;
    for (size_t i = 1; i < L; i++) a[i] = expr_copy(entry->data.function.args[i]);
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), a, L);
    free(a);
    return out;
}

/* True for a scalar value or a (recursively) non-empty list of values/arrays. */
static bool is_real_or_array(const Expr* e) {
    if (is_scalar_value(e)) return true;
    if (e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List
        && e->data.function.arg_count > 0) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!is_real_or_array(e->data.function.args[i])) return false;
        return true;
    }
    return false;
}

/* Extract a non-negative integer from `e` into *out. */
static bool node_to_order(const Expr* e, int* out) {
    if (e && e->type == EXPR_INTEGER && e->data.integer >= 0
        && e->data.integer < 1000000) {
        *out = (int)e->data.integer;
        return true;
    }
    return false;
}

/*
 * Locate the bracketing interval for `x`: the largest index i with
 * xs[i] <= x, clamped to [0, n-2].  xs is strictly increasing, n >= 2.
 */
/* Largest i in [0, n-2] with xs[i] <= x < xs[i+1].  Branchless exponential
 * search: the data-dependent comparison feeds an arithmetic step rather than a
 * conditional branch, so a batch of UNPREDICTABLE (e.g. random) query points
 * costs no misprediction penalty.  On a 2000-knot grid this took a random 10^5
 * evaluation from ~260 ns/point to a few tens of ns/point (a naive
 * if/else binary search mispredicts ~half its iterations). */
static size_t bracket_interval(const double* xs, size_t n, double x) {
    if (x <= xs[0]) return 0;
    if (x >= xs[n - 1]) return n - 2;
    size_t pos = 0;
    size_t step = 1;
    while ((step << 1) <= n - 1) step <<= 1;   /* largest power of two <= n-1 */
    for (; step > 0; step >>= 1) {
        size_t next = pos + step;
        size_t adv = (next < n && xs[next] <= x) ? 1u : 0u;
        pos += adv * step;                     /* branchless advance */
    }
    return pos;
}

/*
 * interp_window_start --- the first node of the w-point stencil the default
 *   (piecewise Newton) method uses on the segment [x_i, x_{i+1}].
 *
 *   The stencil always holds both segment ends and grows one node at a time
 *   toward whichever outer neighbour lies nearer to the segment midpoint
 *   m = (x_i + x_{i+1})/2, so on unevenly spaced data the segment is
 *   interpolated from the data closest to it (issue #248), not from a window
 *   placed symmetrically by index.  When the two neighbours are equally far
 *   -- to a relative 64 ulps, so that a float grid meant to be uniform
 *   (Table[x, {x, 0, 1, 0.1}]) counts as uniform despite its rounding -- the
 *   node goes to the side that has received fewer so far, and to the right
 *   when both have as many.  On a uniform grid that is the index-centred
 *   window, with the extra node of an even order on the right.  This is the
 *   reference system's choice: it was fitted against it on 28,208 segments
 *   (orders 1-7; integer, uneven, and rounded-uniform float grids), including
 *   the exact switch at a relative gap difference of 2^-46.
 *
 *   node(g, j) returns abscissa j of the n stored nodes.  When `per`, the last
 *   stored node repeats the first one period P later, the n-1 distinct nodes
 *   continue cyclically, and the returned start may be negative (the window
 *   wraps; eval_dim unwraps it).  Otherwise the window is kept inside [0, n-1].
 *   w <= the number of distinct nodes; w <= 2 is just the segment itself.
 *   O(w), on the segment alone: no allocation, nothing scanned beyond the
 *   window.
 */
int64_t interp_window_start(double (*node)(const void* g, size_t j), const void* g,
                            size_t n, bool per, double P, size_t i, size_t w) {
    if (w <= 2) return (int64_t)i;
    /* nodes i and i+1 are stored (when periodic, node n-1 is the first node one
     * period on), so the midpoint needs no unwrapping */
    double mid = 0.5 * (node(g, i) + node(g, i + 1));
    /* The next candidate on each side, as a stored index plus a whole-period
     * offset, stepped incrementally: no integer division per evaluation. */
    size_t nd = per ? n - 1 : n;                 /* distinct nodes */
    bool lok = per || i > 0;                     /* a left candidate exists */
    bool rok = per || i + 2 < n;                 /* a right candidate exists */
    size_t lr = i > 0 ? i - 1 : nd - 1;
    double loff = i > 0 ? 0.0 : -P;
    size_t rr = i + 2;
    double roff = 0.0;
    if (per && rr >= nd) { rr -= nd; roff = P; }
    size_t nl = 0, nr = 0;
    for (size_t have = 2; have < w; have++) {
        bool left;
        if (!lok) left = false;
        else if (!rok) left = true;
        else {
            double a = mid - (node(g, lr) + loff);
            double b = (node(g, rr) + roff) - mid;
            double tol = 64.0 * DBL_EPSILON * (a > b ? a : b);
            if (fabs(a - b) <= tol) left = nl < nr;   /* tie: balance the sides */
            else left = a < b;
        }
        if (left) {
            nl++;
            if (lr > 0) lr--;
            else if (per) { lr = nd - 1; loff -= P; }
            else lok = false;
        } else {
            nr++;
            if (rr + 1 < nd) rr++;
            else if (per) { rr = 0; roff += P; }
            else rok = false;
        }
    }
    return (int64_t)i - (int64_t)nl;
}

/* node accessor for a plain double grid */
static double win_node_d(const void* g, size_t j) { return ((const double*)g)[j]; }

/* --- 1-D kernels (double) --------------------------------------------- */

/*
 * newton_deriv_eval:
 *   d-th derivative at p of the Newton divided-difference polynomial through
 *   the w window points (xs[k], ys[k]).  d >= w gives 0.
 */
/* Core, with caller-provided scratch: `c` (>= w doubles) and `val` (>= d+1
 * doubles).  Split out so a vectorised loop allocates the scratch once instead
 * of two malloc/free per query point (the dominant cost of a batch evaluation).*/
static double newton_deriv_eval_buf(const double* xs, const double* ys, size_t w,
                                    double p, size_t d, double* c, double* val) {
    for (size_t k = 0; k < w; k++) c[k] = ys[k];
    for (size_t j = 1; j < w; j++) {
        for (size_t k = w - 1; k >= j; k--) {
            c[k] = (c[k] - c[k - 1]) / (xs[k] - xs[k - j]);
            if (k == j) break;
        }
    }
    for (size_t t = 0; t <= d; t++) val[t] = 0.0;
    val[0] = c[w - 1];
    for (size_t ii = w - 1; ii-- > 0; ) {
        double dx = p - xs[ii];
        for (size_t t = d; t >= 1; t--) {
            val[t] = val[t] * dx + val[t - 1];
            if (t == 1) break;
        }
        val[0] = val[0] * dx + c[ii];
    }
    double fact = 1.0;
    for (size_t t = 2; t <= d; t++) fact *= (double)t;
    return fact * val[d];
}

static double newton_deriv_eval(const double* xs, const double* ys,
                                size_t w, double p, size_t d) {
    double* c = malloc(sizeof(double) * w);
    double* val = malloc(sizeof(double) * (d + 1));
    double result = newton_deriv_eval_buf(xs, ys, w, p, d, c, val);
    free(c);
    free(val);
    return result;
}

/*
 * spline_eval:
 *   d-th derivative at p of the natural cubic spline through the n points
 *   (xs, ys).  Natural boundary: second derivative 0 at both ends.  For n == 2
 *   this reduces to the straight line.  d >= 4 gives 0.
 */
/* Natural cubic spline node second derivatives (M[0] = M[n-1] = 0), by the
 * Thomas algorithm, O(n).  Returns a malloc'd M[n] (caller frees).  Split out
 * from spline_eval so a vectorised evaluation can solve the system ONCE and
 * reuse M across every query point instead of re-solving per point. */
static double* spline_solve_M(const double* xs, const double* ys, size_t n) {
    double* M = calloc(n, sizeof(double));     /* second derivatives at nodes */
    if (n >= 3) {
        size_t ni = n - 2;                     /* interior unknowns M[1..n-2] */
        double* cc = malloc(sizeof(double) * ni);
        double* rr = malloc(sizeof(double) * ni);
        for (size_t j = 0; j < ni; j++) {
            size_t i = j + 1;
            double h0 = xs[i] - xs[i - 1], h1 = xs[i + 1] - xs[i];
            double diag = 2.0 * (h0 + h1), sub = h0, sup = h1;
            double d0 = (ys[i] - ys[i - 1]) / h0, d1 = (ys[i + 1] - ys[i]) / h1;
            double rhs = 6.0 * (d1 - d0);
            if (j == 0) { cc[j] = sup / diag; rr[j] = rhs / diag; }
            else {
                double denom = diag - sub * cc[j - 1];
                cc[j] = sup / denom;
                rr[j] = (rhs - sub * rr[j - 1]) / denom;
            }
        }
        M[n - 2] = rr[ni - 1];
        for (size_t j = ni - 1; j-- > 0; ) M[j + 1] = rr[j] - cc[j] * M[j + 2];
        free(cc); free(rr);
    }
    return M;
}

/* d-th derivative at p of the natural cubic spline with precomputed node second
 * derivatives M (from spline_solve_M).  Binary-search interval, O(1) evaluate. */
static double spline_piece_eval(const double* xs, const double* ys, const double* M,
                                size_t n, double p, size_t d) {
    size_t i = bracket_interval(xs, n, p);
    double h = xs[i + 1] - xs[i];
    double A = xs[i + 1] - p, B = p - xs[i];
    double Mi = M[i], Mi1 = M[i + 1];
    double ci = ys[i] / h - Mi * h / 6.0, ci1 = ys[i + 1] / h - Mi1 * h / 6.0;
    switch (d) {
        case 0: return Mi * A * A * A / (6 * h) + Mi1 * B * B * B / (6 * h)
                       + ci * A + ci1 * B;
        case 1: return -Mi * A * A / (2 * h) + Mi1 * B * B / (2 * h) - ci + ci1;
        case 2: return Mi * A / h + Mi1 * B / h;
        case 3: return (Mi1 - Mi) / h;
        default: return 0.0;
    }
}

static double spline_eval(const double* xs, const double* ys,
                          size_t n, double p, size_t d) {
    double* M = spline_solve_M(xs, ys, n);
    double val = spline_piece_eval(xs, ys, M, n, p, d);
    free(M);
    return val;
}

/*
 * spline_eval_periodic:
 *   d-th derivative at p of the periodic (cyclic) cubic spline through the n
 *   distinct nodes (xs[0..n-1], ys[0..n-1]) with period P (so x_n = x_0 + P,
 *   y_n = y_0).  The C2 periodic conditions give a cyclic tridiagonal system for
 *   the node second derivatives, solved by Sherman-Morrison.  p is assumed
 *   already reduced into [x_0, x_0 + P).
 */
/* Periodic (cyclic) cubic spline node second derivatives, cyclic-tridiagonal via
 * Sherman-Morrison, O(n).  Returns malloc'd M[n] (caller frees).  Split from
 * spline_eval_periodic so the vectorised path solves it once. */
static double* spline_solve_M_periodic(const double* xs, const double* ys,
                                       size_t n, double P) {
    /* h[i] = x_{i+1} - x_i, with the wrap interval h[n-1] = (x_0 + P) - x_{n-1}. */
    double* h = malloc(sizeof(double) * n);
    for (size_t i = 0; i + 1 < n; i++) h[i] = xs[i + 1] - xs[i];
    h[n - 1] = (xs[0] + P) - xs[n - 1];

    double* M;
    if (n < 3) {
        /* Degenerate: treat as piecewise linear (M = 0). */
        M = calloc(n, sizeof(double));
    } else {
        /* Cyclic tridiagonal: a_i M_{i-1} + b_i M_i + c_i M_{i+1} = r_i (mod n). */
        double* a = malloc(sizeof(double) * n);
        double* b = malloc(sizeof(double) * n);
        double* c = malloc(sizeof(double) * n);
        double* r = malloc(sizeof(double) * n);
        for (size_t i = 0; i < n; i++) {
            double hm = h[(i + n - 1) % n], hi = h[i];
            a[i] = hm; b[i] = 2.0 * (hm + hi); c[i] = hi;
            double dnext = (ys[(i + 1) % n] - ys[i]) / hi;
            double dprev = (ys[i] - ys[(i + n - 1) % n]) / hm;
            r[i] = 6.0 * (dnext - dprev);
        }
        /* Sherman-Morrison: A = T + u v^T, where the corner entries a[0] (M_{n-1})
         * and c[n-1] (M_0) are moved into a rank-1 update. */
        double alpha = a[0], beta = c[n - 1];
        double gamma = -b[0];
        double* bb = malloc(sizeof(double) * n);
        for (size_t i = 0; i < n; i++) bb[i] = b[i];
        bb[0] = b[0] - gamma;
        bb[n - 1] = b[n - 1] - alpha * beta / gamma;
        /* Solve T y = r and T z = u (u = gamma e_0 + beta e_{n-1}). */
        double* u = calloc(n, sizeof(double));
        u[0] = gamma; u[n - 1] = beta;
        double* cp = malloc(sizeof(double) * n);
        double* y1 = malloc(sizeof(double) * n);
        double* z1 = malloc(sizeof(double) * n);
        /* Thomas on tridiag (a sub, bb diag, c super) for rhs r -> y1 and u -> z1. */
        cp[0] = c[0] / bb[0]; y1[0] = r[0] / bb[0]; z1[0] = u[0] / bb[0];
        for (size_t i = 1; i < n; i++) {
            double mden = bb[i] - a[i] * cp[i - 1];
            cp[i] = c[i] / mden;
            y1[i] = (r[i] - a[i] * y1[i - 1]) / mden;
            z1[i] = (u[i] - a[i] * z1[i - 1]) / mden;
        }
        for (size_t i = n - 1; i-- > 0; ) { y1[i] -= cp[i] * y1[i + 1]; z1[i] -= cp[i] * z1[i + 1]; }
        /* x = y1 - ((v . y1)/(1 + v . z1)) z1, with v = e_0 + (alpha/gamma) e_{n-1}. */
        double vy = y1[0] + (alpha / gamma) * y1[n - 1];
        double vz = z1[0] + (alpha / gamma) * z1[n - 1];
        double fac = vy / (1.0 + vz);
        M = malloc(sizeof(double) * n);
        for (size_t i = 0; i < n; i++) M[i] = y1[i] - fac * z1[i];
        free(a); free(b); free(c); free(r); free(bb); free(u); free(cp); free(y1); free(z1);
    }
    free(h);
    return M;
}

/* d-th derivative at p (already reduced into [x_0, x_0 + P)) of the periodic
 * cubic spline with precomputed node second derivatives M. */
static double spline_piece_eval_periodic(const double* xs, const double* ys,
                                         const double* M, size_t n, double P,
                                         double p, size_t d) {
    /* Interval i (0..n-1); interval n-1 is the wrap [x_{n-1}, x_0+P]. */
    size_t i = (p >= xs[n - 1]) ? n - 1 : bracket_interval(xs, n, p);
    double xL = xs[i], xR = (i + 1 < n) ? xs[i + 1] : xs[0] + P;
    double yL = ys[i], yR = (i + 1 < n) ? ys[i + 1] : ys[0];
    double ML = M[i], MR = (i + 1 < n) ? M[i + 1] : M[0];
    double hh = xR - xL, A = xR - p, B = p - xL;
    double cL = yL / hh - ML * hh / 6.0, cR = yR / hh - MR * hh / 6.0;
    switch (d) {
        case 0: return ML * A * A * A / (6 * hh) + MR * B * B * B / (6 * hh) + cL * A + cR * B;
        case 1: return -ML * A * A / (2 * hh) + MR * B * B / (2 * hh) - cL + cR;
        case 2: return ML * A / hh + MR * B / hh;
        case 3: return (MR - ML) / hh;
        default: return 0.0;
    }
}

static double spline_eval_periodic(const double* xs, size_t n, const double* ys,
                                   double P, double p, size_t d) {
    double* M = spline_solve_M_periodic(xs, ys, n, P);
    double val = spline_piece_eval_periodic(xs, ys, M, n, P, p, d);
    free(M);
    return val;
}

/* --- Hermite tensor-product machinery (double) ------------------------ */

static double dfact(int n) { double r = 1; for (int i = 2; i <= n; i++) r *= i; return r; }
static double falling(int p, int g) { double r = 1; for (int i = 0; i < g; i++) r *= (p - i); return r; }
static size_t ipow_sz(size_t base, size_t e) { size_t r = 1; while (e--) r *= base; return r; }

static void decode_mi(size_t idx, size_t m, int k, int* a) {
    for (size_t d = m; d-- > 0; ) { a[d] = (int)(idx % (size_t)(k + 1)); idx /= (size_t)(k + 1); }
}
static int mi_sum(const int* a, size_t m) { int s = 0; for (size_t d = 0; d < m; d++) s += a[d]; return s; }

/*
 * build_basis:
 *   Coefficients of the 2(k+1) one-dimensional Hermite basis polynomials on
 *   [0,1].  basis[(e*(k+1)+j)*(2k+2) + p] is the t^p coefficient of phi_{e,j},
 *   the degree-(2k+1) polynomial with phi^{(i)}(e') = delta(e,e') delta(j,i)
 *   for e' in {0,1}, i in {0..k}.  Caller frees.
 */
static double* build_basis(int k) {
    int D = 2 * k + 2, K1 = k + 1;
    double* basis = calloc((size_t)2 * K1 * D, sizeof(double));
    for (int e = 0; e < 2; e++) {
        for (int j = 0; j < K1; j++) {
            double* c = basis + ((size_t)(e * K1 + j)) * D;
            /* low coeffs c_0..c_k fixed by the t=0 conditions: c_i = g0_i / i! */
            for (int i = 0; i < K1; i++) c[i] = (e == 0 && i == j) ? 1.0 / dfact(i) : 0.0;
            /* solve (K1 x K1) system for the high coeffs c_{k+1..2k+1} from the
             * t=1 conditions P^{(i)}(1) = g1_i. */
            double A[16][16], rhs[16];
            for (int i = 0; i < K1; i++) {
                double s = 0;
                for (int p = i; p <= k; p++) s += c[p] * falling(p, i);
                double g1 = (e == 1 && i == j) ? 1.0 : 0.0;
                rhs[i] = g1 - s;
                for (int q = 0; q < K1; q++) { int p = k + 1 + q; A[i][q] = (p >= i) ? falling(p, i) : 0.0; }
            }
            for (int col = 0; col < K1; col++) {
                int piv = col;
                for (int r = col + 1; r < K1; r++) if (fabs(A[r][col]) > fabs(A[piv][col])) piv = r;
                if (piv != col) {
                    for (int cc = 0; cc < K1; cc++) { double t = A[col][cc]; A[col][cc] = A[piv][cc]; A[piv][cc] = t; }
                    double t = rhs[col]; rhs[col] = rhs[piv]; rhs[piv] = t;
                }
                for (int r = 0; r < K1; r++) if (r != col) {
                    double f = A[r][col] / A[col][col];
                    for (int cc = col; cc < K1; cc++) A[r][cc] -= f * A[col][cc];
                    rhs[r] -= f * rhs[col];
                }
            }
            for (int q = 0; q < K1; q++) c[k + 1 + q] = rhs[q] / A[q][q];
        }
    }
    return basis;
}

/* g-th derivative at t of the polynomial with coefficients c[0..deg]. */
static double phi_eval(const double* c, int deg, int g, double t) {
    double s = 0;
    for (int p = deg; p >= g; p--) s = s * t + c[p] * falling(p, g);
    return s;
}

/* --- parsed grid ------------------------------------------------------- */

typedef struct {
    size_t  m;
    size_t* nk;
    double** grid;
    size_t* stride;
    size_t  total;
    double* dmin;
    double* dmax;
    bool*   has_range;
    Expr**  entryAt;     /* data entry sitting at each flat grid node */
    double* V;           /* flat value tensor (value-only kernels), or NULL */
    bool*   periodic;    /* per-dimension periodicity, length m */
    double* period;      /* per-dimension period (grid span), 0 if aperiodic */
    /* Which component `V` currently holds, so that evaluating the same
     * interpolant at another point does not rebuild it -- see fill_values. */
    bool    v_valid;
    int     v_rank;
    int     v_cpath[16];
    /* Packed table (entryAt == NULL): the n x ncol float64 buffer the grid was
     * built from (borrowed from the cached table, which outlives this IFun) and
     * its row length.  ncol = m + 1 for value-only data; a 1-D table with K
     * supplied derivatives per node has ncol = K + 2 (rows x, y, y', ...). */
    const double* pk;
    size_t  pk_ncol;
    /* --- the 1-D machine fast path (if1_prepare / if1_eval) ---------------
     * One representation per (method, order) of a 1-D scalar-valued table, so
     * that evaluating at a point is a bracket and a Horner loop with no Expr
     * and no allocation.  Every machine surface -- the scalar REPL call, the
     * vectorised ifn[array], and the compiled opcode -- calls if1_eval on it,
     * so they agree bit for bit by construction.  fp_kind is one of the IF1_*
     * values below; fp_coef holds per-segment coefficients (IF1_NEWTON:
     * monomials in u = x - x_i; IF1_HERMITE: monomials in s = (x - x_i)/h_i)
     * and fp_M the spline second derivatives (IF1_SPLINE[_PER]). */
    int     fp_kind;        /* IF1_NONE until prepared, IF1_UNSUPPORTED on decline */
    int     fp_method;
    int     fp_order;
    int     fp_ncoef;
    double* fp_coef;        /* IF1_NEWTON coefficients; IF1_HERMITE node data */
    double* fp_M;           /* IF1_SPLINE* second derivatives; IF1_HERMITE h^a */
    double* fp_basis;       /* IF1_HERMITE: build_basis(k) */
    size_t  fp_hint;        /* last segment used: monotone sampling skips the search */
} IFun;

static void ifun_free(IFun* f) {
    if (f->grid) { for (size_t k = 0; k < f->m; k++) free(f->grid[k]); free(f->grid); }
    free(f->nk); free(f->stride); free(f->V);
    free(f->dmin); free(f->dmax); free(f->has_range); free(f->entryAt);
    free(f->periodic); free(f->period);
    free(f->fp_coef); free(f->fp_M); free(f->fp_basis);
    memset(f, 0, sizeof(*f));
}

static Expr* entry_value(Expr* entry) { return entry->data.function.args[1]; }

/* Coordinate k (0-based) of a data entry, given dimensionality m.  Accepts a
 * scalar coord (1-D value-only) or an {x1,...,xm} leading list. */
static Expr* entry_coord(Expr* entry, size_t m, size_t k) {
    Expr* point = entry->data.function.args[0];
    if (interp_is_list(point) && point->data.function.arg_count == m)
        return point->data.function.args[k];
    if (m == 1) return point;
    return NULL;
}

/* Ascending order for qsort. NaN cannot reach here: build_grid rejects a table
 * whose coordinates are not all node_to_double-convertible before this runs. */
static int cmp_double(const void* a, const void* b) {
    double x = *(const double*)a, y = *(const double*)b;
    return (x < y) ? -1 : (x > y) ? 1 : 0;
}

static size_t grid_index(const double* g, size_t len, double v) {
    size_t lo = 0, hi = len;
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        if (g[mid] < v) lo = mid + 1; else hi = mid;
    }
    return (lo < len && g[lo] == v) ? lo : len;
}

static size_t parse_domain_dim(Expr* domain) {
    if (!interp_is_list(domain)) return 0;
    return domain->data.function.arg_count;
}

/*
 * build_grid_packed:
 *   The packed-table twin of build_grid.  `table` is an n x (m+1) float64
 *   NDArray whose row i is [c_{i,1}, ..., c_{i,m}, v_i] (the m coordinates then
 *   the scalar value) -- the representation Interpolation/ListInterpolation build
 *   for machine-real, scalar-valued data.  Reads coordinates and the value column
 *   straight from the buffer, so it needs no per-entry Expr and never delists.
 *   Unlike the boxed path it fills the value tensor `V` DIRECTLY (there are no
 *   boxed entries to point `entryAt` at) and leaves `entryAt == NULL`, which is
 *   the signal every downstream reader uses to mean "packed, scalar-valued, V
 *   already filled".  Returns true on success (no leaks on failure).
 */
static bool build_grid_packed(Expr* domain, Expr* table, size_t m,
                              const bool* periodic, IFun* out) {
    memset(out, 0, sizeof(*out));
    if (!is_ndarray(table) || table->data.ndarray.rank != 2
        || table->data.ndarray.dtype != NDT_FLOAT64) return false;
    size_t npts = (size_t)table->data.ndarray.dims[0];
    size_t ncol = (size_t)table->data.ndarray.dims[1];
    /* value-only rows [c1..cm, v]; a 1-D table may also carry K supplied
     * derivatives per node, rows [x, y, y', ..., y^(K)] (ptab_K) */
    if (ncol < m + 1 || (ncol != m + 1 && m != 1) || npts < 2) return false;
    const double* buf = (const double*)table->data.ndarray.data;

    size_t*  nk     = calloc(m, sizeof(size_t));
    double** grid   = calloc(m, sizeof(double*));
    size_t*  stride = calloc(m, sizeof(size_t));
    double*  dmin   = calloc(m, sizeof(double));
    double*  dmax   = calloc(m, sizeof(double));
    bool*    hasr   = calloc(m, sizeof(bool));
    double*  V      = NULL;
    bool*    filled = NULL;
    bool*    per    = NULL;
    double*  perd   = NULL;
    if (!nk || !grid || !stride || !dmin || !dmax || !hasr) goto fail;

    /* Distinct ascending abscissae per axis, exactly as build_grid does. */
    for (size_t k = 0; k < m; k++) {
        grid[k] = malloc(sizeof(double) * npts);
        if (!grid[k]) goto fail;
        for (size_t i = 0; i < npts; i++) grid[k][i] = buf[i * ncol + k];
        qsort(grid[k], npts, sizeof(double), cmp_double);
        size_t len = 0;
        for (size_t i = 0; i < npts; i++)
            if (len == 0 || grid[k][i] != grid[k][len - 1]) grid[k][len++] = grid[k][i];
        nk[k] = len;
        if (len < 2) goto fail;
    }

    size_t total = 1;
    for (size_t k = 0; k < m; k++) total *= nk[k];
    stride[m - 1] = 1;
    for (size_t k = m - 1; k-- > 0; ) stride[k] = stride[k + 1] * nk[k + 1];

    V = malloc(sizeof(double) * total);
    filled = calloc(total, sizeof(bool));
    if (!V || !filled) goto fail;
    for (size_t i = 0; i < npts; i++) {
        size_t flat = 0;
        for (size_t k = 0; k < m; k++)
            flat += grid_index(grid[k], nk[k], buf[i * ncol + k]) * stride[k];
        V[flat] = buf[i * ncol + m];              /* value column */
        filled[flat] = true;
    }
    for (size_t i = 0; i < total; i++) if (!filled[i]) goto fail;  /* incomplete grid */
    free(filled); filled = NULL;

    for (size_t k = 0; k < m; k++) {
        Expr* iv = domain->data.function.args[k];
        if (interp_is_list(iv) && iv->data.function.arg_count == 2
            && node_to_double(iv->data.function.args[0], &dmin[k])
            && node_to_double(iv->data.function.args[1], &dmax[k]))
            hasr[k] = true;
    }

    per  = calloc(m, sizeof(bool));
    perd = calloc(m, sizeof(double));
    if (!per || !perd) goto fail;
    for (size_t k = 0; k < m; k++) {
        per[k] = periodic && periodic[k];
        perd[k] = per[k] ? (grid[k][nk[k] - 1] - grid[k][0]) : 0.0;
    }

    out->m = m; out->nk = nk; out->grid = grid; out->stride = stride;
    out->total = total; out->dmin = dmin; out->dmax = dmax; out->has_range = hasr;
    out->entryAt = NULL;                 /* packed: no boxed entries */
    out->pk = buf; out->pk_ncol = ncol;
    out->V = V; out->v_valid = true; out->v_rank = 0;
    out->periodic = per; out->period = perd;
    return true;

fail:
    if (grid) { for (size_t k = 0; k < m; k++) free(grid[k]); free(grid); }
    free(nk); free(stride); free(dmin); free(dmax); free(hasr);
    free(V); free(filled); free(per); free(perd);
    return false;
}

/*
 * build_grid:
 *   Parse `domain` and `table` into the tensor grid (abscissae, strides, node
 *   -> entry map, domain bounds).  Validates that coordinates are numeric and
 *   that the points fill the full Cartesian product.  Does NOT inspect values
 *   or derivative tensors.  Returns true on success (no leaks on failure).
 */
static bool build_grid(Expr* domain, Expr* table, size_t m,
                       const bool* periodic, IFun* out) {
    if (is_ndarray(table)) return build_grid_packed(domain, table, m, periodic, out);
    memset(out, 0, sizeof(*out));
    if (!interp_is_list(table)) return false;
    size_t npts = table->data.function.arg_count;
    if (npts < 2) return false;

    for (size_t i = 0; i < npts; i++) {
        Expr* e = table->data.function.args[i];
        if (!interp_is_list(e) || e->data.function.arg_count < 2) return false;
        double tmp;
        for (size_t k = 0; k < m; k++) {
            Expr* ck = entry_coord(e, m, k);
            if (!ck || !node_to_double(ck, &tmp)) return false;
        }
    }

    size_t*  nk     = calloc(m, sizeof(size_t));
    double** grid   = calloc(m, sizeof(double*));
    size_t*  stride = calloc(m, sizeof(size_t));
    double*  dmin   = calloc(m, sizeof(double));
    double*  dmax   = calloc(m, sizeof(double));
    bool*    hasr   = calloc(m, sizeof(bool));
    Expr**   eat    = NULL;
    if (!nk || !grid || !stride || !dmin || !dmax || !hasr) goto fail;

    /* Gather then sort-and-unique, rather than inserting one coordinate at a
     * time into a sorted array. grid_insert scans from the front for the
     * insertion point, so a table whose coordinates ARRIVE IN ORDER -- which is
     * every table produced by Table[{x, f[x]}, {x, a, b, dx}] -- walked the
     * whole grid built so far on every one of its npts insertions: O(npts^2),
     * and the dominant cost of using a large interpolant at all. Building the
     * grid for a 160,000-node table took 4.96 s; it is now 21 ms.
     *
     * The result is identical: both produce the ascending distinct coordinates,
     * and grid_index still binary-searches it. */
    for (size_t k = 0; k < m; k++) {
        grid[k] = malloc(sizeof(double) * npts);
        if (!grid[k]) goto fail;
        for (size_t i = 0; i < npts; i++)
            node_to_double(entry_coord(table->data.function.args[i], m, k),
                           &grid[k][i]);
        qsort(grid[k], npts, sizeof(double), cmp_double);
        size_t len = 0;
        for (size_t i = 0; i < npts; i++)
            if (len == 0 || grid[k][i] != grid[k][len - 1]) grid[k][len++] = grid[k][i];
        nk[k] = len;
        if (len < 2) goto fail;
    }

    size_t total = 1;
    for (size_t k = 0; k < m; k++) total *= nk[k];
    stride[m - 1] = 1;
    for (size_t k = m - 1; k-- > 0; ) stride[k] = stride[k + 1] * nk[k + 1];

    eat = calloc(total, sizeof(Expr*));
    if (!eat) goto fail;
    for (size_t i = 0; i < npts; i++) {
        Expr* e = table->data.function.args[i];
        size_t flat = 0;
        for (size_t k = 0; k < m; k++) {
            double v;
            node_to_double(entry_coord(e, m, k), &v);
            flat += grid_index(grid[k], nk[k], v) * stride[k];
        }
        eat[flat] = e;
    }
    for (size_t i = 0; i < total; i++) if (!eat[i]) goto fail;  /* incomplete grid */

    for (size_t k = 0; k < m; k++) {
        Expr* iv = domain->data.function.args[k];
        if (interp_is_list(iv) && iv->data.function.arg_count == 2
            && node_to_double(iv->data.function.args[0], &dmin[k])
            && node_to_double(iv->data.function.args[1], &dmax[k]))
            hasr[k] = true;
    }

    bool*   per  = calloc(m, sizeof(bool));
    double* perd = calloc(m, sizeof(double));
    if (!per || !perd) { free(per); free(perd); goto fail; }
    for (size_t k = 0; k < m; k++) {
        per[k] = periodic && periodic[k];
        perd[k] = per[k] ? (grid[k][nk[k] - 1] - grid[k][0]) : 0.0;
    }

    out->m = m; out->nk = nk; out->grid = grid; out->stride = stride;
    out->total = total; out->dmin = dmin; out->dmax = dmax; out->has_range = hasr;
    out->entryAt = eat; out->periodic = per; out->period = perd;
    return true;

fail:
    if (grid) { for (size_t k = 0; k < m; k++) free(grid[k]); free(grid); }
    free(nk); free(stride); free(dmin); free(dmax); free(hasr); free(eat);
    return false;
}

/* --- the per-table native cache ---------------------------------------
 *
 * Everything interp_apply needs to know about an object before it can evaluate
 * at a point is a function of the object's TABLE alone: the parsed tensor grid
 * (abscissae, strides, value tensor), the facts that take a walk over every node
 * to establish (supplied-derivative count, arbitrary precision, complex values,
 * a jump in a 1-D table), and the 1-D fast-path coefficients.  Recomputing any
 * of them per evaluated point makes the cost of a point scale with the size of
 * the table.  So they are computed once per table and kept here, in an IfEntry
 * keyed on the table's IDENTITY.
 *
 * Several live tables, not one.  The cache used to hold a single table (three
 * separate single-entry memos), and the commonest use of all defeated it: an
 * NDSolve solution has one interpolant per unknown, and evaluating the rule list
 * {x[t] -> ifx[t], y[t] -> ify[t], z[t] -> ifz[t]} at a numeric t evaluates all
 * three, so the memo alternated x, y, z and every point rebuilt three grids from
 * scratch (issue #205: `Plot[x[t] /. sol, ...]` spent its time in build_grid,
 * common_scan_inexact and qsort).
 *
 * Identity is a sound key: an entry holds a reference to its table (expr_copy is
 * a refcount bump), so the address cannot be recycled while it is cached, and a
 * shared expression is immutable.  A table that only this cache still references
 * (refcount 1) belongs to an object nobody can reach any more; such entries are
 * the first to be reclaimed, and otherwise the least recently used one goes.
 * Machine data and MPFR data are both cached; the MPFR kernels read the table
 * themselves and use only the facts. */

#define IF_CACHE_SLOTS 32

typedef struct {
    Expr*    table;          /* owned reference; the key.  NULL = free slot */
    uint64_t tick;           /* last use, for LRU eviction */
    /* facts (computed when the entry is made) */
    int      Ksupplied;      /* table_Ksupplied: -1 malformed, 0 value-only, K;
                              * for a packed table it depends on m, see entry_K */
#ifdef USE_MPFR
    bool     is_mpfr;
    CommonInexactInfo inexact;
#endif
    /* complex-valued data, split once into real and imaginary tables */
    bool     cplx_known, complex;
    Expr*    re;
    Expr*    im;
    /* first repeated abscissa of a 1-D boxed table (0 = none) */
    bool     jump_known;
    size_t   first_jump;
    /* the parsed grid, for one (domain, periodic): almost always the only one */
    bool     grid_valid;
    Expr*    domain;         /* owned reference */
    size_t   m;
    bool     has_periodic;
    bool*    periodic;       /* owned copy, length m, or NULL */
    IFun     f;
} IfEntry;

static IfEntry  g_if_cache[IF_CACHE_SLOTS];
static uint64_t g_if_tick;
static int      g_if_last = -1;      /* most recently used slot */

static int table_Ksupplied(Expr* table, size_t m);

static void if_entry_clear(IfEntry* e) {
    expr_free(e->table);
    expr_free(e->re);
    expr_free(e->im);
    expr_free(e->domain);
    free(e->periodic);
    ifun_free(&e->f);
    memset(e, 0, sizeof(*e));
}

/* The entry for `table`, made (with its facts) on a miss.  Never NULL. */
static IfEntry* if_entry_get(Expr* table) {
    uint64_t tick = ++g_if_tick;
    if (g_if_last >= 0 && g_if_cache[g_if_last].table == table) {
        g_if_cache[g_if_last].tick = tick;
        return &g_if_cache[g_if_last];
    }
    for (int i = 0; i < IF_CACHE_SLOTS; i++)
        if (g_if_cache[i].table == table) {
            g_if_cache[i].tick = tick; g_if_last = i; return &g_if_cache[i];
        }
    /* A miss.  First release every entry whose table only this cache still
     * holds: its object is gone and nothing can ask for it again, so its
     * parsed data is dead weight (a loop that builds and drops interpolants
     * would otherwise keep up to IF_CACHE_SLOTS dead tables alive).  Then take
     * a free slot, else the least recently used one. */
    int slot = -1, lru = -1;
    for (int i = 0; i < IF_CACHE_SLOTS; i++) {
        IfEntry* e = &g_if_cache[i];
        if (e->table && e->table->refcount <= 1) if_entry_clear(e);
        if (!e->table) { if (slot < 0) slot = i; continue; }
        if (lru < 0 || e->tick < g_if_cache[lru].tick) lru = i;
    }
    if (slot < 0) slot = lru;
    IfEntry* e = &g_if_cache[slot];
    if_entry_clear(e);
    e->table = expr_copy(table);
    e->tick = tick;
    e->Ksupplied = is_ndarray(table) ? 0 : table_Ksupplied(table, 0);
#ifdef USE_MPFR
    /* A packed float64 table is machine-precision by construction: skip the
     * O(n) generic scanner (which would materialise a packed List anyway). */
    if (is_ndarray(table)) {
        e->is_mpfr = false;
        e->inexact = (CommonInexactInfo){0};
        e->inexact.has_inexact = true;
        e->inexact.min_bits = 53;
    } else {
        /* Arbitrary-precision data: every inexact leaf is an MPFR number above
         * machine precision.  (numeric_expr_is_mpfr looks at a scalar only, so
         * it never saw the MPFR leaves of a table: an NDSolve solution computed
         * at WorkingPrecision -> 40 then evaluated at an exact point fell to
         * the double kernels and lost all but ~8 of its digits.) */
        e->inexact = common_scan_inexact(table);
        e->is_mpfr = e->inexact.has_inexact && e->inexact.min_bits > 53;
    }
#endif
    g_if_last = slot;
    return e;
}

/* Supplied derivatives per node of the entry's table for an m-dimensional
 * object (a packed table's row length means different things for different m). */
static int entry_K(const IfEntry* e, size_t m) {
    return is_ndarray(e->table) ? table_Ksupplied(e->table, m) : e->Ksupplied;
}

static bool interp_has_complex(const Expr* e);
static Expr* interp_table_part(const Expr* table, int part);

/* Whether the entry's (boxed) table holds complex values; on first ask the
 * table is scanned once and, if complex, split into its real and imaginary
 * tables (ent->re / ent->im) for interp_complex_apply.  A packed table is real. */
static bool if_entry_complex(IfEntry* ent) {
    Expr* table = ent->table;
    if (ent->cplx_known) return ent->complex;
    ent->cplx_known = true;
    ent->complex = false;
    if (is_ndarray(table) || !interp_is_list(table)) return false;
    bool cx = false;
    for (size_t i = 0; i < table->data.function.arg_count && !cx; i++) {
        Expr* en = table->data.function.args[i];
        if (!interp_is_list(en)) break;
        for (size_t j = 1; j < en->data.function.arg_count && !cx; j++)
            cx = interp_has_complex(en->data.function.args[j]);
    }
    if (cx) {
        for (size_t i = 0; i < table->data.function.arg_count; i++) {
            Expr* en = table->data.function.args[i];
            if (!interp_is_list(en) || en->data.function.arg_count < 2) return false;
        }
    }
    ent->complex = cx;
    ent->re = cx ? interp_table_part(table, 0) : NULL;
    ent->im = cx ? interp_table_part(table, 1) : NULL;
    return cx;
}

/* Index of the first repeated abscissa of a 1-D boxed table (a jump, see
 * interp_apply_jump), or 0 when there is none; found once per table. */
static size_t if_entry_first_jump(IfEntry* ent) {
    if (ent->jump_known) return ent->first_jump;
    Expr* table = ent->table;
    ent->jump_known = true;
    ent->first_jump = 0;
    if (is_ndarray(table) || !interp_is_list(table)) return 0;
    size_t n = table->data.function.arg_count;
    for (size_t i = 1; i < n; i++) {
        Expr* a = table->data.function.args[i - 1];
        Expr* b = table->data.function.args[i];
        if (!interp_is_list(a) || !interp_is_list(b)) return 0;
        Expr* ca = entry_coord(a, 1, 0);
        Expr* cb = entry_coord(b, 1, 0);
        if (ca && cb && expr_eq(ca, cb)) { ent->first_jump = i; break; }
    }
    return ent->first_jump;
}

/* Element-wise compare the entry's periodicity against (periodic, periodic!=NULL). */
static bool if_periodic_match(const IfEntry* e, const bool* periodic, size_t m) {
    bool has = (periodic != NULL);
    if (e->has_periodic != has) return false;
    if (!has) return true;
    for (size_t k = 0; k < m; k++)
        if (e->periodic[k] != periodic[k]) return false;
    return true;
}

/*
 * if_entry_grid:
 *   The parsed grid of the entry's table for (domain, m, periodic), building it
 *   on first use (or when an object over the same table carries a different
 *   domain or periodicity -- a rebuild in place).  The IFun is owned by the
 *   entry: do NOT ifun_free it.  NULL when the grid is malformed.
 */
static IFun* if_entry_grid(IfEntry* e, Expr* domain, size_t m, const bool* periodic) {
    /* An all-False periodicity is no periodicity: one key for both spellings,
     * so the objects of a table that do and do not carry the slot share a grid. */
    if (periodic) {
        bool any = false;
        for (size_t k = 0; k < m; k++) any = any || periodic[k];
        if (!any) periodic = NULL;
    }
    if (e->grid_valid && e->m == m && if_periodic_match(e, periodic, m)
        && (e->domain == domain || expr_eq(e->domain, domain)))
        return &e->f;
    ifun_free(&e->f);
    expr_free(e->domain);
    free(e->periodic);
    e->domain = NULL; e->periodic = NULL; e->grid_valid = false;
    e->m = m;
    e->has_periodic = (periodic != NULL);
    if (periodic) {
        e->periodic = malloc(sizeof(bool) * m);
        if (!e->periodic) return NULL;
        memcpy(e->periodic, periodic, sizeof(bool) * m);
    }
    /* Built against the entry's own references so f.entryAt / f.pk point into
     * memory that lives exactly as long as the IFun. */
    e->domain = expr_copy(domain);
    if (!build_grid(e->domain, e->table, m, e->periodic, &e->f)) return NULL;
    e->grid_valid = true;
    return &e->f;
}

/* The grid for an object's (domain, table, m, periodic) -- the old
 * grid_cache_get, now a lookup in the per-table cache.  Borrowed. */
static IFun* grid_cache_get(Expr* domain, Expr* table, size_t m,
                            const bool* periodic) {
    return if_entry_grid(if_entry_get(table), domain, m, periodic);
}

static bool value_component(Expr* entry, const int* cpath, int vrank, double* out);
static bool if1_prepare(IFun* f, int K, int method, int order);
static double if1_eval(IFun* f, double x, int der);

/*
 * Fill the flat value tensor (component `cpath` of each node value).
 *
 * MEMOISED ON THE COMPONENT, because it is O(number of nodes) and was being run
 * once per EVALUATION POINT. `V` is a function of the table and the component
 * alone -- nothing here depends on where the interpolant is being evaluated --
 * yet eval_component_double called it unconditionally, so evaluating a 10^4-node
 * interpolant at 10^4 points walked 10^8 table entries, converting each Expr to
 * a double, and did 10^4 malloc/free pairs of 80 kB. That is what made the
 * per-point cost scale with the TABLE size instead of being constant: 151 us per
 * point at 10^4 nodes and 906 us at 5x10^4.
 *
 * `f` is owned by the grid cache and lives as long as the table it was built
 * from (grid_cache_get rebuilds it whenever either changes), so the memo is
 * valid for exactly as long as `f` is. Array-valued data evaluates one component
 * per point and so still refills per component -- correct, and no worse than
 * before; the scalar case, which is nearly all of them, refills once ever.
 */
static bool fill_values(IFun* f, const int* cpath, int vrank) {
    if (f->v_valid && f->v_rank == vrank && vrank <= 16) {
        bool same = true;
        for (int d = 0; d < vrank; d++)
            if (f->v_cpath[d] != cpath[d]) { same = false; break; }
        if (same) return true;
    }
    free(f->V);
    f->V = malloc(sizeof(double) * f->total);
    if (!f->V) return false;
    f->v_valid = false;
    for (size_t i = 0; i < f->total; i++)
        if (!value_component(f->entryAt[i], cpath, vrank, &f->V[i])) return false;
    if (vrank <= 16) {
        f->v_rank = vrank;
        for (int d = 0; d < vrank; d++) f->v_cpath[d] = cpath[d];
        f->v_valid = true;
    }
    return true;
}

/* --- value-only tensor evaluation (default / spline) ------------------ */

typedef struct {
    const IFun*   f;
    const double* p;
    const int*    ders;
    const int64_t* s;       /* signed window start (may be negative when periodic) */
    const size_t* w;
    int           kernel;   /* 0 = newton, 1 = spline */
} EvalCtx;

static double eval_dim(const EvalCtx* ctx, size_t k, size_t base) {
    const IFun* f = ctx->f;
    size_t wk = ctx->w[k];
    int64_t start = ctx->s[k];
    bool per = f->periodic && f->periodic[k];
    size_t ndist = per ? f->nk[k] - 1 : f->nk[k];
    double P = per ? f->period[k] : 0.0;

    double* xs = malloc(sizeof(double) * wk);
    double* tmp = malloc(sizeof(double) * wk);
    for (size_t t = 0; t < wk; t++) {
        int64_t j = start + (int64_t)t;
        size_t r; double xoff;
        if (per) {
            int64_t nd = (int64_t)ndist;
            int64_t rr = ((j % nd) + nd) % nd;
            xoff = (double)((j - rr) / nd) * P;
            r = (size_t)rr;
        } else { r = (size_t)j; xoff = 0.0; }
        xs[t] = f->grid[k][r] + xoff;
        size_t off = base + r * f->stride[k];
        tmp[t] = (k + 1 == f->m) ? f->V[off] : eval_dim(ctx, k + 1, off);
    }
    double res;
    if (ctx->kernel == 1)
        res = per ? spline_eval_periodic(xs, wk, tmp, P, ctx->p[k], (size_t)ctx->ders[k])
                  : spline_eval(xs, tmp, wk, ctx->p[k], (size_t)ctx->ders[k]);
    else
        res = newton_deriv_eval(xs, tmp, wk, ctx->p[k], (size_t)ctx->ders[k]);
    free(xs); free(tmp);
    return res;
}

/* --- supplied/estimated mixed-derivative tensor (Hermite) ------------- */

/* Navigate the component path `cpath` (length vrank) into a value/derivative
 * tensor `t` (its outermost vrank axes index the value-array components). */
static Expr* descend_cpath(Expr* t, const int* cpath, int vrank) {
    for (int d = 0; d < vrank; d++) {
        if (!interp_is_list(t) || (int)t->data.function.arg_count <= cpath[d]) return NULL;
        t = t->data.function.args[cpath[d]];
    }
    return t;
}

/* The scalar value of component `cpath` at node `entry` (vrank == 0 -> scalar
 * value). */
static bool value_component(Expr* entry, const int* cpath, int vrank, double* out) {
    Expr* t = descend_cpath(entry->data.function.args[1], cpath, vrank);
    return t && node_to_double(t, out);
}

/* D^a f_component at the node held in `entry` (a has total order s = mi_sum(a));
 * read from the supplied s-th derivative tensor (s==0 -> the value).  For
 * array-valued data, `cpath` (length vrank) selects the value-array component;
 * the derivative axes follow the component axes. */
static bool extract_supplied(Expr* entry, size_t m, const int* cpath, int vrank,
                             const int* a, int s, double* out) {
    if ((size_t)(1 + s) >= entry->data.function.arg_count) return false;
    Expr* t = descend_cpath(entry->data.function.args[1 + s], cpath, vrank);
    if (!t) return false;
    if (m == 1) {
        /* 1-D derivatives are scalars (D[f,x], D[f,{x,2}], ...).  Tolerate the
         * occasional singleton-list wrapping {df}. */
        while (interp_is_list(t) && t->data.function.arg_count == 1) t = t->data.function.args[0];
        return node_to_double(t, out);
    }
    /* m >= 2: navigate the rank-s derivative tensor with the index sequence of a
     * (dimension d repeated a_d times). */
    for (size_t d = 0; d < m; d++) {
        for (int r = 0; r < a[d]; r++) {
            if (!interp_is_list(t) || t->data.function.arg_count != m) return false;
            t = t->data.function.args[d];
        }
    }
    return node_to_double(t, out);
}

/* Estimate d/dx_d of the field F over the grid (3-point parabola interior,
 * one-sided at the ends; cyclic central differences on a periodic dimension),
 * writing into G. */
static void fd_apply(const IFun* g, size_t d, const double* F, double* G) {
    size_t nd = g->nk[d], st = g->stride[d];
    const double* xs = g->grid[d];
    bool per = g->periodic && g->periodic[d];
    if (per && nd >= 3) {
        size_t ndist = nd - 1;          /* node nd-1 ≡ node 0 */
        double P = g->period[d];
        for (size_t n = 0; n < g->total; n++) {
            size_t id = (n / st) % nd;
            size_t base = n - id * st;
            size_t idm = (id == nd - 1) ? 0 : id;       /* duplicate maps to node 0 */
            size_t L = (idm + ndist - 1) % ndist, R = (idm + 1) % ndist;
            double xc = xs[idm];
            double xl = xs[L] - (idm == 0 ? P : 0.0);
            double xr = xs[R] + (idm == ndist - 1 ? P : 0.0);
            double h0 = xc - xl, h1 = xr - xc;
            double d0 = (F[base + idm * st] - F[base + L * st]) / h0;
            double d1 = (F[base + R * st] - F[base + idm * st]) / h1;
            G[n] = (h1 * d0 + h0 * d1) / (h0 + h1);
        }
        return;
    }
    for (size_t n = 0; n < g->total; n++) {
        size_t id = (n / st) % nd;
        size_t base = n - id * st;
        double val;
        if (nd == 1) { val = 0; }
        else if (nd == 2) { val = (F[base + st] - F[base]) / (xs[1] - xs[0]); }
        else if (id == 0) {
            double h0 = xs[1] - xs[0], h1 = xs[2] - xs[1];
            double d0 = (F[base + st] - F[base]) / h0;
            double d1 = (F[base + 2 * st] - F[base + st]) / h1;
            val = ((2 * h0 + h1) * d0 - h0 * d1) / (h0 + h1);
        } else if (id == nd - 1) {
            double h0 = xs[nd - 2] - xs[nd - 3], h1 = xs[nd - 1] - xs[nd - 2];
            double d0 = (F[base + (nd - 2) * st] - F[base + (nd - 3) * st]) / h0;
            double d1 = (F[base + (nd - 1) * st] - F[base + (nd - 2) * st]) / h1;
            val = ((2 * h1 + h0) * d1 - h1 * d0) / (h0 + h1);
        } else {
            double h0 = xs[id] - xs[id - 1], h1 = xs[id + 1] - xs[id];
            double d0 = (F[base + id * st] - F[base + (id - 1) * st]) / h0;
            double d1 = (F[base + (id + 1) * st] - F[base + id * st]) / h1;
            val = (h1 * d0 + h0 * d1) / (h0 + h1);
        }
        G[n] = val;
    }
}

/*
 * build_T:
 *   Full mixed-derivative tensor T[node*dcount + idx], idx enumerating the
 *   multi-indices a in {0..k}^m.  Supplied (sum(a) <= K) entries are read from
 *   the data; the rest are estimated by finite-differencing a supplied
 *   order-K derivative.  Returns NULL on malformed data.
 */
static double* build_T(const IFun* g, size_t m, int K, int k,
                       const int* cpath, int vrank) {
    size_t dcount = ipow_sz((size_t)(k + 1), m);
    double* T = malloc(sizeof(double) * g->total * dcount);
    int* a = malloc(sizeof(int) * m);
    int* b = malloc(sizeof(int) * m);
    double* F = malloc(sizeof(double) * g->total);
    double* Gtmp = malloc(sizeof(double) * g->total);
    bool ok = T && a && b && F && Gtmp;
    for (size_t idx = 0; ok && idx < dcount; idx++) {
        decode_mi(idx, m, k, a);
        int s = mi_sum(a, m);
        if (s <= K) {
            for (size_t n = 0; n < g->total; n++) {
                double v;
                if (!extract_supplied(g->entryAt[n], m, cpath, vrank, a, s, &v)) { ok = false; break; }
                T[n * dcount + idx] = v;
            }
        } else {
            int rem = K;
            for (size_t d = 0; d < m; d++) { int bd = a[d] < rem ? a[d] : rem; b[d] = bd; rem -= bd; }
            for (size_t n = 0; n < g->total; n++) {
                double v;
                if (!extract_supplied(g->entryAt[n], m, cpath, vrank, b, K, &v)) { ok = false; break; }
                F[n] = v;
            }
            if (!ok) break;
            for (size_t d = 0; d < m; d++) {
                int e = a[d] - b[d];
                for (int r = 0; r < e; r++) { fd_apply(g, d, F, Gtmp); double* sw = F; F = Gtmp; Gtmp = sw; }
            }
            for (size_t n = 0; n < g->total; n++) T[n * dcount + idx] = F[n];
        }
    }
    free(a); free(b); free(F); free(Gtmp);
    if (!ok) { free(T); return NULL; }
    return T;
}

/*
 * hermite_tensor_eval:
 *   Evaluate the ders-th mixed derivative of the tensor-product Hermite
 *   interpolant at p, using the mixed-derivative tensor T and the 1-D basis.
 */
static double hermite_tensor_eval(const IFun* g, const double* T, size_t dcount,
                                  size_t m, int k, const double* basis, int D,
                                  const double* p, const int* ders) {
    int* lo = malloc(sizeof(int) * m);
    double* h = malloc(sizeof(double) * m);
    double* t = malloc(sizeof(double) * m);
    double* factor = malloc(sizeof(double) * m * 2 * (size_t)(k + 1));
    int* a = malloc(sizeof(int) * m);
    int* c = malloc(sizeof(int) * m);

    for (size_t d = 0; d < m; d++) {
        size_t i = bracket_interval(g->grid[d], g->nk[d], p[d]);
        lo[d] = (int)i;
        h[d] = g->grid[d][i + 1] - g->grid[d][i];
        t[d] = (p[d] - g->grid[d][i]) / h[d];
        for (int cd = 0; cd < 2; cd++)
            for (int ad = 0; ad <= k; ad++) {
                const double* coeffs = basis + ((size_t)(cd * (k + 1) + ad)) * D;
                double phi = phi_eval(coeffs, 2 * k + 1, ders[d], t[d]);
                factor[(d * 2 + cd) * (size_t)(k + 1) + ad] = phi * pow(h[d], (double)(ad - ders[d]));
            }
    }

    double result = 0;
    size_t ncorner = (size_t)1 << m;
    for (size_t cc = 0; cc < ncorner; cc++) {
        for (size_t d = 0; d < m; d++) c[d] = (int)((cc >> d) & 1);
        size_t node = 0;
        for (size_t d = 0; d < m; d++) node += (size_t)(lo[d] + c[d]) * g->stride[d];
        for (size_t idx = 0; idx < dcount; idx++) {
            double term = T[node * dcount + idx];
            if (term == 0.0) continue;
            decode_mi(idx, m, k, a);
            for (size_t d = 0; d < m; d++)
                term *= factor[(d * 2 + c[d]) * (size_t)(k + 1) + a[d]];
            result += term;
        }
    }
    free(lo); free(h); free(t); free(factor); free(a); free(c);
    return result;
}

/* 1-D two-point Hermite with every derivative through order k supplied at
 * every node: only the two nodes bracketing x enter, so read just those --
 * build_T converts every node of the table on each evaluation, which made a
 * single evaluation of an NDSolve solution O(number of steps). */
static bool hermite_1d_eval(const IFun* g, const int* cpath, int vrank, int k,
                            const double* basis, double x, int der, double* out) {
    size_t i = bracket_interval(g->grid[0], g->nk[0], x);
    double h = g->grid[0][i + 1] - g->grid[0][i];
    double t = (x - g->grid[0][i]) / h;
    int D = 2 * k + 2;
    double acc = 0.0;
    for (int c = 0; c < 2; c++) {
        Expr* entry = g->entryAt[i + (size_t)c];
        for (int a = 0; a <= k; a++) {
            int aa[1] = { a };
            double v;
            if (!extract_supplied(entry, 1, cpath, vrank, aa, a, &v)) return false;
            if (v == 0.0) continue;
            double phi = phi_eval(basis + ((size_t)(c * (k + 1) + a)) * (size_t)D, 2 * k + 1, der, t);
            acc += v * phi * pow(h, (double)(a - der));
        }
    }
    *out = acc;
    return true;
}

/* --- value-array shape + result assembly ------------------------------ */

static Expr* make_list(Expr** items, size_t n);   /* defined below */
static Expr* make_pair(Expr* a, Expr* b);        /* defined below */

/* Shape of the value array `e` (from the first node): vshape[0..*vrank-1].
 * A scalar gives rank 0.  Caller provides space for up to 16 axes. */
static void value_shape(Expr* e, size_t* vshape, int* vrank) {
    int r = 0;
    while (interp_is_list(e) && r < 16) {
        vshape[r++] = e->data.function.arg_count;
        e = e->data.function.args[0];
    }
    *vrank = r;
}

/* Assemble a nested-List Expr of shape vshape from the row-major component
 * results `comps`.  Rank 0 yields a bare Real. */
static Expr* assemble_array(const double* comps, const size_t* vshape,
                            int vrank, int level, size_t* idx) {
    if (level == vrank) return expr_new_real(comps[(*idx)++]);
    size_t n = vshape[level];
    Expr** items = malloc(sizeof(Expr*) * n);
    for (size_t i = 0; i < n; i++) items[i] = assemble_array(comps, vshape, vrank, level + 1, idx);
    Expr* l = make_list(items, n);
    free(items);
    return l;
}

/* Evaluate a single scalar component (selected by `cpath`) of the interpolant
 * at `p`.  Returns false (no value) on malformed data.
 *
 * GCC 16.1.0 miscompiles this function under interprocedural constant
 * propagation (IPA-CP): it specialises a clone on a constant `Ksupplied` and
 * then routes a *runtime* Ksupplied == 2 (supplied second-derivative Hermite)
 * call to a clone that has const-folded the derived order `k` to 1, so
 * `build_basis(k)` below is handed 1 while `build_T(..., k, ...)` on the next
 * line still receives 2.  The k == 1 (16-double) basis is then read as if k == 2
 * (36 doubles) — an out-of-bounds read that returns garbage (the quintic
 * supplied-Hermite regression).  `-fno-ipa-cp-clone` fixes the whole suite; the
 * localised, portable equivalent is to exclude this one function from IPA. */
#if defined(__GNUC__) && !defined(__clang__)
__attribute__((noipa))
#endif
static bool eval_component_double(IFun* f, const int* cpath, int vrank, size_t m,
                                  const double* p, const int* ders,
                                  const int* orders, int method, int Ksupplied,
                                  double* out) {
    /* A 1-D scalar aperiodic table has the fast form: the same answer as the
     * machine fast path in interp_apply (and the only form a packed table with
     * supplied derivatives has -- build_T reads boxed entries). */
    if (m == 1 && vrank == 0 && !(f->periodic && f->periodic[0])
        && if1_prepare(f, Ksupplied, method, orders ? orders[0] : -1)) {
        *out = if1_eval(f, p[0], ders[0]);
        return true;
    }
    if (!f->entryAt && (Ksupplied >= 1 || method == METHOD_HERMITE))
        return false;                     /* build_T reads boxed nodes: none */
    if (method == METHOD_HERMITE || Ksupplied >= 1) {
        int K = Ksupplied, k = K > 1 ? K : 1;
        if (k > INTERP_MAX_SUPPLIED) return false;   /* build_basis' fixed system size */
        double* basis = build_basis(k);
        if (m == 1 && K >= 1 && f->entryAt && !(f->periodic && f->periodic[0])) {
            bool ok = hermite_1d_eval(f, cpath, vrank, k, basis, p[0], ders[0], out);
            free(basis);
            return ok;
        }
        double* T = build_T(f, m, K, k, cpath, vrank);
        if (!T) { free(basis); return false; }
        *out = hermite_tensor_eval(f, T, ipow_sz((size_t)(k + 1), m), m, k,
                                   basis, 2 * k + 2, p, ders);
        free(T); free(basis);
        return true;
    }
    if (!fill_values(f, cpath, vrank)) return false;
    int64_t* s = malloc(sizeof(int64_t) * m);
    size_t* w = malloc(sizeof(size_t) * m);
    int kernel = (method == METHOD_SPLINE) ? 1 : 0;
    for (size_t k = 0; k < m; k++) {
        size_t nkk = f->nk[k];
        bool per = f->periodic && f->periodic[k];
        size_t ndist = per ? nkk - 1 : nkk;            /* distinct cyclic nodes */
        if (kernel == 1) { s[k] = 0; w[k] = ndist; continue; }  /* spline: full grid */
        size_t order;
        if (orders) { order = (size_t)orders[k]; }
        else { order = nkk - 1; if (order > 3) order = 3; }
        if (order > ndist - 1) order = ndist - 1;
        size_t wk = order + 1;
        size_t i = bracket_interval(f->grid[k], nkk, p[k]);
        /* signed; a periodic window may wrap */
        s[k] = interp_window_start(win_node_d, f->grid[k], nkk, per,
                                   per ? f->period[k] : 0.0, i, wk);
        w[k] = wk;
    }
    EvalCtx ctx = { f, p, ders, s, w, kernel };
    *out = eval_dim(&ctx, 0, 0);
    free(s); free(w);
    return true;
}

/*
 * interp_eval_double:
 *   Evaluate the object at the (machine-precision) point.  Returns a fresh
 *   EXPR_REAL (or a nested List for array-valued data), or NULL if the point is
 *   non-numeric / the data is malformed.  `Ksupplied` is the number of supplied
 *   derivative tensors per node (0 for value-only data).
 */
static Expr* interp_eval_double(Expr* domain, Expr* table, size_t m,
                                Expr** call_args, const int* ders,
                                const int* orders, int method, int Ksupplied,
                                const bool* periodic) {
    double* p = malloc(sizeof(double) * m);
    for (size_t k = 0; k < m; k++)
        if (!node_to_double(call_args[k], &p[k])) { free(p); return NULL; }

    /* Borrowed: owned by the grid cache (do not ifun_free). */
    IFun* f = grid_cache_get(domain, table, m, periodic);
    if (!f) { free(p); return NULL; }

    /* Reduce periodic coordinates into [x0, x0 + P); warn on aperiodic dims. */
    for (size_t k = 0; k < m; k++) {
        if (f->periodic[k]) {
            double x0 = f->grid[k][0], P = f->period[k];
            double u = x0 + fmod(p[k] - x0, P);
            if (u < x0) u += P;
            p[k] = u;
        } else if (f->has_range[k] && (p[k] < f->dmin[k] || p[k] > f->dmax[k])) {
            mth_message("InterpolatingFunction", "dmval", "Input value %g lies outside the range of data in the interpolating function. Extrapolation will be used.", p[k]);
        }
    }

    size_t vshape[16];
    int vrank;
    if (f->entryAt) value_shape(entry_value(f->entryAt[0]), vshape, &vrank);
    else vrank = 0;                       /* packed table: scalar-valued */
    size_t vtotal = 1;
    for (int d = 0; d < vrank; d++) vtotal *= vshape[d];

    double* comps = malloc(sizeof(double) * vtotal);
    int* cpath = malloc(sizeof(int) * (vrank ? (size_t)vrank : 1));
    bool ok = true;
    for (size_t ci = 0; ci < vtotal && ok; ci++) {
        size_t rem = ci;
        for (int d = vrank; d-- > 0; ) { cpath[d] = (int)(rem % vshape[d]); rem /= vshape[d]; }
        ok = eval_component_double(f, cpath, vrank, m, p, ders, orders, method, Ksupplied, &comps[ci]);
    }

    free(p); free(cpath);
    if (!ok) { free(comps); return NULL; }
    size_t idx = 0;
    Expr* result = assemble_array(comps, vshape, vrank, 0, &idx);
    free(comps);
    return result;
}

#ifdef USE_MPFR
/* Implemented in interp_mpfr.c. */
Expr* interp_eval_mpfr(Expr* domain, Expr* table, size_t m,
                       Expr** call_args, const int* ders,
                       const int* orders, int method, int Ksupplied,
                       const bool* periodic, long bits);
#endif

/* --- object inspection (table form) ---------------------------------- */

/* Row length of a packed n x ncol float64 table, or 0 when `t` is not one. */
static size_t ptab_ncol(const Expr* t) {
    if (!is_ndarray(t) || t->data.ndarray.rank != 2
        || t->data.ndarray.dtype != NDT_FLOAT64) return 0;
    return (size_t)t->data.ndarray.dims[1];
}

/* Number of supplied derivative tensors per node (0 = value-only).  Returns -1
 * if entries are malformed or non-uniform in length. */
static int table_Ksupplied(Expr* table, size_t m) {
    /* A packed table is scalar-valued.  Its rows are [c1..cm, v] (value-only)
     * or, in 1-D, [x, y, y', ..., y^(K)]: K = ncol - 2 supplied derivatives. */
    if (is_ndarray(table)) {
        size_t ncol = ptab_ncol(table);
        if (m >= 1 && ncol == m + 1) return 0;
        return (m == 1 && ncol >= 2) ? (int)(ncol - 2) : -1;
    }
    if (!interp_is_list(table) || table->data.function.arg_count < 1) return -1;
    size_t npts = table->data.function.arg_count;
    Expr* e0 = table->data.function.args[0];
    if (!interp_is_list(e0)) return -1;
    size_t L = e0->data.function.arg_count;
    for (size_t i = 1; i < npts; i++) {
        Expr* e = table->data.function.args[i];
        if (!interp_is_list(e) || e->data.function.arg_count != L) return -1;
    }
    if (L < 2) return -1;
    return (int)(L - 2);
}

/* --- vectorised 1-D application (the scipy cs(array) equivalent) ------- */

/* True when `a` is a real array of query points: a rank-1 real NDArray, or a
 * non-empty List whose every element is a real scalar.  Sets *n to its length. */
static bool interp_arg_is_real_array(const Expr* a, size_t* n) {
    if (is_ndarray(a) && a->data.ndarray.rank == 1 && !ndt_is_complex(a->data.ndarray.dtype)) {
        *n = (size_t)a->data.ndarray.dims[0];
        return *n >= 1;
    }
    if (interp_is_list(a) && a->data.function.arg_count >= 1) {
        size_t k = a->data.function.arg_count;
        for (size_t i = 0; i < k; i++) {
            double t;
            if (!node_to_double(a->data.function.args[i], &t)) return false;
        }
        *n = k;
        return true;
    }
    return false;
}

/* --- the 1-D machine fast path ------------------------------------------
 *
 * A 1-D, scalar-valued, machine-precision interpolant -- every NDSolve solution
 * of an ODE, every Interpolation of {x, y} data -- is a piecewise polynomial.
 * if1_prepare turns the table into that piecewise polynomial ONCE (cached in the
 * IFun, so in the table's cache entry), and if1_eval evaluates it at a point
 * with a bracket and a Horner loop: no Expr, no allocation, no walk over the
 * table.  The forms, by method:
 *
 *   IF1_NEWTON     default method: the sliding-window Newton polynomial of each
 *                  segment, as monomial coefficients in u = x - x_i (the window
 *                  logic of eval_component_double, a la scipy's PPoly).
 *   IF1_HERMITE    two-point Hermite of degree 2k+1: k = K supplied derivatives
 *                  per node (an NDSolve solution carries y, y', y'', y'''), or
 *                  k = 1 with finite-difference slopes for Method -> "Hermite".
 *                  Kept in the basis form -- node data as doubles, h_i^a and
 *                  the basis taken once -- because the expanded monomial form
 *                  loses digits to cancellation.
 *   IF1_SPLINE     natural cubic spline: node second derivatives solved once,
 *                  then spline_piece_eval -- the same arithmetic as the
 *                  per-point solve it replaces.
 *   IF1_SPLINE_PER periodic cubic spline, likewise.
 *
 * Periodic default-method and periodic Hermite data, array values and m > 1 are
 * not in this form and stay on the general path (IF1_UNSUPPORTED).
 *
 * if1_eval is THE machine helper behind every surface: the scalar call
 * ifn[x], the vectorised ifn[array], and the Compile[] opcode
 * (interp_native_eval).  Sharing it is what makes their answers bit-identical. */

enum { IF1_NONE = 0, IF1_UNSUPPORTED, IF1_NEWTON, IF1_HERMITE, IF1_SPLINE, IF1_SPLINE_PER };

/* Bracket x in the grid, trying the segment of the previous call first: a
 * monotone sweep (Plot, Table, an ODE's own steps) almost always lands in the
 * same or the next segment.  Returns exactly what bracket_interval returns: the
 * hint is taken only when xs[h] <= x < xs[h+1], and then h IS the largest i in
 * [0, n-2] with xs[i] <= x. */
static size_t if1_bracket(IFun* f, const double* xs, size_t n, double x) {
    size_t h = f->fp_hint;
    if (h + 1 < n && xs[h] <= x && x < xs[h + 1]) return h;
    if (h + 2 < n && xs[h + 1] <= x && x < xs[h + 2]) { f->fp_hint = h + 1; return h + 1; }
    size_t i = bracket_interval(xs, n, x);
    f->fp_hint = i;
    return i;
}

/* The node data D[i*(k+1) + a] = a-th derivative at node i, a = 0..k, of a 1-D
 * table with K >= 1 supplied derivatives (k = K), read from the packed buffer or
 * from the boxed entries.  NULL on malformed data. */
static double* if1_supplied_nodes(const IFun* f, int K) {
    size_t n = f->nk[0], w = (size_t)K + 1;
    double* D = malloc(sizeof(double) * n * w);
    if (!D) return NULL;
    if (f->entryAt) {
        for (size_t i = 0; i < n; i++)
            for (int a = 0; a <= K; a++) {
                int aa[1] = { a };
                if (!extract_supplied(f->entryAt[i], 1, NULL, 0, aa, a, &D[i * w + (size_t)a])) {
                    free(D); return NULL;
                }
            }
        return D;
    }
    if (!f->pk || f->pk_ncol != w + 1) { free(D); return NULL; }
    /* rows are [x, y, y', ...]; place each at its grid node */
    bool* seen = calloc(n, sizeof(bool));
    if (!seen) { free(D); return NULL; }
    for (size_t r = 0; r < n; r++) {
        const double* row = f->pk + r * f->pk_ncol;
        size_t i = grid_index(f->grid[0], n, row[0]);
        if (i >= n || seen[i]) { free(seen); free(D); return NULL; }
        seen[i] = true;
        memcpy(D + i * w, row + 1, sizeof(double) * w);
    }
    free(seen);
    return D;
}

/* pow(h_i, a) for every segment i and order a = 0..k: the scale of the order-a
 * node datum in the Hermite basis sum at derivative order 0, taken once rather
 * than per point (pow is the costliest step of hermite_1d_eval). */
static double* if1_hermite_hpow(const double* xs, size_t n, int k) {
    size_t w = (size_t)k + 1;
    double* HP = malloc(sizeof(double) * (n - 1) * w);
    if (!HP) return NULL;
    for (size_t i = 0; i + 1 < n; i++) {
        double h = xs[i + 1] - xs[i];
        for (int a = 0; a <= k; a++) HP[i * w + (size_t)a] = pow(h, (double)a);
    }
    return HP;
}

/*
 * if1_prepare:
 *   Make (or reuse) the fast form of the 1-D grid `f` for a table with K
 *   supplied derivatives, interpolation `method` and requested `order` (-1 =
 *   the default).  True when the fast form applies; false (and the general
 *   path is used) otherwise.  Cached in f by (method, order).
 */
static bool if1_prepare(IFun* f, int K, int method, int order) {
    if (f->fp_kind != IF1_NONE && f->fp_method == method && f->fp_order == order)
        return f->fp_kind != IF1_UNSUPPORTED;
    free(f->fp_coef); free(f->fp_M); free(f->fp_basis);
    f->fp_coef = NULL; f->fp_M = NULL; f->fp_basis = NULL; f->fp_hint = 0; f->fp_ncoef = 0;
    f->fp_method = method; f->fp_order = order;
    f->fp_kind = IF1_UNSUPPORTED;
    if (f->m != 1 || f->nk[0] < 2) return false;
    if (f->entryAt) {                            /* boxed: scalar values only */
        size_t vshape[16]; int vrank;
        value_shape(entry_value(f->entryAt[0]), vshape, &vrank);
        if (vrank != 0) return false;
    }
    bool per = f->periodic && f->periodic[0];
    size_t n = f->nk[0];
    const double* xs = f->grid[0];

    if (K >= 1 || method == METHOD_HERMITE) {
        if (per || K > INTERP_MAX_SUPPLIED) return false;
        int k = K >= 1 ? K : 1;
        double* D;
        if (K >= 1) {
            D = if1_supplied_nodes(f, K);
        } else {                                 /* slopes by finite differences */
            if (!fill_values(f, NULL, 0)) return false;
            D = malloc(sizeof(double) * n * 2);
            double* G = malloc(sizeof(double) * n);
            if (D && G) {
                fd_apply(f, 0, f->V, G);
                for (size_t i = 0; i < n; i++) { D[2 * i] = f->V[i]; D[2 * i + 1] = G[i]; }
            } else { free(D); D = NULL; }
            free(G);
        }
        if (!D) return false;
        f->fp_coef = D;                          /* node data, (k+1) per node */
        f->fp_M = if1_hermite_hpow(xs, n, k);    /* h_i^a, (k+1) per segment */
        f->fp_basis = build_basis(k);
        if (!f->fp_M || !f->fp_basis) return false;
        f->fp_ncoef = k;
        f->fp_kind = IF1_HERMITE;
        return true;
    }

    if (!fill_values(f, NULL, 0)) return false;
    const double* V = f->V;
    if (method == METHOD_SPLINE) {
        f->fp_M = per ? spline_solve_M_periodic(xs, V, n - 1, f->period[0])
                      : spline_solve_M(xs, V, n);
        if (!f->fp_M) return false;
        f->fp_kind = per ? IF1_SPLINE_PER : IF1_SPLINE;
        return true;
    }
    if (per) return false;                       /* periodic Newton: general path */

    /* Default: the sliding window eval_component_double uses, per segment. */
    int ord = order >= 0 ? order : (n - 1 < 3 ? (int)(n - 1) : 3);
    if (ord > (int)(n - 1)) ord = (int)(n - 1);
    size_t w = (size_t)ord + 1;
    int nc = ord + 1;
    double* C = malloc(sizeof(double) * (n - 1) * (size_t)nc);
    double* c = malloc(sizeof(double) * w);
    double* vs = malloc(sizeof(double) * w);
    if (!C || !c || !vs) { free(C); free(c); free(vs); return false; }
    for (size_t i = 0; i + 1 < n; i++) {
        size_t sk = (size_t)interp_window_start(win_node_d, xs, n, false, 0.0, i, w);
        double* a = C + i * (size_t)nc;
        double fact = 1.0;
        for (int t = 0; t < nc; t++) {
            a[t] = newton_deriv_eval_buf(xs + sk, V + sk, w, xs[i], (size_t)t, c, vs) / fact;
            fact *= (double)(t + 1);
        }
    }
    free(c); free(vs);
    f->fp_coef = C;
    f->fp_ncoef = nc;
    f->fp_kind = IF1_NEWTON;
    return true;
}

/* The der-th derivative at x of a prepared 1-D fast form.  Pure arithmetic;
 * outside the grid the end segment's polynomial is extrapolated, as the general
 * path does. */
static double if1_eval(IFun* f, double x, int der) {
    const double* xs = f->grid[0];
    size_t n = f->nk[0];
    switch (f->fp_kind) {
    case IF1_SPLINE:
        return spline_piece_eval(xs, f->V, f->fp_M, n, x, (size_t)der);
    case IF1_SPLINE_PER: {
        double x0 = xs[0], P = f->period[0];
        double u = x0 + fmod(x - x0, P);
        if (u < x0) u += P;
        return spline_piece_eval_periodic(xs, f->V, f->fp_M, n - 1, P, u, (size_t)der);
    }
    case IF1_NEWTON: {
        size_t i = if1_bracket(f, xs, n, x);
        int nc = f->fp_ncoef;
        const double* a = f->fp_coef + i * (size_t)nc;
        double t = x - xs[i], acc = 0.0;
        if (der == 0) {
            for (int k = nc - 1; k >= 0; k--) acc = acc * t + a[k];
        } else {
            for (int k = nc - 1; k >= der; k--) acc = acc * t + a[k] * falling(k, der);
        }
        return acc;
    }
    case IF1_HERMITE: {
        /* hermite_1d_eval's sum over the two ends c and the orders a of
         * D[c][a] phi_ca^(der)(t) h^(a - der), with the node data already
         * doubles and h^a already taken: the same arithmetic in the same
         * order.  (Expanding it into one monomial per segment is cheaper
         * still, but cancellation in the expanded coefficients cost up to
         * three digits on a solver's tiny first steps.) */
        size_t i = if1_bracket(f, xs, n, x);
        int k = f->fp_ncoef, D2 = 2 * k + 2;
        size_t w = (size_t)k + 1;
        double h = xs[i + 1] - xs[i];
        double t = (x - xs[i]) / h, acc = 0.0;
        const double* hp = f->fp_M + i * w;
        for (int c = 0; c < 2; c++) {
            const double* d = f->fp_coef + (i + (size_t)c) * w;
            for (int a = 0; a <= k; a++) {
                double v = d[a];
                if (v == 0.0) continue;
                double phi = phi_eval(f->fp_basis + ((size_t)(c * (k + 1) + a)) * (size_t)D2,
                                      2 * k + 1, der, t);
                acc += v * phi * (der == 0 ? hp[a] : pow(h, (double)(a - der)));
            }
        }
        return acc;
    }
    default:
        return NAN;
    }
}

/*
 * Evaluate a 1-D, scalar-valued InterpolatingFunction at every point of the real
 * array `arg` in a single C loop over the fast form (if1_prepare / if1_eval) ---
 * the counterpart of scipy's cs(array), and the same arithmetic as the scalar
 * call, point for point.  Returns a packed float64 result (inheriting `arg`'s
 * presentation for an NDArray, else a List of reals), or NULL if the object is
 * not in the fast form (array-valued, or periodic with the default or Hermite
 * method) so the caller can leave it unevaluated.
 */
static Expr* interp_vector_1d(Expr* domain, Expr* table, const Expr* arg, size_t n,
                              int der0, const int* orders, int method,
                              const bool* periodic, int Ksupplied) {
    IFun* f = grid_cache_get(domain, table, 1, periodic);
    if (!f) return NULL;
    if (!if1_prepare(f, Ksupplied, method, orders ? orders[0] : -1)) return NULL;

    bool per = f->periodic && f->periodic[0];
    bool ranged = !per && f->has_range && f->has_range[0];
    double dmin = ranged ? f->dmin[0] : 0.0;
    double dmax = ranged ? f->dmax[0] : 0.0;

    /* Query points: use the float64 buffer directly when possible (no copy). */
    const double* q;
    double* q_owned = NULL;
    if (is_ndarray(arg) && arg->data.ndarray.dtype == NDT_FLOAT64) {
        q = (const double*)arg->data.ndarray.data;
    } else if (is_ndarray(arg)) {
        const void* nd = arg->data.ndarray.data;
        NDType dt = arg->data.ndarray.dtype;
        q_owned = malloc(sizeof(double) * n);
        if (!q_owned) return NULL;
        for (size_t i = 0; i < n; i++) { double re, im; ndt_get(nd, i, dt, &re, &im); q_owned[i] = re; }
        q = q_owned;
    } else {
        q_owned = malloc(sizeof(double) * n);
        if (!q_owned) return NULL;
        for (size_t i = 0; i < n; i++)
            if (!node_to_double(arg->data.function.args[i], &q_owned[i])) { free(q_owned); return NULL; }
        q = q_owned;
    }

    double* out = malloc(sizeof(double) * n);
    if (!out) { free(q_owned); return NULL; }
    /* One loop over the shared machine helper: the same arithmetic as the
     * scalar call and the compiled opcode, so every surface agrees bit for bit
     * (the bracket hint makes a sorted batch -- Range, a Plot grid -- O(1) per
     * point instead of a binary search). */
    for (size_t i = 0; i < n; i++) out[i] = if1_eval(f, q[i], der0);
    if (ranged) {
        for (size_t i = 0; i < n; i++)
            if (q[i] < dmin || q[i] > dmax) {
                mth_message("InterpolatingFunction", "dmval", "Input value %g lies outside the range of data in the interpolating function. Extrapolation will be used.", q[i]);
                break;
            }
    }
    free(q_owned);

    Expr* result;
    if (is_ndarray(arg)) {
        int64_t dims[1] = { (int64_t)n };
        result = expr_new_ndarray_like(arg, 1, dims, out, NDT_FLOAT64);  /* moves out */
    } else {
        Expr** cells = malloc(sizeof(Expr*) * n);
        for (size_t i = 0; i < n; i++) cells[i] = expr_new_real(out[i]);
        result = make_list(cells, n);
        free(cells);
        free(out);
    }
    return result;
}

/* --- property queries: ifun["Domain"], ifun["Grid"], ... --------------- */

/* One distinct abscissa along an axis: its double (for sorting/lookup) and the
 * coordinate as stored (borrowed for a boxed table, NULL for a packed one). */
typedef struct { double v; Expr* e; } IpAxisPt;

static int cmp_axis_pt(const void* a, const void* b) {
    double x = ((const IpAxisPt*)a)->v, y = ((const IpAxisPt*)b)->v;
    return (x < y) ? -1 : (x > y) ? 1 : 0;
}

/* The tabulated grid of an object, read straight off its table.  ax[k] holds
 * the nk[k] distinct ascending abscissae of axis k; node[flat] is the table row
 * sitting at each row-major grid node (or SIZE_MAX if the grid has a hole). */
typedef struct {
    size_t m, npts, total;
    size_t* nk;
    IpAxisPt** ax;
    size_t* node;
} IpGrid;

static void ip_grid_free(IpGrid* g) {
    if (g->ax) for (size_t k = 0; k < g->m; k++) free(g->ax[k]);
    free(g->ax); free(g->nk); free(g->node);
    memset(g, 0, sizeof(*g));
}

/* Coordinate k of table row i, as a double and (boxed table only) the Expr. */
static bool ip_row_coord(Expr* table, size_t m, size_t i, size_t k,
                         double* v, Expr** e) {
    if (is_ndarray(table)) {
        const double* buf = (const double*)table->data.ndarray.data;
        *v = buf[i * ptab_ncol(table) + k]; *e = NULL;
        return true;
    }
    Expr* c = entry_coord(table->data.function.args[i], m, k);
    if (!c) return false;
    *e = c;
    return node_to_double(c, v);
}

static bool ip_grid_build(Expr* table, size_t m, IpGrid* g) {
    memset(g, 0, sizeof(*g));
    size_t npts;
    if (is_ndarray(table)) {
        if (table_Ksupplied(table, m) < 0) return false;
        npts = (size_t)table->data.ndarray.dims[0];
    } else {
        if (table_Ksupplied(table, m) < 0) return false;
        npts = table->data.function.arg_count;
    }
    if (npts == 0) return false;
    g->m = m; g->npts = npts;
    g->nk = calloc(m, sizeof(size_t));
    g->ax = calloc(m, sizeof(IpAxisPt*));
    if (!g->nk || !g->ax) { ip_grid_free(g); return false; }
    g->total = 1;
    for (size_t k = 0; k < m; k++) {
        IpAxisPt* a = malloc(sizeof(IpAxisPt) * npts);
        if (!a) { ip_grid_free(g); return false; }
        g->ax[k] = a;
        for (size_t i = 0; i < npts; i++)
            if (!ip_row_coord(table, m, i, k, &a[i].v, &a[i].e)) { ip_grid_free(g); return false; }
        qsort(a, npts, sizeof(IpAxisPt), cmp_axis_pt);
        size_t len = 0;
        for (size_t i = 0; i < npts; i++)
            if (len == 0 || a[i].v != a[len - 1].v) a[len++] = a[i];
        g->nk[k] = len;
        if (g->total > SIZE_MAX / len) { ip_grid_free(g); return false; }
        g->total *= len;
    }
    g->node = malloc(sizeof(size_t) * g->total);
    if (!g->node) { ip_grid_free(g); return false; }
    for (size_t f = 0; f < g->total; f++) g->node[f] = SIZE_MAX;
    for (size_t i = 0; i < npts; i++) {
        size_t flat = 0;
        for (size_t k = 0; k < m; k++) {
            double v; Expr* e;
            ip_row_coord(table, m, i, k, &v, &e);
            /* binary search the distinct abscissae */
            size_t lo = 0, hi = g->nk[k];
            while (lo < hi) {
                size_t mid = lo + (hi - lo) / 2;
                if (g->ax[k][mid].v < v) lo = mid + 1; else hi = mid;
            }
            flat = flat * g->nk[k] + lo;
        }
        g->node[flat] = i;
    }
    return true;
}

/* Coordinate as an Expr: the stored one when boxed, else a machine Real. */
static Expr* ip_axis_expr(const IpAxisPt* p) {
    return p->e ? expr_copy(p->e) : expr_new_real(p->v);
}

/* Value stored at table row i (scalar or array, as tabulated). */
static Expr* ip_row_value(Expr* table, size_t m, size_t i) {
    if (is_ndarray(table)) {
        const double* buf = (const double*)table->data.ndarray.data;
        return expr_new_real(buf[i * ptab_ncol(table) + m]);
    }
    return expr_copy(entry_value(table->data.function.args[i]));
}

/* Nest the row-major flat array `items` (owned, consumed) into a tensor of
 * shape nk[0] x ... x nk[m-1]. */
static Expr* ip_nest(Expr** items, const size_t* nk, size_t m, size_t level,
                     size_t* pos) {
    size_t len = nk[level];
    Expr** row = malloc(sizeof(Expr*) * len);
    for (size_t j = 0; j < len; j++)
        row[j] = (level + 1 == m) ? items[(*pos)++] : ip_nest(items, nk, m, level + 1, pos);
    Expr* out = make_list(row, len);
    free(row);
    return out;
}

/* Interpolation order per axis: the object's explicit orders slot, else the
 * order the evaluator uses -- 2K+1 for K supplied derivatives (Hermite), cubic
 * for the Spline/Hermite methods, min(3, n_k - 1) for the default Newton
 * window. */
static Expr* ip_orders(Expr* ifun, const IpGrid* g, int Ksupplied) {
    size_t m = g->m;
    size_t obj_argc = ifun->data.function.arg_count;
    if (obj_argc >= 4 && interp_is_list(ifun->data.function.args[3])
        && ifun->data.function.args[3]->data.function.arg_count == m && Ksupplied == 0)
        return expr_copy(ifun->data.function.args[3]);
    bool cubic_method = false;
    if (obj_argc >= 5 && ifun->data.function.args[4]->type == EXPR_STRING) cubic_method = true;
    Expr** os = malloc(sizeof(Expr*) * m);
    for (size_t k = 0; k < m; k++) {
        int64_t o;
        if (Ksupplied >= 1) o = 2 * (int64_t)Ksupplied + 1;
        else if (cubic_method) o = 3;
        else o = (g->nk[k] > 4) ? 3 : (int64_t)g->nk[k] - 1;
        os[k] = expr_new_integer(o);
    }
    Expr* out = make_list(os, m);
    free(os);
    return out;
}

/*
 * interp_property:
 *   ifun["Domain"]             {{x1min, x1max}, ...}
 *   ifun["Coordinates"]        {{x1 abscissae...}, {x2 abscissae...}, ...}
 *   ifun["Grid"]               tensor of grid points {x1, ..., xm}
 *   ifun["ValuesOnGrid"]       tensor of the tabulated values
 *   ifun["InterpolationOrder"] {o1, ..., om}
 *   ifun["Properties"]         the list of property names
 *   Returns NULL for an unknown property (the call stays unevaluated).
 */
static Expr* interp_property(Expr* ifun, const char* name) {
    Expr* domain = ifun->data.function.args[0];
    Expr* table  = ifun->data.function.args[1];
    size_t m = parse_domain_dim(domain);
    if (m == 0) return NULL;
    if (strcmp(name, "Domain") == 0) return expr_copy(domain);
    if (strcmp(name, "Properties") == 0) {
        static const char* const props[] = { "Coordinates", "Domain", "Grid",
            "InterpolationOrder", "Properties", "ValuesOnGrid" };
        size_t np = sizeof(props) / sizeof(props[0]);
        Expr* ps[6];
        for (size_t i = 0; i < np; i++) ps[i] = expr_new_string(props[i]);
        return make_list(ps, np);
    }
    bool want_coords = strcmp(name, "Coordinates") == 0;
    bool want_grid   = strcmp(name, "Grid") == 0;
    bool want_vals   = strcmp(name, "ValuesOnGrid") == 0;
    bool want_order  = strcmp(name, "InterpolationOrder") == 0;
    if (!want_coords && !want_grid && !want_vals && !want_order) return NULL;

    IpGrid g;
    if (!ip_grid_build(table, m, &g)) return NULL;
    Expr* out = NULL;
    if (want_order) {
        out = ip_orders(ifun, &g, table_Ksupplied(table, m));
    } else if (want_coords) {
        Expr** axes = malloc(sizeof(Expr*) * m);
        for (size_t k = 0; k < m; k++) {
            Expr** cs = malloc(sizeof(Expr*) * g.nk[k]);
            for (size_t j = 0; j < g.nk[k]; j++) cs[j] = ip_axis_expr(&g.ax[k][j]);
            axes[k] = make_list(cs, g.nk[k]);
            free(cs);
        }
        out = make_list(axes, m);
        free(axes);
    } else {
        /* Grid / ValuesOnGrid need every node of the tensor grid present. */
        bool full = true;
        for (size_t f = 0; f < g.total; f++) if (g.node[f] == SIZE_MAX) { full = false; break; }
        if (full) {
            Expr** items = malloc(sizeof(Expr*) * g.total);
            size_t* idx = calloc(m, sizeof(size_t));
            for (size_t f = 0; f < g.total; f++) {
                if (want_vals) {
                    items[f] = ip_row_value(table, m, g.node[f]);
                } else {
                    Expr** pt = malloc(sizeof(Expr*) * m);
                    for (size_t k = 0; k < m; k++) pt[k] = ip_axis_expr(&g.ax[k][idx[k]]);
                    items[f] = make_list(pt, m);
                    free(pt);
                }
                /* advance the row-major multi-index */
                for (size_t k = m; k-- > 0; ) { if (++idx[k] < g.nk[k]) break; idx[k] = 0; }
            }
            size_t pos = 0;
            out = ip_nest(items, g.nk, m, 0, &pos);
            free(items); free(idx);
        }
    }
    ip_grid_free(&g);
    return out;
}

/* --- public entry points ---------------------------------------------- */

/* A 1-D table with a repeated abscissa {..., {{t}, left...}, {{t}, right...},
 * ...} has a jump at t: an NDSolve solution through a WhenEvent state reset
 * (the reference stores it the same way).  The interpolant is then evaluated
 * on the piece between consecutive jumps that contains x, right-continuous at
 * a jump (the last piece is closed at the end).  Returns false when the table
 * has no jump (the caller evaluates as usual); otherwise *out is the value, or
 * NULL to leave the application unevaluated. */
static bool interp_apply_jump(Expr* ifun, Expr* arg, Expr** out) {
    Expr* table = ifun->data.function.args[1];
    size_t n = table->data.function.arg_count;
    *out = NULL;
    /* Whether the table has a jump is a property of the table: scan it once
     * (it walks every node) and keep the answer in the table's cache entry. */
    size_t first_jump = if_entry_first_jump(if_entry_get(table));
    if (!first_jump) return false;
    if (interp_is_list(arg)) {             /* a list of points: one at a time */
        size_t na = arg->data.function.arg_count;
        Expr** vals = malloc(sizeof(Expr*) * (na ? na : 1));
        for (size_t j = 0; j < na; j++) {
            Expr* v = NULL;
            Expr* aj = arg->data.function.args[j];
            if (!interp_apply_jump(ifun, aj, &v) || !v) {
                for (size_t q = 0; q < j; q++) expr_free(vals[q]);
                free(vals);
                return true;
            }
            vals[j] = v;
        }
        *out = make_list(vals, na);
        free(vals);
        return true;
    }
    double x;
    if (!node_to_double(arg, &x)) return true;
    /* the piece [lo, hi] (entry indices) containing x */
    size_t lo = 0, hi = n - 1;
    for (size_t i = first_jump; i < n; i++) {
        Expr* ca = entry_coord(table->data.function.args[i - 1], 1, 0);
        Expr* cb = entry_coord(table->data.function.args[i], 1, 0);
        double tj;
        if (!ca || !cb || !expr_eq(ca, cb) || !node_to_double(cb, &tj)) continue;
        if (x < tj) { hi = i - 1; break; }
        lo = i;
    }
    if (hi <= lo) return true;
    size_t pn = hi - lo + 1;
    Expr** rows = malloc(sizeof(Expr*) * pn);
    for (size_t i = 0; i < pn; i++) rows[i] = expr_copy(table->data.function.args[lo + i]);
    Expr* dom = make_list((Expr*[]){ make_pair(expr_copy(entry_coord(rows[0], 1, 0)),
                                               expr_copy(entry_coord(rows[pn - 1], 1, 0))) }, 1);
    size_t oa = ifun->data.function.arg_count;
    Expr** sargs = malloc(sizeof(Expr*) * oa);
    sargs[0] = dom;
    sargs[1] = make_list(rows, pn);
    for (size_t i = 2; i < oa; i++) sargs[i] = expr_copy(ifun->data.function.args[i]);
    Expr* sub = expr_new_function(expr_copy(ifun->data.function.head), sargs, oa);
    free(sargs); free(rows);
    *out = interp_apply(sub, &arg, 1);
    expr_free(sub);
    return true;
}

/* ---- complex-valued data ------------------------------------------------
 *
 * Interpolation is linear in the data values, so an interpolant of complex
 * values is Re-interpolant + I Im-interpolant, exactly (audit Interpolation#1,
 * ListInterpolation#2).  The object keeps the complex table as given; at
 * application the table is split once into its real and imaginary value
 * tables (coordinates untouched, derivative tensors split like values), which
 * are memoised by the table's identity so the split tables -- and with them
 * every downstream cache keyed on table identity -- are reused across calls.
 * Every kernel below therefore still sees real data only. */
/* (The split tables live in the table's IfEntry: re / im.) */

/* Whether e (a value, or a value array) holds a complex atom. */
static bool interp_has_complex(const Expr* e) {
    if (is_complex_atom(e)) return true;
    if (!interp_is_list(e)) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (interp_has_complex(e->data.function.args[i])) return true;
    return false;
}

/* The real (part 0) or imaginary (part 1) part of a value or value array:
 * Complex[a, b] -> a / b, a real atom -> itself / exact 0 (0. if inexact). */
static Expr* interp_value_part(const Expr* e, int part) {
    if (is_complex_atom(e)) return expr_copy(e->data.function.args[part]);
    if (interp_is_list(e)) {
        size_t n = e->data.function.arg_count;
        Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
        for (size_t i = 0; i < n; i++) a[i] = interp_value_part(e->data.function.args[i], part);
        Expr* r = expr_new_function(expr_new_symbol(SYM_List), a, n);
        free(a);
        return r;
    }
    if (part == 0) return expr_copy((Expr*)e);
    return e->type == EXPR_REAL ? expr_new_real(0.0) : expr_new_integer(0);
}

/* The table with every entry's values (all but the coordinate) taken to part. */
static Expr* interp_table_part(const Expr* table, int part) {
    size_t n = table->data.function.arg_count;
    Expr** es = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) {
        Expr* en = table->data.function.args[i];
        size_t L = en->data.function.arg_count;
        Expr** a = malloc(sizeof(Expr*) * L);
        a[0] = expr_copy(en->data.function.args[0]);
        for (size_t j = 1; j < L; j++) a[j] = interp_value_part(en->data.function.args[j], part);
        es[i] = expr_new_function(expr_new_symbol(SYM_List), a, L);
        free(a);
    }
    Expr* r = expr_new_function(expr_new_symbol(SYM_List), es, n);
    free(es);
    return r;
}

/* True (with *out the value, or NULL for "unevaluated") when ifun's table is
 * complex-valued; false for real data, which the caller evaluates itself. */
static bool interp_complex_apply(Expr* ifun, Expr** call_args, size_t argc, Expr** out) {
    Expr* table = ifun->data.function.args[1];
    if (is_ndarray(table) || !interp_is_list(table)) return false;   /* packed: real */
    IfEntry* ent = if_entry_get(table);
    if (!if_entry_complex(ent)) return false;
    /* Own references to the parts: applying them makes cache entries of their
     * own, which may reuse this entry's slot. */
    Expr* tabs[2] = { expr_copy(ent->re), expr_copy(ent->im) };
    /* the parts are applied through copies of the object (refcount bumps) */
    size_t oc = ifun->data.function.arg_count;
    Expr* parts[2] = { NULL, NULL };
    for (int part = 0; part < 2; part++) {
        Expr** a = malloc(sizeof(Expr*) * oc);
        for (size_t i = 0; i < oc; i++)
            a[i] = expr_copy(i == 1 ? tabs[part] : ifun->data.function.args[i]);
        Expr* obj = expr_new_function(expr_copy(ifun->data.function.head), a, oc);
        free(a);
        parts[part] = interp_apply(obj, call_args, argc);
        expr_free(obj);
        if (!parts[part]) break;
    }
    expr_free(tabs[0]);
    expr_free(tabs[1]);
    if (!parts[0] || !parts[1]) {
        if (parts[0]) expr_free(parts[0]);
        if (parts[1]) expr_free(parts[1]);
        *out = NULL;
        return true;
    }
    Expr* ia[2] = { expr_new_function(expr_new_symbol(SYM_Complex),
                        (Expr*[]){ expr_new_integer(0), expr_new_integer(1) }, 2), parts[1] };
    Expr* pa[2] = { parts[0], expr_new_function(expr_new_symbol(SYM_Times), ia, 2) };
    *out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), pa, 2));
    return true;
}

/* The object's slots 3-6 for a 1-D object: derivative order, interpolation
 * order (-1 = default), method and periodicity.  False on a malformed slot. */
static bool if1_object_config(const Expr* ifun, int* der, int* order, int* method,
                              bool* per) {
    size_t oc = ifun->data.function.arg_count;
    *der = 0; *order = -1; *method = METHOD_DEFAULT; *per = false;
    if (oc >= 3) {
        Expr* ds = ifun->data.function.args[2];
        if (!interp_is_list(ds) || ds->data.function.arg_count != 1
            || !node_to_order(ds->data.function.args[0], der)) return false;
    }
    if (oc >= 4) {
        Expr* os = ifun->data.function.args[3];
        if (!interp_is_list(os) || os->data.function.arg_count != 1
            || !node_to_order(os->data.function.args[0], order)) return false;
    }
    if (oc >= 5) {
        Expr* me = ifun->data.function.args[4];
        if (me->type == EXPR_STRING && me->data.string) {
            if (strcmp(me->data.string, "Spline") == 0) *method = METHOD_SPLINE;
            else if (strcmp(me->data.string, "Hermite") == 0) *method = METHOD_HERMITE;
        }
    }
    if (oc == 6) {
        Expr* pe = ifun->data.function.args[5];
        if (!interp_is_list(pe) || pe->data.function.arg_count != 1) return false;
        Expr* b = pe->data.function.args[0];
        *per = (b->type == EXPR_SYMBOL && b->data.symbol.name == SYM_True);
    }
    return true;
}

/* The prepared 1-D grid of a machine-precision object, or NULL when the object
 * is not in the fast form.  Sets *der to the object's derivative order. */
static IFun* if1_object_grid(Expr* ifun, int* der) {
    size_t oc = ifun->data.function.arg_count;
    if (oc < 2 || oc > 6) return NULL;
    Expr* domain = ifun->data.function.args[0];
    Expr* table = ifun->data.function.args[1];
    if (parse_domain_dim(domain) != 1 || fem_is_mesh_function(table)) return NULL;
    int order, method; bool per;
    if (!if1_object_config(ifun, der, &order, &method, &per)) return NULL;
    IfEntry* ent = if_entry_get(table);
#ifdef USE_MPFR
    if (ent->is_mpfr) return NULL;
    CommonInexactInfo di = common_scan_inexact(domain);   /* two numbers */
    if (di.has_inexact && di.min_bits > 53) return NULL;
#endif
    if (if_entry_complex(ent) || if_entry_first_jump(ent)) return NULL;
    int K = entry_K(ent, 1);
    if (K < 0) return NULL;
    IFun* f = if_entry_grid(ent, domain, 1, per ? &per : NULL);
    if (!f || !if1_prepare(f, K, method, order)) return NULL;
    return f;
}

/* ifun[x] at a machine point through the fast form, or NULL to take the
 * general path.  Emits dmval exactly as interp_eval_double does. */
static Expr* interp_apply_fast1(Expr* ifun, const Expr* arg) {
    int der;
    IFun* f = if1_object_grid(ifun, &der);
    if (!f) return NULL;
    double x = arg->type == EXPR_REAL ? arg->data.real : (double)arg->data.integer;
    if (!(f->periodic && f->periodic[0]) && f->has_range[0]
        && (x < f->dmin[0] || x > f->dmax[0]))
        mth_message("InterpolatingFunction", "dmval", "Input value %g lies outside the range of data in the interpolating function. Extrapolation will be used.", x);
    return expr_new_real(if1_eval(f, x, der));
}

/* --- native handles (the Compile[] lowering) ------------------------------
 *
 * A compiled program cannot consult the per-table cache on every call -- the
 * cache may evict the entry between two calls, and a program outlives any one
 * evaluation -- so it holds an InterpNative: a reference to the object and its
 * OWN parsed grid in the fast form, built by exactly the code that builds the
 * cache's (build_grid + if1_prepare), so it evaluates bit-identically through
 * the same if1_eval.  Its bracket hint is private to the handle; a racing hint
 * in a parallel strip loop is harmless, because if1_bracket only takes a hint
 * that verifies. */
struct InterpNative {
    Expr*  ifun;          /* owned reference: keeps the table alive */
    IFun   f;             /* private grid, prepared */
    int    der;           /* total derivative order */
};

InterpNative* interp_native_new(const Expr* ifun, int der_extra) {
    if (!ifun || ifun->type != EXPR_FUNCTION || der_extra < 0
        || ifun->data.function.head->type != EXPR_SYMBOL
        || ifun->data.function.head->data.symbol.name != SYM_InterpolatingFunction)
        return NULL;
    /* Decide with the cache (it knows complex / jump / MPFR / fast form), then
     * build a private copy of the grid. */
    int der;
    if (!if1_object_grid((Expr*)ifun, &der)) return NULL;
    int order, method; bool per;
    if (!if1_object_config(ifun, &der, &order, &method, &per)) return NULL;
    int K = table_Ksupplied(ifun->data.function.args[1], 1);
    InterpNative* h = calloc(1, sizeof *h);
    if (!h) return NULL;
    h->ifun = expr_copy((Expr*)ifun);
    h->der = der + der_extra;
    bool pv = per;
    if (!build_grid(h->ifun->data.function.args[0], h->ifun->data.function.args[1], 1,
                    per ? &pv : NULL, &h->f)
        || !if1_prepare(&h->f, K, method, order)) {
        interp_native_free(h);
        return NULL;
    }
    return h;
}

bool interp_native_supported(const Expr* ifun, bool exact_int_arg) {
    if (!ifun || ifun->type != EXPR_FUNCTION
        || ifun->data.function.head->type != EXPR_SYMBOL
        || ifun->data.function.head->data.symbol.name != SYM_InterpolatingFunction)
        return false;
    /* An exact Integer at a boxed table may hit a node and answer the stored
     * value exactly; a compiled call would answer a Real.  Packed data is
     * machine data, where the interpreter answers a Real either way. */
    if (exact_int_arg && (ifun->data.function.arg_count < 2
                          || !is_ndarray(ifun->data.function.args[1])))
        return false;
    int der;
    return if1_object_grid((Expr*)ifun, &der) != NULL;
}

void interp_native_free(InterpNative* h) {
    if (!h) return;
    ifun_free(&h->f);
    expr_free(h->ifun);
    free(h);
}

/* Out-of-domain note, exactly as the scalar path words it. */
static void interp_native_dmval(const IFun* f, double x) {
    if (!(f->periodic && f->periodic[0]) && f->has_range[0]
        && (x < f->dmin[0] || x > f->dmax[0]))
        mth_message("InterpolatingFunction", "dmval", "Input value %g lies outside the range of data in the interpolating function. Extrapolation will be used.", x);
}

double interp_native_eval(InterpNative* h, double x) {
    interp_native_dmval(&h->f, x);
    return if1_eval(&h->f, x, h->der);
}

void interp_native_eval_n(InterpNative* h, const double* x, double* out, size_t n) {
    for (size_t i = 0; i < n; i++) out[i] = if1_eval(&h->f, x[i], h->der);
    for (size_t i = 0; i < n; i++)
        if (!(h->f.periodic && h->f.periodic[0]) && h->f.has_range[0]
            && (x[i] < h->f.dmin[0] || x[i] > h->f.dmax[0])) {
            interp_native_dmval(&h->f, x[i]);
            break;
        }
}

Expr* interp_map_1d(const Expr* ifun, const Expr* list) {
    if (!ifun || ifun->type != EXPR_FUNCTION
        || ifun->data.function.head->type != EXPR_SYMBOL
        || ifun->data.function.head->data.symbol.name != SYM_InterpolatingFunction)
        return NULL;
    if (!list || list->type != EXPR_NDARRAY || list->data.ndarray.rank != 1
        || list->data.ndarray.dtype != NDT_FLOAT64) return NULL;
    int der;
    IFun* f = if1_object_grid((Expr*)ifun, &der);
    if (!f) return NULL;
    size_t n = (size_t)list->data.ndarray.dims[0];
    const double* q = (const double*)list->data.ndarray.data;
    double* out = malloc(sizeof(double) * (n ? n : 1));
    if (!out) return NULL;
    bool ranged = !(f->periodic && f->periodic[0]) && f->has_range[0];
    for (size_t i = 0; i < n; i++) {
        /* one note per out-of-domain element, as one call per element gives
         * (the message funnel stops repeating them after three) */
        if (ranged && (q[i] < f->dmin[0] || q[i] > f->dmax[0]))
            mth_message("InterpolatingFunction", "dmval", "Input value %g lies outside the range of data in the interpolating function. Extrapolation will be used.", q[i]);
        out[i] = if1_eval(f, q[i], der);
    }
    int64_t dims[1] = { (int64_t)n };
    return expr_new_ndarray_like(list, 1, dims, out, NDT_FLOAT64);   /* moves out */
}

Expr* interp_apply(Expr* ifun, Expr** call_args, size_t argc) {
    if (ifun->type != EXPR_FUNCTION) return NULL;
    size_t obj_argc = ifun->data.function.arg_count;
    if (obj_argc < 2 || obj_argc > 6) return NULL;
    Expr* domain = ifun->data.function.args[0];
    Expr* table  = ifun->data.function.args[1];

    /* a function over a finite element mesh (NDSolve / NDEigensystem on a
     * region): evaluated on its triangles, see numerical_calculus/fem.c */
    if (fem_is_mesh_function(table)) return fem_interp_apply(ifun, call_args, argc);

    if (argc == 1 && call_args[0]->type == EXPR_STRING && call_args[0]->data.string)
        return interp_property(ifun, call_args[0]->data.string);

    {
        Expr* cr;
        if (interp_complex_apply(ifun, call_args, argc, &cr)) return cr;
    }

    size_t m = parse_domain_dim(domain);
    if (m == 0 || argc != m) return NULL;

    if (m == 1 && !is_ndarray(table) && interp_is_list(table)) {
        Expr* jr;
        if (interp_apply_jump(ifun, call_args[0], &jr)) return jr;
    }

    /* The machine fast path: a 1-D scalar-valued object at a machine point.
     * Everything about the table is in its cache entry, so this is a lookup,
     * a bracket and a Horner loop (if1_eval) -- no walk over the table and no
     * scratch allocation.  Anything it does not cover (MPFR data or domain,
     * array values, a periodic default-method table, an exact argument on boxed
     * data, which may hit a node exactly) falls through to the general path. */
    if (m == 1) {
        Expr* a0 = call_args[0];
        if (a0->type == EXPR_REAL || (a0->type == EXPR_INTEGER && is_ndarray(table))) {
            Expr* r = interp_apply_fast1(ifun, a0);
            if (r) return r;
        }
    }

    int* ders = calloc(m, sizeof(int));
    bool any_der = false;
    if (obj_argc >= 3) {
        Expr* ds = ifun->data.function.args[2];
        if (!interp_is_list(ds) || ds->data.function.arg_count != m) { free(ders); return NULL; }
        for (size_t k = 0; k < m; k++) {
            if (!node_to_order(ds->data.function.args[k], &ders[k])) { free(ders); return NULL; }
            if (ders[k] > 0) any_der = true;
        }
    }

    int* orders = NULL;
    if (obj_argc >= 4) {
        Expr* os = ifun->data.function.args[3];
        if (!interp_is_list(os) || os->data.function.arg_count != m) { free(ders); return NULL; }
        orders = calloc(m, sizeof(int));
        for (size_t k = 0; k < m; k++)
            if (!node_to_order(os->data.function.args[k], &orders[k])) { free(ders); free(orders); return NULL; }
    }

    int method = METHOD_DEFAULT;
    if (obj_argc >= 5) {
        Expr* me = ifun->data.function.args[4];
        if (me->type == EXPR_STRING && me->data.string) {
            if (strcmp(me->data.string, "Spline") == 0) method = METHOD_SPLINE;
            else if (strcmp(me->data.string, "Hermite") == 0) method = METHOD_HERMITE;
        }
    }

    /* Per-dimension periodicity (6th arg): a List of True/False. */
    bool* periodic = NULL;
    if (obj_argc == 6) {
        Expr* pe = ifun->data.function.args[5];
        if (!interp_is_list(pe) || pe->data.function.arg_count != m) { free(ders); free(orders); return NULL; }
        periodic = calloc(m, sizeof(bool));
        for (size_t k = 0; k < m; k++) {
            Expr* b = pe->data.function.args[k];
            periodic[k] = (b->type == EXPR_SYMBOL && b->data.symbol.name == SYM_True);
        }
    }

    /* The table's facts, copied out of its cache entry (a nested evaluation
     * may reuse the slot). */
    IfEntry* ent = if_entry_get(table);
    int Ksupplied = entry_K(ent, m);
#ifdef USE_MPFR
    bool obj_is_mpfr = ent->is_mpfr;
    CommonInexactInfo obj_inexact = ent->inexact;
#endif
    if (Ksupplied < 0) { free(ders); free(orders); free(periodic); return NULL; }

    /* An exact numeric coordinate that is not a rational -- Pi, Sqrt[2],
     * 1/2 + 2 Pi -- is a point of the domain like any other: evaluate at its
     * numerical value, taken at the data's precision (machine for machine
     * data, the table's own precision for arbitrary-precision data, as an
     * exact rational argument is).  Without this the kernels, which read only
     * real atoms, left ifn[1/2 + 2 Pi] unevaluated: an NDSolve solution
     * queried at the end of a {t, 0, 2 Pi + 1/2} range gave no value.  A
     * coordinate that is numeric but not real (complex) is left alone. */
    {
        bool need = false;
        for (size_t k = 0; k < m && !need; k++)
            if (!is_scalar_real(call_args[k]) && expr_is_numeric_quantity(call_args[k]))
                need = true;
        if (need) {
            NumericSpec spec = numeric_machine_spec();
#ifdef USE_MPFR
            if (obj_is_mpfr) {
                spec.mode = NUMERIC_MODE_MPFR;
                spec.bits = obj_inexact.min_bits;
            }
#endif
            free(ders); free(orders); free(periodic);
            Expr** na = malloc(m * sizeof(Expr*));
            bool ok = na != NULL;
            for (size_t k = 0; k < m && ok; k++) {
                na[k] = is_scalar_real(call_args[k]) ? expr_copy(call_args[k])
                                                     : numericalize(call_args[k], spec);
                if (!na[k] || !is_scalar_real(na[k])) {
                    if (na[k]) expr_free(na[k]);
                    for (size_t j = 0; j < k; j++) expr_free(na[j]);
                    ok = false;
                }
            }
            if (!ok) { free(na); return NULL; }
            Expr* r = interp_apply(ifun, na, m);
            for (size_t k = 0; k < m; k++) expr_free(na[k]);
            free(na);
            return r;
        }
    }

    /* Exact node-coincident value query -> exact stored value.  Skipped for a
     * packed (machine) table: its stored values are float64, and evaluating the
     * interpolant AT a node returns that same double bit-for-bit (the local
     * polynomial's constant term is the node value), so the shortcut would only
     * duplicate the numeric path -- and it iterates boxed entries a packed table
     * does not have. */
    if (!any_der && !is_ndarray(table)) {
        bool all_exact = true;
        for (size_t k = 0; k < m; k++)
            if (!is_exact_real(call_args[k])) { all_exact = false; break; }
        if (all_exact) {
            size_t npts = table->data.function.arg_count;
            for (size_t i = 0; i < npts; i++) {
                Expr* e = table->data.function.args[i];
                bool hit = true;
                for (size_t k = 0; k < m; k++) {
                    /* a periodic dimension's upper end is its lower end */
                    const Expr* q = call_args[k];
                    if (periodic && periodic[k] && interp_is_list(domain->data.function.args[k])
                        && domain->data.function.args[k]->data.function.arg_count == 2
                        && expr_eq(q, domain->data.function.args[k]->data.function.args[1]))
                        q = domain->data.function.args[k]->data.function.args[0];
                    if (!expr_eq(q, entry_coord(e, m, k))) { hit = false; break; }
                }
                if (hit) {
                    Expr* y = expr_copy(entry_value(e));
                    free(ders); free(orders); free(periodic);
                    return y;
                }
            }
        }
    }

    Expr* result = NULL;

    /* Vectorised application: ifn[{x1, x2, ...}] / ifn[packedArray] evaluates
     * every point in one C loop (the scipy cs(array) equivalent) instead of one
     * evaluator round-trip per point.  Checked BEFORE the per-argument MPFR
     * scan below, which is O(number of points) and would dominate a machine
     * batch: the machine fast path fires when the DATA is not arbitrary
     * precision (a packed float64 argument never is), so only the object's own
     * precision is consulted here, not the whole point array. */
    {
        size_t nvec = 0;
        bool data_mpfr = false;
#ifdef USE_MPFR
        CommonInexactInfo dom = common_scan_inexact(domain);
        data_mpfr = obj_is_mpfr || (dom.has_inexact && dom.min_bits > 53);
#endif
        if (!data_mpfr && m == 1 && argc == 1 &&
            interp_arg_is_real_array(call_args[0], &nvec)) {
            result = interp_vector_1d(domain, table, call_args[0], nvec,
                                      ders[0], orders, method, periodic, Ksupplied);
            if (result) { free(ders); free(orders); free(periodic); return result; }
        }
    }

#ifdef USE_MPFR
    /* Route to the MPFR kernels when the data or the argument carry
     * arbitrary precision. */
    bool want_mpfr = false;
    long bits = 53;
    {
        /* `di` and the table's mpfr-ness come from the object memo: both walk
         * every node, and neither depends on the point being evaluated. The
         * domain is m intervals and the arguments are scalars, so those stay
         * inline. */
        CommonInexactInfo di = obj_inexact;
        CommonInexactInfo ai = common_scan_inexact(domain);
        long mn = 0;
        bool any = false;
        if (di.has_inexact) { any = true; mn = di.min_bits; }
        if (ai.has_inexact) { any = true; mn = (!any || ai.min_bits < mn) ? ai.min_bits : mn; mn = (di.has_inexact && di.min_bits < mn) ? di.min_bits : mn; }
        for (size_t k = 0; k < m; k++) {
            CommonInexactInfo ci = common_scan_inexact(call_args[k]);
            if (ci.has_inexact) { if (!any || ci.min_bits < mn) mn = ci.min_bits; any = true; }
        }
        if (obj_is_mpfr || (ai.has_inexact && ai.min_bits > 53)) want_mpfr = true;
        for (size_t k = 0; k < m; k++) if (numeric_expr_is_mpfr(call_args[k])) want_mpfr = true;
        if (want_mpfr) bits = (mn > 53) ? mn : 53;
    }
    /* A machine-number argument makes the value a machine number (precision
     * contagion), but on arbitrary-precision data it is still computed by the
     * MPFR kernels at the data's precision: a high-order Hermite table (an
     * NDSolve solution) is ill-conditioned in double, and rounding once at
     * the end is what a machine query of exact-enough data should give. */
    bool machine_arg = false;
    if (want_mpfr && bits <= 53) {
        CommonInexactInfo di = obj_inexact;
        if (di.has_inexact && di.min_bits > 53) { bits = di.min_bits; machine_arg = true; }
        /* Conversely, an arbitrary-precision argument on MACHINE data: the
         * value can carry no more than machine precision, so it is the
         * double kernel's answer.  (The MPFR kernels do not read a packed
         * machine table, and this case used to stay unevaluated: a machine
         * interpolant inside NIntegrate[..., WorkingPrecision -> 25].) */
        else if (di.has_inexact) want_mpfr = false;
    }
    if (want_mpfr) {
        result = interp_eval_mpfr(domain, table, m, call_args, ders, orders, method, Ksupplied, periodic, bits);
        if (result && machine_arg) {
            Expr* r = numericalize(result, numeric_machine_spec());
            expr_free(result);
            result = r;
        }
    } else
#endif
        result = interp_eval_double(domain, table, m, call_args, ders, orders,
                                    method, Ksupplied, periodic);

    free(ders); free(orders); free(periodic);
    return result;
}

Expr* interp_make_derivative(Expr* deriv_head, Expr* ifun) {
    if (ifun->type != EXPR_FUNCTION) return NULL;
    size_t obj_argc = ifun->data.function.arg_count;
    if (obj_argc < 2 || obj_argc > 6) return NULL;
    Expr* domain = ifun->data.function.args[0];
    Expr* table  = ifun->data.function.args[1];

    size_t m = parse_domain_dim(domain);
    if (m == 0) return NULL;
    if (deriv_head->data.function.arg_count != m) return NULL;

    int* ders = calloc(m, sizeof(int));
    if (!ders) return NULL;
    if (obj_argc >= 3) {
        Expr* ds = ifun->data.function.args[2];
        if (!interp_is_list(ds) || ds->data.function.arg_count != m) { free(ders); return NULL; }
        for (size_t k = 0; k < m; k++)
            if (!node_to_order(ds->data.function.args[k], &ders[k])) { free(ders); return NULL; }
    }
    for (size_t k = 0; k < m; k++) {
        int inc;
        if (!node_to_order(deriv_head->data.function.args[k], &inc)) { free(ders); return NULL; }
        ders[k] += inc;
    }

    Expr** der_args = malloc(sizeof(Expr*) * m);
    for (size_t k = 0; k < m; k++) der_args[k] = expr_new_integer(ders[k]);
    Expr* ders_list = expr_new_function(expr_new_symbol(SYM_List), der_args, m);
    free(der_args);
    free(ders);

    size_t out_argc = (obj_argc >= 4) ? obj_argc : 3;
    Expr** args = malloc(sizeof(Expr*) * out_argc);
    args[0] = expr_copy(domain);
    args[1] = expr_copy(table);
    args[2] = ders_list;
    for (size_t k = 3; k < out_argc; k++) args[k] = expr_copy(ifun->data.function.args[k]);
    Expr* result = expr_new_function(expr_new_symbol(SYM_InterpolatingFunction), args, out_argc);
    free(args);
    return result;
}

/* --- Interpolation builtin -------------------------------------------- */

/* List[a, b], taking ownership of a and b. */
static Expr* make_pair(Expr* a, Expr* b) {
    Expr* args[2] = { a, b };
    return expr_new_function(expr_new_symbol(SYM_List), args, 2);
}

/* List from an owned array of `n` exprs (array borrowed; caller frees). */
static Expr* make_list(Expr** items, size_t n) {
    return expr_new_function(expr_new_symbol(SYM_List), items, n);
}

static void free_exprs(Expr** xs, size_t n) {
    for (size_t i = 0; i < n; i++) expr_free(xs[i]);
    free(xs);
}

/* Parse one Rule[lhs, rhs] interpolation option into (order, method,
 * periodic_spec).  Returns false for an unknown option or a malformed value.
 * Shared by builtin_interpolation_impl and builtin_listinterpolation. */
static bool interp_parse_option(Expr* lhs, Expr* rhs, int* order, int* method,
                                Expr** periodic_spec) {
    if (lhs->type != EXPR_SYMBOL) return false;
    if (lhs->data.symbol.name == SYM_InterpolationOrder) {
        return node_to_order(rhs, order);
    } else if (lhs->data.symbol.name == SYM_Method) {
        if (rhs->type == EXPR_SYMBOL && rhs->data.symbol.name == SYM_Automatic) return true;
        if (rhs->type == EXPR_STRING && rhs->data.string
            && strcmp(rhs->data.string, "Spline") == 0) { *method = METHOD_SPLINE; return true; }
        if (rhs->type == EXPR_STRING && rhs->data.string
            && strcmp(rhs->data.string, "Hermite") == 0) { *method = METHOD_HERMITE; return true; }
        return false;
    } else if (lhs->data.symbol.name == SYM_PeriodicInterpolation) {
        *periodic_spec = rhs;
        return true;
    }
    return false;
}

/* Resolve a PeriodicInterpolation rhs (True / False / list of True|False) against
 * the dimensionality m into a bool[m] (NULL if none periodic).  Returns false on
 * a malformed spec; on success *periodic_out is a malloc'd array or NULL. */
static bool interp_resolve_periodic(Expr* periodic_spec, size_t m,
                                    bool** periodic_out, bool* any_out) {
    *periodic_out = NULL;
    *any_out = false;
    if (!periodic_spec) return true;
    bool all_true  = (periodic_spec->type == EXPR_SYMBOL && periodic_spec->data.symbol.name == SYM_True);
    bool all_false = (periodic_spec->type == EXPR_SYMBOL && periodic_spec->data.symbol.name == SYM_False);
    if (all_false) return true;
    bool* periodic = calloc(m, sizeof(bool));
    if (!periodic) return false;
    bool any = false;
    if (all_true) { for (size_t k = 0; k < m; k++) periodic[k] = true; any = true; }
    else if (interp_is_list(periodic_spec) && periodic_spec->data.function.arg_count == m) {
        for (size_t k = 0; k < m; k++) {
            Expr* b = periodic_spec->data.function.args[k];
            periodic[k] = (b->type == EXPR_SYMBOL && b->data.symbol.name == SYM_True);
            if (periodic[k]) any = true;
        }
    } else { free(periodic); return false; }   /* malformed */
    if (!any) { free(periodic); periodic = NULL; }
    *periodic_out = periodic;
    *any_out = any;
    return true;
}

/* Wrap a filled row-major n x (m+1) float64 buffer as the packed table NDArray
 * (row i = [c_{i,1}, ..., c_{i,m}, v_i]).  Takes ownership of `buf` (moved into
 * the NDArray).  Presents as a VISIBLE NDArray, deliberately: it lives inside the
 * HoldAll InterpolatingFunction object as private data, and a visible NDArray is
 * never touched by the transparency gate -- whereas a packed List would be
 * materialised into a nested List of flat {c...,v} triples the boxed readers
 * cannot parse.  The object still prints as InterpolatingFunction[domain, <>];
 * only FullForm reveals the table, now as NDArray[...] rather than List[...]. */
static Expr* interp_packed_table_cols(double* buf, size_t npts, size_t ncol) {
    int64_t dims[2] = { (int64_t)npts, (int64_t)ncol };
    return expr_new_ndarray_raw(2, dims, buf, NDT_FLOAT64);   /* moves buf */
}

static Expr* interp_packed_table(double* buf, size_t npts, size_t m) {
    return interp_packed_table_cols(buf, npts, m + 1);         /* moves buf */
}

/* Try to build a packed n x (m+1) table + domain from value-only data
 * (K == 0), or a packed n x (K+2) one -- rows [x, y, y', ..., y^(K)] -- from
 * 1-D data with K supplied derivatives per node, the form every NDSolve
 * solution takes.  The latter also needs strictly increasing abscissae (a
 * repeated one is a jump, which interp_apply_jump reads from boxed entries).
 * Succeeds only when every entry is SCALAR-valued, every
 * coordinate and value coerces to double, AND the data is machine-inexact (at
 * least one Real leaf) -- fully-exact data stays boxed to preserve exact node
 * values and exact arithmetic.  Returns the packed table and sets *domain_out on
 * success, or NULL (leaving *domain_out untouched) so the caller falls back to
 * the boxed path.  Does not consume `data`. */
static Expr* interp_try_pack_data(const Expr* seq, size_t npts, size_t m,
                                  bool synth_x, int K, Expr** domain_out) {
    if (m == 0 || m > 64 || npts < 2) return NULL;
    if (K < 0 || (K > 0 && (m != 1 || synth_x || K > INTERP_MAX_SUPPLIED))) return NULL;
    size_t ncol = m + 1 + (size_t)K;
    double* buf   = malloc(sizeof(double) * npts * ncol);
    double* dmin  = malloc(sizeof(double) * m);
    double* dmax  = malloc(sizeof(double) * m);
    Expr**  dminE = malloc(sizeof(Expr*) * m);   /* coord Expr at the min (type-preserving) */
    Expr**  dmaxE = malloc(sizeof(Expr*) * m);
    if (!buf || !dmin || !dmax || !dminE || !dmaxE) {
        free(buf); free(dmin); free(dmax); free(dminE); free(dmaxE); return NULL;
    }

    bool has_inexact = false, ok = true;
    Expr* cur_e = NULL;          /* the point being read (new reference) */
    for (size_t i = 0; i < npts && ok; i++) {
        expr_free(cur_e);
        bool vo;
        Expr* ve = ll_seq_view(seq, (int64_t)i, &vo);
        cur_e = vo ? ve : expr_copy(ve);
        Expr* e = cur_e;
        double* row = buf + i * ncol;
        Expr* coordE[64];
        if (synth_x) {
            if (!is_scalar_real(e) || !node_to_double(e, &row[1])) { ok = false; break; }
            row[0] = (double)(i + 1);
            coordE[0] = NULL;                         /* synthesized -> Integer domain */
            if (e->type == EXPR_REAL) has_inexact = true;
        } else {
            if (!interp_is_list(e) || e->data.function.arg_count != 2 + (size_t)K) { ok = false; break; }
            Expr* val = entry_value(e);
            if (!is_scalar_real(val)) { ok = false; break; }   /* array-valued -> boxed */
            /* supplied derivatives y', ..., y^(K): scalars, after the value */
            for (int j = 1; j <= K && ok; j++) {
                Expr* dj = e->data.function.args[1 + j];
                if (!node_to_double(dj, &row[m + (size_t)j])) ok = false;
                else if (dj->type == EXPR_REAL) has_inexact = true;
            }
            if (!ok) break;
            /* a jump (a repeated abscissa) or unsorted nodes stay boxed:
             * interp_apply_jump reads the boxed entries */
            if (K > 0 && i > 0 && !(entry_coord(e, m, 0) && node_to_double(entry_coord(e, m, 0), &row[0])
                                    && row[0] > buf[(i - 1) * ncol])) { ok = false; break; }
            for (size_t k = 0; k < m; k++) {
                Expr* ck = entry_coord(e, m, k);
                if (!ck || !node_to_double(ck, &row[k])) { ok = false; break; }
                coordE[k] = ck;
                if (ck->type == EXPR_REAL) has_inexact = true;
            }
            if (!ok) break;
            if (!node_to_double(val, &row[m])) { ok = false; break; }
            if (val->type == EXPR_REAL) has_inexact = true;
        }
        for (size_t k = 0; k < m; k++) {
            if (i == 0) { dmin[k] = dmax[k] = row[k]; dminE[k] = dmaxE[k] = coordE[k]; }
            else {
                if (row[k] < dmin[k]) { dmin[k] = row[k]; dminE[k] = coordE[k]; }
                if (row[k] > dmax[k]) { dmax[k] = row[k]; dmaxE[k] = coordE[k]; }
            }
        }
    }
    expr_free(cur_e);
    if (!ok || !has_inexact) { free(buf); free(dmin); free(dmax); free(dminE); free(dmaxE); return NULL; }

    Expr** dom_items = malloc(sizeof(Expr*) * m);
    if (!dom_items) { free(buf); free(dmin); free(dmax); free(dminE); free(dmaxE); return NULL; }
    for (size_t k = 0; k < m; k++) {
        Expr* lo = dminE[k] ? expr_copy(dminE[k]) : expr_new_integer((int64_t)(dmin[k] + 0.5));
        Expr* hi = dmaxE[k] ? expr_copy(dmaxE[k]) : expr_new_integer((int64_t)(dmax[k] + 0.5));
        dom_items[k] = make_pair(lo, hi);
    }
    *domain_out = make_list(dom_items, m);
    free(dom_items); free(dmin); free(dmax); free(dminE); free(dmaxE);
    return interp_packed_table_cols(buf, npts, ncol);   /* moves buf */
}

Expr* interp_from_packed(double* buf, size_t npts, size_t m) {
    if (!buf || m == 0 || m > 64 || npts < 2) { free(buf); return NULL; }
    Expr* dom_items[64];
    for (size_t k = 0; k < m; k++) {
        double lo = buf[k], hi = buf[k];
        for (size_t i = 1; i < npts; i++) {
            double c = buf[i * (m + 1) + k];
            if (c < lo) lo = c;
            if (c > hi) hi = c;
        }
        dom_items[k] = make_pair(expr_new_real(lo), expr_new_real(hi));
    }
    Expr* domain = make_list(dom_items, m);
    Expr* table = interp_packed_table(buf, npts, m);          /* moves buf */
    Expr* oargs[2] = { domain, table };
    return expr_new_function(expr_new_symbol(SYM_InterpolatingFunction), oargs, 2);
}

/* Assemble the InterpolatingFunction[...] object from a built (domain, table)
 * pair and, if an immediate evaluation point was given, evaluate it there.
 * Takes ownership of `domain`, `table`, and `periodic` (all freed / consumed
 * here); `eval_point` is borrowed. Shared by the boxed and packed build paths. */
/* A periodic 1-D interpolant takes the value at the lower end for both ends
 * (the period's two ends are one point).  Data whose two end values differ are
 * not periodic: say so, rather than silently answering one value at x = xmax
 * for a machine query and another for an exact one (audit Interpolation#3;
 * interp_apply maps an exact xmax query to xmin).  Reads a boxed table or a
 * packed n x 2 one. */
static void interp_check_periodic_ends(Expr* table, size_t m, const bool* periodic) {
    if (m != 1 || !periodic || !periodic[0]) return;
    Expr* vlo = NULL; Expr* vhi = NULL;      /* borrowed (boxed) or owned (packed) */
    bool owned = false;
    if (is_ndarray(table)) {
        if (table->data.ndarray.rank != 2 || table->data.ndarray.dims[1] != 2
            || table->data.ndarray.dtype != NDT_FLOAT64) return;
        const double* b = (const double*)table->data.ndarray.data;
        size_t n = (size_t)table->data.ndarray.dims[0];
        if (n < 2) return;
        size_t ilo = 0, ihi = 0;
        for (size_t i = 1; i < n; i++) {
            if (b[2 * i] < b[2 * ilo]) ilo = i;
            if (b[2 * i] > b[2 * ihi]) ihi = i;
        }
        if (ilo == ihi) return;
        vlo = expr_new_real(b[2 * ilo + 1]);
        vhi = expr_new_real(b[2 * ihi + 1]);
        owned = true;
    } else {
        if (!interp_is_list(table) || table_Ksupplied(table, m) != 0) return;
        double xl = 0, xh = 0;
        Expr* lo = NULL; Expr* hi = NULL;
        for (size_t i = 0; i < table->data.function.arg_count; i++) {
            Expr* en = table->data.function.args[i];
            double x;
            if (!node_to_double(entry_coord(en, 1, 0), &x)) continue;
            if (!lo || x < xl) { lo = en; xl = x; }
            if (!hi || x > xh) { hi = en; xh = x; }
        }
        if (!lo || !hi || lo == hi) return;
        vlo = entry_value(lo); vhi = entry_value(hi);
    }
    if (!expr_sameq(vlo, vhi)) {
        char* a = expr_to_string(vlo);
        char* b = expr_to_string(vhi);
        mth_message("Interpolation", "periodic",
                    "The first and last values %s and %s of the periodic data differ; "
                    "the first value is used at both ends of the period.",
                    a ? a : "", b ? b : "");
        free(a); free(b);
    }
    if (owned) { expr_free(vlo); expr_free(vhi); }
}

static Expr* interp_finish_object(Expr* domain, Expr* table, size_t m,
                                  int explicit_order, int method,
                                  bool* periodic, bool any_periodic,
                                  Expr* eval_point) {
    Expr* object;
    if (any_periodic) interp_check_periodic_ends(table, m, periodic);
    bool need_full = (explicit_order >= 0) || (method != METHOD_DEFAULT) || any_periodic;
    if (!need_full) {
        Expr* oargs[2] = { domain, table };
        object = expr_new_function(expr_new_symbol(SYM_InterpolatingFunction), oargs, 2);
    } else {
        int ov = (explicit_order >= 0) ? explicit_order : 3;
        Expr** zeros = malloc(sizeof(Expr*) * m);
        Expr** ords  = malloc(sizeof(Expr*) * m);
        for (size_t k = 0; k < m; k++) { zeros[k] = expr_new_integer(0); ords[k] = expr_new_integer(ov); }
        Expr* ders_list  = make_list(zeros, m);
        Expr* order_list = make_list(ords, m);
        free(zeros); free(ords);
        if (!any_periodic && method == METHOD_DEFAULT) {
            Expr* oargs[4] = { domain, table, ders_list, order_list };
            object = expr_new_function(expr_new_symbol(SYM_InterpolatingFunction), oargs, 4);
        } else {
            Expr* mslot = (method == METHOD_DEFAULT)
                ? expr_new_symbol(SYM_Automatic)
                : expr_new_string(method == METHOD_SPLINE ? "Spline" : "Hermite");
            if (!any_periodic) {
                Expr* oargs[5] = { domain, table, ders_list, order_list, mslot };
                object = expr_new_function(expr_new_symbol(SYM_InterpolatingFunction), oargs, 5);
            } else {
                Expr** pf = malloc(sizeof(Expr*) * m);
                for (size_t k = 0; k < m; k++) pf[k] = expr_new_symbol(periodic[k] ? "True" : "False");
                Expr* per_list = make_list(pf, m);
                free(pf);
                Expr* oargs[6] = { domain, table, ders_list, order_list, mslot, per_list };
                object = expr_new_function(expr_new_symbol(SYM_InterpolatingFunction), oargs, 6);
            }
        }
    }
    free(periodic);

    if (eval_point) {
        Expr* value;
        if (m == 1) {
            if (!is_scalar_real(eval_point)) { expr_free(object); return NULL; }
            value = interp_apply(object, &eval_point, 1);
        } else {
            if (!interp_is_list(eval_point) || eval_point->data.function.arg_count != m) {
                expr_free(object); return NULL;
            }
            value = interp_apply(object, eval_point->data.function.args, m);
        }
        expr_free(object);
        return value;
    }
    return object;
}

/* Order of two abscissae that are equal as doubles: arbitrary-precision
 * nodes closer together than a double resolves (an NDSolve solution running
 * into a singular point at 30 digits) are still distinct, and the domain must
 * end at the true extreme node.  0 when either is not an MPFR number. */
static int coord_exact_cmp(const Expr* a, const Expr* b) {
#ifdef USE_MPFR
    if (a && b && a->type == EXPR_MPFR && b->type == EXPR_MPFR)
        return mpfr_cmp(a->data.mpfr, b->data.mpfr);
#else
    (void)a; (void)b;
#endif
    return 0;
}

/* Interpolation over the data points pts[0..npts): a List's elements, or a
 * LinkedList's read from its slots (res supplies the options). */
static Expr* interp_impl_pts(Expr* res, const Expr* seq);

/* Point i of a List or a LinkedList, as a new reference, read on demand. */
static Expr* ip_at(const Expr* seq, size_t i) {
    bool o;
    Expr* e = ll_seq_view(seq, (int64_t)i, &o);
    return o ? e : expr_copy(e);
}

static Expr* builtin_interpolation_impl(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    if (res->data.function.arg_count < 1) return NULL;
    Expr* data = res->data.function.args[0];
    /* the points of a List, or of a LinkedList read one at a time */
    if (data->type != EXPR_LINKEDLIST && !interp_is_list(data)) return NULL;
    return interp_impl_pts(res, data);
}

static Expr* interp_impl_pts(Expr* res, const Expr* seq) {
    size_t argc = res->data.function.arg_count;
    size_t npts = (size_t)ll_seq_len(seq);
    if (npts < 2) return NULL;

    /* options / immediate evaluation point */
    Expr* eval_point = NULL;
    int explicit_order = -1;
    int method = METHOD_DEFAULT;
    Expr* periodic_spec = NULL;   /* PeriodicInterpolation rhs: True/False/List */
    for (size_t i = 1; i < argc; i++) {
        Expr* a = res->data.function.args[i];
        if (a->type == EXPR_FUNCTION && a->data.function.arg_count == 2
            && a->data.function.head->type == EXPR_SYMBOL
            && (a->data.function.head->data.symbol.name == SYM_Rule
                || a->data.function.head->data.symbol.name == SYM_RuleDelayed)) {
            if (!interp_parse_option(a->data.function.args[0], a->data.function.args[1],
                                     &explicit_order, &method, &periodic_spec))
                return NULL;
            continue;
        }
        if (eval_point) return NULL;
        eval_point = a;
    }

    /* determine the data form */
    Expr* e0_ref = ip_at(seq, 0);              /* held for the form checks below */
    Expr* e0 = e0_ref;
    size_t m;
    bool synth_x = false;     /* form 1 */
    int Ksupplied = 0;
    if (is_scalar_value(e0)) {
        m = 1; synth_x = true;
    } else if (interp_is_list(e0)) {
        size_t L = e0->data.function.arg_count;
        if (L < 2) { expr_free(e0_ref); return NULL; }
        Expr* first = e0->data.function.args[0];
        if (L == 2 && is_coord_like(first)) { m = 1; }
        else if (interp_is_list(first)) {
            m = first->data.function.arg_count;
            if (m < 1) { expr_free(e0_ref); return NULL; }
            Ksupplied = (int)(L - 2);   /* L==2 -> value-only n-D; L>2 -> derivatives */
        } else { expr_free(e0_ref); return NULL; }
    expr_free(e0_ref);
    } else return NULL;

    /* Resolve PeriodicInterpolation against the dimensionality. */
    bool* periodic = NULL;
    bool any_periodic = false;
    if (!interp_resolve_periodic(periodic_spec, m, &periodic, &any_periodic))
        return NULL;   /* malformed periodic spec */

    /* Fast path: machine-real, scalar-valued data becomes a packed float64
     * table, skipping the ~3n boxed {coord,value} Expr nodes the loop below
     * would allocate (the build's dominant cost): n x (m+1) for value-only
     * data, n x (K+2) for 1-D data with K supplied derivatives (an NDSolve
     * solution: 5 doubles a node instead of ~7 Expr nodes, a 14x smaller
     * object that ReplaceAll and the evaluator never walk into).  Excludes
     * the "Hermite" method on value-only m-D data, whose evaluator estimates
     * derivatives from the boxed entries (build_T reads entryAt, NULL for a
     * packed grid), and periodic supplied-derivative data, which takes the
     * same tensor path.  On decline it leaves `periodic` untouched for the
     * boxed path, which frees it. */
    if ((Ksupplied == 0 && method != METHOD_HERMITE)
        || (Ksupplied >= 1 && m == 1 && !any_periodic)) {
        Expr* pdomain = NULL;
        Expr* ptable = interp_try_pack_data(seq, npts, m, synth_x, Ksupplied, &pdomain);
        if (ptable)
            return interp_finish_object(pdomain, ptable, m, explicit_order, method,
                                        periodic, any_periodic, eval_point);
    }

    /* build the {coord,...} table and the per-dimension domain bounds */
    Expr** entries = malloc(sizeof(Expr*) * npts);
    double* dmin = malloc(sizeof(double) * m);
    double* dmax = malloc(sizeof(double) * m);
    Expr**  dminE = malloc(sizeof(Expr*) * m);
    Expr**  dmaxE = malloc(sizeof(Expr*) * m);
    if (!entries || !dmin || !dmax || !dminE || !dmaxE) {
        free(entries); free(dmin); free(dmax); free(dminE); free(dmaxE); return NULL;
    }

    bool ok = true;
    size_t built = 0;
    Expr* cur_e = NULL;          /* the point being read (new reference) */
    for (size_t i = 0; i < npts && ok; i++) {
        expr_free(cur_e);
        cur_e = ip_at(seq, i);
        Expr* e = cur_e;
        double coord[64];
        Expr* coordE[64];
        if (m > 64) { ok = false; break; }

        if (synth_x) {
            if (!is_scalar_value(e)) { ok = false; break; }
            coord[0] = (double)(i + 1); coordE[0] = NULL;
        } else {
            if (!interp_is_list(e) || e->data.function.arg_count < 2) { ok = false; break; }
            Expr* fixed = interp_entry_numeric_coords(e, m);   /* Pi -> 3.14159... */
            if (fixed) { expr_free(cur_e); cur_e = fixed; e = fixed; }
            if ((int)(e->data.function.arg_count - 2) != Ksupplied) { ok = false; break; }
            if (!is_real_or_array(e->data.function.args[1])) { ok = false; break; }  /* value */
            for (size_t k = 0; k < m; k++) {
                Expr* ck = entry_coord(e, m, k);
                if (!ck || !node_to_double(ck, &coord[k])) { ok = false; break; }
                coordE[k] = ck;
            }
            if (!ok) break;
        }

        for (size_t k = 0; k < m; k++) {
            if (i == 0) { dmin[k] = dmax[k] = coord[k]; dminE[k] = dmaxE[k] = coordE[k]; }
            else {
                if (coord[k] < dmin[k] || (coord[k] == dmin[k] && coord_exact_cmp(coordE[k], dminE[k]) < 0))
                    { dmin[k] = coord[k]; dminE[k] = coordE[k]; }
                if (coord[k] > dmax[k] || (coord[k] == dmax[k] && coord_exact_cmp(coordE[k], dmaxE[k]) > 0))
                    { dmax[k] = coord[k]; dmaxE[k] = coordE[k]; }
            }
        }

        if (synth_x) entries[i] = make_pair(expr_new_integer((int64_t)(i + 1)), expr_copy(e));
        else         entries[i] = expr_copy(e);
        built = i + 1;
    }
    expr_free(cur_e);

    if (!ok) {
        free_exprs(entries, built);
        free(dmin); free(dmax); free(dminE); free(dmaxE); free(periodic);
        return NULL;
    }

    Expr** dom_items = malloc(sizeof(Expr*) * m);
    for (size_t k = 0; k < m; k++) {
        Expr* lo = dminE[k] ? expr_copy(dminE[k]) : expr_new_integer((int64_t)(dmin[k] + 0.5));
        Expr* hi = dmaxE[k] ? expr_copy(dmaxE[k]) : expr_new_integer((int64_t)(dmax[k] + 0.5));
        dom_items[k] = make_pair(lo, hi);
    }
    Expr* domain = make_list(dom_items, m);
    free(dom_items);
    Expr* table = make_list(entries, npts);
    free(entries);
    free(dmin); free(dmax); free(dminE); free(dmaxE);


    return interp_finish_object(domain, table, m, explicit_order, method,
                                periodic, any_periodic, eval_point);
}

/* Accept a packed / visible NDArray data table (a rank-2 {{x,v},...} matrix or a
 * rank-1 value vector) by delisting it once, then process it as a List --- so
 * Interpolation[NDArray[...]] / a packed data table works instead of returning
 * unevaluated, and (with Interpolation packed-aware) the gate does not
 * materialise it twice.  The object stores copies, so the temporary List is
 * freed here. */
/* Buffer-direct packed build for Interpolation[NDArray[...]]: a real, machine
 * (float64/float32) NDArray that is rank-1 (value-only, synthesised integer grid)
 * or rank-2 n x 2 (1-D {x, y} points) becomes a packed n x 2 table straight from
 * the buffer -- no ndarray_to_nested_list, which would allocate ~3n boxed nodes.
 * Returns the object (or its value at an immediate point), or NULL to fall back
 * to the generic delist+impl path (any other shape/dtype, unknown option, or a
 * malformed periodic spec, all of which the generic path reports correctly). */
static Expr* interp_ndarray_fast(Expr* res, Expr* nd) {
    NDType dt = nd->data.ndarray.dtype;
    if (dt != NDT_FLOAT64 && dt != NDT_FLOAT32) return NULL;  /* int64/exact -> generic */
    int rank = nd->data.ndarray.rank;
    bool synth_x;
    size_t npts;
    if (rank == 1) { synth_x = true;  npts = (size_t)nd->data.ndarray.dims[0]; }
    else if (rank == 2 && nd->data.ndarray.dims[1] == 2) {
        synth_x = false; npts = (size_t)nd->data.ndarray.dims[0];
    } else return NULL;                                       /* other shapes -> generic */
    if (npts < 2) return NULL;

    int explicit_order = -1, method = METHOD_DEFAULT;
    Expr* periodic_spec = NULL;
    Expr* eval_point = NULL;
    for (size_t i = 1; i < res->data.function.arg_count; i++) {
        Expr* a = res->data.function.args[i];
        if (a->type == EXPR_FUNCTION && a->data.function.arg_count == 2
            && a->data.function.head->type == EXPR_SYMBOL
            && (a->data.function.head->data.symbol.name == SYM_Rule
                || a->data.function.head->data.symbol.name == SYM_RuleDelayed)) {
            if (!interp_parse_option(a->data.function.args[0], a->data.function.args[1],
                                     &explicit_order, &method, &periodic_spec))
                return NULL;
        } else if (!eval_point) eval_point = a;
        else return NULL;
    }
    if (method == METHOD_HERMITE) return NULL;               /* needs boxed entries */

    const void* nb = nd->data.ndarray.data;
    double* buf = malloc(sizeof(double) * npts * 2);
    if (!buf) return NULL;
    double dmin = 0.0, dmax = 0.0, im;
    for (size_t i = 0; i < npts; i++) {
        double c, v;
        if (synth_x) { c = (double)(i + 1); ndt_get(nb, i, dt, &v, &im); }
        else { ndt_get(nb, 2 * i, dt, &c, &im); ndt_get(nb, 2 * i + 1, dt, &v, &im); }
        buf[2 * i] = c; buf[2 * i + 1] = v;
        if (i == 0) { dmin = dmax = c; }
        else { if (c < dmin) dmin = c; if (c > dmax) dmax = c; }
    }

    /* synth_x has an integer grid (Integer domain); rank-2 x-coords are the
     * NDArray's machine reals (Real domain), matching the boxed path's types. */
    Expr* lo = synth_x ? expr_new_integer((int64_t)dmin) : expr_new_real(dmin);
    Expr* hi = synth_x ? expr_new_integer((int64_t)dmax) : expr_new_real(dmax);
    Expr* dom_item = make_pair(lo, hi);
    Expr* domain = make_list(&dom_item, 1);
    Expr* table = interp_packed_table(buf, npts, 1);          /* moves buf */

    bool* periodic = NULL; bool any_periodic = false;
    if (!interp_resolve_periodic(periodic_spec, 1, &periodic, &any_periodic)) {
        expr_free(domain); expr_free(table); return NULL;    /* generic reports it */
    }
    return interp_finish_object(domain, table, 1, explicit_order, method,
                                periodic, any_periodic, eval_point);
}

static Expr* builtin_interpolation(Expr* res) {
    if (res->type == EXPR_FUNCTION && res->data.function.arg_count >= 1 &&
        is_ndarray(res->data.function.args[0])) {
        Expr* orig = res->data.function.args[0];
        Expr* fast = interp_ndarray_fast(res, orig);          /* buffer-direct pack */
        if (fast) return fast;
        Expr* lst = ndarray_to_nested_list(orig);
        res->data.function.args[0] = lst;         /* borrow the delisted table */
        Expr* r = builtin_interpolation_impl(res);
        res->data.function.args[0] = orig;        /* restore; evaluator owns res */
        expr_free(lst);
        return r;
    }
    return builtin_interpolation_impl(res);
}

/* ===================================================================== *
 *  ListInterpolation
 *
 *  The value-only companion to Interpolation[]: it interpolates a raw
 *  rectangular array of VALUES on a regular grid, synthesising the abscissae
 *  itself (integer positions by default, an equally-spaced grid from a
 *  {{xmin,xmax},...} domain spec, or explicit position lists) and then handing
 *  the resulting {{coord, val}, ...} table to builtin_interpolation_impl.  All
 *  of the numerics, MPFR handling, options, and the vectorised
 *  InterpolatingFunction[...] object are therefore shared verbatim -- this is
 *  purely a front-end that turns "values on a grid" into "value at abscissa".
 *
 *    ListInterpolation[array]
 *    ListInterpolation[array, {{x1min,x1max}, ...}]   -- equally-spaced grid
 *    ListInterpolation[array, {{p1,p2,...}, ...}]     -- explicit positions
 *      (+ trailing InterpolationOrder / Method / PeriodicInterpolation options)
 * ===================================================================== */

#define LISTINTERP_MAXDIM 16

/*
 * listinterp_shape:
 *   Read the rectangular shape of `array` along its representative spine.  When
 *   want_m > 0 the array is descended exactly want_m List levels (the node
 *   below is the per-grid-point value, scalar or array-valued); when want_m ==
 *   0 it is descended until a non-List, so the nesting depth becomes the
 *   dimensionality.  shape[k] receives the extent of axis k and *m_out the
 *   dimensionality.  Returns false if the array is not at least want_m levels
 *   deep, has an empty axis, or exceeds LISTINTERP_MAXDIM.  Per-node
 *   rectangularity (every sibling the same length) is enforced later by
 *   listinterp_emit, which visits every node.
 */
/* A List level or a LinkedList level (the List of its elements). */
static size_t li_seq_n(const Expr* e) {
    return e->type == EXPR_LINKEDLIST ? (size_t)ll_length(e->data.llist)
                                      : e->data.function.arg_count;
}

static bool listinterp_shape(const Expr* array, size_t want_m,
                             size_t* shape, size_t* m_out) {
    const Expr* node = array;
    size_t m = 0;
    Expr* held = NULL;                                 /* a boxed typed slot */
    bool own = false;
    for (;;) {
        if (!ll_is_seq(node)) break;                   /* reached the value level */
        if (want_m != 0 && m == want_m) break;         /* reached requested depth */
        if (m >= LISTINTERP_MAXDIM) { if (held) ll_elem_done(held, own); return false; }
        size_t n = li_seq_n(node);
        if (n == 0) { if (held) ll_elem_done(held, own); return false; }   /* empty axis */
        shape[m] = n;
        m++;
        bool o;
        Expr* next = ll_seq_view(node, 0, &o);          /* descend representative */
        if (held) ll_elem_done(held, own);
        held = next; own = o;
        node = next;
    }
    if (held) ll_elem_done(held, own);
    if (want_m != 0 && m != want_m) return false;      /* array shallower than domain */
    if (m == 0) return false;                          /* array must be a list */
    *m_out = m;
    return true;
}

/*
 * listinterp_axis:
 *   Fill xs[0..n-1] with the abscissa Exprs for one axis of length n.  `spec`
 *   is NULL (integer positions 1..n), a 2-element interval {lo, hi} (n
 *   equally-spaced points; the exact endpoint Exprs are copied so the object's
 *   domain prints exactly, interior points are machine reals), or an explicit
 *   list of exactly n positions.  Returns false on a malformed spec; xs entries
 *   past the failure point are left NULL for the caller to free.
 */
static bool listinterp_axis(const Expr* spec, size_t n, Expr** xs) {
    if (!spec) {
        for (size_t i = 0; i < n; i++) xs[i] = expr_new_integer((int64_t)(i + 1));
        return true;
    }
    if (!interp_is_list(spec)) return false;
    size_t L = spec->data.function.arg_count;

    /* explicit positions: a full list of n grid coordinates (n != 2, since a
     * 2-element spec is read as an interval -- which for n == 2 is the same two
     * points anyway). */
    if (L == n && n != 2) {
        for (size_t i = 0; i < n; i++) {
            Expr* p = spec->data.function.args[i];
            if (!is_scalar_real(p)) return false;
            xs[i] = expr_copy(p);
        }
        return true;
    }

    /* interval {lo, hi}: n equally-spaced points, lo < hi.  Endpoints are copied
     * verbatim so the object's domain prints exactly as given. */
    if (L == 2) {
        if (n < 2) return false;
        Expr* lo = spec->data.function.args[0];
        Expr* hi = spec->data.function.args[1];
        double lod, hid;
        if (!node_to_double(lo, &lod) || !node_to_double(hi, &hid)) return false;
        if (!(lod < hid)) return false;                /* need a strictly increasing grid */
        xs[0] = expr_copy(lo);
        xs[n - 1] = expr_copy(hi);
        if (expr_is_integer_like(lo) && expr_is_integer_like(hi)) {
            /* Exact integer endpoints: interior points are the exact rationals
             * lo + i*(hi-lo)/(n-1), so the grid stays exact and an MPFR data
             * table keeps full precision (a machine-real grid would cap the
             * result at double precision). */
            mpz_t lz, hz;
            expr_to_mpz(lo, lz);                        /* inits lz */
            expr_to_mpz(hi, hz);                        /* inits hz */
            mpz_t dz, num, prod;
            mpz_init(dz); mpz_init(num); mpz_init(prod);
            mpz_sub(dz, hz, lz);                        /* dz = hi - lo */
            for (size_t i = 1; i + 1 < n; i++) {
                mpz_mul_ui(prod, dz, (unsigned long)i);        /* (hi-lo)*i        */
                mpz_mul_ui(num, lz, (unsigned long)(n - 1));   /* lo*(n-1)         */
                mpz_add(num, num, prod);                       /* lo*(n-1)+(hi-lo)i*/
                mpz_set_ui(prod, (unsigned long)(n - 1));       /* denominator      */
                xs[i] = make_rational_mpz(num, prod);          /* canonicalised    */
            }
            mpz_clears(lz, hz, dz, num, prod, NULL);
        } else {
            double h = (hid - lod) / (double)(n - 1);
            for (size_t i = 1; i + 1 < n; i++) xs[i] = expr_new_real(lod + (double)i * h);
        }
        return true;
    }

    return false;                                      /* length neither n nor 2 */
}

/* Double-only abscissa synthesis for the packed path: fills xd[0..n-1] with the
 * axis coordinates as doubles and returns the type-preserving endpoint Exprs
 * lo/hi for the domain -- WITHOUT boxing the n interior coordinates that
 * listinterp_axis allocates (the dominant cost of a large 1-D packed build).
 * Machine data only, so the interval interior is plain double arithmetic rather
 * than the exact rationals the boxed path uses for MPFR precision.  Returns false
 * on a malformed / non-increasing spec (caller falls back to the boxed path);
 * lo/hi receive new references on success, untouched on failure. */
static bool listinterp_axis_double(const Expr* spec, size_t n, double* xd,
                                   Expr** lo, Expr** hi) {
    if (!spec) {                                       /* default integer grid 1..n */
        for (size_t i = 0; i < n; i++) xd[i] = (double)(i + 1);
        *lo = expr_new_integer(1);
        *hi = expr_new_integer((int64_t)n);
        return true;
    }
    if (!interp_is_list(spec)) return false;
    size_t L = spec->data.function.arg_count;
    if (L == n && n != 2) {                             /* explicit positions */
        for (size_t i = 0; i < n; i++)
            if (!node_to_double(spec->data.function.args[i], &xd[i])) return false;
        *lo = expr_copy(spec->data.function.args[0]);
        *hi = expr_copy(spec->data.function.args[n - 1]);
        return true;
    }
    if (L == 2) {                                       /* interval {lo, hi} */
        if (n < 2) return false;
        Expr* elo = spec->data.function.args[0];
        Expr* ehi = spec->data.function.args[1];
        double lod, hid;
        if (!node_to_double(elo, &lod) || !node_to_double(ehi, &hid)) return false;
        if (!(lod < hid)) return false;
        double h = (hid - lod) / (double)(n - 1);
        xd[0] = lod; xd[n - 1] = hid;
        for (size_t i = 1; i + 1 < n; i++) xd[i] = lod + (double)i * h;
        *lo = expr_copy(elo);
        *hi = expr_copy(ehi);
        return true;
    }
    return false;
}

/* Coordinate for grid point idx[0..m-1]: a scalar abscissa for m == 1, else the
 * List {xs[0][i0], ..., xs[m-1][i_{m-1}]}.  Returns NULL on allocation failure. */
static Expr* listinterp_coord(size_t m, Expr*** xs, const size_t* idx) {
    if (m == 1) return expr_copy(xs[0][idx[0]]);
    Expr** cs = malloc(sizeof(Expr*) * m);
    if (!cs) return NULL;
    for (size_t k = 0; k < m; k++) cs[k] = expr_copy(xs[k][idx[k]]);
    Expr* c = make_list(cs, m);
    free(cs);
    return c;
}

/*
 * listinterp_emit:
 *   Row-major walk of a nested-List value tensor, emitting one {coord, value}
 *   entry per grid point into out[] (advancing *count).  Validates that every
 *   node at depth < m is a List of the expected length shape[depth] and that
 *   every leaf value is real or array-valued -- so a jagged or non-numeric array
 *   is rejected here.  idx[] is scratch of length m.  Returns false on the first
 *   violation; the caller frees the entries emitted so far.
 */
static bool listinterp_emit(Expr* node, size_t depth, size_t m,
                            const size_t* shape, Expr*** xs,
                            size_t* idx, Expr** out, size_t* count) {
    if (depth < m) {
        if (!ll_is_seq(node) || li_seq_n(node) != shape[depth])
            return false;
        for (size_t i = 0; i < shape[depth]; i++) {
            idx[depth] = i;
            bool own;
            Expr* el = ll_seq_view(node, (int64_t)i, &own);
            bool ok = listinterp_emit(el, depth + 1, m, shape, xs, idx, out, count);
            ll_elem_done(el, own);
            if (!ok) return false;
        }
        return true;
    }
    /* depth == m: `node` is the per-grid-point value. */
    if (!is_real_or_array(node)) return false;
    Expr* coord = listinterp_coord(m, xs, idx);
    if (!coord) return false;
    out[*count] = make_pair(coord, expr_copy(node));
    (*count)++;
    return true;
}

/*
 * listinterp_entries_from_buffer:
 *   Build the {coord, value} entries directly from a real NDArray's flat,
 *   row-major buffer -- the scalar-valued case, where the grid has m == rank
 *   dimensions and each value is one buffer element.  This skips materialising
 *   the intermediate nested List that ndarray_to_nested_list would build (its
 *   per-row/sub-array List wrappers and one extra O(N) traversal); the value
 *   leaves are created once here, exactly as they would be by a delist.  Returns
 *   a malloc'd array of npts entries (caller frees each entry and the array), or
 *   NULL on allocation failure.  Rectangularity and realness are guaranteed by
 *   the dense-tensor representation, so no per-node validation is needed.
 */
static Expr** listinterp_entries_from_buffer(const Expr* nd, size_t m,
                                             const size_t* shape, Expr*** xs,
                                             size_t npts) {
    Expr** entries = malloc(sizeof(Expr*) * npts);
    if (!entries) return NULL;
    const void* buf = nd->data.ndarray.data;
    NDType dt = nd->data.ndarray.dtype;
    size_t idx[LISTINTERP_MAXDIM];
    for (size_t k = 0; k < m; k++) idx[k] = 0;
    for (size_t lin = 0; lin < npts; lin++) {
        Expr* coord = listinterp_coord(m, xs, idx);
        Expr* val = coord ? ndarray_buffer_element_to_expr(buf, lin, dt) : NULL;
        if (!coord || !val) {
            if (coord) expr_free(coord);
            for (size_t j = 0; j < lin; j++) expr_free(entries[j]);
            free(entries);
            return NULL;
        }
        entries[lin] = make_pair(coord, val);
        /* advance the row-major multi-index (last axis fastest == buffer order) */
        for (size_t k = m; k-- > 0; ) { if (++idx[k] < shape[k]) break; idx[k] = 0; }
    }
    return entries;
}

/* listinterp_pack_emit / _buffer: the packed-table twins of listinterp_emit /
 * listinterp_entries_from_buffer.  They write [c_1, ..., c_m, value] doubles into
 * the row-major buffer `buf` (ncol == m+1) instead of boxed {coord,value} pairs,
 * so a machine-real, scalar-valued value tensor builds the packed table with no
 * intermediate Expr nodes.  Both require every value leaf to be a SCALAR real and
 * report whether any value/coord is inexact-machine (*has_inexact) -- a fully
 * exact tensor declines so the boxed path can keep it exact.  Return false on a
 * shape violation, a non-scalar-real leaf, or an uncoercible coordinate. */
static bool listinterp_pack_emit(Expr* node, size_t depth, size_t m,
                                 const size_t* shape, const double* const* xd,
                                 size_t* idx, double* buf, size_t ncol,
                                 size_t* lin, bool* has_inexact) {
    if (depth < m) {
        if (!ll_is_seq(node) || li_seq_n(node) != shape[depth])
            return false;
        for (size_t i = 0; i < shape[depth]; i++) {
            idx[depth] = i;
            bool own;
            Expr* el = ll_seq_view(node, (int64_t)i, &own);
            bool ok = listinterp_pack_emit(el, depth + 1, m, shape, xd, idx, buf, ncol,
                                           lin, has_inexact);
            ll_elem_done(el, own);
            if (!ok) return false;
        }
        return true;
    }
    if (!is_scalar_real(node)) return false;              /* array-valued -> boxed */
    double* row = buf + (*lin) * ncol;
    for (size_t k = 0; k < m; k++) row[k] = xd[k][idx[k]];
    if (!node_to_double(node, &row[m])) return false;
    if (node->type == EXPR_REAL) *has_inexact = true;
    (*lin)++;
    return true;
}

static bool listinterp_pack_buffer(const Expr* nd, size_t m, const size_t* shape,
                                   const double* const* xd, size_t npts,
                                   double* buf, size_t ncol, bool* has_inexact) {
    NDType dt = nd->data.ndarray.dtype;
    /* Only genuine machine floats pack; an int64 value buffer stays boxed so its
     * exact-Integer node values are preserved (matching the buffer-direct path). */
    if (dt != NDT_FLOAT64 && dt != NDT_FLOAT32) return false;
    const void* nbuf = nd->data.ndarray.data;
    size_t idx[LISTINTERP_MAXDIM];
    for (size_t k = 0; k < m; k++) idx[k] = 0;
    for (size_t lin = 0; lin < npts; lin++) {
        double* row = buf + lin * ncol;
        for (size_t k = 0; k < m; k++) row[k] = xd[k][idx[k]];
        double re, im; ndt_get(nbuf, lin, dt, &re, &im);
        row[m] = re;
        for (size_t k = m; k-- > 0; ) { if (++idx[k] < shape[k]) break; idx[k] = 0; }
    }
    *has_inexact = true;                                  /* float buffer is machine */
    return true;
}

/* The domain / grid spec {{...}, ...} with every exact numeric entry that is
 * not a real atom (Pi, Sqrt[2]) replaced by its machine value; NULL when no
 * entry needs it. */
static Expr* listinterp_numeric_domain(const Expr* domain) {
    bool any = false;
    for (size_t k = 0; k < domain->data.function.arg_count && !any; k++) {
        const Expr* ax = domain->data.function.args[k];
        if (!interp_is_list(ax)) continue;
        for (size_t i = 0; i < ax->data.function.arg_count && !any; i++) {
            Expr* t = interp_numeric_coord(ax->data.function.args[i]);
            if (t) { any = true; expr_free(t); }
        }
    }
    if (!any) return NULL;
    size_t m = domain->data.function.arg_count;
    Expr** axes = malloc(sizeof(Expr*) * m);
    if (!axes) return NULL;
    for (size_t k = 0; k < m; k++) {
        const Expr* ax = domain->data.function.args[k];
        if (!interp_is_list(ax)) { axes[k] = expr_copy((Expr*)ax); continue; }
        size_t L = ax->data.function.arg_count;
        Expr** v = malloc(sizeof(Expr*) * (L ? L : 1));
        for (size_t i = 0; i < L; i++) {
            Expr* t = interp_numeric_coord(ax->data.function.args[i]);
            v[i] = t ? t : expr_copy(ax->data.function.args[i]);
        }
        axes[k] = expr_new_function(expr_new_symbol(SYM_List), v, L);
        free(v);
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), axes, m);
    free(axes);
    return out;
}

static Expr* builtin_listinterpolation(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 1) return builtin_arg_error("ListInterpolation", argc, 1, 2);

    Expr* array = res->data.function.args[0];
    bool arr_is_nd = is_ndarray(array);
    /* a LinkedList level is walked through its slots (listinterp_shape/emit) */
    if (!arr_is_nd && !interp_is_list(array) && !ll_has_ll_level1(array)) return NULL;
    /* An empty array has no points to interpolate; answer exactly as the
     * empty List does rather than build a function over the domain {1, 0}. */
    if (arr_is_nd && ndarray_size(array) == 0) return ndarray_delist_and_reeval(res);

    /* Split the trailing arguments: every Rule/RuleDelayed is an option passed
     * through to Interpolation verbatim; at most one non-rule positional is the
     * domain / grid spec. */
    Expr* domain = NULL;
    Expr* opt_rules[8];
    size_t n_opts = 0;
    for (size_t i = 1; i < argc; i++) {
        Expr* a = res->data.function.args[i];
        if (a->type == EXPR_FUNCTION && a->data.function.arg_count == 2
            && a->data.function.head->type == EXPR_SYMBOL
            && (a->data.function.head->data.symbol.name == SYM_Rule
                || a->data.function.head->data.symbol.name == SYM_RuleDelayed)) {
            if (n_opts >= 8) return NULL;
            opt_rules[n_opts++] = a;
            continue;
        }
        if (domain) return NULL;               /* two positional specs */
        domain = a;
    }

    size_t want_m = 0;
    if (domain) {
        if (!interp_is_list(domain)) return NULL;
        want_m = domain->data.function.arg_count;
        if (want_m == 0 || want_m > LISTINTERP_MAXDIM) return NULL;
        /* Exact numeric positions or bounds (Pi, Sqrt[2]) are taken at machine
         * precision (audit ListInterpolation#1): re-run on the numericalised
         * spec, which has none left. */
        Expr* nd = listinterp_numeric_domain(domain);
        if (nd) {
            Expr** a = malloc(sizeof(Expr*) * argc);
            if (!a) { expr_free(nd); return NULL; }
            for (size_t i = 0; i < argc; i++)
                a[i] = res->data.function.args[i] == domain ? expr_copy(nd)
                                                           : expr_copy(res->data.function.args[i]);
            expr_free(nd);
            Expr* call = expr_new_function(expr_copy(res->data.function.head), a, argc);
            free(a);
            Expr* r = builtin_listinterpolation(call);
            expr_free(call);
            return r;
        }
    }

    /* Determine the dimensionality m and per-axis extents.  For a visible/packed
     * NDArray whose value tensor is scalar-valued (grid dims m == its rank) and
     * real, read the shape from its dims and later build the table straight from
     * the buffer -- no intermediate nested List.  An array-valued (m < rank) or
     * complex NDArray, or a plain List, is walked as a nested List (delisting the
     * NDArray once here). */
    size_t shape[LISTINTERP_MAXDIM];
    size_t m = 0;
    Expr* delisted = NULL;        /* owned temporary if we delist an NDArray */
    const Expr* nd_src = NULL;    /* NDArray to read buffer-direct from, else NULL */
    if (arr_is_nd) {
        size_t rank = (size_t)array->data.ndarray.rank;
        size_t wm = domain ? want_m : rank;   /* no domain: full depth = rank */
        if (wm == 0 || wm > rank || wm > LISTINTERP_MAXDIM) return NULL;
        if (wm == rank && !ndt_is_complex(array->data.ndarray.dtype)) {
            m = rank;
            for (size_t k = 0; k < m; k++) shape[k] = (size_t)array->data.ndarray.dims[k];
            nd_src = array;
        } else {                              /* array-valued or complex: delist */
            delisted = ndarray_to_nested_list(array);
            if (!delisted) return NULL;
            array = delisted;
            if (!listinterp_shape(array, want_m, shape, &m)) { expr_free(delisted); return NULL; }
        }
    } else if (!listinterp_shape(array, want_m, shape, &m)) {
        return NULL;
    }

    /* Explicit grid positions must be distinct: two values at one position
     * are not a function (audit ListInterpolation#3 -- one of them used to be
     * dropped silently). */
    for (size_t k = 0; domain && k < m; k++) {
        const Expr* spec = domain->data.function.args[k];
        if (!interp_is_list(spec) || spec->data.function.arg_count != shape[k] || shape[k] == 2)
            continue;
        size_t L = shape[k];
        double* xs = malloc(sizeof(double) * L);
        bool dup = false, readable = xs != NULL;
        for (size_t i = 0; readable && i < L; i++)
            readable = node_to_double(spec->data.function.args[i], &xs[i]);
        if (readable) {
            qsort(xs, L, sizeof(double), cmp_double);
            for (size_t i = 1; i < L && !dup; i++) dup = xs[i] == xs[i - 1];
        }
        free(xs);
        if (dup) {
            char* cs = expr_to_string((Expr*)spec);
            mth_message("ListInterpolation", "indup",
                        "The grid positions %s contain a repeated coordinate; "
                        "the positions on each axis must be distinct.", cs ? cs : "");
            free(cs);
            if (delisted) expr_free(delisted);
            return NULL;
        }
    }

    size_t npts = 1;
    for (size_t k = 0; k < m; k++) npts *= shape[k];

    /* --- Fast packed build: a machine-real, scalar-valued value tensor becomes a
     * packed n x (m+1) table with NO boxed {coord,value} pairs AND no boxed
     * abscissae (double-only axes) -- together the front-end's dominant cost.
     * Any decline -- exact data, array-valued, "Hermite", an unknown option, or a
     * malformed grid -- falls through to the boxed path below (which handles all
     * of those, including the diagnostics). */
    {
        int p_order = -1, p_method = METHOD_DEFAULT;
        Expr* p_perspec = NULL;
        bool opts_ok = true;
        for (size_t i = 0; i < n_opts && opts_ok; i++)
            opts_ok = interp_parse_option(opt_rules[i]->data.function.args[0],
                                          opt_rules[i]->data.function.args[1],
                                          &p_order, &p_method, &p_perspec);
        if (opts_ok && p_method != METHOD_HERMITE) {
            double* xd[LISTINTERP_MAXDIM];
            Expr*   dlo[LISTINTERP_MAXDIM];
            Expr*   dhi[LISTINTERP_MAXDIM];
            for (size_t k = 0; k < m; k++) { xd[k] = NULL; dlo[k] = dhi[k] = NULL; }
            bool axes_ok = true;
            for (size_t k = 0; k < m && axes_ok; k++) {
                xd[k] = malloc(sizeof(double) * shape[k]);
                const Expr* spec = domain ? domain->data.function.args[k] : NULL;
                if (!xd[k] || !listinterp_axis_double(spec, shape[k], xd[k], &dlo[k], &dhi[k]))
                    axes_ok = false;
            }
            double* pbuf = axes_ok ? malloc(sizeof(double) * npts * (m + 1)) : NULL;
            bool hasx = false, pack_ok = false;
            if (pbuf) {
                if (nd_src) {
                    pack_ok = listinterp_pack_buffer(nd_src, m, shape,
                                                     (const double* const*)xd, npts,
                                                     pbuf, m + 1, &hasx);
                } else {
                    size_t pidx[LISTINTERP_MAXDIM], plin = 0;
                    pack_ok = listinterp_pack_emit(array, 0, m, shape,
                                                   (const double* const*)xd, pidx,
                                                   pbuf, m + 1, &plin, &hasx)
                              && plin == npts;
                }
            }
            bool* p_periodic = NULL; bool p_anyper = false;
            if (pack_ok && hasx
                && interp_resolve_periodic(p_perspec, m, &p_periodic, &p_anyper)) {
                Expr** dom_items = malloc(sizeof(Expr*) * m);
                for (size_t k = 0; k < m; k++) {
                    dom_items[k] = make_pair(dlo[k], dhi[k]);   /* ownership moves */
                    dlo[k] = dhi[k] = NULL;
                }
                Expr* pdomain = make_list(dom_items, m);
                free(dom_items);
                Expr* ptable = interp_packed_table(pbuf, npts, m);   /* moves pbuf */
                for (size_t k = 0; k < m; k++) free(xd[k]);
                if (delisted) expr_free(delisted);
                return interp_finish_object(pdomain, ptable, m, p_order, p_method,
                                            p_periodic, p_anyper, NULL);
            }
            /* decline: release everything the attempt allocated */
            free(p_periodic);
            free(pbuf);
            for (size_t k = 0; k < m; k++) {
                free(xd[k]);
                if (dlo[k]) expr_free(dlo[k]);
                if (dhi[k]) expr_free(dhi[k]);
            }
        }
    }

    /* Synthesise per-axis abscissae (boxed path: exact/symbolic/array-valued). */
    Expr** xs[LISTINTERP_MAXDIM];
    for (size_t k = 0; k < m; k++) xs[k] = NULL;
    bool ok = true;
    for (size_t k = 0; k < m && ok; k++) {
        xs[k] = malloc(sizeof(Expr*) * shape[k]);
        if (!xs[k]) { ok = false; break; }
        for (size_t i = 0; i < shape[k]; i++) xs[k][i] = NULL;
        const Expr* spec = domain ? domain->data.function.args[k] : NULL;
        if (!listinterp_axis(spec, shape[k], xs[k])) { ok = false; break; }
    }

    /* Build the {coord, val} entries: buffer-direct for a scalar-valued NDArray,
     * otherwise the validating nested-List walk. */
    Expr** entries = NULL;
    size_t count = 0;
    if (ok) {
        if (nd_src) {
            entries = listinterp_entries_from_buffer(nd_src, m, shape, xs, npts);
            if (entries) count = npts; else ok = false;
        } else {
            entries = malloc(sizeof(Expr*) * npts);
            if (!entries) ok = false;
            else {
                size_t idx[LISTINTERP_MAXDIM];
                ok = listinterp_emit(array, 0, m, shape, xs, idx, entries, &count);
            }
        }
    }

    /* The abscissa buffers are transient: entries hold their own copies. */
    for (size_t k = 0; k < m; k++) {
        if (xs[k]) {
            for (size_t i = 0; i < shape[k]; i++)
                if (xs[k][i]) expr_free(xs[k][i]);
            free(xs[k]);
        }
    }

    if (!ok) {
        if (entries) {
            for (size_t i = 0; i < count; i++) expr_free(entries[i]);
            free(entries);
        }
        if (delisted) expr_free(delisted);
        return NULL;
    }

    Expr* table = make_list(entries, count);
    free(entries);
    if (delisted) expr_free(delisted);         /* leaves already copied into table */

    /* Delegate to the Interpolation engine: Interpolation[table, opts...]. */
    size_t nargs = 1 + n_opts;
    Expr** oargs = malloc(sizeof(Expr*) * nargs);
    if (!oargs) { expr_free(table); return NULL; }
    oargs[0] = table;
    for (size_t i = 0; i < n_opts; i++) oargs[1 + i] = expr_copy(opt_rules[i]);
    Expr* synthetic = expr_new_function(expr_new_symbol(SYM_Interpolation), oargs, nargs);
    free(oargs);

    Expr* out = builtin_interpolation_impl(synthetic);
    expr_free(synthetic);                      /* frees table + the rule copies */
    return out;
}

/* ===================================================================== *
 *  InterpolatingPolynomial
 *
 *  Exact single-polynomial interpolant (unlike InterpolatingFunction, which
 *  is a piecewise-spline object).  Two engines share one condition model:
 *
 *    Engine A  (1-D, all values present) -- Newton confluent divided
 *              differences -> nested Newton-Horner form.  Exact/symbolic via
 *              the CAS arithmetic heads; a double fast path for inexact data.
 *
 *    Engine B  (multivariate, OR 1-D with Automatic) -- minimal-total-degree
 *              solve over a graded monomial basis by exact Expr Gauss-Jordan
 *              (matrix numeric, RHS may be symbolic).  Success gate is
 *              CONSISTENCY (not full column rank); the degree loop is capped
 *              at d_sq = min d with C(d+m,m) >= N so noipf/poised fire at the
 *              Mathematica-correct degree.
 *
 *    Modulus->n -- the same graded solve done in Z/nZ (ip_solve_modular).
 * ===================================================================== */

/* Small consuming Expr-arithmetic helpers: each ADOPTS its arguments (they are
 * folded into the built node and freed with it) and returns a fresh evaluated
 * result -- the eval_and_free contract, as in central_moment.c. */
static Expr* ip_add(Expr* a, Expr* b) {
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
                                           (Expr*[]){ a, b }, 2));
}
static Expr* ip_mul(Expr* a, Expr* b) {
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                                           (Expr*[]){ a, b }, 2));
}
static Expr* ip_sub(Expr* a, Expr* b) {  /* a - b */
    Expr* nb = expr_new_function(expr_new_symbol(SYM_Times),
                                 (Expr*[]){ expr_new_integer(-1), b }, 2);
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
                                           (Expr*[]){ a, nb }, 2));
}
static Expr* ip_div(Expr* a, Expr* b) {  /* a / b */
    Expr* ib = expr_new_function(expr_new_symbol(SYM_Power),
                                 (Expr*[]){ b, expr_new_integer(-1) }, 2);
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                                           (Expr*[]){ a, ib }, 2));
}
static Expr* ip_pow_i(Expr* base, int e) {  /* base^e, e >= 1 */
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
                                           (Expr*[]){ base, expr_new_integer(e) }, 2));
}

/* True when e is the symbol Automatic. */
static bool ip_is_automatic(const Expr* e) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_Automatic;
}

/* Integer falling factorial e*(e-1)*...*(e-a+1): 0 if a>e, 1 if a==0. */
static int64_t ip_falling_i(int e, int a) {
    if (a > e) return 0;
    int64_t r = 1;
    for (int i = 0; i < a; i++) r *= (int64_t)(e - i);
    return r;
}
static int64_t ip_factorial_i(int j) {
    int64_t r = 1;
    for (int i = 2; i <= j; i++) r *= (int64_t)i;
    return r;
}

/* ---- condition model ---- */
/* Each known interpolation condition is D^alpha P(point) = value. Automatic
 * conditions are dropped at collection time, so `n` counts KNOWN conditions.
 * Points/values are OWNED copies; IPData owns and frees everything. */
typedef struct {
    size_t m;               /* number of variables */
    size_t n, cap;          /* known conditions */
    Expr**  pE;             /* n*m owned coord Exprs   (pE[i*m + k]) */
    double* pD;             /* n*m coord doubles       (pD[i*m + k]) */
    int*    alpha;          /* n*m multi-indices       (alpha[i*m + k]) */
    Expr**  val;            /* n owned value Exprs */
    bool    any_automatic;  /* any Automatic seen (routes 1-D to Engine B) */
    bool    coords_numeric; /* every coord node_to_double-convertible */
    bool    conflict;       /* one condition given twice with different values
                               (ip_newton_1d reported ::noipf) */
} IPData;

static void ipdata_free(IPData* D) {
    if (D->pE)  { for (size_t t = 0; t < D->n * D->m; t++) expr_free(D->pE[t]); free(D->pE); }
    if (D->val) { for (size_t t = 0; t < D->n; t++) expr_free(D->val[t]); free(D->val); }
    free(D->pD); free(D->alpha);
    memset(D, 0, sizeof(*D));
}

/* Append one condition. coordE[k] borrowed (copied here); value borrowed
 * (copied). alpha copied. */
static bool ip_push(IPData* D, Expr** coordE, const double* coordD,
                    const int* alpha, Expr* value) {
    if (D->n == D->cap) {
        size_t nc = D->cap ? D->cap * 2 : 8;
        Expr**  npE = realloc(D->pE,    nc * D->m * sizeof(Expr*));
        double* npD = realloc(D->pD,    nc * D->m * sizeof(double));
        int*    na  = realloc(D->alpha, nc * D->m * sizeof(int));
        Expr**  nv  = realloc(D->val,   nc * sizeof(Expr*));
        if (!npE || !npD || !na || !nv) { free(npE); free(npD); free(na); free(nv); return false; }
        D->pE = npE; D->pD = npD; D->alpha = na; D->val = nv; D->cap = nc;
    }
    size_t i = D->n;
    for (size_t k = 0; k < D->m; k++) {
        D->pE[i * D->m + k]    = expr_copy(coordE[k]);
        D->pD[i * D->m + k]    = coordD[k];
        D->alpha[i * D->m + k] = alpha[k];
    }
    D->val[i] = expr_copy(value);
    D->n++;
    return true;
}

/* Navigate a rank-`len` derivative tensor by the index sequence seq[0..len-1];
 * returns the borrowed leaf, or NULL if the shape does not match. */
static Expr* ip_tensor_at(Expr* t, const int* seq, int len) {
    for (int d = 0; d < len; d++) {
        if (!interp_is_list(t)) return NULL;
        if (seq[d] < 0 || (size_t)seq[d] >= t->data.function.arg_count) return NULL;
        t = t->data.function.args[seq[d]];
    }
    return t;
}

/* Enumerate weak compositions of `g` into `m` parts (first part slowest),
 * invoking cb(comp) for each. Used both for the order-g derivative tensor
 * multi-indices and for the graded monomial basis. */
typedef void (*ip_comp_cb)(const int* comp, void* ctx);
static void ip_comps_rec(int g, size_t m, size_t pos, int* cur, ip_comp_cb cb, void* ctx) {
    if (pos == m - 1) { cur[pos] = g; cb(cur, ctx); return; }
    for (int v = g; v >= 0; v--) { cur[pos] = v; ip_comps_rec(g - v, m, pos + 1, cur, cb, ctx); }
}

/* Collection context for one entry's tensor of order k. */
typedef struct { IPData* D; Expr** coordE; double* coordD; Expr* tensor; size_t m; bool ok; } IPTensorCtx;
static void ip_tensor_cb(const int* alpha, void* vctx) {
    IPTensorCtx* c = (IPTensorCtx*)vctx;
    if (!c->ok) return;
    /* sorted index sequence for alpha: axis 0 alpha_0 times, axis 1 ... */
    int seq[64]; int len = 0;
    for (size_t k = 0; k < c->m; k++) for (int r = 0; r < alpha[k]; r++) seq[len++] = (int)k;
    Expr* el = ip_tensor_at(c->tensor, seq, len);
    if (!el) return;                 /* malformed tensor: skip this component */
    if (ip_is_automatic(el)) { c->D->any_automatic = true; return; }
    if (!ip_push(c->D, c->coordE, c->coordD, alpha, el)) c->ok = false;
}

/* Parse `data`/`vars` into the condition list. Returns false on malformed data
 * (caller leaves the call unevaluated). */
/* Point i of the data, read on demand: a List's argument (borrowed), or a
 * LinkedList's slot held in *hold until the next read (the caller frees it). */
static Expr* ip_pt(const Expr* seq, size_t i, Expr** hold) {
    if (seq->type != EXPR_LINKEDLIST) return seq->data.function.args[i];
    expr_free(*hold);
    *hold = ll_get(seq->data.llist, (int64_t)i);
    return *hold;
}

static bool ip_collect_pts(const Expr* seq, size_t npts, size_t m, IPData* D, Expr** hold) {
    memset(D, 0, sizeof(*D));
    D->m = m;
    D->coords_numeric = true;
    if (npts < 1) return false;

    if (m == 1) {
        /* value-form if any top-level element is a scalar; else pairs-form. */
        bool all_lists = true;
        for (size_t i = 0; i < npts; i++)
            if (!interp_is_list(ip_pt(seq, i, hold))) { all_lists = false; break; }

        if (!all_lists) {
            /* value form: point = i+1; scalar -> value; list -> {f, df, ...}. */
            for (size_t i = 0; i < npts; i++) {
                Expr* e = ip_pt(seq, i, hold);
                double xd = (double)(i + 1);
                Expr* xE = expr_new_integer((int64_t)(i + 1));
                Expr* coordE[1] = { xE }; double coordD[1] = { xd };
                if (interp_is_list(e)) {
                    size_t L = e->data.function.arg_count;
                    if (L < 1) { expr_free(xE); return false; }
                    for (size_t k = 0; k < L; k++) {
                        Expr* v = e->data.function.args[k];
                        if (ip_is_automatic(v)) { D->any_automatic = true; continue; }
                        int a[1] = { (int)k };
                        if (!ip_push(D, coordE, coordD, a, v)) { expr_free(xE); return false; }
                    }
                } else {
                    int a[1] = { 0 };
                    if (!ip_push(D, coordE, coordD, a, e)) { expr_free(xE); return false; }
                }
                expr_free(xE);
            }
        } else {
            /* pairs form: entry = {x, f, df, ...}. x may be symbolic. */
            for (size_t i = 0; i < npts; i++) {
                Expr* e = ip_pt(seq, i, hold);
                if (e->data.function.arg_count < 2) return false;
                Expr* xE = e->data.function.args[0];
                double xd = 0.0;
                if (!node_to_double(xE, &xd)) D->coords_numeric = false;
                Expr* coordE[1] = { xE }; double coordD[1] = { xd };
                size_t L = e->data.function.arg_count;
                for (size_t k = 0; k + 1 < L; k++) {
                    Expr* v = e->data.function.args[1 + k];
                    if (ip_is_automatic(v)) { D->any_automatic = true; continue; }
                    int a[1] = { (int)k };
                    if (!ip_push(D, coordE, coordD, a, v)) return false;
                }
            }
        }
        return true;
    }

    /* m >= 2: entry = {{x1,...,xm}, f, t1, t2, ...} with tk the order-k tensor. */
    if (m > 64) return false;
    for (size_t i = 0; i < npts; i++) {
        Expr* e = ip_pt(seq, i, hold);
        if (!interp_is_list(e) || e->data.function.arg_count < 2) return false;
        Expr* coord = e->data.function.args[0];
        if (!interp_is_list(coord) || coord->data.function.arg_count != m) return false;
        Expr* coordE[64]; double coordD[64];
        for (size_t k = 0; k < m; k++) {
            coordE[k] = coord->data.function.args[k];
            if (!node_to_double(coordE[k], &coordD[k])) { D->coords_numeric = false; coordD[k] = 0.0; }
        }
        size_t L = e->data.function.arg_count;
        for (size_t k = 0; k + 1 < L; k++) {          /* k = derivative order */
            Expr* tk = e->data.function.args[1 + k];
            if (k == 0) {
                if (ip_is_automatic(tk)) { D->any_automatic = true; continue; }
                int a0[64]; for (size_t q = 0; q < m; q++) a0[q] = 0;
                if (!ip_push(D, coordE, coordD, a0, tk)) return false;
            } else {
                IPTensorCtx c = { D, coordE, coordD, tk, m, true };
                int cur[64];
                ip_comps_rec((int)k, m, 0, cur, ip_tensor_cb, &c);
                if (!c.ok) return false;
            }
        }
    }
    return true;
}

/* The data points of a List, or of a LinkedList read from its slots. */
static bool ip_collect(Expr* data, size_t m, IPData* D) {
    int64_t n = ll_seq_len(data);
    if (n < 0) { memset(D, 0, sizeof(*D)); return false; }
    Expr* hold = NULL;
    bool ok = ip_collect_pts(data, (size_t)n, m, D, &hold);
    expr_free(hold);
    return ok;
}

/* ---- Engine A: 1-D Newton (confluent) divided differences ---- */

/* Build the interpolant from Newton coefficients c[0..M-1] and nodes z[0..M-1]
 * (both borrowed): P = c0 + (x-z0)(c1 + (x-z1)(... )). Consumes nothing. */
static Expr* ip_newton_horner(Expr** c, Expr** z, size_t M, Expr* xvar) {
    Expr* P = expr_copy(c[M - 1]);
    for (size_t ii = M - 1; ii-- > 0; ) {
        Expr* xm = ip_sub(expr_copy(xvar), expr_copy(z[ii]));
        P = ip_add(expr_copy(c[ii]), ip_mul(xm, P));
    }
    return P;
}

/* An Integer, BigInt or Rational as an mpq (out initialised); false otherwise. */
static bool ip_to_mpq(const Expr* e, mpq_t out) {
    if (e->type == EXPR_INTEGER) {
        mpz_t z;
        mpz_init(z);
        mth_mpz_set_i64(z, e->data.integer);
        mpq_set_z(out, z);
        mpz_clear(z);
        return true;
    }
    if (e->type == EXPR_BIGINT) { mpq_set_z(out, e->data.bigint); return true; }
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Rational && e->data.function.arg_count == 2) {
        mpq_t d;
        mpq_init(d);
        bool ok = ip_to_mpq(e->data.function.args[0], out) &&
                  ip_to_mpq(e->data.function.args[1], d) && mpq_sgn(d) != 0;
        if (ok) mpq_div(out, out, d);
        mpq_clear(d);
        return ok;
    }
    return false;
}

/* A canonical mpq as the Integer or Rational expression it equals. */
static Expr* ip_mpq_expr(const mpq_t q) {
    Expr* n = expr_bigint_normalize(expr_new_bigint_from_mpz(mpq_numref(q)));
    if (mpz_cmp_ui(mpq_denref(q), 1) == 0) return n;
    Expr* d = expr_bigint_normalize(expr_new_bigint_from_mpz(mpq_denref(q)));
    return expr_new_function(expr_new_symbol(SYM_Rational), (Expr*[]){ n, d }, 2);
}

/* Engine A's divided differences in GMP rationals, for nodes and values that
 * are all Integer / Rational. The evaluator path below forms a Plus, a Times
 * and a Power per table entry -- O(M^2) evaluations, 1.2 s at 200 nodes; this
 * runs the same recurrence on mpq, in place on one column (descending i keeps
 * column j-1 readable), and fills the Newton coefficients c[0..M-1] (owned
 * Exprs). Exact rational arithmetic gives the same canonical numbers, so the
 * Newton-Horner nest built from them is the one the evaluator path builds.
 * false (c untouched) when any node or value is not rational. */
static bool ip_newton_q(Expr** z, const int* znode, size_t M, Expr** deriv, size_t N,
                        Expr** c) {
    mpq_t* zq = malloc(M * sizeof(mpq_t));
    mpq_t* col = malloc(M * sizeof(mpq_t));
    if (!zq || !col) { free(zq); free(col); return false; }
    for (size_t i = 0; i < M; i++) { mpq_init(zq[i]); mpq_init(col[i]); }
    bool ok = true;
    for (size_t i = 0; i < M && ok; i++) {
        Expr* v0 = deriv[(size_t)znode[i] * N + 0];
        ok = v0 && ip_to_mpq(z[i], zq[i]) && ip_to_mpq(v0, col[i]);
    }
    mpq_t num, den;
    mpq_init(num); mpq_init(den);
    if (ok) {
        c[0] = ip_mpq_expr(col[0]);
        for (size_t j = 1; j < M && ok; j++) {
            for (size_t i = M; i-- > j && ok; ) {
                if (znode[i] == znode[i - j]) {          /* coincident run: f^(j)/j! */
                    Expr* dv = deriv[(size_t)znode[i] * N + j];
                    if (!dv || !ip_to_mpq(dv, col[i])) { ok = false; break; }
                    mpz_set_si(mpq_numref(den), 1);
                    mpz_set_ui(mpq_denref(den), 1);
                    for (size_t f = 2; f <= j; f++) mpz_mul_ui(mpq_numref(den), mpq_numref(den), (unsigned long)f);
                    mpq_div(col[i], col[i], den);
                } else {
                    mpq_sub(num, col[i], col[i - 1]);
                    mpq_sub(den, zq[i], zq[i - j]);
                    mpq_div(col[i], num, den);
                }
            }
            if (ok) c[j] = ip_mpq_expr(col[j]);
            else for (size_t k = 0; k < j; k++) expr_free(c[k]);
        }
    }
    mpq_clear(num); mpq_clear(den);
    for (size_t i = 0; i < M; i++) { mpq_clear(zq[i]); mpq_clear(col[i]); }
    free(zq); free(col);
    return ok;
}

/* Engine A. Returns the interpolating polynomial, or NULL only on a degenerate
 * table (which routes to the general engine). 1-D, no Automatic. */
static Expr* ip_newton_1d(IPData* D, Expr* xvar) {
    size_t N = D->n;
    if (N == 0) return NULL;

    /* Group conditions into distinct nodes (first-appearance order); collect
     * per-node derivative values indexed by order alpha[0]. */
    Expr** nodeX  = malloc(N * sizeof(Expr*));      /* distinct node coord (borrowed) */
    int*   nodeMx = calloc(N, sizeof(int));         /* max order + 1 at node */
    Expr** deriv  = calloc(N * N, sizeof(Expr*));   /* deriv[node*N + order] borrowed */
    if (!nodeX || !nodeMx || !deriv) { free(nodeX); free(nodeMx); free(deriv); return NULL; }
    size_t nnodes = 0;
    bool numeric_nodes = true, any_confluent = false;
    for (size_t i = 0; i < N; i++) {
        Expr* x = D->pE[i * 1 + 0];
        int   ord = D->alpha[i * 1 + 0];
        size_t ni = nnodes;
        /* 1 and 1. are one abscissa: compared by value when both are numbers,
         * else the divided difference divided by 1 - 1. = 0 (audit
         * InterpolatingPolynomial#2). */
        double xd; bool xnum = node_to_double(x, &xd);
        for (size_t t = 0; t < nnodes; t++) {
            double td;
            if (expr_eq(nodeX[t], x) ||
                (xnum && node_to_double(nodeX[t], &td) && td == xd)) { ni = t; break; }
        }
        if (ni == nnodes) { nodeX[nnodes] = x; nnodes++; }
        if (ord + 1 > nodeMx[ni]) nodeMx[ni] = ord + 1;
        if (ord > 0) any_confluent = true;
        /* The same condition given twice with different values has no
         * interpolant: the later value silently replaced the earlier one, so
         * the polynomial violated the data (audit InterpolatingPolynomial#1). */
        Expr* prev = deriv[ni * N + ord];
        if (prev && !expr_eq(prev, D->val[i])) {
            double pv, cv;
            bool same = node_to_double(prev, &pv) && node_to_double(D->val[i], &cv) && pv == cv;
            if (!same) {
                free(nodeX); free(nodeMx); free(deriv);
                mth_message("InterpolatingPolynomial", "noipf",
                            "Unable to find an interpolating polynomial of total degree %d.",
                            (int)N - 1);
                D->conflict = true;
                return NULL;
            }
        }
        deriv[ni * N + ord] = D->val[i];
        double t; if (!node_to_double(x, &t)) numeric_nodes = false;
    }

    /* Double fast path: non-confluent, numeric nodes, at least one inexact
     * value -> compute divided differences in machine doubles. */
    bool any_inexact = false, all_real = true;
    for (size_t i = 0; i < N; i++) {
        Expr* v = D->val[i];
        if (v->type == EXPR_REAL) any_inexact = true;
        double tmp; if (!node_to_double(v, &tmp)) all_real = false;
    }
    if (!any_confluent && numeric_nodes && all_real && any_inexact && nnodes == N) {
        double* xs = malloc(N * sizeof(double));
        double* ys = malloc(N * sizeof(double));
        if (xs && ys) {
            for (size_t i = 0; i < N; i++) { node_to_double(nodeX[i], &xs[i]); node_to_double(deriv[i * N + 0], &ys[i]); }
            for (size_t j = 1; j < N; j++)
                for (size_t i = N; i-- > j; )
                    ys[i] = (ys[i] - ys[i - 1]) / (xs[i] - xs[i - j]);
            /* Drop trailing zero Newton coefficients: a zero top coefficient
             * means the data lie on a lower-degree polynomial, so the minimal
             * (Mathematica-matching) degree is used -- e.g. {1.,4.,9.,16.} is
             * degree 2, not a cubic with a dangling 0. (x-z_i) term. */
            size_t Meff = N;
            while (Meff > 1 && ys[Meff - 1] == 0.0) Meff--;
            Expr** cE = malloc(Meff * sizeof(Expr*));
            Expr** zE = malloc(Meff * sizeof(Expr*));
            for (size_t i = 0; i < Meff; i++) { cE[i] = expr_new_real(ys[i]); zE[i] = expr_new_real(xs[i]); }
            Expr* P = ip_newton_horner(cE, zE, Meff, xvar);
            for (size_t i = 0; i < Meff; i++) { expr_free(cE[i]); expr_free(zE[i]); }
            free(cE); free(zE); free(xs); free(ys);
            free(nodeX); free(nodeMx); free(deriv);
            return P;
        }
        free(xs); free(ys);
    }

    /* Exact / symbolic confluent path. Expand nodes with multiplicity into z[]. */
    size_t M = 0;
    for (size_t t = 0; t < nnodes; t++) M += (size_t)nodeMx[t];
    Expr** z    = malloc(M * sizeof(Expr*));   /* borrowed node Exprs */
    int*   znode = malloc(M * sizeof(int));    /* distinct-node index of each row */
    Expr** Q    = calloc(M * M, sizeof(Expr*));/* owned divided-difference table */
    if (!z || !znode || !Q) { free(z); free(znode); free(Q); free(nodeX); free(nodeMx); free(deriv); return NULL; }
    size_t row = 0;
    for (size_t t = 0; t < nnodes; t++)
        for (int r = 0; r < nodeMx[t]; r++) { z[row] = nodeX[t]; znode[row] = (int)t; row++; }

    {
        Expr** cq = malloc(M * sizeof(Expr*));
        if (cq && ip_newton_q(z, znode, M, deriv, N, cq)) {
            Expr* P = ip_newton_horner(cq, z, M, xvar);
            for (size_t k = 0; k < M; k++) expr_free(cq[k]);
            free(cq); free(Q); free(z); free(znode);
            free(nodeX); free(nodeMx); free(deriv);
            return P;
        }
        free(cq);
    }
    for (size_t i = 0; i < M; i++) Q[i * M + 0] = expr_copy(deriv[znode[i] * N + 0]);
    for (size_t j = 1; j < M; j++) {
        for (size_t i = j; i < M; i++) {
            if (znode[i] == znode[i - j]) {                /* coincident run of length j+1 */
                Expr* dv = expr_copy(deriv[znode[i] * N + (int)j]);
                Q[i * M + j] = ip_div(dv, expr_new_integer(ip_factorial_i((int)j)));
            } else {
                Expr* num = ip_sub(expr_copy(Q[i * M + (j - 1)]), expr_copy(Q[(i - 1) * M + (j - 1)]));
                Expr* den = ip_sub(expr_copy(z[i]), expr_copy(z[i - j]));
                Q[i * M + j] = ip_div(num, den);
            }
        }
    }
    Expr** c = malloc(M * sizeof(Expr*));
    for (size_t k = 0; k < M; k++) c[k] = Q[k * M + k];   /* borrow the diagonal */
    Expr* P = ip_newton_horner(c, z, M, xvar);
    free(c);
    for (size_t t = 0; t < M * M; t++) expr_free(Q[t]);
    free(Q); free(z); free(znode);
    free(nodeX); free(nodeMx); free(deriv);
    return P;
}

/* ---- Engine B: minimal-total-degree graded solve ---- */

/* C(a, b) as int64 (small arguments). */
static int64_t ip_binom(int a, int b) {
    if (b < 0 || b > a) return 0;
    int64_t r = 1;
    for (int i = 0; i < b; i++) { r = r * (a - i) / (i + 1); }
    return r;
}

/* Monomial collection (graded). */
typedef struct { int* E; size_t m; size_t cnt; } IPMonos;
static void ip_mono_cb(const int* comp, void* vctx) {
    IPMonos* M = (IPMonos*)vctx;
    for (size_t k = 0; k < M->m; k++) M->E[M->cnt * M->m + k] = comp[k];
    M->cnt++;
}
/* All exponent vectors of total degree <= d, graded. Returns malloc'd E
 * (count*m) and sets *count. */
static int* ip_monomials(int d, size_t m, size_t* count) {
    int64_t total = 0;
    for (int g = 0; g <= d; g++) total += ip_binom(g + (int)m - 1, (int)m - 1);
    int* E = malloc((size_t)total * m * sizeof(int));
    if (!E) { *count = 0; return NULL; }
    IPMonos M = { E, m, 0 };
    int* cur = malloc(m * sizeof(int));
    for (int g = 0; g <= d; g++) ip_comps_rec(g, m, 0, cur, ip_mono_cb, &M);
    free(cur);
    *count = M.cnt;
    return E;
}

/* A[i][j] = D^{alpha_i}(x^{E_j})(p_i), as a fresh numeric Expr. 0^0 == 1. */
static Expr* ip_entry(IPData* D, size_t i, const int* Ej) {
    int64_t coeff = 1;
    for (size_t k = 0; k < D->m; k++) {
        coeff *= ip_falling_i(Ej[k], D->alpha[i * D->m + k]);
        if (coeff == 0) return expr_new_integer(0);
    }
    Expr* e = expr_new_integer(coeff);
    for (size_t k = 0; k < D->m; k++) {
        int exp = Ej[k] - D->alpha[i * D->m + k];
        if (exp > 0) e = ip_mul(e, ip_pow_i(expr_copy(D->pE[i * D->m + k]), exp));
    }
    return e;
}

/* Recursive Horner-by-variable over the terms `idxs` (indices into E/C),
 * factoring variable `k`. */
static Expr* ip_horner(const int* E, Expr** C, const int* idxs, size_t nid,
                       size_t m, size_t k, Expr** vars) {
    if (k == m) {
        Expr* s = expr_new_integer(0);
        for (size_t t = 0; t < nid; t++) s = ip_add(s, expr_copy(C[idxs[t]]));
        return s;
    }
    int pmax = 0;
    for (size_t t = 0; t < nid; t++) if (E[idxs[t] * m + k] > pmax) pmax = E[idxs[t] * m + k];
    Expr* result = NULL;
    int* grp = malloc(nid * sizeof(int));
    for (int p = pmax; p >= 0; p--) {
        size_t ng = 0;
        for (size_t t = 0; t < nid; t++) if (E[idxs[t] * m + k] == p) grp[ng++] = idxs[t];
        Expr* sub = ng ? ip_horner(E, C, grp, ng, m, k + 1, vars) : expr_new_integer(0);
        result = result ? ip_add(ip_mul(result, expr_copy(vars[k])), sub) : sub;
    }
    free(grp);
    return result;
}

/* Build the polynomial from coefficients C[0..L-1] over monomials E. */
static Expr* ip_build_poly(const int* E, Expr** C, size_t L, size_t m, Expr** vars) {
    int* idxs = malloc(L * sizeof(int));
    size_t nid = 0;
    for (size_t j = 0; j < L; j++)
        if (zero_test_decide(C[j]) != ZERO_TEST_TRUE) idxs[nid++] = (int)j;
    Expr* P = nid ? ip_horner(E, C, idxs, nid, m, 0, vars) : expr_new_integer(0);
    free(idxs);
    return P;
}

/* Solve the interpolation system at total degree d. On success returns the
 * polynomial; on an INCONSISTENT system returns NULL with *consistent=false so
 * the caller raises d. */
static Expr* ip_solve_degree(IPData* D, int d, Expr** vars, bool* consistent) {
    size_t m = D->m, N = D->n, L = 0;
    int* E = ip_monomials(d, m, &L);
    if (!E) { *consistent = false; return NULL; }

    Expr** A = malloc(N * L * sizeof(Expr*));
    Expr** f = malloc(N * sizeof(Expr*));
    int64_t* pivrow = malloc(L * sizeof(int64_t));
    for (size_t j = 0; j < L; j++) pivrow[j] = -1;
    for (size_t i = 0; i < N; i++) {
        f[i] = expr_copy(D->val[i]);
        for (size_t j = 0; j < L; j++) A[i * L + j] = ip_entry(D, i, &E[j * m]);
    }

    /* Gauss-Jordan; the matrix A is numeric so pivots are exact. */
    size_t prow = 0;
    for (size_t j = 0; j < L && prow < N; j++) {
        size_t piv = N;
        for (size_t r = prow; r < N; r++)
            if (zero_test_decide(A[r * L + j]) != ZERO_TEST_TRUE) { piv = r; break; }
        if (piv == N) continue;
        if (piv != prow) {
            for (size_t jj = 0; jj < L; jj++) { Expr* t = A[piv * L + jj]; A[piv * L + jj] = A[prow * L + jj]; A[prow * L + jj] = t; }
            Expr* tf = f[piv]; f[piv] = f[prow]; f[prow] = tf;
        }
        Expr* pivc = expr_copy(A[prow * L + j]);
        for (size_t jj = j; jj < L; jj++) A[prow * L + jj] = ip_div(A[prow * L + jj], expr_copy(pivc));
        f[prow] = ip_div(f[prow], expr_copy(pivc));
        expr_free(pivc);
        for (size_t r = 0; r < N; r++) {
            if (r == prow) continue;
            if (zero_test_decide(A[r * L + j]) == ZERO_TEST_TRUE) continue;
            Expr* facc = expr_copy(A[r * L + j]);
            for (size_t jj = j; jj < L; jj++)
                A[r * L + jj] = ip_sub(A[r * L + jj], ip_mul(expr_copy(facc), expr_copy(A[prow * L + jj])));
            f[r] = ip_sub(f[r], ip_mul(expr_copy(facc), expr_copy(f[prow])));
            expr_free(facc);
        }
        pivrow[j] = (int64_t)prow;
        prow++;
    }

    bool ok = true;
    for (size_t r = prow; r < N; r++)
        if (zero_test_decide(f[r]) != ZERO_TEST_TRUE) { ok = false; break; }

    Expr* result = NULL;
    if (ok) {
        Expr** C = malloc(L * sizeof(Expr*));
        for (size_t j = 0; j < L; j++)
            C[j] = (pivrow[j] >= 0) ? expr_copy(f[pivrow[j]]) : expr_new_integer(0);
        result = ip_build_poly(E, C, L, m, vars);
        for (size_t j = 0; j < L; j++) expr_free(C[j]);
        free(C);
    }

    for (size_t t = 0; t < N * L; t++) expr_free(A[t]);
    for (size_t i = 0; i < N; i++) expr_free(f[i]);
    free(A); free(f); free(pivrow); free(E);
    *consistent = ok;
    return result;
}

/* Emit the ::poised / ::noipf diagnostic and return NULL (unevaluated). */
static Expr* ip_fail(IPData* D, int d_sq) {
    if (D->m == 1) {
        mth_message("InterpolatingPolynomial", "noipf", "Unable to find an interpolating polynomial of total degree %d.", d_sq);
        return NULL;
    }
    /* Distinct abscissae in input order, for the message. */
    Expr** pts = malloc(D->n * sizeof(Expr*));
    size_t np = 0;
    for (size_t i = 0; i < D->n; i++) {
        Expr* coord;
        if (D->m == 1) coord = expr_copy(D->pE[i]);
        else {
            Expr** cs = malloc(D->m * sizeof(Expr*));
            for (size_t k = 0; k < D->m; k++) cs[k] = expr_copy(D->pE[i * D->m + k]);
            coord = make_list(cs, D->m); free(cs);
        }
        bool dup = false;
        for (size_t t = 0; t < np; t++) if (expr_eq(pts[t], coord)) { dup = true; break; }
        if (dup) { expr_free(coord); continue; }
        pts[np++] = coord;
    }
    Expr* lst = make_list(pts, np);   /* adopts pts[] elements (no refcount bump) */
    free(pts);
    char* s = expr_to_string(lst);
    expr_free(lst);
    mth_message("InterpolatingPolynomial", "poised", "The interpolation points %s are not poised, so an interpolating polynomial of total degree %d could not be found.", s ? s : "{}", d_sq);
    free(s);
    return NULL;
}

/* Engine B driver: raise the degree to d_sq; return the first consistent
 * interpolant, else the poised/noipf diagnostic. */
static Expr* ip_solve_general(IPData* D, Expr** vars) {
    size_t N = D->n, m = D->m;
    int d_sq = 0;
    int64_t count = 0;
    while (count < (int64_t)N) { count += ip_binom(d_sq + (int)m - 1, (int)m - 1); if (count >= (int64_t)N) break; d_sq++; }
    for (int d = 0; d <= d_sq; d++) {
        bool consistent = false;
        Expr* r = ip_solve_degree(D, d, vars, &consistent);
        if (consistent) return r;   /* r may be a valid polynomial (incl. 0) */
    }
    return ip_fail(D, d_sq);
}

/* ---- driver + option parsing ---- */

static Expr* ip_solve_modular(IPData* D, Expr** vars, const mpz_t n);  /* below */

static Expr* ip_impl(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;

    /* Separate positional args from option rules (only Modulus is recognised). */
    Expr* pos[2] = { NULL, NULL };
    size_t npos = 0;
    mpz_t modulus; mpz_init_set_ui(modulus, 0);
    for (size_t i = 0; i < argc; i++) {
        Expr* a = res->data.function.args[i];
        if (a->type == EXPR_FUNCTION && a->data.function.arg_count == 2
            && a->data.function.head->type == EXPR_SYMBOL
            && (a->data.function.head->data.symbol.name == SYM_Rule
                || a->data.function.head->data.symbol.name == SYM_RuleDelayed)
            && a->data.function.args[0]->type == EXPR_SYMBOL
            && a->data.function.args[0]->data.symbol.name == SYM_Modulus) {
            Expr* rhs = a->data.function.args[1];
            if (rhs->type == EXPR_INTEGER) mth_mpz_set_i64(modulus, rhs->data.integer);
            else if (rhs->type == EXPR_BIGINT) mpz_set(modulus, rhs->data.bigint);
            else { mpz_clear(modulus); return NULL; }
            continue;
        }
        if (npos < 2) pos[npos] = a;
        npos++;
    }
    if (npos != 2) { mpz_clear(modulus); return builtin_arg_error("InterpolatingPolynomial", argc, 2, 2); }

    Expr* data = pos[0];
    Expr* vars = pos[1];
    size_t m;
    Expr** varr;
    if (vars->type == EXPR_SYMBOL) { m = 1; varr = &vars; }
    else if (interp_is_list(vars) && vars->data.function.arg_count >= 1) {
        m = vars->data.function.arg_count;
        varr = vars->data.function.args;
        for (size_t k = 0; k < m; k++) if (varr[k]->type != EXPR_SYMBOL) { mpz_clear(modulus); return NULL; }
    } else if (vars->type == EXPR_LINKEDLIST && ll_length(vars->data.llist) >= 1) {
        /* a LinkedList holding one variable, read from its slot; a longer
         * one would need every variable at once (the solvers take an array of
         * them), which a LinkedList does not hand out: left unevaluated */
        const Expr* v0 = ll_length(vars->data.llist) == 1 ? ll_peek_boxed(vars->data.llist, 0) : NULL;
        Expr* r = NULL;
        if (v0 && v0->type == EXPR_SYMBOL) {
            Expr* varr1[1] = { (Expr*)v0 };
            IPData D;
            if (ip_collect(data, 1, &D)) {
                if (mpz_sgn(modulus) > 0) r = ip_solve_modular(&D, varr1, modulus);
                else if (!D.any_automatic) {
                    r = ip_newton_1d(&D, varr1[0]);
                    if (!r && !D.conflict) r = ip_solve_general(&D, varr1);
                } else r = ip_solve_general(&D, varr1);
            }
            ipdata_free(&D);
        }
        mpz_clear(modulus);
        return r;
    } else { mpz_clear(modulus); return NULL; }

    IPData D;
    if (!ip_collect(data, m, &D)) { ipdata_free(&D); mpz_clear(modulus); return NULL; }

    Expr* result;
    if (mpz_sgn(modulus) > 0) {
        result = ip_solve_modular(&D, varr, modulus);
    } else if (m == 1 && !D.any_automatic) {
        result = ip_newton_1d(&D, varr[0]);
        if (!result && !D.conflict)
            result = ip_solve_general(&D, varr);   /* degenerate fallback */
    } else {
        result = ip_solve_general(&D, varr);
    }
    ipdata_free(&D);
    mpz_clear(modulus);
    return result;
}

/* NDArray / packed intake: delist a packed or visible NDArray data table once,
 * then process it as a List (mirrors builtin_interpolation). */
static Expr* builtin_interpolatingpolynomial(Expr* res) {
    if (res->type == EXPR_FUNCTION && res->data.function.arg_count >= 1
        && is_ndarray(res->data.function.args[0])) {
        Expr* orig = res->data.function.args[0];
        Expr* lst = ndarray_to_nested_list(orig);
        res->data.function.args[0] = lst;
        Expr* r = ip_impl(res);
        res->data.function.args[0] = orig;
        expr_free(lst);
        return r;
    }
    return ip_impl(res);
}

/* ---- Modulus->n path: the graded solve done exactly in Z/nZ ---- */

/* mpz residue in [0,n) -> Expr integer (or bigint). */
static Expr* ip_mpz_to_expr(const mpz_t z) {
    int64_t v;
    if (expr_mpz_get_int64(z, &v)) return expr_new_integer(v);
    return expr_new_bigint_from_mpz(z);
}

/* Reduce an exact value (Integer/BigInt/int64-Rational) mod n. Returns 1 on
 * success, 0 for an inexact/symbolic value or a non-invertible denominator. */
static int ip_mod_value(const Expr* v, const mpz_t n, mpz_t out) {
    if (v->type == EXPR_INTEGER) { mth_mpz_set_i64(out, v->data.integer); mpz_mod(out, out, n); return 1; }
    if (v->type == EXPR_BIGINT)  { mpz_mod(out, v->data.bigint, n); return 1; }
    int64_t pn, pd;
    if (is_rational(v, &pn, &pd)) {
        mpz_t p, q, qi; mth_mpz_init_set_i64(p, pn); mth_mpz_init_set_i64(q, pd); mpz_init(qi);
        mpz_mod(q, q, n);
        int ok = mpz_invert(qi, q, n);
        if (ok) { mpz_mul(out, p, qi); mpz_mod(out, out, n); }
        mpz_clears(p, q, qi, NULL);
        return ok;
    }
    return 0;
}

/* The 1-D, prime-modulus case of ip_solve_modular in O(N^2): Newton divided
 * differences mod p, then the Newton form expanded to monomial coefficients.
 * With distinct nodes mod a prime the interpolant of degree <= N-1 is unique,
 * so the graded solve's first consistent degree d is this polynomial's degree
 * and its solution is these coefficients -- the same answer, built by the same
 * ip_build_poly over the same graded exponent list. The graded solve forms an
 * N x (d+1) system for every d up to N-1, O(N^4): 68 ms at 50 points.
 * Declines (NULL) for a derivative condition, a composite modulus, or two
 * nodes equal mod p; the graded solve then runs as before. */
static Expr* ip_solve_modular_newton1(IPData* D, Expr** vars, const mpz_t n) {
    size_t N = D->n;
    if (D->m != 1 || N == 0 || mpz_probab_prime_p(n, 24) == 0) return NULL;
    for (size_t i = 0; i < N; i++) if (D->alpha[i] != 0) return NULL;
    mpz_t* xs = malloc(N * sizeof(mpz_t));
    mpz_t* c = malloc(N * sizeof(mpz_t));
    mpz_t* poly = malloc(N * sizeof(mpz_t));
    for (size_t i = 0; i < N; i++) { mpz_init(xs[i]); mpz_init(c[i]); mpz_init(poly[i]); }
    mpz_t t, inv;
    mpz_init(t); mpz_init(inv);
    bool ok = true;
    for (size_t i = 0; i < N && ok; i++)
        ok = ip_mod_value(D->pE[i], n, xs[i]) && ip_mod_value(D->val[i], n, c[i]);
    /* divided differences in place; a zero (or non-unit) node difference
     * means two nodes coincide mod p */
    for (size_t j = 1; j < N && ok; j++)
        for (size_t i = N; i-- > j && ok; ) {
            mpz_sub(t, xs[i], xs[i - j]);
            mpz_mod(t, t, n);
            if (!mpz_invert(inv, t, n)) { ok = false; break; }
            mpz_sub(c[i], c[i], c[i - 1]);
            mpz_mul(c[i], c[i], inv);
            mpz_mod(c[i], c[i], n);
        }
    Expr* result = NULL;
    if (ok) {
        /* Horner on the Newton form: poly = c[k] + (x - x_k) poly, k = N-1..0,
         * kept as monomial coefficients poly[0..N-1] mod p. */
        size_t deg = 0;                               /* poly has degree <= deg */
        mpz_set(poly[0], c[N - 1]);
        for (size_t k = N - 1; k-- > 0; ) {
            /* poly <- poly * (x - x_k) + c[k] */
            mpz_set_ui(poly[deg + 1], 0);
            for (size_t e = deg + 1; e > 0; e--) {
                mpz_mul(t, poly[e], xs[k]);
                mpz_sub(poly[e], poly[e - 1], t);
                mpz_mod(poly[e], poly[e], n);
            }
            mpz_mul(t, poly[0], xs[k]);
            mpz_sub(poly[0], c[k], t);
            mpz_mod(poly[0], poly[0], n);
            deg++;
        }
        int d = (int)deg;
        while (d > 0 && mpz_sgn(poly[d]) == 0) d--;    /* the minimal degree */
        size_t L = 0;
        int* E = ip_monomials(d, 1, &L);
        if (E && L == (size_t)d + 1) {
            Expr** C = malloc(L * sizeof(Expr*));
            for (size_t j = 0; j < L; j++) C[j] = ip_mpz_to_expr(poly[E[j]]);
            result = ip_build_poly(E, C, L, 1, vars);
            for (size_t j = 0; j < L; j++) expr_free(C[j]);
            free(C);
        }
        free(E);
    }
    mpz_clear(t); mpz_clear(inv);
    for (size_t i = 0; i < N; i++) { mpz_clear(xs[i]); mpz_clear(c[i]); mpz_clear(poly[i]); }
    free(xs); free(c); free(poly);
    return result;
}

static Expr* ip_solve_modular(IPData* D, Expr** vars, const mpz_t n) {
    size_t m = D->m, N = D->n;
    {
        Expr* fast = ip_solve_modular_newton1(D, vars, n);
        if (fast) return fast;
    }

    /* Coordinate and value residues (Modulus requires exact integer data). */
    mpz_t* pres = malloc(N * m * sizeof(mpz_t));
    mpz_t* bres = malloc(N * sizeof(mpz_t));
    bool bad = false;
    for (size_t t = 0; t < N * m; t++) mpz_init(pres[t]);
    for (size_t i = 0; i < N; i++) mpz_init(bres[i]);
    for (size_t i = 0; i < N && !bad; i++) {
        if (!ip_mod_value(D->val[i], n, bres[i])) bad = true;
        for (size_t k = 0; k < m; k++)
            if (!ip_mod_value(D->pE[i * m + k], n, pres[i * m + k])) bad = true;
    }
    if (bad) {
        for (size_t t = 0; t < N * m; t++) mpz_clear(pres[t]);
        for (size_t i = 0; i < N; i++) mpz_clear(bres[i]);
        free(pres); free(bres);
        return NULL;
    }

    int d_sq = 0; int64_t count = 0;
    while (count < (int64_t)N) { count += ip_binom(d_sq + (int)m - 1, (int)m - 1); if (count >= (int64_t)N) break; d_sq++; }

    Expr* result = NULL; bool solved = false;
    mpz_t inv, fac, prod, tpow; mpz_inits(inv, fac, prod, tpow, NULL);
    for (int d = 0; d <= d_sq && !solved; d++) {
        size_t L = 0;
        int* E = ip_monomials(d, m, &L);
        mpz_t* A = malloc(N * L * sizeof(mpz_t));
        mpz_t* b = malloc(N * sizeof(mpz_t));
        int64_t* pivrow = malloc(L * sizeof(int64_t));
        for (size_t t = 0; t < N * L; t++) mpz_init(A[t]);
        for (size_t i = 0; i < N; i++) { mpz_init(b[i]); mpz_set(b[i], bres[i]); }
        for (size_t j = 0; j < L; j++) pivrow[j] = -1;

        for (size_t i = 0; i < N; i++) {
            for (size_t j = 0; j < L; j++) {
                int64_t coeff = 1;
                for (size_t k = 0; k < m; k++) { coeff *= ip_falling_i(E[j * m + k], D->alpha[i * m + k]); if (coeff == 0) break; }
                mpz_t* aij = &A[i * L + j];
                if (coeff == 0) { mpz_set_ui(*aij, 0); continue; }
                mth_mpz_set_i64(*aij, coeff); mpz_mod(*aij, *aij, n);
                for (size_t k = 0; k < m; k++) {
                    int e = E[j * m + k] - D->alpha[i * m + k];
                    if (e > 0) { mpz_powm_ui(tpow, pres[i * m + k], (unsigned long)e, n); mpz_mul(*aij, *aij, tpow); mpz_mod(*aij, *aij, n); }
                }
            }
        }

        size_t prow = 0;
        for (size_t j = 0; j < L && prow < N; j++) {
            size_t piv = N;
            for (size_t r = prow; r < N; r++)
                if (mpz_sgn(A[r * L + j]) != 0 && mpz_invert(inv, A[r * L + j], n)) { piv = r; break; }
            if (piv == N) continue;
            if (piv != prow) {
                for (size_t jj = 0; jj < L; jj++) mpz_swap(A[piv * L + jj], A[prow * L + jj]);
                mpz_swap(b[piv], b[prow]);
            }
            mpz_invert(inv, A[prow * L + j], n);
            for (size_t jj = j; jj < L; jj++) { mpz_mul(A[prow * L + jj], A[prow * L + jj], inv); mpz_mod(A[prow * L + jj], A[prow * L + jj], n); }
            mpz_mul(b[prow], b[prow], inv); mpz_mod(b[prow], b[prow], n);
            for (size_t r = 0; r < N; r++) {
                if (r == prow || mpz_sgn(A[r * L + j]) == 0) continue;
                mpz_set(fac, A[r * L + j]);
                for (size_t jj = j; jj < L; jj++) { mpz_mul(prod, fac, A[prow * L + jj]); mpz_sub(A[r * L + jj], A[r * L + jj], prod); mpz_mod(A[r * L + jj], A[r * L + jj], n); }
                mpz_mul(prod, fac, b[prow]); mpz_sub(b[r], b[r], prod); mpz_mod(b[r], b[r], n);
            }
            pivrow[j] = (int64_t)prow; prow++;
        }

        bool ok = true;
        for (size_t r = prow; r < N; r++) if (mpz_sgn(b[r]) != 0) { ok = false; break; }
        if (ok) {
            Expr** C = malloc(L * sizeof(Expr*));
            for (size_t j = 0; j < L; j++)
                C[j] = (pivrow[j] >= 0) ? ip_mpz_to_expr(b[pivrow[j]]) : expr_new_integer(0);
            result = ip_build_poly(E, C, L, m, vars);
            for (size_t j = 0; j < L; j++) expr_free(C[j]);
            free(C);
            solved = true;
        }

        for (size_t t = 0; t < N * L; t++) mpz_clear(A[t]);
        for (size_t i = 0; i < N; i++) mpz_clear(b[i]);
        free(A); free(b); free(pivrow); free(E);
    }
    mpz_clears(inv, fac, prod, tpow, NULL);
    for (size_t t = 0; t < N * m; t++) mpz_clear(pres[t]);
    for (size_t i = 0; i < N; i++) mpz_clear(bres[i]);
    free(pres); free(bres);

    if (!solved) result = ip_fail(D, d_sq);
    return result;
}

/* --- registration ------------------------------------------------------ */

void interp_init(void) {
    SymbolDef* def = symtab_get_def("InterpolatingFunction");
    /* HoldAll: the object's `domain` and `table` arguments are constant,
     * already-evaluated numeric data (built by Interpolation[] or by
     * interp_make_derivative).  Without holding them, every application
     * `ifun[x]` makes the evaluator re-evaluate the entire N-point table on
     * each call -- an O(N) deep re-traversal that dominated per-point cost.
     * Holding them keeps the object a true normal form and makes evaluating it
     * O(1); the application's own argument `x` is still evaluated normally
     * (attributes of the object head, not InterpolatingFunction, govern that).
     *
     * NHoldAll: the object is a self-contained approximation, so N and
     * SetPrecision must leave its data alone.  Numericalizing it rewrote the
     * domain and every node to the new precision and the result no longer
     * evaluated: SetPrecision[k[y] ifun[y], 25] -- the integrand of an
     * operator iteration -- became an expression with no numeric value.  The
     * application's argument is still numericalized (it is an argument of
     * the call ifun[y], not of the object), and the object's own kernels
     * already compute at the precision of that argument and of its data. */
    def->attributes |= ATTR_HOLDALL | ATTR_NHOLDALL | ATTR_PROTECTED;

    symtab_add_builtin("Interpolation", builtin_interpolation);
    SymbolDef* idef = symtab_get_def("Interpolation");
    idef->attributes |= ATTR_PROTECTED;
    /* Options[Interpolation] = {InterpolationOrder -> 3, Method -> Automatic,
     *                            PeriodicInterpolation -> False} — mirrors the
     * runtime option parser in builtin_interpolation_impl. */
    Expr* iopts = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){
        expr_new_function(expr_new_symbol(SYM_Rule),
            (Expr*[]){ expr_new_symbol(SYM_InterpolationOrder), expr_new_integer(3) }, 2),
        expr_new_function(expr_new_symbol(SYM_Rule),
            (Expr*[]){ expr_new_symbol(SYM_Method), expr_new_symbol(SYM_Automatic) }, 2),
        expr_new_function(expr_new_symbol(SYM_Rule),
            (Expr*[]){ expr_new_symbol(SYM_PeriodicInterpolation), expr_new_symbol(SYM_False) }, 2),
    }, 3);
    symtab_set_options("Interpolation", iopts);   /* takes ownership */

    symtab_add_builtin("ListInterpolation", builtin_listinterpolation);
    SymbolDef* lidef = symtab_get_def("ListInterpolation");
    lidef->attributes |= ATTR_PROTECTED;
    /* Options[ListInterpolation] = {InterpolationOrder -> 3, Method -> Automatic,
     *                                PeriodicInterpolation -> False} — the options
     * pass straight through to the Interpolation engine. */
    Expr* liopts = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){
        expr_new_function(expr_new_symbol(SYM_Rule),
            (Expr*[]){ expr_new_symbol(SYM_InterpolationOrder), expr_new_integer(3) }, 2),
        expr_new_function(expr_new_symbol(SYM_Rule),
            (Expr*[]){ expr_new_symbol(SYM_Method), expr_new_symbol(SYM_Automatic) }, 2),
        expr_new_function(expr_new_symbol(SYM_Rule),
            (Expr*[]){ expr_new_symbol(SYM_PeriodicInterpolation), expr_new_symbol(SYM_False) }, 2),
    }, 3);
    symtab_set_options("ListInterpolation", liopts);   /* takes ownership */

    symtab_add_builtin("InterpolatingPolynomial", builtin_interpolatingpolynomial);
    SymbolDef* pdef = symtab_get_def("InterpolatingPolynomial");
    pdef->attributes |= ATTR_PROTECTED;
    /* Options[InterpolatingPolynomial] = {Modulus -> 0}. */
    Expr* mrule = expr_new_function(expr_new_symbol(SYM_Rule),
                     (Expr*[]){ expr_new_symbol(SYM_Modulus), expr_new_integer(0) }, 2);
    Expr* popts = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ mrule }, 1);
    symtab_set_options("InterpolatingPolynomial", popts);
}
