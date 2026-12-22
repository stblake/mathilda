/* dist_formula.c -- closed forms of the specified distributions.
 *
 * NormalDistribution[mu, sigma] and UniformDistribution[{a, b}] are specified by
 * their parameters, so their properties are formulas in those parameters, exact
 * whenever the inputs are:
 *
 *                 NormalDistribution[m, s]            UniformDistribution[{a, b}]
 *   PDF[d, x]     E^(-(x - m)^2/(2 s^2))/(Sqrt[2 Pi] s)  Piecewise[{{1/(b - a), a <= x <= b}}, 0]
 *   CDF[d, x]     Erfc[(m - x)/(Sqrt[2] s)]/2          Piecewise[{{(x - a)/(b - a), a <= x <= b},
 *                                                                  {1, x > b}}, 0]
 *   Quantile[d,q] m - Sqrt[2] s InverseErfc[2 q]       a + (b - a) q
 *   Mean          m                                    (a + b)/2
 *   Median        m                                    (a + b)/2
 *   Variance      s^2                                  (b - a)^2/12
 *
 * StandardDeviation is Sqrt[Variance[d]] (stats), so it follows. Quantile is
 * answered only for a numeric q in [0, 1]. A numeric parameter set that is not
 * a distribution (s <= 0, b <= a) is declined, as the sampler does.
 *
 * The machine-number PDF of dist.c stays the fast path for approximate input;
 * this file answers exact and symbolic input, where a rounded density would be
 * the wrong answer (PDF[NormalDistribution[], 0] is 1/Sqrt[2 Pi], not 0.398942).
 *
 * Memory (SPEC section 4): arguments are borrowed; results are fresh.
 */
#include <stdlib.h>
#include <stdbool.h>
#include <math.h>

#include "expr.h"
#include "eval.h"
#include "numeric.h"
#include "parse.h"
#include "numarray.h"
#include "sym_names.h"
#include "common.h"
#include "dist.h"
#include "message.h"
#include "print.h"

static Expr* mk1(const char* h, Expr* a) {
    return expr_new_function(expr_new_symbol(h), &a, 1);
}
static Expr* mk2(const char* h, Expr* a, Expr* b) {
    Expr* v[2] = { a, b };
    return expr_new_function(expr_new_symbol(h), v, 2);
}
static Expr* mk3(const char* h, Expr* a, Expr* b, Expr* c) {
    Expr* v[3] = { a, b, c };
    return expr_new_function(expr_new_symbol(h), v, 3);
}
static Expr* rat(int64_t p, int64_t q) { return mk2(SYM_Rational, expr_new_integer(p), expr_new_integer(q)); }
static Expr* neg(Expr* a) { return mk2(SYM_Times, expr_new_integer(-1), a); }
static Expr* sub(Expr* a, Expr* b) { return mk2(SYM_Plus, a, neg(b)); }
static Expr* inv(Expr* a) { return mk2(SYM_Power, a, expr_new_integer(-1)); }

/* True iff evaluating test gives True (consumes test). */
static bool holds(Expr* test) {
    Expr* r = eval_and_free(test);
    bool t = r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_True;
    expr_free(r);
    return t;
}

typedef enum { FD_NONE, FD_NORMAL, FD_UNIFORM, FD_UNIFORM_BOX, FD_EXPONENTIAL } FdKind;

/* The distribution d names no distribution: say which parameter is wrong. */
static void fd_bad_param(const char* head, const char* tag, const char* fmt,
                         const Expr* param, const Expr* d) {
    char* ps = expr_to_string((Expr*)param);
    char* ds = expr_to_string((Expr*)d);
    mth_message(head, tag, fmt, ps ? ps : "?", ds ? ds : "?");
    free(ps); free(ds);
}

/* A box {{a1, b1}, ..., {an, bn}} (n >= 1) of numeric or symbolic bounds. */
static bool fd_is_box(const Expr* r) {
    if (!head_is(r, SYM_List) || r->data.function.arg_count == 0) return false;
    for (size_t i = 0; i < r->data.function.arg_count; i++) {
        const Expr* p = r->data.function.args[i];
        if (!head_is(p, SYM_List) || p->data.function.arg_count != 2 ||
            head_is(p->data.function.args[0], SYM_List) ||
            head_is(p->data.function.args[1], SYM_List)) return false;
    }
    return true;
}

/* The distribution's kind and parameters (borrowed into p[0..1]); FD_NONE when
 * dist is neither family or a numeric parameter set is not a distribution. */
static FdKind fd_read(const Expr* d, Expr** p0, Expr** p1) {
    if (!d || d->type != EXPR_FUNCTION || d->data.function.head->type != EXPR_SYMBOL)
        return FD_NONE;
    const char* h = d->data.function.head->data.symbol.name;
    size_t argc = d->data.function.arg_count;
    if (h == SYM_NormalDistribution) {
        if (argc == 0) { *p0 = expr_new_integer(0); *p1 = expr_new_integer(1); return FD_NORMAL; }
        if (argc != 2) return FD_NONE;
        Expr* s = d->data.function.args[1];
        if (expr_is_numeric_quantity(s) && !holds(mk1(SYM_Positive, expr_copy(s)))) {
            fd_bad_param("NormalDistribution", "posprm",
                         "Parameter %s at position 2 in %s is expected to be positive.", s, d);
            return FD_NONE;
        }
        *p0 = expr_copy(d->data.function.args[0]);
        *p1 = expr_copy(s);
        return FD_NORMAL;
    }
    if (h == SYM_UniformDistribution) {
        if (argc == 0) { *p0 = expr_new_integer(0); *p1 = expr_new_integer(1); return FD_UNIFORM; }
        if (argc != 1) return FD_NONE;
        const Expr* r = d->data.function.args[0];
        /* {{a1, b1}, {a2, b2}, ...}: the uniform distribution on a box. */
        if (fd_is_box(r)) {
            for (size_t i = 0; i < r->data.function.arg_count; i++) {
                const Expr* pr = r->data.function.args[i];
                Expr* a = pr->data.function.args[0];
                Expr* b = pr->data.function.args[1];
                if (expr_is_numeric_quantity(a) && expr_is_numeric_quantity(b) &&
                    !holds(mk2(SYM_Less, expr_copy(a), expr_copy(b)))) {
                    fd_bad_param("UniformDistribution", "ordr",
                                 "The bounds %s in %s are expected to be in increasing order.", pr, d);
                    return FD_NONE;
                }
            }
            *p0 = expr_copy((Expr*)r);
            *p1 = NULL;
            return FD_UNIFORM_BOX;
        }
        if (!head_is(r, SYM_List) || r->data.function.arg_count != 2) return FD_NONE;
        Expr* a = r->data.function.args[0];
        Expr* b = r->data.function.args[1];
        if (expr_is_numeric_quantity(a) && expr_is_numeric_quantity(b) &&
            !holds(mk2(SYM_Less, expr_copy(a), expr_copy(b)))) {
            fd_bad_param("UniformDistribution", "ordr",
                         "The bounds %s in %s are expected to be in increasing order.", r, d);
            return FD_NONE;
        }
        *p0 = expr_copy(a);
        *p1 = expr_copy(b);
        return FD_UNIFORM;
    }
    /* ExponentialDistribution[lambda]: the rate lambda > 0 (p1 unused). */
    if (h == SYM_ExponentialDistribution) {
        if (argc != 1) return FD_NONE;
        Expr* l = d->data.function.args[0];
        if (expr_is_numeric_quantity(l) && !holds(mk1(SYM_Positive, expr_copy(l)))) {
            fd_bad_param("ExponentialDistribution", "posprm",
                         "Parameter %s at position 1 in %s is expected to be positive.", l, d);
            return FD_NONE;
        }
        *p0 = expr_copy(l);
        *p1 = expr_new_integer(0);
        return FD_EXPONENTIAL;
    }
    return FD_NONE;
}

/* +1 / -1 for Infinity / -Infinity (also DirectedInfinity[+-1]), else 0. */
static int fd_inf_sign(const Expr* e) {
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == SYM_Infinity ? 1 : 0;
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return 0;
    const char* h = e->data.function.head->data.symbol.name;
    if (h == SYM_DirectedInfinity && e->data.function.arg_count == 1) {
        const Expr* a = e->data.function.args[0];
        if (a->type == EXPR_INTEGER && (a->data.integer == 1 || a->data.integer == -1))
            return (int)a->data.integer;
    }
    if (h == SYM_Times && e->data.function.arg_count == 2 &&
        e->data.function.args[0]->type == EXPR_INTEGER && e->data.function.args[0]->data.integer == -1 &&
        fd_inf_sign(e->data.function.args[1]) == 1) return -1;
    return 0;
}

/* True iff e holds an MPFR (arbitrary-precision) number anywhere. */
static bool fd_has_mpfr(const Expr* e) {
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    if (e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (fd_has_mpfr(e->data.function.args[i])) return true;
    return false;
}

/* The unevaluated formula for one scalar point x (consumed). */
static Expr* mk_apply(Expr* f, Expr** a, size_t n) { return expr_new_function(f, a, n); }

static Expr* fd_point(MlDistProp prop, FdKind k, const Expr* p0, const Expr* p1, Expr* x) {
    /* The tails: PDF[d, +-Infinity] = 0, CDF[d, Infinity] = 1, CDF[d, -Infinity] = 0. */
    int isg = prop == ML_PROP_QUANTILE ? 0 : fd_inf_sign(x);
    if (isg) {
        expr_free(x);
        return expr_new_integer(prop == ML_PROP_CDF && isg > 0 ? 1 : 0);
    }
    if (k == FD_EXPONENTIAL) {
        Expr* l = expr_copy((Expr*)p0);
        /* Quantile: -Log[1 - q]/lambda (q = 1 gives Infinity) */
        if (prop == ML_PROP_QUANTILE) {
            /* machine q and lambda: -Log1p[-q]/lambda, so a tiny q (1.*^-20) keeps its digits
             * instead of rounding 1 - q to 1 */
            double qd, ld, im = 0.0;
            if (expr_is_numeric_quantity(x) && expr_is_numeric_quantity(l) &&
                (common_has_machine_real(x) || common_has_machine_real(l)) && !fd_has_mpfr(x) && !fd_has_mpfr(l) &&
                na_read_scalar(x, &qd, &im) && im == 0.0 && na_read_scalar(l, &ld, &im) && im == 0.0 &&
                qd >= 0.0 && qd < 1.0 && ld > 0.0) {
                expr_free(x); expr_free(l);
                return expr_new_real(-log1p(-qd) / ld);
            }
            /* arbitrary precision: -Log[1 - q] cancels the leading digits of a small q, so
             * run it at precision + guard digits and round back */
            if (expr_is_numeric_quantity(x) && expr_is_numeric_quantity(l) && fd_has_mpfr(x) &&
                !common_has_machine_real(x) && !common_has_machine_real(l) &&
                na_read_scalar(x, &qd, &im) && im == 0.0 && qd > 0.0 && qd < 1.0) {
                CommonInexactInfo cx = common_scan_inexact(x), cl = common_scan_inexact(l);
                long bits = cx.min_bits;
                if (cl.has_inexact && cl.min_bits < bits) bits = cl.min_bits;
                long od = (long)((double)bits * 0.30102999566398120);
                long dg = od + (long)ceil(-log10(qd)) + 15;
                Expr* f = parse_expression("Function[{q, l, dg, od}, SetPrecision[-Log[1 - "
                                           "SetPrecision[q, dg]]/SetPrecision[l, dg], od]]");
                if (f) {
                    Expr* a4[4] = { x, l, expr_new_integer(dg), expr_new_integer(od) };
                    return mk_apply(f, a4, 4);
                }
            }
            return mk3(SYM_Times, expr_new_integer(-1),
                       mk1(SYM_Log, sub(expr_new_integer(1), x)), inv(l));
        }
        /* PDF: lambda E^(-lambda x); CDF: 1 - E^(-lambda x); both for x >= 0 */
        Expr* ex = mk2(SYM_Power, expr_new_symbol(SYM_E),
                       mk3(SYM_Times, expr_new_integer(-1), expr_copy(l), expr_copy(x)));
        Expr* val;
        if (prop == ML_PROP_PDF) {
            val = mk2(SYM_Times, l, ex);
        } else {
            expr_free(l);
            val = sub(expr_new_integer(1), ex);
        }
        Expr* inside = mk2(SYM_List, val,
                           mk2(SYM_GreaterEqual, x, expr_new_integer(0)));
        return mk2(SYM_Piecewise, mk1(SYM_List, inside), expr_new_integer(0));
    }
    Expr* m = expr_copy((Expr*)p0);
    Expr* s = expr_copy((Expr*)p1);
    if (k == FD_NORMAL) {
        if (prop == ML_PROP_PDF) {
            /* E^(-(x - m)^2/(2 s^2)) (2 Pi)^(-1/2) / s */
            Expr* ex = mk3(SYM_Times, rat(-1, 2),
                           mk2(SYM_Power, sub(x, m), expr_new_integer(2)),
                           mk2(SYM_Power, expr_copy(s), expr_new_integer(-2)));
            return mk3(SYM_Times, mk2(SYM_Power, expr_new_symbol(SYM_E), ex),
                       mk2(SYM_Power, mk2(SYM_Times, expr_new_integer(2), expr_new_symbol(SYM_Pi)),
                           rat(-1, 2)),
                       inv(s));
        }
        if (prop == ML_PROP_CDF) {
            /* Erfc[(m - x)/(Sqrt[2] s)]/2 */
            Expr* arg = mk3(SYM_Times, sub(m, x),
                            mk2(SYM_Power, expr_new_integer(2), rat(-1, 2)), inv(s));
            return mk2(SYM_Times, rat(1, 2), mk1(SYM_Erfc, arg));
        }
        /* Quantile: m - Sqrt[2] s InverseErfc[2 q] */
        Expr* t = mk3(SYM_Times, mk2(SYM_Power, expr_new_integer(2), rat(1, 2)), s,
                      mk1(SYM_InverseErfc, mk2(SYM_Times, expr_new_integer(2), x)));
        return sub(m, t);
    }
    /* Uniform on [a, b] = [m, s] */
    Expr* a = m;
    Expr* b = s;
    if (prop == ML_PROP_QUANTILE)
        return mk2(SYM_Plus, a, mk2(SYM_Times, sub(b, expr_copy(a)), x));
    Expr* inside = mk2(SYM_List,
        prop == ML_PROP_PDF ? inv(sub(expr_copy(b), expr_copy(a)))
                            : mk2(SYM_Times, sub(expr_copy(x), expr_copy(a)),
                                  inv(sub(expr_copy(b), expr_copy(a)))),
        mk3(SYM_LessEqual, expr_copy(a), expr_copy(x), expr_copy(b)));
    Expr* cases;
    if (prop == ML_PROP_PDF) {
        cases = mk1(SYM_List, inside);
    } else {
        Expr* above = mk2(SYM_List, expr_new_integer(1), mk2(SYM_Greater, expr_copy(x), expr_copy(b)));
        cases = mk2(SYM_List, inside, above);
    }
    expr_free(a); expr_free(b); expr_free(x);
    return mk2(SYM_Piecewise, cases, expr_new_integer(0));
}

/* A q Quantile can be read for: a number in [0, 1]. */
static bool fd_prob_ok(const Expr* q) {
    if (!expr_is_numeric_quantity(q)) return false;
    return holds(mk3(SYM_LessEqual, expr_new_integer(0), expr_copy((Expr*)q), expr_new_integer(1)));
}

/* The uniform distribution on the box b = {{a1, b1}, ...} at the point x
 * (a List of the same length): PDF Piecewise[{{1/Product[bi - ai],
 * a1 <= x1 <= b1 && ...}}, 0]; CDF Product of each coordinate's clamped
 * fraction; Mean the midpoints.  NULL for anything else. */
static Expr* fd_box(MlDistProp prop, const Expr* box, const Expr* x) {
    size_t n = box->data.function.arg_count;
    if (prop == ML_PROP_MEAN) {
        Expr** el = malloc(sizeof(Expr*) * n);
        if (!el) return NULL;
        for (size_t i = 0; i < n; i++) {
            const Expr* pr = box->data.function.args[i];
            el[i] = mk2(SYM_Times, rat(1, 2), mk2(SYM_Plus, expr_copy(pr->data.function.args[0]),
                                                 expr_copy(pr->data.function.args[1])));
        }
        Expr* out = expr_new_function(expr_new_symbol(SYM_List), el, n);
        free(el);
        return out;
    }
    if (prop != ML_PROP_PDF && prop != ML_PROP_CDF) return NULL;
    if (!x || !head_is(x, SYM_List) || x->data.function.arg_count != n) return NULL;
    Expr** f = malloc(sizeof(Expr*) * n);
    Expr** c = malloc(sizeof(Expr*) * n);
    if (!f || !c) { free(f); free(c); return NULL; }
    for (size_t i = 0; i < n; i++) {
        const Expr* pr = box->data.function.args[i];
        Expr* a = pr->data.function.args[0];
        Expr* b = pr->data.function.args[1];
        Expr* xi = x->data.function.args[i];
        if (prop == ML_PROP_PDF) {
            f[i] = inv(sub(expr_copy(b), expr_copy(a)));
            c[i] = mk3(SYM_LessEqual, expr_copy(a), expr_copy(xi), expr_copy(b));
        } else {
            /* Piecewise[{{(x - a)/(b - a), a <= x <= b}, {1, x > b}}, 0] */
            Expr* in = mk2(SYM_List, mk2(SYM_Times, sub(expr_copy(xi), expr_copy(a)),
                                         inv(sub(expr_copy(b), expr_copy(a)))),
                           mk3(SYM_LessEqual, expr_copy(a), expr_copy(xi), expr_copy(b)));
            Expr* up = mk2(SYM_List, expr_new_integer(1), mk2(SYM_Greater, expr_copy(xi), expr_copy(b)));
            f[i] = mk2(SYM_Piecewise, mk2(SYM_List, in, up), expr_new_integer(0));
        }
    }
    Expr* prod = expr_new_function(expr_new_symbol(SYM_Times), f, n);
    Expr* out;
    if (prop == ML_PROP_PDF) {
        Expr* cond = expr_new_function(expr_new_symbol(SYM_And), c, n);
        out = mk2(SYM_Piecewise, mk1(SYM_List, mk2(SYM_List, prod, cond)), expr_new_integer(0));
    } else {
        out = prod;
    }
    free(f); free(c);
    return out;
}

Expr* ml_dist_closed_form(MlDistProp prop, const Expr* dist, const Expr* x) {
    if (dist && dist->type == EXPR_FUNCTION && dist->data.function.head->type == EXPR_SYMBOL) {
        const char* dh = dist->data.function.head->data.symbol.name;
        if (dh == SYM_BinomialDistribution || dh == SYM_PoissonDistribution ||
            dh == SYM_ChiSquareDistribution)
            return ml_dist_extra(prop, dist, x);
        if (dh == SYM_BetaDistribution || dh == SYM_GammaDistribution ||
            dh == SYM_ErlangDistribution || dh == SYM_StudentTDistribution ||
            dh == SYM_FRatioDistribution)
            return ml_dist_betagamma(prop, dist, x);
    }
    Expr *p0 = NULL, *p1 = NULL;
    FdKind k = fd_read(dist, &p0, &p1);
    if (k == FD_NONE) return NULL;
    if (k == FD_UNIFORM_BOX) {
        Expr* bo = fd_box(prop, p0, x);
        expr_free(p0);
        return bo ? eval_and_free(bo) : NULL;
    }
    Expr* out = NULL;
    if (k == FD_EXPONENTIAL && prop != ML_PROP_PDF && prop != ML_PROP_CDF &&
        prop != ML_PROP_QUANTILE) {
        /* Mean 1/lambda, Median Log[2]/lambda, Variance 1/lambda^2 */
        if (prop == ML_PROP_MEAN) out = inv(expr_copy(p0));
        else if (prop == ML_PROP_MEDIAN)
            out = mk2(SYM_Times, mk1(SYM_Log, expr_new_integer(2)), inv(expr_copy(p0)));
        else if (prop == ML_PROP_VARIANCE)
            out = mk2(SYM_Power, expr_copy(p0), expr_new_integer(-2));
        expr_free(p0);
        expr_free(p1);
        return out ? eval_and_free(out) : NULL;
    }
    switch (prop) {
        case ML_PROP_MEAN:
        case ML_PROP_MEDIAN:
            out = (k == FD_NORMAL) ? expr_copy(p0)
                : mk2(SYM_Times, rat(1, 2), mk2(SYM_Plus, expr_copy(p0), expr_copy(p1)));
            break;
        case ML_PROP_VARIANCE:
            out = (k == FD_NORMAL) ? mk2(SYM_Power, expr_copy(p1), expr_new_integer(2))
                : mk2(SYM_Times, rat(1, 12),
                      mk2(SYM_Power, sub(expr_copy(p1), expr_copy(p0)), expr_new_integer(2)));
            break;
        case ML_PROP_PDF:
        case ML_PROP_CDF:
        case ML_PROP_QUANTILE: {
            if (!x) break;
            /* A list of points threads (the univariate families only). */
            if (head_is(x, SYM_List)) {
                size_t n = x->data.function.arg_count;
                Expr** el = malloc(sizeof(Expr*) * (n ? n : 1));
                bool ok = el != NULL;
                for (size_t i = 0; ok && i < n; i++) {
                    const Expr* xi = x->data.function.args[i];
                    if (prop == ML_PROP_QUANTILE && !fd_prob_ok(xi)) {
                        for (size_t j = 0; j < i; j++) expr_free(el[j]);
                        ok = false;
                        break;
                    }
                    el[i] = fd_point(prop, k, p0, p1, expr_copy((Expr*)xi));
                }
                if (ok) out = expr_new_function(expr_new_symbol(SYM_List), el, n);
                free(el);
                break;
            }
            if (prop == ML_PROP_QUANTILE && !fd_prob_ok(x)) break;
            out = fd_point(prop, k, p0, p1, expr_copy((Expr*)x));
            break;
        }
    }
    expr_free(p0);
    expr_free(p1);
    return out ? eval_and_free(out) : NULL;
}
