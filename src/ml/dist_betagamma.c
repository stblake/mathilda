/* dist_betagamma.c -- the distributions whose CDF is a regularized incomplete
 * beta or gamma function, and whose quantile is therefore its inverse:
 *
 *   BetaDistribution[a, b]        CDF BetaRegularized[x, a, b]            on 0 < x < 1
 *                                 Quantile InverseBetaRegularized[q, a, b]
 *   GammaDistribution[a, b]       CDF GammaRegularized[a, 0, x/b]         (shape a, scale b)
 *                                 Quantile b InverseGammaRegularized[a, 0, q]
 *   ErlangDistribution[k, l]      GammaDistribution[k, 1/l] (k a positive integer, rate l)
 *   StudentTDistribution[n]       CDF through BetaRegularized[n/(n + x^2), n/2, 1/2];
 *                                 Quantile +-Sqrt[n] Sqrt[-1 + 1/InverseBetaRegularized[2 q, n/2, 1/2]]
 *   FRatioDistribution[n, m]      CDF BetaRegularized[n x/(m + n x), n/2, m/2]
 *                                 Quantile m (-1 + 1/InverseBetaRegularized[1, -q, m/2, n/2])/n
 *
 * (ChiSquareDistribution's quantile, 2 InverseGammaRegularized[nu/2, 0, q], is in
 * dist_extra.c with the rest of that family.)
 *
 * The formulas are the reference system's, written as pure functions of the
 * parameters and the point, and evaluated: exact input gives the exact (or
 * unevaluated-inverse) form, approximate input a number from the inverse
 * functions' machine or arbitrary-precision kernels, and a List of
 * probabilities a List -- a packed one stays on the buffer, since
 * InverseBetaRegularized / InverseGammaRegularized are Listable with packed
 * kernels.  A symbolic point or probability gives the reference's Piecewise /
 * ConditionalExpression.  A numeric parameter outside its domain issues
 * Head::posprm (posint for Erlang's k) and leaves the call unevaluated; a
 * probability outside [0, 1] leaves Quantile unevaluated.
 *
 * Memory (SPEC section 4): arguments are borrowed; results are fresh.
 */
#include <stdlib.h>
#include <stdbool.h>
#include <string.h>

#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "numeric.h"
#include "message.h"
#include "print.h"
#include "sym_names.h"
#include "dist.h"
#include "ndarray.h"
#include "pack.h"

typedef struct {
    const char* const* head;     /* &SYM_... */
    int np;                      /* parameter count */
    bool int_first;              /* first parameter a positive integer (Erlang's k) */
    /* pure functions of (params..., x): numeric point / symbolic point */
    const char* pdf;  const char* pdf_s;
    const char* cdf;  const char* cdf_s;
    const char* q;    const char* q_s;
    /* pure functions of (params...) */
    const char* mean; const char* var; const char* median;
} BGDist;

static const BGDist BG[] = {
    { &SYM_BetaDistribution, 2, false,
      "Function[{a, b, x}, If[0 < x < 1, x^(a - 1) (1 - x)^(b - 1)/Beta[a, b], 0]]",
      "Function[{a, b, x}, Piecewise[{{x^(a - 1) (1 - x)^(b - 1)/Beta[a, b], 0 < x < 1}}, 0]]",
      "Function[{a, b, x}, Which[x <= 0, 0, x >= 1, 1, True, BetaRegularized[x, a, b]]]",
      "Function[{a, b, x}, Piecewise[{{BetaRegularized[x, a, b], 0 < x < 1}, {1, x >= 1}}, 0]]",
      "Function[{a, b, q}, InverseBetaRegularized[q, a, b]]",
      "Function[{a, b, q}, ConditionalExpression[Piecewise[{{InverseBetaRegularized[q, a, b], 0 < q < 1}, "
      "{0, q <= 0}}, 1], 0 <= q <= 1]]",
      "Function[{a, b}, a/(a + b)]",
      "Function[{a, b}, a b/((a + b)^2 (1 + a + b))]",
      "Function[{a, b}, InverseBetaRegularized[1/2, a, b]]" },
    { &SYM_GammaDistribution, 2, false,
      "Function[{a, b, x}, If[x > 0, x^(a - 1)/(b^a E^(x/b) Gamma[a]), 0]]",
      "Function[{a, b, x}, Piecewise[{{x^(a - 1)/(b^a E^(x/b) Gamma[a]), x > 0}}, 0]]",
      "Function[{a, b, x}, If[x > 0, GammaRegularized[a, 0, x/b], 0]]",
      "Function[{a, b, x}, Piecewise[{{GammaRegularized[a, 0, x/b], x > 0}}, 0]]",
      "Function[{a, b, q}, b InverseGammaRegularized[a, 0, q]]",
      "Function[{a, b, q}, ConditionalExpression[Piecewise[{{b InverseGammaRegularized[a, 0, q], 0 < q < 1}, "
      "{0, q <= 0}}, Infinity], 0 <= q <= 1]]",
      "Function[{a, b}, a b]",
      "Function[{a, b}, a b^2]",
      "Function[{a, b}, b InverseGammaRegularized[a, 0, 1/2]]" },
    { &SYM_ErlangDistribution, 2, true,
      "Function[{k, l, x}, If[x > 0, l^k x^(k - 1)/(E^(l x) Gamma[k]), 0]]",
      "Function[{k, l, x}, Piecewise[{{l^k x^(k - 1)/(E^(l x) Gamma[k]), x > 0}}, 0]]",
      "Function[{k, l, x}, If[x > 0, GammaRegularized[k, 0, l x], 0]]",
      "Function[{k, l, x}, Piecewise[{{GammaRegularized[k, 0, l x], x > 0}}, 0]]",
      "Function[{k, l, q}, InverseGammaRegularized[k, 0, q]/l]",
      "Function[{k, l, q}, ConditionalExpression[Piecewise[{{InverseGammaRegularized[k, 0, q]/l, 0 < q < 1}, "
      "{0, q <= 0}}, Infinity], 0 <= q <= 1]]",
      "Function[{k, l}, k/l]",
      "Function[{k, l}, k/l^2]",
      "Function[{k, l}, InverseGammaRegularized[k, 0, 1/2]/l]" },
    { &SYM_StudentTDistribution, 1, false,
      "Function[{n, x}, (n/(n + x^2))^((1 + n)/2)/(Sqrt[n] Beta[n/2, 1/2])]",
      "Function[{n, x}, (n/(n + x^2))^((1 + n)/2)/(Sqrt[n] Beta[n/2, 1/2])]",
      "Function[{n, x}, If[x <= 0, BetaRegularized[n/(n + x^2), n/2, 1/2]/2, "
      "(1 + BetaRegularized[x^2/(n + x^2), 1/2, n/2])/2]]",
      "Function[{n, x}, Piecewise[{{BetaRegularized[n/(n + x^2), n/2, 1/2]/2, x <= 0}}, "
      "(1 + BetaRegularized[x^2/(n + x^2), 1/2, n/2])/2]]",
      "Function[{n, q}, Which[q == 0, -Infinity, q == 1, Infinity, q == 1/2, 0, "
      "q < 1/2, -Sqrt[n] Sqrt[-1 + 1/InverseBetaRegularized[2 q, n/2, 1/2]], "
      "True, Sqrt[n] Sqrt[-1 + 1/InverseBetaRegularized[2 (1 - q), n/2, 1/2]]]]",
      "Function[{n, q}, ConditionalExpression[Piecewise[{"
      "{-Sqrt[n] Sqrt[-1 + 1/InverseBetaRegularized[2 q, n/2, 1/2]], 0 < q < 1/2}, {0, q == 1/2}, "
      "{Sqrt[n] Sqrt[-1 + 1/InverseBetaRegularized[2 (1 - q), n/2, 1/2]], 1/2 < q < 1}, "
      "{-Infinity, q <= 0}}, Infinity], 0 <= q <= 1]]",
      "Function[{n}, Piecewise[{{0, n > 1}}, Indeterminate]]",
      "Function[{n}, Piecewise[{{n/(n - 2), n > 2}}, Indeterminate]]",
      "Function[{n}, 0]" },
    { &SYM_FRatioDistribution, 2, false,
      "Function[{n, m, x}, If[x > 0, m^(m/2) n^(n/2) x^(n/2 - 1) (m + n x)^(-(m + n)/2)/Beta[n/2, m/2], 0]]",
      "Function[{n, m, x}, Piecewise[{{m^(m/2) n^(n/2) x^(n/2 - 1) (m + n x)^(-(m + n)/2)/Beta[n/2, m/2], "
      "x > 0}}, 0]]",
      "Function[{n, m, x}, If[x > 0, BetaRegularized[n x/(m + n x), n/2, m/2], 0]]",
      "Function[{n, m, x}, Piecewise[{{BetaRegularized[n x/(m + n x), n/2, m/2], x > 0}}, 0]]",
      "Function[{n, m, q}, Which[q == 0, 0, q == 1, Infinity, "
      "True, m (-1 + 1/InverseBetaRegularized[1, -q, m/2, n/2])/n]]",
      "Function[{n, m, q}, ConditionalExpression[Piecewise[{{m (-1 + 1/InverseBetaRegularized[1, -q, m/2, n/2])/n, "
      "0 < q < 1}, {0, q <= 0}}, Infinity], 0 <= q <= 1]]",
      "Function[{n, m}, Piecewise[{{m/(m - 2), m > 2}}, Indeterminate]]",
      "Function[{n, m}, Piecewise[{{2 m^2 (m + n - 2)/((m - 2)^2 (m - 4) n), m > 4}}, Indeterminate]]",
      "Function[{n, m}, m (-1 + 1/InverseBetaRegularized[1, -1/2, m/2, n/2])/n]" },
};
#define NBG (sizeof BG / sizeof BG[0])

static const BGDist* bg_find(const Expr* dist) {
    if (!dist || dist->type != EXPR_FUNCTION || dist->data.function.head->type != EXPR_SYMBOL)
        return NULL;
    const char* h = dist->data.function.head->data.symbol.name;
    for (size_t i = 0; i < NBG; i++)
        if (*BG[i].head == h && (int)dist->data.function.arg_count == BG[i].np) return &BG[i];
    return NULL;
}

static bool bg_true(Expr* test) {
    Expr* r = eval_and_free(test);
    bool t = r && r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_True;
    if (r) expr_free(r);
    return t;
}

/* Every numeric parameter in its domain (a message, and false, otherwise);
 * a symbolic parameter passes. */
static bool bg_params_ok(const BGDist* d, const Expr* dist) {
    for (int i = 0; i < d->np; i++) {
        const Expr* p = dist->data.function.args[i];
        if (!expr_is_numeric_quantity(p)) continue;
        bool intreq = d->int_first && i == 0;
        Expr* t = intreq
            ? expr_new_function(expr_new_symbol(SYM_And), (Expr*[]){
                  expr_new_function(expr_new_symbol(SYM_IntegerQ), (Expr*[]){ expr_copy((Expr*)p) }, 1),
                  expr_new_function(expr_new_symbol(SYM_Positive), (Expr*[]){ expr_copy((Expr*)p) }, 1) }, 2)
            : expr_new_function(expr_new_symbol(SYM_Positive), (Expr*[]){ expr_copy((Expr*)p) }, 1);
        if (bg_true(t)) continue;
        char* ps = expr_to_string((Expr*)p);
        char* ds = expr_to_string((Expr*)dist);
        mth_message(*d->head, intreq ? "posint" : "posprm",
                    intreq ? "Parameter %s at position %d in %s is expected to be a positive integer."
                           : "Parameter %s at position %d in %s is expected to be positive.",
                    ps, i + 1, ds);
        free(ps);
        free(ds);
        return false;
    }
    return true;
}

/* The pure function `tmpl` applied to the parameters (and x), evaluated. */
static Expr* bg_apply(const char* tmpl, const Expr* dist, const Expr* x) {
    Expr* f = parse_expression(tmpl);
    if (!f) return NULL;
    size_t np = dist->data.function.arg_count, n = np + (x ? 1 : 0);
    Expr* a[4];
    for (size_t i = 0; i < np; i++) a[i] = expr_copy(dist->data.function.args[i]);
    if (x) a[np] = expr_copy((Expr*)x);
    return eval_and_free(expr_new_function(f, a, n));
}

static bool bg_is_list(const Expr* e) {
    return e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == SYM_List;
}

/* A probability: a numeric quantity in [0, 1]. */
static bool bg_prob(const Expr* q) {
    if (q->type == EXPR_REAL) return q->data.real >= 0.0 && q->data.real <= 1.0;
    if (q->type == EXPR_INTEGER) return q->data.integer == 0 || q->data.integer == 1;
    if (!expr_is_numeric_quantity(q)) return false;
    Expr* t = expr_new_function(expr_new_symbol(SYM_LessEqual), (Expr*[]){
        expr_new_integer(0), expr_copy((Expr*)q), expr_new_integer(1) }, 3);
    return bg_true(t);
}

static Expr* bg_point(MlDistProp prop, const BGDist* d, const Expr* dist, const Expr* x) {
    bool num = expr_is_numeric_quantity(x);
    switch (prop) {
        case ML_PROP_PDF:      return bg_apply(num ? d->pdf : d->pdf_s, dist, x);
        case ML_PROP_CDF:      return bg_apply(num ? d->cdf : d->cdf_s, dist, x);
        case ML_PROP_QUANTILE:
            if (num) return bg_prob(x) ? bg_apply(d->q, dist, x) : NULL;
            return bg_apply(d->q_s, dist, x);
        default: return NULL;
    }
}

Expr* ml_dist_betagamma(MlDistProp prop, const Expr* dist, const Expr* x) {
    const BGDist* d = bg_find(dist);
    if (!d) return NULL;
    if (!bg_params_ok(d, dist)) return NULL;
    switch (prop) {
        case ML_PROP_MEAN:     return bg_apply(d->mean, dist, NULL);
        case ML_PROP_VARIANCE: return bg_apply(d->var, dist, NULL);
        case ML_PROP_MEDIAN:   return bg_apply(d->median, dist, NULL);
        default: break;
    }
    if (!x) return NULL;
    bool listq = d->head == &SYM_BetaDistribution || d->head == &SYM_GammaDistribution ||
                 d->head == &SYM_ErlangDistribution;
    if (x->type == EXPR_NDARRAY) {
        /* a packed / NDArray buffer of probabilities: straight to the inverse's
         * buffer kernel when every element is a probability */
        const NDArrayData* nd = &x->data.ndarray;
        if (prop == ML_PROP_QUANTILE && listq && nd->dtype == NDT_FLOAT64) {
            size_t m = ndarray_size(x);
            const double* v = (const double*)nd->data;
            bool ok = true;
            for (size_t i = 0; i < m && ok; i++) ok = v[i] >= 0.0 && v[i] <= 1.0;
            return ok ? bg_apply(d->q, dist, x) : NULL;
        }
        Expr* u = pack_unpack(x);
        if (!u || u->type == EXPR_NDARRAY) { if (u) expr_free(u); return NULL; }
        Expr* r = ml_dist_betagamma(prop, dist, u);
        expr_free(u);
        return r;
    }
    if (!bg_is_list(x)) return bg_point(prop, d, dist, x);
    /* A List of numeric probabilities: the inverse function threads over the
     * whole List at once (a packed one stays packed, through the inverse's
     * buffer kernel). The Beta / Gamma / Erlang quantiles are Listable in q. */
    size_t n = x->data.function.arg_count;
    bool all_prob = n > 0;
    for (size_t i = 0; i < n && all_prob; i++) all_prob = bg_prob(x->data.function.args[i]);
    if (prop == ML_PROP_QUANTILE && all_prob && listq) {
        /* the transparency gate hands Quantile a packed argument as a plain
         * List; offer it back to the packer so the inverse runs on the buffer */
        Expr* px = pack_offer(expr_copy((Expr*)x));
        Expr* r = bg_apply(d->q, dist, px);
        expr_free(px);
        return r;
    }
    Expr** el = malloc(sizeof(Expr*) * (n ? n : 1));
    if (!el) return NULL;
    for (size_t i = 0; i < n; i++) {
        el[i] = bg_point(prop, d, dist, x->data.function.args[i]);
        if (!el[i]) {
            for (size_t j = 0; j < i; j++) expr_free(el[j]);
            free(el);
            return NULL;
        }
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), el, n);
    free(el);
    return out;
}
