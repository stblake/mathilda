/* integrate_sample.c -- sample points of an assumption region for the numeric
 * cross-checks of the definite-integration methods.  See integrate_sample.h. */

#include "integrate_sample.h"
#include "expr.h"
#include "eval.h"
#include "sym_names.h"
#include "message.h"
#include "arithmetic.h"      /* arith_warnings_mute_push/pop, is_complex */
#include "numeric.h"         /* numeric_machine_value */
#include "symtab.h"          /* symtab_lookup */

#include <limits.h>
#include <math.h>
#include <stdbool.h>
#include <stdlib.h>
#include <string.h>

static Expr* mk_fn2(const char* h, Expr* a, Expr* b) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a, b }, 2);
}
static Expr* eval_take(Expr* call) { Expr* r = evaluate(call); expr_free(call); return r; }
static bool head_is(const Expr* e, const char* name) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == name;
}

static bool is_known_const(const char* s) {
    static const char* K[] = { "Pi", "E", "EulerGamma", "Catalan", "Degree", "GoldenRatio",
        "I", "Infinity", "ComplexInfinity", "Indeterminate", "Glaisher", "Khinchin",
        "True", "False", NULL };
    for (int i = 0; K[i]; i++) if (strcmp(s, K[i]) == 0) return true;
    return false;
}

static void collect(const Expr* e, const Expr* x, const Expr** out, size_t* n, size_t cap) {
    if (!e) return;
    if (e->type == EXPR_SYMBOL) {
        if ((x && x->type == EXPR_SYMBOL && e->data.symbol.name == x->data.symbol.name) ||
            is_known_const(e->data.symbol.name)) return;
        for (size_t i = 0; i < *n && i < cap; i++)
            if (out[i]->data.symbol.name == e->data.symbol.name) return;
        if (*n < cap) out[*n] = e;
        (*n)++;
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    /* arguments only: a head (Log, Power, f) is not a parameter */
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        collect(e->data.function.args[i], x, out, n, cap);
}

size_t integrate_sample_collect_params(const Expr* e, const Expr* x,
                                       const Expr** out, size_t cap) {
    size_t n = 0;
    collect(e, x, out, &n, cap);
    return n;
}

/* Generic sample values: distinct non-integer rationals per parameter, at the
 * scales a parameter region usually has -- inside (0, 1), around 2-3, around
 * 20, around 50 and 1000, and the negatives -- so an interval assumption of
 * either sign or a lower bound finds one.  Columns are parameters. */
#define SAMPLE_NCOL 8
static const long SAMPLE_TABLE[][SAMPLE_NCOL][2] = {
    { {3,7},   {5,11},  {7,13},  {11,17}, {13,19}, {2,3},   {4,9},   {6,23}  },
    { {17,7},  {23,9},  {29,11}, {31,13}, {37,15}, {41,17}, {43,19}, {47,21} },
    { {-3,7},  {-5,11}, {-7,13}, {-11,17},{-13,19},{-2,3},  {-4,9},  {-6,23} },
    { {-17,7}, {-23,9}, {-29,11},{-31,13},{-37,15},{-41,17},{-43,19},{-47,21} },
    { {61,3},  {73,4},  {97,5},  {113,6}, {131,7}, {151,8}, {173,9}, {191,10} },
    { {-61,3}, {-73,4}, {-97,5}, {-113,6},{-131,7},{-151,8},{-173,9},{-191,10} },
    { {301,7}, {353,8}, {409,9}, {457,10},{503,11},{557,12},{601,13},{653,14} },
    { {7001,7},{8009,8},{9011,9},{10007,10},{11003,11},{12007,12},{13001,13},{14009,14} },
};
#define SAMPLE_NROW ((int)(sizeof(SAMPLE_TABLE) / sizeof(SAMPLE_TABLE[0])))

static Expr* table_point(const Expr* const* params, size_t n, int row) {
    Expr** rules = malloc(n * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) {
        long p = SAMPLE_TABLE[row][i][0], q = SAMPLE_TABLE[row][i][1];
        Expr* v = eval_take(mk_fn2("Rational", expr_new_integer((int64_t)p),
                                   expr_new_integer((int64_t)q)));
        rules[i] = mk_fn2("Rule", expr_copy((Expr*)params[i]), v);
    }
    Expr* l = expr_new_function(expr_new_symbol(SYM_List), rules, n);
    free(rules);
    return l;
}

/* Do the assumptions evaluate to True at the point?  Silent probe. */
static bool admissible(const Expr* as, const Expr* point) {
    if (!as) return true;
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    Expr* r = eval_take(mk_fn2("ReplaceAll", expr_copy((Expr*)as), expr_copy((Expr*)point)));
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    bool ok = r && r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_True;
    if (r) expr_free(r);
    return ok;
}

/* Every value of the instance is numeric and every parameter is bound. */
static Expr* instance_point(const Expr* inst, const Expr* const* params, size_t n) {
    if (!head_is(inst, SYM_List)) return NULL;
    Expr** rules = malloc(n * sizeof(Expr*));
    size_t got = 0;
    for (size_t i = 0; i < n; i++) {
        const Expr* val = NULL;
        for (size_t j = 0; j < inst->data.function.arg_count && !val; j++) {
            const Expr* r = inst->data.function.args[j];
            if (head_is(r, SYM_Rule) && r->data.function.arg_count == 2 &&
                expr_eq(r->data.function.args[0], (Expr*)params[i]))
                val = r->data.function.args[1];
        }
        if (!val) break;
        Expr* nq = eval_take(expr_new_function(expr_new_symbol(SYM_NumericQ),
                                               (Expr*[]){ expr_copy((Expr*)val) }, 1));
        bool num = nq && nq->type == EXPR_SYMBOL && nq->data.symbol.name == SYM_True;
        if (nq) expr_free(nq);
        if (!num) break;
        rules[got++] = mk_fn2("Rule", expr_copy((Expr*)params[i]), expr_copy((Expr*)val));
    }
    if (got < n) {
        for (size_t k = 0; k < got; k++) expr_free(rules[k]);
        free(rules);
        return NULL;
    }
    Expr* l = expr_new_function(expr_new_symbol(SYM_List), rules, n);
    free(rules);
    return l;
}

Expr* integrate_sample_region_point(const Expr* assumptions,
                                    const Expr* const* params, size_t n,
                                    int index) {
    if (index < 0) return NULL;
    if (n == 0)
        return index == 0 ? expr_new_function(expr_new_symbol(SYM_List), NULL, 0) : NULL;
    if (n > SAMPLE_NCOL) return NULL;
    int seen = 0;
    for (int row = 0; row < SAMPLE_NROW; row++) {
        Expr* pt = table_point(params, n, row);
        if (admissible(assumptions, pt)) {
            if (seen == index) return pt;
            seen++;
        }
        expr_free(pt);
    }
    if (!assumptions) return NULL;
    /* No (further) generic table point: ask FindInstance for index - seen + 1
     * points of the region.  An internal probe -- its diagnostics are neither
     * printed nor seen by an enclosing Check[]. */
    int want = index - seen + 1;
    Expr** vs = malloc(n * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) vs[i] = expr_copy((Expr*)params[i]);
    Expr* vl = expr_new_function(expr_new_symbol(SYM_List), vs, n);
    free(vs);
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    Expr* fi = eval_take(expr_new_function(expr_new_symbol(SYM_FindInstance),
        (Expr*[]){ expr_copy((Expr*)assumptions), vl, expr_new_symbol(SYM_Reals),
                   expr_new_integer(want) }, 4));
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    Expr* out = NULL;
    if (head_is(fi, SYM_List) && fi->data.function.arg_count >= (size_t)want) {
        out = instance_point(fi->data.function.args[want - 1], params, n);
        if (out && !admissible(assumptions, out)) { expr_free(out); out = NULL; }
    }
    if (fi) expr_free(fi);
    return out;
}

/* ---- the cross-check ---------------------------------------------------- */

static int to_double(const Expr* e, double* out) {   /* borrows e */
    Expr* n = eval_take(expr_new_function(expr_new_symbol(SYM_N),
                                          (Expr*[]){ expr_copy((Expr*)e) }, 1));
    int ok = 0;
    if (n && n->type == EXPR_REAL)         { *out = n->data.real; ok = 1; }
    else if (n && n->type == EXPR_INTEGER) { *out = (double)n->data.integer; ok = 1; }
    if (n) expr_free(n);
    return ok;
}

#define SAMPLE_CHECK_POINTS 2

bool integrate_sample_numeric_agrees(const Expr* f, const Expr* x, const Expr* a,
                                     const Expr* b, const Expr* val,
                                     const Expr* assumptions, double rtol) {
    const Expr* params[SAMPLE_NCOL + 1];
    const Expr* vparams[SAMPLE_NCOL + 1];
    size_t np = integrate_sample_collect_params(f, x, params, SAMPLE_NCOL + 1);
    size_t nv = integrate_sample_collect_params(val, x, vparams, SAMPLE_NCOL + 1);
    if (np > SAMPLE_NCOL || nv > SAMPLE_NCOL) return false;
    /* every parameter of the value must be one of the integrand's: a symbol
     * the integrand does not have (a stray internal variable) is never right */
    for (size_t i = 0; i < nv; i++) {
        bool found = false;
        for (size_t j = 0; j < np && !found; j++)
            found = vparams[i]->data.symbol.name == params[j]->data.symbol.name;
        if (!found) return false;
    }
    int agreed = 0;
    int npts = np ? SAMPLE_CHECK_POINTS : 1;
    for (int k = 0; k < npts; k++) {
        Expr* pt = integrate_sample_region_point(assumptions, params, np, k);
        if (!pt) break;
        Expr* vn = eval_take(mk_fn2("ReplaceAll", expr_copy((Expr*)val), expr_copy(pt)));
        Expr* fn = eval_take(mk_fn2("ReplaceAll", expr_copy((Expr*)f), pt));   /* pt consumed */
        double vd = 0.0, nd = 0.0;
        int vok = vn ? to_double(vn, &vd) : 0;
        if (vn) expr_free(vn);
        if (!vok || !fn) { if (fn) expr_free(fn); continue; }
        /* an internal probe: silent, and invisible to an enclosing Check[] */
        double nim = 0.0;
        int nok = integrate_nintegrate_probe(fn, x, a, b, &nd, &nim) && nim == 0.0;
        expr_free(fn);
        if (!nok || !isfinite(nd) || !isfinite(vd)) continue;
        if (fabs(vd - nd) > rtol * (1.0 + fabs(vd))) return false;   /* disagreement */
        agreed++;
    }
    return agreed > 0;
}

/* ---- the shared numeric probe ------------------------------------------ */

static bool sample_depends_on(const Expr* e, const Expr* x) {
    if (expr_eq((Expr*)e, (Expr*)x)) return true;
    if (e->type != EXPR_FUNCTION) return false;
    if (sample_depends_on(e->data.function.head, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (sample_depends_on(e->data.function.args[i], x)) return true;
    return false;
}

bool integrate_has_undefined_function(const Expr* e, const Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    /* An x-free subtree is a constant w.r.t. the integration: every definite
     * method folds it into an opaque coefficient, so an undefined head buried
     * in it (a parameter List {a, b}, an opaque constant g[a]) obstructs
     * nothing.  Only an x-DEPENDENT arbitrary function counts. */
    if (!sample_depends_on(e, x)) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL) {
        if (h->data.symbol.name == SYM_Derivative) return true;
        SymbolDef* d = symtab_lookup(h->data.symbol.name);
        if (!d || (!d->builtin_func && !d->down_values)) return true;
    } else if (integrate_has_undefined_function(h, x)) {
        return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (integrate_has_undefined_function(e->data.function.args[i], x)) return true;
    return false;
}

/* A numeric leaf as a double, without evaluation. */
static bool probe_leaf_double(const Expr* e, double* out) {
#ifdef USE_MPFR
    if (e && e->type == EXPR_MPFR) {
        *out = mpfr_get_d(e->data.mpfr, MPFR_RNDN);
        return true;
    }
#endif
    return numeric_machine_value(e, out);
}

static bool nintegrate_probe_impl(const Expr* f, const Expr* x, const Expr* a,
                                  const Expr* b, Expr* const* mids, size_t nmid,
                                  double* re, double* im, bool require_clean);

bool integrate_nintegrate_probe(const Expr* f, const Expr* x, const Expr* a,
                                const Expr* b, double* re, double* im) {
    return nintegrate_probe_impl(f, x, a, b, NULL, 0, re, im, false);
}

bool integrate_nintegrate_probe_split(const Expr* f, const Expr* x, const Expr* a,
                                      const Expr* b, Expr* const* mids, size_t nmid,
                                      double* re, double* im) {
    return nintegrate_probe_impl(f, x, a, b, mids, nmid, re, im, false);
}

bool integrate_nintegrate_probe_clean(const Expr* f, const Expr* x, const Expr* a,
                                      const Expr* b, double* re, double* im) {
    return nintegrate_probe_impl(f, x, a, b, NULL, 0, re, im, true);
}

static bool nintegrate_probe_impl(const Expr* f, const Expr* x, const Expr* a,
                                  const Expr* b, Expr* const* mids, size_t nmid,
                                  double* re, double* im, bool require_clean) {
    if (!f || !x || !a || !b) return false;
    if (integrate_has_undefined_function(f, x)) return false;
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    /* The internal-probe mute silences NIntegrate's convergence verdicts at
     * the source (ni_warn gates on it), so they would never be counted.  A
     * clean probe instead lifts the mute for the quadrature and relies on the
     * Quiet depth (no print) and the fired-count restore below (invisible to
     * Check[]); the mute is a TimeConstrained unwind counter, so a timeout
     * inside restores it. */
    int saved_mute = g_arith_warnings_muted;
    if (require_clean) g_arith_warnings_muted = 0;
    else arith_warnings_mute_push();
    /* {x, a, mids..., b} */
    Expr** sv = malloc((nmid + 3) * sizeof(Expr*));
    size_t ns = 0;
    sv[ns++] = expr_copy((Expr*)x);
    sv[ns++] = expr_copy((Expr*)a);
    for (size_t i = 0; i < nmid; i++) sv[ns++] = expr_copy(mids[i]);
    sv[ns++] = expr_copy((Expr*)b);
    Expr* spec = expr_new_function(expr_new_symbol(SYM_List), sv, ns);
    free(sv);
    Expr* ni = eval_take(mk_fn2("NIntegrate", expr_copy((Expr*)f), spec));
    /* a quadrature that warned (ncvb, slwcon, eincr: a divergent or
     * unresolved integral) is not evidence of a value */
    bool warned = mth_msg_fired_count() != fired;
    g_arith_warnings_muted = saved_mute;
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    if (!ni) return false;
    if (require_clean && warned) { expr_free(ni); return false; }
    double r = 0.0, i = 0.0;
    Expr* rp = NULL; Expr* ip = NULL;
    bool ok;
    if (is_complex(ni, &rp, &ip))
        ok = probe_leaf_double(rp, &r) && probe_leaf_double(ip, &i);
    else
        ok = probe_leaf_double(ni, &r);
    expr_free(ni);
    if (!ok || !isfinite(r) || !isfinite(i)) return false;
    *re = r; *im = i;
    return true;
}

/* ---- an integrand that is zero on part of its domain ------------------- */

/* The binary exponent of a numeric leaf (LONG_MIN for zero): magnitudes are
 * compared by exponent, since a double underflows on E^(-E^9). */
static bool leaf_exponent(const Expr* e, long* out) {
#ifdef USE_MPFR
    if (e && e->type == EXPR_MPFR) {
        if (mpfr_nan_p(e->data.mpfr) || mpfr_inf_p(e->data.mpfr)) return false;
        *out = mpfr_zero_p(e->data.mpfr) ? LONG_MIN : (long)mpfr_get_exp(e->data.mpfr);
        return true;
    }
#endif
    double d;
    if (!numeric_machine_value(e, &d) || !isfinite(d)) return false;
    int k = 0;
    if (d != 0.0) frexp(d, &k);
    *out = d == 0.0 ? LONG_MIN : (long)k;
    return true;
}

/* The exponent of N[value, digits]; false when it is not a finite number. */
static bool value_exponent(const Expr* value, int digits, long* out) {
    Expr* v = eval_take(mk_fn2("N", expr_copy((Expr*)value), expr_new_integer(digits)));
    Expr* rp = NULL; Expr* ip = NULL;
    long r, i;
    bool ok;
    if (v && is_complex(v, &rp, &ip)) {
        ok = leaf_exponent(rp, &r) && leaf_exponent(ip, &i);
        if (ok) *out = r > i ? r : i;
    } else {
        ok = v && leaf_exponent(v, out);
    }
    if (v) expr_free(v);
    return ok;
}

/* A power in the numeric value e whose exponent is beyond 2^28, or has no
 * value: b^exponent may leave MPFR's range, and N[E^(-10^9), n] is then 0. */
static bool may_underflow(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2) {
        long k;
        if (!value_exponent(e->data.function.args[1], 30, &k) || k > 28) return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (may_underflow(e->data.function.args[i])) return true;
    return false;
}

/* f at x = re + im I (rationals p/q): 1 zero, 0 nonzero, -1 no number.  Zero
 * when N at 60 digits gives 0, or a value that shrank with the precision by
 * more than 60 bits from its 30-digit value (rounding noise), and no power in
 * the value can have underflowed. */
static int zero_at(const Expr* f, const Expr* x, int64_t p, int64_t q, int64_t ip, int64_t iq) {
    Expr* pt = mk_fn2("Rational", expr_new_integer(p), expr_new_integer(q));
    if (ip != 0)
        pt = mk_fn2("Complex", pt, mk_fn2("Rational", expr_new_integer(ip), expr_new_integer(iq)));
    Expr* v = eval_take(mk_fn2("ReplaceAll", expr_copy((Expr*)f),
                               mk_fn2("Rule", expr_copy((Expr*)x), pt)));
    long lo, hi;
    int r = -1;
    if (v && value_exponent(v, 30, &lo)) {
        if (lo != LONG_MIN && lo > -60) r = 0;            /* plainly nonzero */
        else if (value_exponent(v, 60, &hi))
            r = hi == LONG_MIN || (lo != LONG_MIN && hi < lo - 60);
        if (r == 1 && may_underflow(v)) r = -1;
    }
    if (v) expr_free(v);
    return r;
}

bool integrate_vanishes_on_region(const Expr* f, const Expr* x) {
    /* x = p/q + (ip/iq) I: the real line on both sides of 0 at several scales,
     * then points off it, some with a large imaginary part (Log[E^x] - x) */
    static const int PTS[][4] = {
        { 5, 13, 0, 1 }, { 19, 11, 0, 1 }, { 47, 9, 0, 1 }, { 211, 7, 0, 1 },
        { -4, 11, 0, 1 }, { -17, 12, 0, 1 }, { -37, 9, 0, 1 }, { -197, 9, 0, 1 },
        { 7, 5, 11, 9 }, { 7, 5, -11, 9 }, { -8, 5, 13, 11 }, { -8, 5, -13, 11 },
        { 3, 10, 29, 4 }, { 3, 10, -29, 4 }, { -2, 9, 47, 4 }, { -2, 9, -47, 4 },
        { -5, 1, 2, 9 }, { -5, 1, -2, 9 }
    };
    const Expr* params[SAMPLE_NCOL + 1];
    size_t np = integrate_sample_collect_params(f, x, params, SAMPLE_NCOL + 1);
    if (np > SAMPLE_NCOL) return false;
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    arith_warnings_mute_push();
    bool found = false;
    /* rows 0-3 of the table: small and larger values of both signs */
    for (int row = 0; row < (np ? 4 : 1) && !found; row++) {
        Expr* g = expr_copy((Expr*)f);
        if (np) g = eval_take(mk_fn2("ReplaceAll", g, table_point(params, np, row)));
        for (size_t k = 0; g && k < sizeof(PTS) / sizeof(PTS[0]) && !found; k++) {
            int64_t p = PTS[k][0], q = PTS[k][1], ip = PTS[k][2], iq = PTS[k][3];
            /* the point and its neighbours at distance 1/(1000 q), 1/(700 q) */
            found = zero_at(g, x, p, q, ip, iq) == 1
                 && zero_at(g, x, 1000 * p + 1, 1000 * q, ip, iq) == 1
                 && zero_at(g, x, 700 * p - 1, 700 * q, ip, iq) == 1;
        }
        if (g) expr_free(g);
    }
    arith_warnings_mute_pop();
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    return found;
}
