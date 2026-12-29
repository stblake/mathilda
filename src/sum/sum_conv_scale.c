/*
 * sum_conv_scale.c -- read a series term onto the asymptotic scale of
 * sum_conv.h, with EXACT (possibly parametric) coefficients.
 *
 *   t(k) ~ C exp(sum_e c_e k^e) (k!)^F G^k k^A Log[k]^B Log[Log[k]]^E
 *
 * Two readers:
 *
 *   sum_scale_read          the growth reader: products and powers of
 *                           polynomials, k^alpha (alpha symbolic), Log of a
 *                           growing factor, c^(P(k)) and Exp[P(k)] with P a
 *                           generalised polynomial in k and Log[k],
 *                           Factorial / Gamma / Pochhammer / Binomial of linear
 *                           arguments (Stirling), k^(a k + b), small-argument
 *                           functions H(u) ~ u (Sin, Tan, ArcTan, Log[1 + u],
 *                           ...), Cos[u] -> 1, and a table of special
 *                           functions with known leading behaviour
 *                           (HarmonicNumber, PolyGamma, Zeta, Fibonacci,
 *                           LucasL, Prime, ArcTan / ArcCot at Infinity).
 *                           A sum keeps its strictly dominant term when every
 *                           term is eventually of one sign; a tie is resolved
 *                           by Series at Infinity.
 *
 *   sum_scale_hypergeometric  the exact term ratio r = P/Q (sum_term_ratio):
 *                           r = G k^F (1 + a/k + O(1/k^2)) with
 *                           F = deg P - deg Q, G = lc P / lc Q and
 *                           a = P_(p-1)/lc P - Q_(q-1)/lc Q, whence
 *                           t ~ C (k!)^F G^k k^(a - F) (compare the ratio
 *                           (k+1)^F (1 + 1/k)^alpha of the model).
 *
 * F is the coefficient of k Log[k] in the exponent (so k! has F = 1, G = 1/E,
 * A = 1/2 by Stirling).
 *
 * Stirling: Log Gamma(a k + b) = a k Log k + (a Log a - a) k
 * + (b - 1/2) Log k + O(1), so Gamma(a k + b) contributes F += a,
 * G *= a^a E^-a, A += b - 1/2 (a > 0).
 *
 * A leading coefficient in the parameters that is not provably nonzero is
 * never assumed nonzero (the specialisation trap: 1/(k + p k^2) converges
 * only for p != 0).  The reader hands it back through *split and the engine
 * decides both branches.
 */

#include "sum_conv.h"
#include "sum_internal.h"
#include "sym_names.h"
#include "eval.h"
#include "expr.h"
#include <stdlib.h>
#include <string.h>

/* ------------------------------------------------------------------ */
/*  Small builders                                                      */
/* ------------------------------------------------------------------ */

static Expr* cp(const Expr* e) { return expr_copy((Expr*)e); }
static Expr* mi(int64_t v) { return expr_new_integer(v); }
static Expr* fn(const char* h, Expr** a, size_t n) {
    return expr_new_function(expr_new_symbol(h), a, n);
}
static Expr* fn1(const char* h, Expr* a) { return fn(h, (Expr*[]){ a }, 1); }
static Expr* fn2(const char* h, Expr* a, Expr* b) { return fn(h, (Expr*[]){ a, b }, 2); }
static Expr* ev(Expr* call) { Expr* r = evaluate(call); expr_free(call); return r; }
static Expr* add(Expr* a, Expr* b) { return ev(fn2("Plus", a, b)); }
static Expr* mul(Expr* a, Expr* b) { return ev(fn2("Times", a, b)); }
static Expr* pw(Expr* a, Expr* b) { return ev(fn2("Power", a, b)); }

static bool hd(const Expr* e, const char* h) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head &&
           e->data.function.head->type == EXPR_SYMBOL &&
           strcmp(e->data.function.head->data.symbol.name, h) == 0;
}
static size_t argc(const Expr* e) { return e->data.function.arg_count; }
static Expr* arg(const Expr* e, size_t i) { return e->data.function.args[i]; }
static bool is_sym(const Expr* e, const char* s) {
    return e && e->type == EXPR_SYMBOL && strcmp(e->data.symbol.name, s) == 0;
}
static bool is_int(const Expr* e, int64_t v) {
    return e && e->type == EXPR_INTEGER && e->data.integer == v;
}
static bool truthy(Expr* r) { bool t = is_sym(r, "True"); if (r) expr_free(r); return t; }

/* Exact numeric (no machine real) that is real: integers, rationals,
 * numeric constants like Pi or Log[2]. */
static bool numeric_q(const Expr* e) { return truthy(ev(fn1("NumericQ", cp(e)))); }

/* Evaluated sign test under the assumptions: does pred hold provably? */
static bool proves(Expr* pred, Expr* as) {      /* consumes pred */
    Expr* r = ev(pred);
    if (is_sym(r, "True")) { expr_free(r); return true; }
    if (is_sym(r, "False") || !as) { expr_free(r); return false; }
    return truthy(ev(fn2("Refine", r, cp(as))));
}

static bool nonzero(Expr* c, Expr* as) { return proves(fn2("Unequal", cp(c), mi(0)), as); }

/* A real number > 0, provably. */
static bool positive(Expr* c, Expr* as) { return proves(fn2("Greater", cp(c), mi(0)), as); }

/* ------------------------------------------------------------------ */
/*  The record                                                          */
/* ------------------------------------------------------------------ */

void sum_scale_init(SumScale* s) {
    memset(s, 0, sizeof *s);
    s->F = mi(0); s->G = mi(1); s->A = mi(0); s->B = mi(0); s->E = mi(0);
}

void sum_scale_clear(SumScale* s) {
    for (int i = 0; i < s->npw; i++) { expr_free(s->pe[i]); expr_free(s->pc[i]); }
    expr_free(s->F); expr_free(s->G); expr_free(s->A); expr_free(s->B); expr_free(s->E);
    memset(s, 0, sizeof *s);
}

/* c k^e added to the exponent (e > 0, e != 1; both consumed). */
static bool add_pw(SumScale* s, Expr* e, Expr* c) {
    for (int i = 0; i < s->npw; i++) {
        Expr* same = ev(fn2("SameQ", cp(s->pe[i]), cp(e)));
        if (truthy(same)) { expr_free(e); s->pc[i] = add(s->pc[i], c); return true; }
    }
    if (s->npw >= SUM_SCALE_MAXPW) { expr_free(e); expr_free(c); return false; }
    s->pe[s->npw] = e; s->pc[s->npw] = c; s->npw++;
    return true;
}

static bool scale_add(SumScale* d, const SumScale* s) {
    d->F = add(d->F, cp(s->F));
    d->G = mul(d->G, cp(s->G));
    d->A = add(d->A, cp(s->A));
    d->B = add(d->B, cp(s->B));
    d->E = add(d->E, cp(s->E));
    d->rough |= s->rough;
    d->zero |= s->zero;
    for (int i = 0; i < s->npw; i++)
        if (!add_pw(d, cp(s->pe[i]), cp(s->pc[i]))) return false;
    return true;
}

/* Every exponent multiplied by x (consumed): the record of t^x for a t that is
 * eventually positive up to a constant phase (checked by the caller). */
static void scale_mul(SumScale* s, Expr* x) {
    s->F = mul(s->F, cp(x));
    s->A = mul(s->A, cp(x));
    s->B = mul(s->B, cp(x));
    s->E = mul(s->E, cp(x));
    s->G = pw(s->G, cp(x));
    for (int i = 0; i < s->npw; i++) s->pc[i] = mul(s->pc[i], cp(x));
    expr_free(x);
}


/* ------------------------------------------------------------------ */
/*  Polynomial helpers                                                  */
/* ------------------------------------------------------------------ */

static bool polyq(Expr* e, Expr* k) { return truthy(ev(fn2("PolynomialQ", cp(e), cp(k)))); }

static int64_t degree(Expr* p, Expr* k) {
    Expr* d = ev(fn2("Exponent", cp(p), cp(k)));
    int64_t v = (d && d->type == EXPR_INTEGER) ? d->data.integer : -1;
    if (d) expr_free(d);
    return v;
}

static Expr* coeff(Expr* p, Expr* k, int64_t j) {
    if (j < 0) return mi(0);
    Expr* ex = ev(fn1("Expand", cp(p)));
    return ev(fn(("Coefficient"), (Expr*[]){ ex, cp(k), mi(j) }, 3));
}

/* a k + b with a, b free of k. */
static bool linear(Expr* e, Expr* k, Expr** a, Expr** b) {
    if (!polyq(e, k) || degree(e, k) != 1) return false;
    *a = coeff(e, k, 1);
    *b = coeff(e, k, 0);
    return true;
}

/* A positive exact number a (rational or numeric): for Stirling. */
static bool pos_number(Expr* a) {
    if (!numeric_q(a)) return false;
    return truthy(ev(fn2("Greater", cp(a), mi(0))));
}

/* ------------------------------------------------------------------ */
/*  The growth reader                                                   */
/* ------------------------------------------------------------------ */

typedef struct {
    Expr* k;
    Expr* as;
    Expr** split;
    int   depth;
} Rd;

static bool rd(Expr* e, Rd* r, SumScale* s);

static void want_split(Rd* r, Expr* c) {
    if (r->split && !*r->split) *r->split = cp(c);
}

/* Is the factor e eventually positive real up to a constant phase that cannot
 * flip (so that a non-integer power of it reads as the power of its record)? */
static bool pos_base(Expr* e, Rd* r) {
    Expr* k = r->k;
    if (sum_free_of(e, k)) return true;
    if (e->type == EXPR_SYMBOL) return true;              /* k itself */
    if (polyq(e, k)) {
        int64_t d = degree(e, k);
        if (d < 1) return false;
        Expr* lc = coeff(e, k, d);
        bool ok = positive(lc, r->as);
        if (!ok && numeric_q(lc)) {
            /* a non-real leading coefficient keeps the argument away from
             * the cut on the negative axis */
            Expr* im = ev(fn1("Im", cp(lc)));
            ok = !is_int(im, 0) && numeric_q(im);
            expr_free(im);
        }
        expr_free(lc);
        return ok;
    }
    if (hd(e, "Times")) {
        for (size_t i = 0; i < argc(e); i++)
            if (!pos_base(arg(e, i), r)) return false;
        return true;
    }
    if (hd(e, "Power") && argc(e) == 2 && sum_free_of(arg(e, 1), k)) {
        Expr* im = ev(fn1("Im", cp(arg(e, 1))));
        bool real = is_int(im, 0);
        expr_free(im);
        return real && pos_base(arg(e, 0), r);
    }
    if (hd(e, "Log") && argc(e) == 1) return pos_base(arg(e, 0), r);
    if ((hd(e, "Factorial") || hd(e, "Gamma") || hd(e, "HarmonicNumber") ||
         hd(e, "Prime") || hd(e, "Fibonacci") || hd(e, "LucasL")) && argc(e) == 1)
        return true;
    return false;
}

/* Parse an exponent P(k) of a base c (Log[c] = L, owned by the caller):
 * c^P = exp(L P).  P is expanded; each term is (k-free coefficient) times 1,
 * k, k^e, Log[k] or k Log[k].  Terms of negative order tend to 0 and only
 * multiply the term by 1 + o(1). */
/* Log[k^c] -> c Log[k] (k > 0): Series at Infinity writes Log[k] as
 * -Log[1/k].  A new expression. */
static Expr* log_power_expand(Expr* e, Expr* k) {
    if (!e || e->type != EXPR_FUNCTION) return e ? cp(e) : NULL;
    if (hd(e, "Log") && argc(e) == 1 && hd(arg(e, 0), "Power") && argc(arg(e, 0)) == 2 &&
        expr_eq(arg(arg(e, 0), 0), k) && sum_free_of(arg(arg(e, 0), 1), k))
        return fn2("Times", cp(arg(arg(e, 0), 1)), fn1("Log", cp(k)));
    size_t n = argc(e);
    Expr** a = malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = log_power_expand(arg(e, i), k);
    Expr* r = expr_new_function(cp(e->data.function.head), a, n);
    free(a);
    return r;
}

static bool rd_exponent(Expr* P, Expr* base, Rd* r, SumScale* s) {
    Expr* k = r->k;
    Expr* ex = ev(fn1("Expand", log_power_expand(P, k)));
    size_t nt = hd(ex, "Plus") ? argc(ex) : 1;
    bool ok = true;
    for (size_t i = 0; i < nt && ok; i++) {
        Expr* t = hd(ex, "Plus") ? arg(ex, i) : ex;
        if (sum_free_of(t, k)) continue;
        /* split t into coefficient and monomial */
        Expr* coef = mi(1);
        Expr* mono = NULL;
        size_t nf = hd(t, "Times") ? argc(t) : 1;
        for (size_t j = 0; j < nf; j++) {
            Expr* f = hd(t, "Times") ? arg(t, j) : t;
            if (sum_free_of(f, k)) { coef = mul(coef, cp(f)); continue; }
            mono = mono ? mul(mono, cp(f)) : cp(f);
        }
        /* classify the monomial k^e Log[k]^j */
        Expr* e = mi(0);
        Expr* jj = mi(0);
        bool okm = mono != NULL;
        size_t nm = hd(mono, "Times") ? argc(mono) : 1;
        for (size_t q = 0; q < nm && okm; q++) {
            Expr* g = hd(mono, "Times") ? arg(mono, q) : mono;
            Expr* gb = g; Expr* ge = NULL;
            if (hd(g, "Power") && argc(g) == 2 && numeric_q(arg(g, 1))) { gb = arg(g, 0); ge = arg(g, 1); }
            if (gb->type == EXPR_SYMBOL && expr_eq(gb, k))
                e = add(e, ge ? cp(ge) : mi(1));
            else if (hd(gb, "Log") && argc(gb) == 1 && expr_eq(arg(gb, 0), k))
                jj = add(jj, ge ? cp(ge) : mi(1));
            else okm = false;
        }
        expr_free(mono);
        if (!okm) { expr_free(coef); expr_free(e); expr_free(jj); ok = false; break; }
        bool lg = false;
        if (truthy(ev(fn2("Less", cp(e), mi(0)))) ||
            (is_int(e, 0) && truthy(ev(fn2("Less", cp(jj), mi(0)))))) {
            /* tends to 0: only a factor 1 + o(1) */
            expr_free(coef); expr_free(e); expr_free(jj);
            continue;
        }
        if (is_int(jj, 1)) lg = true;
        else if (!is_int(jj, 0)) { expr_free(coef); expr_free(e); expr_free(jj); ok = false; break; }
        expr_free(jj);
        bool neg = truthy(ev(fn2("Less", cp(e), mi(0))));
        if (neg) { expr_free(coef); expr_free(e); continue; }   /* -> 0 */
        if (is_int(e, 1) && !lg) {
            /* the k level: G *= c^coef, exactly at the integers */
            s->G = mul(s->G, pw(cp(base), coef));
            expr_free(e);
            continue;
        }
        /* c^(coef m) contributes coef Log[c] to that level */
        Expr* cl = is_sym(base, "E") ? coef : mul(coef, fn1("Log", cp(base)));
        if (lg && is_int(e, 0))      { s->A = add(s->A, cl); expr_free(e); }
        else if (lg && is_int(e, 1)) { s->F = add(s->F, cl); expr_free(e); }
        else if (lg)                 { expr_free(cl); expr_free(e); ok = false; }
        else if (!add_pw(s, e, cl))  ok = false;
    }
    expr_free(ex);
    return ok;
}

/* Gamma(x) with x = a k + b (a > 0 exact): Stirling. */
static bool rd_gamma(Expr* x, Rd* r, SumScale* s) {
    Expr *a = NULL, *b = NULL;
    if (!linear(x, r->k, &a, &b)) return false;
    if (!pos_number(a)) { expr_free(a); expr_free(b); return false; }
    s->F = add(s->F, cp(a));
    /* G *= a^a E^-a */
    s->G = mul(s->G, mul(pw(cp(a), cp(a)), pw(expr_new_symbol("E"), mul(mi(-1), cp(a)))));
    s->A = add(s->A, b);                     /* + b; the -1/2 in rd_gamma_signed */
    expr_free(a);
    return true;
}

static bool rd_gamma_signed(Expr* x, Rd* r, SumScale* s, int sign) {
    SumScale g;
    sum_scale_init(&g);
    bool ok = rd_gamma(x, r, &g);
    if (ok) {
        /* the A of Gamma[a k + b] is b - 1/2 */
        g.A = add(g.A, ev(fn2("Rational", mi(-1), mi(2))));
        if (sign < 0) scale_mul(&g, mi(-1));
        ok = scale_add(s, &g);
    }
    sum_scale_clear(&g);
    return ok;
}

/* The real parts of the levels of a record, in decreasing order of growth
 * (owned, evaluated; Log[Abs[G]] at the k level).  Returns the count. */
static int level_re_parts(const SumScale* s, Expr** out) {
    int n = 0;
    Expr* one = mi(1);
    for (int i = 0; i < s->npw; i++)
        if (truthy(ev(fn2("Greater", cp(s->pe[i]), cp(one))))) out[n++] = ev(fn1("Re", cp(s->pc[i])));
    out[n++] = ev(fn1("Re", cp(s->F)));
    out[n++] = ev(fn1("Log", ev(fn1("Abs", cp(s->G)))));
    for (int i = 0; i < s->npw; i++)
        if (truthy(ev(fn2("Less", cp(s->pe[i]), cp(one))))) out[n++] = ev(fn1("Re", cp(s->pc[i])));
    out[n++] = ev(fn1("Re", cp(s->A)));
    out[n++] = ev(fn1("Re", cp(s->B)));
    out[n++] = ev(fn1("Re", cp(s->E)));
    expr_free(one);
    return n;
}

/* -1: the modulus provably tends to 0; +1: provably to Infinity; 0: tends to
 * a nonzero constant (every level 0); 2: undecided. */
static int decay_verdict(const SumScale* s, Expr* as) {
    Expr* parts[SUM_SCALE_MAXPW + 6];
    int np = level_re_parts(s, parts);
    int v = 0;
    for (int i = 0; i < np && v == 0; i++) {
        if (is_int(parts[i], 0)) continue;
        if (proves(fn2("Less", cp(parts[i]), mi(0)), as)) v = -1;
        else if (proves(fn2("Greater", cp(parts[i]), mi(0)), as)) v = 1;
        else v = 2;
    }
    for (int i = 0; i < np; i++) expr_free(parts[i]);
    return v;
}

/* The record of u, required to tend to 0 (provably). */
static bool rd_small(Expr* u, Rd* r, SumScale* s) {
    SumScale su;
    sum_scale_init(&su);
    bool ok = rd(u, r, &su) && !su.zero && decay_verdict(&su, r->as) == -1 &&
              scale_add(s, &su);
    sum_scale_clear(&su);
    return ok;
}

/* Does u grow without bound (provably, real positive A > 0 at least)? */
static bool grows_real(Expr* u, Rd* r) {
    SumScale su;
    sum_scale_init(&su);
    bool ok = rd(u, r, &su) && su.npw == 0 && is_int(su.F, 0) && is_int(su.G, 1) &&
              numeric_q(su.A) && truthy(ev(fn2("Greater", cp(su.A), mi(0))));
    sum_scale_clear(&su);
    return ok;
}

/* Log[x]: Log[1 + u] ~ u for u -> 0; Log x ~ A Log k for x ~ k^A (A real
 * nonzero); ~ B Log Log k for x ~ Log[k]^B; ~ k Log G for G > 1 real; ~
 * F k Log k for factorial growth. */
static bool rd_log(Expr* x, Rd* r, SumScale* s) {
    if (hd(x, "Plus") && argc(x) >= 2 && is_int(arg(x, 0), 1)) {
        size_t m = argc(x) - 1;
        Expr** a = malloc(sizeof(Expr*) * m);
        for (size_t i = 0; i < m; i++) a[i] = cp(arg(x, i + 1));
        Expr* u = m == 1 ? (a[0]) : fn("Plus", a, m);
        if (m == 1) { /* adopted */ }
        free(a);
        bool ok = rd_small(u, r, s);
        expr_free(u);
        if (ok) return true;
    }
    SumScale sx;
    sum_scale_init(&sx);
    bool ok = rd(x, r, &sx) && !sx.zero && sx.npw == 0;
    if (ok && is_int(sx.F, 0) && is_int(sx.G, 1) && is_int(sx.A, 0) && is_int(sx.B, 0) &&
        is_int(sx.E, 0)) {
        /* x tends to a constant: Log x ~ x - 1 when it is 1 */
        sum_scale_clear(&sx);
        Expr* rule = fn2("Rule", cp(r->k), expr_new_symbol("Infinity"));
        Expr* L = ev(fn1("Quiet", fn("Internal`CPUTimeConstrained",
                    (Expr*[]){ fn2("Limit", cp(x), rule), mi(2), expr_new_symbol("$Failed") }, 3)));
        bool one = is_int(L, 1);
        if (L) expr_free(L);
        if (!one) return false;
        Expr* u = ev(fn1("Together", fn2("Plus", cp(x), mi(-1))));
        bool okk = rd_small(u, r, s);
        expr_free(u);
        return okk;
    }
    if (ok) {
        if (!is_int(sx.F, 0)) {
            ok = numeric_q(sx.F) && truthy(ev(fn2("Greater", cp(sx.F), mi(0))));
            if (ok) { s->A = add(s->A, mi(1)); s->B = add(s->B, mi(1)); }
        } else if (!is_int(sx.G, 1)) {
            ok = numeric_q(sx.G) && truthy(ev(fn2("Greater", cp(sx.G), mi(1))));
            if (ok) s->A = add(s->A, mi(1));
        } else if (!is_int(sx.A, 0)) {
            ok = numeric_q(sx.A) && truthy(ev(fn2("Element", cp(sx.A), expr_new_symbol("Reals"))));
            if (ok) s->B = add(s->B, mi(1));
        } else if (!is_int(sx.B, 0)) {
            ok = numeric_q(sx.B) && truthy(ev(fn2("Element", cp(sx.B), expr_new_symbol("Reals"))));
            if (ok) s->E = add(s->E, mi(1));
        } else ok = false;
    }
    sum_scale_clear(&sx);
    return ok;
}

/* A sum of terms: the strictly dominant term, when every term is eventually
 * of one sign (numeric real record with a positive base): then nothing can
 * cancel the dominant term.  Compared level by level on numeric values. */
/* The assumptions of the reading in progress (sum_scale_read sets it), so
 * that dominance between parametric terms can be decided under them
 * (n^a - n^b under a > b > 0 is dominated by n^a). */
static Expr* g_rd_as = NULL;

static int cmp_num(Expr* a, Expr* b) {
    if (truthy(ev(fn2("Greater", cp(a), cp(b))))) return 1;
    if (truthy(ev(fn2("Less", cp(a), cp(b))))) return -1;
    if (truthy(ev(fn2("Equal", cp(a), cp(b))))) return 0;
    if (g_rd_as) {
        if (proves(fn2("Greater", cp(a), cp(b)), g_rd_as)) return 1;
        if (proves(fn2("Less", cp(a), cp(b)), g_rd_as)) return -1;
        if (proves(fn2("Equal", cp(a), cp(b)), g_rd_as)) return 0;
    }
    return 2;                                   /* undecided */
}

static bool real_under_rd(Expr* x) {
    if (numeric_q(x)) return truthy(ev(fn2("Element", cp(x), expr_new_symbol("Reals"))));
    return g_rd_as && proves(fn2("Element", cp(x), expr_new_symbol("Reals")), g_rd_as);
}

static bool real_numeric_record(const SumScale* s) {
    if (!numeric_q(s->F) || !numeric_q(s->A) || !numeric_q(s->B) || !numeric_q(s->E)) {
        /* parametric exponents real under the assumptions, a positive base */
        if (!g_rd_as) return false;
        Expr* lv[4] = { s->F, s->A, s->B, s->E };
        for (int i = 0; i < 4; i++) if (!real_under_rd(lv[i])) return false;
        if (!(pos_number(s->G) || proves(fn2("Greater", cp(s->G), mi(0)), g_rd_as))) return false;
        for (int i = 0; i < s->npw; i++) if (!real_under_rd(s->pc[i])) return false;
        return true;
    }
    if (!pos_number(s->G)) return false;
    for (int i = 0; i < s->npw; i++)
        if (!numeric_q(s->pc[i])) return false;
    Expr* lst = fn("List", (Expr*[]){ cp(s->F), cp(s->A), cp(s->B), cp(s->E) }, 4);
    bool real = truthy(ev(fn2("Element", lst, expr_new_symbol("Reals"))));
    for (int i = 0; i < s->npw && real; i++)
        real = truthy(ev(fn2("Element", cp(s->pc[i]), expr_new_symbol("Reals"))));
    return real;
}

/* coefficient of level k^e in s (0 when absent; borrowed or new int) */
static Expr* pw_coeff(const SumScale* s, Expr* e) {
    for (int i = 0; i < s->npw; i++)
        if (expr_eq(s->pe[i], e)) return cp(s->pc[i]);
    return mi(0);
}

static int scale_cmp(const SumScale* x, const SumScale* y) {
    /* all exponents of either, sorted descending, interleaving F (k Log k,
     * between e > 1 and e = 1) and G (e = 1) */
    Expr* es[2 * SUM_SCALE_MAXPW]; int ne = 0;
    for (int i = 0; i < x->npw; i++) es[ne++] = x->pe[i];
    for (int i = 0; i < y->npw; i++) {
        bool dup = false;
        for (int j = 0; j < ne; j++) if (expr_eq(es[j], y->pe[i])) dup = true;
        if (!dup) es[ne++] = y->pe[i];
    }
    /* insertion sort descending */
    for (int i = 1; i < ne; i++)
        for (int j = i; j > 0 && cmp_num(es[j], es[j - 1]) == 1; j--) {
            Expr* t = es[j]; es[j] = es[j - 1]; es[j - 1] = t;
        }
    int c = 0;
    int i = 0;
    Expr* one = mi(1);
    for (; i < ne && c == 0 && cmp_num(es[i], one) == 1; i++) {
        Expr* a = pw_coeff(x, es[i]); Expr* b = pw_coeff(y, es[i]);
        c = cmp_num(a, b); expr_free(a); expr_free(b);
    }
    if (c == 0) c = cmp_num(x->F, y->F);
    if (c == 0) {
        Expr* a = ev(fn1("Log", cp(x->G))); Expr* b = ev(fn1("Log", cp(y->G)));
        c = cmp_num(a, b); expr_free(a); expr_free(b);
    }
    for (; i < ne && c == 0; i++) {
        Expr* a = pw_coeff(x, es[i]); Expr* b = pw_coeff(y, es[i]);
        c = cmp_num(a, b); expr_free(a); expr_free(b);
    }
    if (c == 0) c = cmp_num(x->A, y->A);
    if (c == 0) c = cmp_num(x->B, y->B);
    if (c == 0) c = cmp_num(x->E, y->E);
    expr_free(one);
    return c;
}

static bool rd_series_leading(Expr* e, Rd* r, SumScale* s);

static bool rd_plus(Expr* e, Rd* r, SumScale* s) {
    SumScale best;
    bool have = false, tie = false, ok = true;
    sum_scale_init(&best);
    for (size_t i = 0; i < argc(e) && ok; i++) {
        SumScale t;
        sum_scale_init(&t);
        if (!rd(arg(e, i), r, &t) || t.zero || t.rough || !real_numeric_record(&t)) {
            ok = false;
        } else if (!have) {
            sum_scale_clear(&best); best = t; have = true; continue;
        } else {
            int c = scale_cmp(&t, &best);
            if (c == 2) ok = false;
            else if (c > 0) { sum_scale_clear(&best); best = t; tie = false; continue; }
            else if (c == 0) tie = true;
        }
        sum_scale_clear(&t);
    }
    if (ok && have && !tie) {
        ok = scale_add(s, &best);
        sum_scale_clear(&best);
        return ok;
    }
    sum_scale_clear(&best);
    /* Sum c_i Log[x_i] with Sum c_i = 0 and every x_i eventually positive:
     * Log[Prod x_i^c_i], a logarithm of a ratio tending to a constant */
    {
        bool logs = true;
        Expr* csum = mi(0);
        Expr* prod = mi(1);
        for (size_t i = 0; i < argc(e) && logs; i++) {
            Expr* t = arg(e, i);
            Expr* c = mi(1); Expr* lg = t;
            if (hd(t, "Times") && argc(t) == 2 && numeric_q(arg(t, 0))) { expr_free(c); c = cp(arg(t, 0)); lg = arg(t, 1); }
            if (!(hd(lg, "Log") && argc(lg) == 1 && pos_base(arg(lg, 0), r))) { expr_free(c); logs = false; break; }
            csum = add(csum, cp(c));
            prod = mul(prod, pw(cp(arg(lg, 0)), c));
        }
        if (logs && is_int(csum, 0)) {
            Expr* x = ev(fn1("Together", prod));
            prod = NULL;
            bool okl = rd_log(x, r, s);
            expr_free(x);
            expr_free(csum);
            if (okl) return true;
        } else {
            expr_free(csum);
        }
        if (prod) expr_free(prod);
    }
    /* a tie (1 - Cos[1/k], 1/k - 1/(k+1)): the leading term of the expansion */
    return rd_series_leading(e, r, s);
}

/* The leading term of Series[e, {k, Infinity, 4}] when it is a readable,
 * eventually one-signed monomial (limit comparison: e / lead -> 1).  Bounded
 * in time; quiet. */
static bool rd_series_leading(Expr* e, Rd* r, SumScale* s) {
    if (r->depth > 2) return false;
    Expr* k = r->k;
    /* term by term (Series of a sum can fail where each term expands:
     * HarmonicNumber[k] - Log[k] - EulerGamma), each normalised so that
     * Log[1/k] meets Log[k] (Series writes one, the input the other) */
    Expr* nr = mi(0);
    size_t nt = hd(e, "Plus") ? argc(e) : 1;
    for (size_t i = 0; i < nt && nr; i++) {
        Expr* t = hd(e, "Plus") ? arg(e, i) : e;
        Expr* tn;
        if (sum_free_of(t, k)) tn = cp(t);
        else {
            Expr* spec = fn("List", (Expr*[]){ cp(k), expr_new_symbol("Infinity"), mi(4) }, 3);
            Expr* ser = fn2("Series", cp(t), spec);
            Expr* call = fn("Internal`CPUTimeConstrained",
                            (Expr*[]){ fn1("Normal", ser), mi(2), expr_new_symbol("$Failed") }, 3);
            tn = ev(fn1("Quiet", call));
            if (!tn || is_sym(tn, "$Failed") || hd(tn, "Normal") || hd(tn, "Series")) {
                if (tn) expr_free(tn);
                expr_free(nr); nr = NULL;
                break;
            }
            Expr* t2 = log_power_expand(tn, k);
            expr_free(tn);
            tn = t2;
        }
        nr = ev(fn2("Plus", nr, tn));
    }
    if (nr) { Expr* t = ev(fn1("Expand", nr)); nr = t; }
    bool ok = false;
    if (nr && !is_sym(nr, "$Failed") && !hd(nr, "Normal") && !hd(nr, "Series") &&
        !expr_eq(nr, e) && !sum_free_of(nr, k)) {
        Expr* nre = ev(fn1("Expand", cp(nr)));
        r->depth++;
        if (!hd(nre, "Plus")) {
            SumScale t; sum_scale_init(&t);
            ok = rd(nre, r, &t) && !t.zero && real_numeric_record(&t) && scale_add(s, &t);
            sum_scale_clear(&t);
        } else {
            /* the dominant term of the expansion */
            SumScale best; sum_scale_init(&best);
            bool have = false, bad = false, tie = false;
            for (size_t i = 0; i < argc(nre) && !bad; i++) {
                if (sum_free_of(arg(nre, i), k)) {
                    SumScale t; sum_scale_init(&t);
                    if (!have) { sum_scale_clear(&best); best = t; have = true; continue; }
                    int c = scale_cmp(&t, &best);
                    if (c > 0) { sum_scale_clear(&best); best = t; tie = false; continue; }
                    if (c == 0) tie = true;
                    if (c == 2) bad = true;
                    sum_scale_clear(&t);
                    continue;
                }
                SumScale t; sum_scale_init(&t);
                if (!rd(arg(nre, i), r, &t) || t.zero || !real_numeric_record(&t)) { bad = true; sum_scale_clear(&t); break; }
                if (!have) { sum_scale_clear(&best); best = t; have = true; continue; }
                int c = scale_cmp(&t, &best);
                if (c == 2) bad = true;
                else if (c > 0) { sum_scale_clear(&best); best = t; tie = false; continue; }
                else if (c == 0) tie = true;
                sum_scale_clear(&t);
            }
            ok = have && !bad && !tie && scale_add(s, &best);
            sum_scale_clear(&best);
        }
        r->depth--;
        expr_free(nre);
    }
    if (nr) expr_free(nr);
    return ok;
}

static bool rd_power(Expr* b, Expr* x, Rd* r, SumScale* s) {
    Expr* k = r->k;
    if (sum_free_of(b, k)) return rd_exponent(x, b, r, s);
    if (sum_free_of(x, k)) {
        SumScale sb;
        sum_scale_init(&sb);
        bool ok = rd(b, r, &sb);
        if (ok && sb.zero) { s->zero = true; sum_scale_clear(&sb); return true; }
        if (ok && x->type != EXPR_INTEGER) ok = pos_base(b, r);
        if (ok) { scale_mul(&sb, cp(x)); ok = scale_add(s, &sb); }
        sum_scale_clear(&sb);
        return ok;
    }
    /* k^(a k + c) */
    if (expr_eq(b, k)) {
        Expr *a = NULL, *c = NULL;
        if (linear(x, k, &a, &c)) {
            s->F = add(s->F, a);
            s->A = add(s->A, c);
            return true;
        }
    }
    /* b^x = exp(x Log b): the exponent expanded at Infinity */
    if (r->depth > 2) return false;
    Expr* lg = fn2("Times", cp(x), fn1("Log", cp(b)));
    Expr* spec = fn("List", (Expr*[]){ cp(k), expr_new_symbol("Infinity"), mi(2) }, 3);
    Expr* call = fn("Internal`CPUTimeConstrained",
                    (Expr*[]){ fn1("Normal", fn2("Series", lg, spec)), mi(2),
                               expr_new_symbol("$Failed") }, 3);
    Expr* P = ev(fn1("Quiet", call));
    bool ok = false;
    if (P && !is_sym(P, "$Failed") && !hd(P, "Normal") && !hd(P, "Series")) {
        r->depth++;
        ok = rd_exponent(P, expr_new_symbol("E"), r, s);
        r->depth--;
    }
    if (P) expr_free(P);
    return ok;
}

static bool rd(Expr* e, Rd* r, SumScale* s) {
    Expr* k = r->k;
    if (sum_free_of(e, k)) {
        if (is_int(e, 0) || truthy(ev(fn1("PossibleZeroQ", cp(e))))) s->zero = true;
        return true;
    }
    if (e->type == EXPR_SYMBOL) { s->A = add(s->A, mi(1)); return true; }   /* k */
    if (polyq(e, k)) {
        int64_t d = degree(e, k);
        if (d < 1) return false;
        Expr* lc = coeff(e, k, d);
        bool nz = nonzero(lc, r->as);
        if (!nz) want_split(r, lc);
        expr_free(lc);
        if (!nz) return false;
        s->A = add(s->A, mi(d));
        return true;
    }
    if (hd(e, "Times")) {
        for (size_t i = 0; i < argc(e); i++)
            if (!rd(arg(e, i), r, s)) return false;
        return true;
    }
    if (hd(e, "Power") && argc(e) == 2) return rd_power(arg(e, 0), arg(e, 1), r, s);
    if (hd(e, "Log") && argc(e) == 1) return rd_log(arg(e, 0), r, s);
    if (hd(e, "Plus")) return rd_plus(e, r, s);
    if (argc(e) == 1) {
        Expr* x = arg(e, 0);
        if (hd(e, "Factorial")) {
            Expr* x1 = add(cp(x), mi(1));
            bool ok = rd_gamma_signed(x1, r, s, 1);
            expr_free(x1);
            return ok;
        }
        if (hd(e, "Gamma")) return rd_gamma_signed(x, r, s, 1);
        /* Sin / Cos[c Log[k] + d], c real nonzero: a slow phase on the Log
         * level, read as k^(I c) -- the two exponentials of the sinusoid have
         * the mirrored criteria (c <-> -c) and distinct frequencies, so the
         * conditions coincide and nothing can cancel (Cos[Log[k]]/k
         * diverges; Cos[Log[k]]/(k Log[k]^2) converges) */
        if ((hd(e, "Sin") || hd(e, "Cos")) && !polyq(x, k)) {
            Expr* ex = ev(fn1("Expand", log_power_expand(x, k)));
            Expr* lk = fn1("Log", cp(k));
            Expr* c = ev(fn(("Coefficient"), (Expr*[]){ cp(ex), cp(lk), mi(1) }, 3));
            Expr* rest = ev(fn2("Plus", cp(ex), fn2("Times", mi(-1), fn2("Times", cp(c), cp(lk)))));
            bool phase = sum_free_of(rest, k) && sum_free_of(c, k) && !is_int(c, 0) &&
                         truthy(ev(fn2("Element", cp(c), expr_new_symbol("Reals"))));
            if (!phase && r->as && sum_free_of(rest, k) && sum_free_of(c, k) && !is_int(c, 0))
                phase = proves(fn2("Element", cp(c), expr_new_symbol("Reals")), r->as) &&
                        nonzero(c, r->as);
            expr_free(ex); expr_free(lk); expr_free(rest);
            if (phase) {
                s->A = add(s->A, mul(expr_new_symbol("I"), c));
                return true;
            }
            expr_free(c);
        }
        if ((hd(e, "Tanh") || hd(e, "Coth")) && grows_real(x, r))
            return true;                     /* -> 1, exponentially fast */
        if (hd(e, "Sin") || hd(e, "Tan") || hd(e, "Sinh") || hd(e, "Tanh") ||
            hd(e, "ArcSin") || hd(e, "ArcSinh") || hd(e, "ArcTanh")) {
            if (polyq(x, k)) return false;
            return rd_small(x, r, s);
        }
        if (hd(e, "ArcTan")) {
            if (!polyq(x, k) && rd_small(x, r, s)) return true;
            return grows_real(x, r);         /* -> Pi/2 */
        }
        if (hd(e, "ArcCot")) {               /* ~ 1/x for x -> Infinity */
            if (!grows_real(x, r)) return false;
            SumScale sx; sum_scale_init(&sx);
            bool ok = rd(x, r, &sx);
            if (ok) { scale_mul(&sx, mi(-1)); ok = scale_add(s, &sx); }
            sum_scale_clear(&sx);
            return ok;
        }
        if (hd(e, "Cos") || hd(e, "Cosh") || hd(e, "Sech") || hd(e, "Sec")) {
            if (polyq(x, k)) return false;
            SumScale sx; sum_scale_init(&sx);
            bool ok = rd_small(x, r, &sx);   /* -> 1 */
            sum_scale_clear(&sx);
            return ok;
        }
        if (hd(e, "HarmonicNumber")) {
            Expr *a = NULL, *b = NULL;
            if (!linear(x, k, &a, &b)) return false;
            bool ok = pos_number(a);
            expr_free(a); expr_free(b);
            if (ok) s->B = add(s->B, mi(1));
            return ok;
        }
        if (hd(e, "PolyGamma") || hd(e, "Zeta") || hd(e, "Prime") ||
            hd(e, "Fibonacci") || hd(e, "LucasL")) {
            Expr *a = NULL, *b = NULL;
            if (!linear(x, k, &a, &b)) return false;
            bool ok = pos_number(a);
            if (ok && hd(e, "PolyGamma")) s->B = add(s->B, mi(1));
            else if (ok && hd(e, "Prime")) {
                s->A = add(s->A, mi(1)); s->B = add(s->B, mi(1)); s->rough = true;
            } else if (ok && (hd(e, "Fibonacci") || hd(e, "LucasL"))) {
                ok = a->type == EXPR_INTEGER;
                if (ok) s->G = mul(s->G, pw(expr_new_symbol("GoldenRatio"), cp(a)));
            }
            /* Zeta[a k + b] -> 1 */
            expr_free(a); expr_free(b);
            return ok;
        }
    }
    if (hd(e, "PolyGamma") && argc(e) == 2 && arg(e, 0)->type == EXPR_INTEGER &&
        arg(e, 0)->data.integer >= 1) {
        Expr *a = NULL, *b = NULL;
        if (!linear(arg(e, 1), k, &a, &b)) return false;
        bool ok = pos_number(a);
        expr_free(a); expr_free(b);
        if (ok) s->A = add(s->A, mi(-arg(e, 0)->data.integer));
        return ok;
    }
    if (hd(e, "PolyGamma") && argc(e) == 2 && is_int(arg(e, 0), 0)) {
        SumScale t; sum_scale_init(&t);
        Expr* pg = fn1("PolyGamma", cp(arg(e, 1)));
        bool ok = rd(pg, r, &t) && scale_add(s, &t);
        expr_free(pg); sum_scale_clear(&t);
        return ok;
    }
    if (hd(e, "Pochhammer") && argc(e) == 2 && sum_free_of(arg(e, 0), k)) {
        Expr* cx = add(cp(arg(e, 0)), cp(arg(e, 1)));
        bool ok = rd_gamma_signed(cx, r, s, 1);
        expr_free(cx);
        return ok;
    }
    if (hd(e, "Binomial") && argc(e) == 2) {
        Expr* x = arg(e, 0); Expr* y = arg(e, 1);
        Expr* xmy = add(cp(x), mul(mi(-1), cp(y)));
        Expr* parts[3] = { x, y, xmy };
        int sg[3] = { 1, -1, -1 };
        bool ok = true;
        for (int i = 0; i < 3 && ok; i++) {
            if (sum_free_of(parts[i], k)) continue;
            Expr* p1 = add(cp(parts[i]), mi(1));
            ok = rd_gamma_signed(p1, r, s, sg[i]);
            expr_free(p1);
        }
        expr_free(xmy);
        return ok;
    }
    return false;
}

bool sum_scale_read(Expr* f, Expr* k, Expr* as, SumScale* s, Expr** split) {
    if (!f || !k || k->type != EXPR_SYMBOL) return false;
    Rd r = { k, as, split, 0 };
    Expr* saved = g_rd_as;
    g_rd_as = as;
    bool ok = rd(f, &r, s);
    g_rd_as = saved;
    return ok;
}

/* ------------------------------------------------------------------ */
/*  The hypergeometric reader                                           */
/* ------------------------------------------------------------------ */

/* A product of powers of parameters (times a nonzero number): a constant
 * ratio c = x, a z, 1/x.  Its zeros make the term identically 0 or undefined
 * -- non-generic parameter values, not a change of growth class -- so no case
 * split is made on it. */
static bool monomial_param(Expr* c) {
    if (c->type == EXPR_SYMBOL) return true;
    if (numeric_q(c)) return !is_int(c, 0);
    if (hd(c, "Power") && argc(c) == 2) return monomial_param(arg(c, 0)) && numeric_q(arg(c, 1));
    if (hd(c, "Times")) {
        for (size_t i = 0; i < argc(c); i++) if (!monomial_param(arg(c, i))) return false;
        return true;
    }
    return false;
}

/* Does c divide every coefficient of the polynomial P in k (a content
 * factor)?  Then c = 0 makes P vanish identically -- a zero or undefined
 * term, not a drop of degree (unlike p in k + p k^2). */
static bool is_content(Expr* P, Expr* c, Expr* k) {
    Expr* q = ev(fn1("Together", fn2("Times", cp(P), fn2("Power", cp(c), mi(-1)))));
    Expr* d = ev(fn1("Denominator", q));
    bool ok = polyq(d, k) && degree(d, k) == 0 && !hd(d, "Power") &&
              truthy(ev(fn1("NumericQ", cp(d))));
    expr_free(d);
    return ok;
}

Expr* sum_scale_termination(Expr* f, Expr* k) {
    if (!f || !k || k->type != EXPR_SYMBOL) return NULL;
    /* Structural zeros only: a numerator factor Pochhammer[c, k + d] is 0 for
     * every large k exactly when c is an integer <= 0, Binomial[c, k + d]
     * when c is an integer >= 0.  (A root of the term ratio's numerator is
     * not enough: Gamma[k + a]/Gamma[k + b] has one at k = -a, where Gamma
     * has a pole, and never terminates.) */
    Expr* res = NULL;
    size_t nf = hd(f, "Times") ? argc(f) : 1;
    for (size_t i = 0; i < nf; i++) {
        Expr* g = hd(f, "Times") ? arg(f, i) : f;
        Expr* base = g;
        if (hd(g, "Power") && argc(g) == 2) {
            if (!(arg(g, 1)->type == EXPR_INTEGER && arg(g, 1)->data.integer > 0)) continue;
            base = arg(g, 0);
        }
        bool poch = hd(base, "Pochhammer") && argc(base) == 2;
        bool binom = hd(base, "Binomial") && argc(base) == 2;
        if (!poch && !binom) continue;
        Expr* c = arg(base, 0);
        Expr* m = arg(base, 1);
        if (!sum_free_of(c, k) || numeric_q(c)) continue;
        Expr *a1 = NULL, *b1 = NULL;
        if (!linear(m, k, &a1, &b1)) continue;
        bool up = is_int(a1, 1);
        expr_free(a1); expr_free(b1);
        if (!up) continue;
        Expr* cnd = ev(fn2("And", fn2("Element", cp(c), expr_new_symbol("Integers")),
                           fn2(poch ? "LessEqual" : "GreaterEqual", cp(c), mi(0))));
        res = res ? ev(fn2("Or", res, cnd)) : cnd;
    }
    return res;
}

/* The parameter values at which the term is identically 0 through a content
 * factor of its ratio (x in x k/(k + 1)): x == 0 for each such symbol.
 * (n! x^n converges exactly at x = 0.)  Owned Or, or NULL. */
Expr* sum_scale_zero_set(Expr* f, Expr* k) {
    if (!f || !k || k->type != EXPR_SYMBOL) return NULL;
    Expr* ratio = sum_term_ratio(f, k);
    if (!ratio) return NULL;
    Expr* tg = ev(fn1("Together", ratio));
    Expr* num = ev(fn1("Numerator", tg));
    Expr* res = NULL;
    if (polyq(num, k)) {
        int64_t p = degree(num, k);
        Expr* lc = p >= 0 ? coeff(num, k, p) : NULL;
        if (lc && monomial_param(lc) && is_content(num, lc, k)) {
            size_t nf = hd(lc, "Times") ? argc(lc) : 1;
            for (size_t i = 0; i < nf; i++) {
                Expr* g = hd(lc, "Times") ? arg(lc, i) : lc;
                Expr* b = hd(g, "Power") ? arg(g, 0) : g;
                bool posp = !hd(g, "Power") || truthy(ev(fn2("Greater", cp(arg(g, 1)), mi(0))));
                if (b->type == EXPR_SYMBOL && posp) {
                    Expr* c = ev(fn2("Equal", cp(b), mi(0)));
                    res = res ? ev(fn2("Or", res, c)) : c;
                }
            }
        }
        if (lc) expr_free(lc);
    }
    expr_free(num);
    return res;
}

bool sum_scale_hypergeometric(Expr* f, Expr* k, Expr* as, SumScale* s, Expr** split) {
    if (!f || !k || k->type != EXPR_SYMBOL) return false;
    Expr* ratio = sum_term_ratio(f, k);
    if (!ratio) return false;
    Expr* tg = ev(fn1("Together", ratio));
    Expr* num = ev(fn1("Numerator", cp(tg)));
    Expr* den = ev(fn1("Denominator", tg));
    bool ok = false;
    if (polyq(num, k) && polyq(den, k)) {
        int64_t p = degree(num, k), q = degree(den, k);
        if (p >= 0 && q >= 0) {
            Expr* lcN = coeff(num, k, p);
            Expr* lcD = coeff(den, k, q);
            if (is_int(lcN, 0)) {
                /* the ratio is 0: the term is eventually 0 */
                s->zero = true;
                ok = true;
            } else if (!nonzero(lcN, as) && !(monomial_param(lcN) && is_content(num, lcN, k))) {
                if (split && !*split) *split = cp(lcN);
            } else if (!nonzero(lcD, as) && !(monomial_param(lcD) && is_content(den, lcD, k))) {
                if (split && !*split) *split = cp(lcD);
            } else {
                Expr* F = mi(p - q);
                Expr* G = mul(cp(lcN), pw(cp(lcD), mi(-1)));
                Expr* a = add(mul(coeff(num, k, p - 1), pw(cp(lcN), mi(-1))),
                              mul(mi(-1), mul(coeff(den, k, q - 1), pw(cp(lcD), mi(-1)))));
                /* (k!)^F G^k k^(a - F) on the scale's exp(F k Log k)
                 * convention (Stirling): exp(F k Log k) (G E^-F)^k
                 * k^(a - F/2).  Only F = 0 lets the lower levels matter, and
                 * there the two coincide. */
                Expr* A = add(a, mul(ev(fn2("Rational", mi(-1), mi(2))), cp(F)));
                if (p != q) G = mul(G, pw(expr_new_symbol("E"), mul(mi(-1), cp(F))));
                expr_free(s->F); s->F = F;
                expr_free(s->G); s->G = ev(fn1("Together", G));
                expr_free(s->A); s->A = ev(fn1("Together", A));
                ok = true;
            }
            expr_free(lcN); expr_free(lcD);
        }
    }
    expr_free(num); expr_free(den);
    return ok;
}
