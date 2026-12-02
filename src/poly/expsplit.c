/* expsplit.c -- powers with a symbolic exponent as polynomial generators.
 *
 * The reference reads b^(n + k t) as the monomial b^n (b^t)^k: b^t is a
 * generator, the integer coefficient k its degree, the numeric part n a power
 * of b itself.  So
 *     Variables[x^(1 + e) + x^(2 + e)]   is {x, x^e},
 *     Factor[x^(2 + e) - x^e]            is (-1 + x) x^e (1 + x),
 *     FactorList[(x + y)^(-3 + 3 e)]     is {{1, 1}, {(x + y)^e, 3}, {x + y, -3}}.
 * A rational non-integer coefficient keeps its term whole (x^(e/2) is its own
 * generator, as there).  Mathilda's polynomial code takes every power with a
 * symbolic exponent as one opaque atom, so these builtins abstract first:
 * expsplit_abstract rewrites each such power as b^n K^k, K a private symbol
 * standing for b^t, and the result is mapped back afterwards. */

#include "expsplit.h"
#include "eval.h"
#include "sym_names.h"
#include "sym_intern.h"
#include "arithmetic.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

void expsplit_free(ExpSplitTab* t) {
    for (size_t i = 0; i < t->n; i++) {
        expr_free(t->base[i]); expr_free(t->term[i]); expr_free(t->sym[i]);
    }
    free(t->base); free(t->term); free(t->sym);
    memset(t, 0, sizeof *t);
}

static bool is_head(const Expr* e, const char* h) {
    return e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == h;
}

/* The private symbol standing for base^term, created on first use. */
static Expr* gen_symbol(ExpSplitTab* t, const Expr* base, const Expr* term) {
    for (size_t i = 0; i < t->n; i++)
        if (expr_eq(t->base[i], (Expr*)base) && expr_eq(t->term[i], (Expr*)term))
            return expr_copy(t->sym[i]);
    if (t->n == t->cap) {
        size_t cap = t->cap ? 2 * t->cap : 8;
        t->base = realloc(t->base, cap * sizeof(Expr*));
        t->term = realloc(t->term, cap * sizeof(Expr*));
        t->sym  = realloc(t->sym,  cap * sizeof(Expr*));
        t->cap = cap;
    }
    char name[64];
    if (t->level <= 1) snprintf(name, sizeof name, "ExpSplit`g%zu", t->n);
    else               snprintf(name, sizeof name, "ExpSplit`L%ug%zu", t->level, t->n);
    t->base[t->n] = expr_copy((Expr*)base);
    t->term[t->n] = expr_copy((Expr*)term);
    t->sym[t->n]  = expr_new_symbol(name);
    t->n++;
    return expr_copy(t->sym[t->n - 1]);
}

/* Split a symbolic term c m into its numeric coefficient and monomial. */
static void term_coeff(const Expr* term, Expr** c, Expr** m) {
    if (is_head(term, SYM_Times) && term->data.function.arg_count >= 2 &&
        expr_is_numeric_like(term->data.function.args[0])) {
        *c = expr_copy(term->data.function.args[0]);
        size_t k = term->data.function.arg_count - 1;
        if (k == 1) *m = expr_copy(term->data.function.args[1]);
        else {
            Expr** a = malloc(k * sizeof(Expr*));
            for (size_t i = 0; i < k; i++) a[i] = expr_copy(term->data.function.args[i + 1]);
            *m = expr_new_function(expr_new_symbol(SYM_Times), a, k);
            free(a);
        }
        return;
    }
    *c = expr_new_integer(1);
    *m = expr_copy((Expr*)term);
}

/* b^(n + k t) = b^n (b^t)^k is an identity only for b != 0: splitting
 * 0^(1 - a) gave 0 0^(-a) = 0, so Together[0^(1 - a)/(a - 1) + c] was c.  A
 * zero-based power stays whole (expr_is_zero_base_power, arithmetic.h). */
/* b^p rewritten over generators, or NULL when p has nothing to split.  With
 * `all`, a power that is already a generator (x^e) maps to its symbol too, so
 * it meets the split ones: x^(2 + e) - x^e is x^2 K - K. */
/* The denominator table of expsplit_abstract_field: per (base, monomial),
 * the lcm of the denominators of the rational coefficients met. */
struct ExpSplitDen {
    Expr** base; Expr** mono; int64_t* L;
    size_t n, cap;
};

static int64_t den_gcd(int64_t a, int64_t b) {
    while (b) { int64_t r = a % b; a = b; b = r; }
    return a;
}

static int64_t* den_slot(struct ExpSplitDen* D, const Expr* b, const Expr* m, bool make) {
    for (size_t i = 0; i < D->n; i++)
        if (expr_eq(D->base[i], (Expr*)b) && expr_eq(D->mono[i], (Expr*)m)) return &D->L[i];
    if (!make) return NULL;
    if (D->n == D->cap) {
        D->cap = D->cap ? 2 * D->cap : 8;
        D->base = realloc(D->base, D->cap * sizeof(Expr*));
        D->mono = realloc(D->mono, D->cap * sizeof(Expr*));
        D->L = realloc(D->L, D->cap * sizeof(int64_t));
    }
    D->base[D->n] = expr_copy((Expr*)b);
    D->mono[D->n] = expr_copy((Expr*)m);
    D->L[D->n] = 1;
    return &D->L[D->n++];
}

static void den_free(struct ExpSplitDen* D) {
    for (size_t i = 0; i < D->n; i++) { expr_free(D->base[i]); expr_free(D->mono[i]); }
    free(D->base); free(D->mono); free(D->L);
    memset(D, 0, sizeof *D);
}

/* c (Integer or Rational with int64 parts) as num/den, den > 0. */
static bool small_rational(const Expr* c, int64_t* num, int64_t* den) {
    if (c->type == EXPR_INTEGER) { *num = c->data.integer; *den = 1; return true; }
    return is_rational(c, num, den) && *den > 0;
}

/* A numeric coefficient distributed over a sum, c (a + b) -> c a + c b
 * (fresh, evaluated), or NULL when p is not of that shape. */
static Expr* distribute_exponent(const Expr* p) {
    if (!(is_head(p, SYM_Times) && p->data.function.arg_count == 2 &&
          expr_is_numeric_like(p->data.function.args[0]) &&
          is_head(p->data.function.args[1], SYM_Plus))) return NULL;
    const Expr* s = p->data.function.args[1];
    size_t k = s->data.function.arg_count;
    Expr** a = malloc(k * sizeof(Expr*));
    for (size_t i = 0; i < k; i++)
        a[i] = expr_new_function(expr_new_symbol(SYM_Times),
                   (Expr*[]){ expr_copy(p->data.function.args[0]), expr_copy(s->data.function.args[i]) }, 2);
    Expr* d = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), a, k));
    free(a);
    return d;
}

static Expr* split_power(const Expr* b, const Expr* p, ExpSplitTab* t, bool all) {
    if (expr_is_numeric_zero(b)) return NULL;
    Expr* dist = t->den_mode ? distribute_exponent(p) : NULL;
    if (dist) p = dist;
    size_t nt = is_head(p, SYM_Plus) ? p->data.function.arg_count : 1;
    Expr* const* terms = is_head(p, SYM_Plus) ? p->data.function.args : (Expr* const*)&p;
    size_t nsym = 0;
    bool has_num = false, nontrivial = false;
    for (size_t i = 0; i < nt; i++) {
        if (expr_is_numeric_like(terms[i])) { has_num = true; continue; }
        nsym++;
        Expr *c, *m;
        term_coeff(terms[i], &c, &m);
        if (!(c->type == EXPR_INTEGER && c->data.integer == 1) && expr_is_integer_like(c))
            nontrivial = true;                       /* x^(2 e), x^(-e) */
        expr_free(c); expr_free(m);
    }
    if (nsym == 0 || (!all && !has_num && nsym == 1 && !nontrivial)) {
        if (dist) expr_free(dist);
        return NULL;
    }
    Expr** f = malloc((nt + 1) * sizeof(Expr*));
    size_t nf = 0;
    Expr* num = expr_new_integer(0);
    for (size_t i = 0; i < nt; i++) {
        if (expr_is_numeric_like(terms[i])) {
            num = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
                                    (Expr*[]){ num, expr_copy(terms[i]) }, 2));
            continue;
        }
        Expr *c, *m;
        term_coeff(terms[i], &c, &m);
        int64_t cn, cd;
        if (t->den_mode == 1 && small_rational(c, &cn, &cd)) {
            int64_t* L = den_slot(t->den, b, m, true);
            int64_t g = den_gcd(*L, cd);
            if (*L / g <= INT64_C(1) << 20 && cd <= INT64_C(1) << 20) *L = (*L / g) * cd;
        } else if (t->den_mode == 2 && small_rational(c, &cn, &cd)) {
            /* c m = (c L) (m/L), c L an integer: one generator b^(m/L) */
            int64_t* L = den_slot(t->den, b, m, false);
            if (L && *L > 1 && *L % cd == 0 && cn > -(INT64_C(1) << 20) && cn < (INT64_C(1) << 20)) {
                Expr* mL = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                               (Expr*[]){ make_rational(1, *L), m }, 2));
                Expr* g = gen_symbol(t, b, mL);
                expr_free(mL);
                expr_free(c);
                f[nf++] = expr_new_function(expr_new_symbol(SYM_Power),
                              (Expr*[]){ g, expr_new_integer(cn * (*L / cd)) }, 2);
                continue;
            }
        }
        if (expr_is_integer_like(c)) {
            Expr* g = gen_symbol(t, b, m);
            f[nf++] = expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ g, c }, 2);
            expr_free(m);
        } else {                                     /* x^(e/2): its own generator */
            Expr* whole = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ c, m }, 2);
            f[nf++] = gen_symbol(t, b, whole);
            expr_free(whole);
        }
    }
    f[nf++] = expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ expr_copy((Expr*)b), num }, 2);
    Expr* r = expr_new_function(expr_new_symbol(SYM_Times), f, nf);
    free(f);
    if (dist) expr_free(dist);
    return r;
}

/* Constructs that BIND variables (Integrate[f, x], Sum[f, {k, ..}],
 * Function[x, ..], Module[{..}, ..], ...).  A generator abstracted inside one
 * must not mention a variable it binds: it would hide that variable, and the
 * construct, re-evaluated, reads the kernel as a constant --
 * Simplify[Integrate[c ArcTan[x]^n, x]] went through FactorList's split as
 * Integrate[c g0, x] and came back c x ArcTan[x]^n, a wrong answer (v0.6957).
 * A kernel FREE of the bound variables is abstracted as anywhere else: E^x in
 * the body of RootSum[# + E^x &, ...] (v0.6957 had left every binder whole,
 * which lost ten RootSum zeros of benchmark 267).
 *
 * BoundFrame: one binder's bound symbols, as the expressions that spell them
 * (an iterator {k, 1, n}, a variable x, a list {x, y}); slot marks a pure
 * Function without parameters (#, #1 are bound).  Frames live on the C stack. */
typedef struct BoundFrame {
    const Expr* const* vars;
    size_t nvars;
    bool slot;
    const struct BoundFrame* up;
} BoundFrame;

static bool binder_head(const Expr* e) {
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    static const char* names[] = { "Integrate", "NIntegrate", "Sum", "NSum", "Product", "NProduct",
        "D", "Dt", "Limit", "Series", "Function", "Module", "With", "Block", "Table", "Do",
        "DSolve", "NDSolve", "Solve", "Reduce", "Minimize", "Maximize", "InverseFunction", NULL };
    const char* h = e->data.function.head->data.symbol.name;
    for (int i = 0; names[i]; i++) if (h == intern_symbol(names[i])) return true;
    return false;
}

/* The frame of binder e (fr filled; e borrowed): Function[body] binds the
 * slots, Function[x, body] its parameter(s); Module/With/Block their local
 * list; every other binder the symbols of its arguments after the first. */
static void binder_frame(const Expr* e, const BoundFrame* up, BoundFrame* fr) {
    const char* h = e->data.function.head->data.symbol.name;
    size_t n = e->data.function.arg_count;
    fr->up = up; fr->slot = false; fr->vars = NULL; fr->nvars = 0;
    if (h == intern_symbol("Function")) {
        if (n == 1) fr->slot = true;
        else { fr->vars = (const Expr* const*)e->data.function.args; fr->nvars = 1; }
    } else if (h == intern_symbol("Module") || h == intern_symbol("With") || h == intern_symbol("Block")) {
        if (n >= 1) { fr->vars = (const Expr* const*)e->data.function.args; fr->nvars = 1; }
    } else if (n >= 2) {
        fr->vars = (const Expr* const*)e->data.function.args + 1;
        fr->nvars = n - 1;
    }
}

static bool mentions_symbol(const Expr* e, const char* name) {
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == name;
    if (e->type != EXPR_FUNCTION) return false;
    if (mentions_symbol(e->data.function.head, name)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (mentions_symbol(e->data.function.args[i], name)) return true;
    return false;
}

/* Does p mention any symbol of vars (walked), or a Slot? */
static bool mentions_any_of(const Expr* p, const Expr* vars) {
    if (vars->type == EXPR_SYMBOL) return mentions_symbol(p, vars->data.symbol.name);
    if (vars->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < vars->data.function.arg_count; i++)
        if (mentions_any_of(p, vars->data.function.args[i])) return true;
    return mentions_any_of(p, vars->data.function.head);
}

/* The power p mentions a variable bound by an enclosing construct. */
static bool mentions_bound(const Expr* p, const BoundFrame* bf) {
    for (; bf; bf = bf->up) {
        if (bf->slot && (mentions_symbol(p, intern_symbol("Slot"))
                         || mentions_symbol(p, intern_symbol("SlotSequence")))) return true;
        for (size_t i = 0; i < bf->nvars; i++)
            if (mentions_any_of(p, bf->vars[i])) return true;
    }
    return false;
}

/* numeric_only: split only powers whose base is a number (b^t with b in Q),
 * leaving x^t whole for the caller's own power rules. */
static Expr* abstract_rec_b(const Expr* e, ExpSplitTab* t, bool numeric_only, const BoundFrame* bf) {
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    BoundFrame fr;
    if (binder_head(e)) { binder_frame(e, bf, &fr); bf = &fr; }
    size_t n = e->data.function.arg_count;
    Expr** a = malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = abstract_rec_b(e->data.function.args[i], t, numeric_only, bf);
    Expr* r = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    if (is_head(r, SYM_Power) && r->data.function.arg_count == 2 &&
        (!numeric_only || expr_is_numeric_like(r->data.function.args[0])) &&
        !mentions_bound(r, bf)) {
        const Expr* p = r->data.function.args[1];
        if (!expr_is_numeric_like(p)) {
            Expr* s = split_power(r->data.function.args[0], p, t, true);
            if (s) { expr_free(r); return s; }
        }
    }
    return r;
}

static Expr* abstract_rec(const Expr* e, ExpSplitTab* t, bool numeric_only) {
    return abstract_rec_b(e, t, numeric_only, NULL);
}

/* The nesting level of a generator symbol name -- ExpSplit`g<i> is level 1,
 * ExpSplit`L<k>g<i> level k -- or 0 for any other symbol. */
static unsigned generator_level(const char* name) {
    static const char pfx[] = "ExpSplit`";
    if (strncmp(name, pfx, sizeof pfx - 1) != 0) return 0;
    name += sizeof pfx - 1;
    if (name[0] == 'g') return 1;
    if (name[0] != 'L') return 0;
    unsigned k = 0;
    for (name++; *name >= '0' && *name <= '9'; name++) k = 10 * k + (unsigned)(*name - '0');
    return *name == 'g' ? k : 0;
}

static unsigned max_generator_level(const Expr* e) {
    if (e->type == EXPR_SYMBOL) return generator_level(e->data.symbol.name);
    if (e->type != EXPR_FUNCTION) return 0;
    unsigned m = max_generator_level(e->data.function.head);
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        unsigned k = max_generator_level(e->data.function.args[i]);
        if (k > m) m = k;
    }
    return m;
}

/* Name this table's generators one level above any generator already in e.
 * An abstraction can run while an enclosing one is still open, on an
 * expression carrying the enclosing table's symbols (Integrate over
 * s^(1 + mu) (1 - s^2)^nu BesselJ[mu, s t] nests Together inside Together);
 * with the same names, the inner table read the outer ExpSplit`g0 as its own
 * and restore_rec recursed without end. */
static void choose_level(ExpSplitTab* t, const Expr* e) {
    if (t->n == 0) t->level = 1 + max_generator_level(e);
}

static bool has_splittable_b(const Expr* e, bool numeric_only, const BoundFrame* bf) {
    if (e->type != EXPR_FUNCTION) return false;
    BoundFrame fr;
    if (binder_head(e)) { binder_frame(e, bf, &fr); bf = &fr; }
    if (is_head(e, SYM_Power) && e->data.function.arg_count == 2 &&
        !expr_is_numeric_like(e->data.function.args[1]) &&
        (!numeric_only || expr_is_numeric_like(e->data.function.args[0])) &&
        !mentions_bound(e, bf)) {
        ExpSplitTab t = {0};
        Expr* s = split_power(e->data.function.args[0], e->data.function.args[1], &t, false);
        bool yes = s != NULL;
        expr_free(s);
        expsplit_free(&t);
        if (yes) return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_splittable_b(e->data.function.args[i], numeric_only, bf)) return true;
    return false;
}

static bool has_splittable(const Expr* e, bool numeric_only) {
    return has_splittable_b(e, numeric_only, NULL);
}

static Expr* abstract_top(const Expr* e, ExpSplitTab* t, bool numeric_only) {
    static int off = -1;                 /* MATHILDA_NO_EXPSPLIT: A/B kill switch */
    if (off < 0) off = getenv("MATHILDA_NO_EXPSPLIT") != NULL;
    if (off) return NULL;
    if (!has_splittable(e, numeric_only)) return NULL;
    choose_level(t, e);
    return eval_and_free(abstract_rec(e, t, numeric_only));
}

Expr* expsplit_abstract(const Expr* e, ExpSplitTab* t) {
    return abstract_top(e, t, false);
}

Expr* expsplit_abstract_numeric(const Expr* e, ExpSplitTab* t) {
    return abstract_top(e, t, true);
}

/* Every power with a symbolic exponent becomes generators, a lone (c + d)^n
 * included (expsplit_abstract leaves one that has nothing to split); NULL
 * when e has no such power. */
static bool has_symbolic_power(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return false;
    if (is_head(e, SYM_Power) && e->data.function.arg_count == 2 &&
        !expr_is_numeric_like(e->data.function.args[1]))
        return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_symbolic_power(e->data.function.args[i])) return true;
    return false;
}

Expr* expsplit_abstract_all(const Expr* e, ExpSplitTab* t) {
    if (getenv("MATHILDA_NO_EXPSPLIT") || !has_symbolic_power(e)) return NULL;
    choose_level(t, e);
    return eval_and_free(abstract_rec(e, t, false));
}

/* The class of a numeric coefficient c in an exponent term c m: 1 for a
 * real rational, 2 for I times a real rational, 3 for anything else (a real
 * irrational such as Sqrt[2] is 3 too, and a 3 is compared with every
 * class: the test below then errs towards "dependent", the safe side). */
static int coeff_class(const Expr* c) {
    if (is_rational_like(c)) return 1;
    if (is_head(c, SYM_Complex) && c->data.function.arg_count == 2) {
        const Expr* re = c->data.function.args[0];
        const Expr* im = c->data.function.args[1];
        if (re->type == EXPR_INTEGER && re->data.integer == 0 && is_rational_like(im)) return 2;
    }
    return 3;
}

/* The non-numeric terms of an exponent, a numeric coefficient distributed
 * over a sum first, so the whole generator (1 + x)/2 is seen as 1/2 + x/2.
 * Fresh copies in a malloc'd array. */
static void exp_terms(const Expr* p, Expr*** out, size_t* n) {
    *out = NULL; *n = 0;
    Expr* d = NULL;
    if (is_head(p, SYM_Times) && p->data.function.arg_count == 2 &&
        expr_is_numeric_like(p->data.function.args[0]) &&
        is_head(p->data.function.args[1], SYM_Plus)) {
        const Expr* s = p->data.function.args[1];
        size_t k = s->data.function.arg_count;
        Expr** a = malloc(k * sizeof(Expr*));
        for (size_t i = 0; i < k; i++)
            a[i] = expr_new_function(expr_new_symbol(SYM_Times),
                       (Expr*[]){ expr_copy(p->data.function.args[0]), expr_copy(s->data.function.args[i]) }, 2);
        d = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), a, k));
        free(a);
    } else {
        d = expr_copy((Expr*)p);
    }
    size_t k = is_head(d, SYM_Plus) ? d->data.function.arg_count : 1;
    *out = malloc(k * sizeof(Expr*));
    for (size_t i = 0; i < k; i++) {
        const Expr* ti = is_head(d, SYM_Plus) ? d->data.function.args[i] : d;
        if (!expr_is_numeric_like(ti)) (*out)[(*n)++] = expr_copy((Expr*)ti);
    }
    expr_free(d);
}

/* Does exponent u share a monomial, with a coefficient of a compatible
 * class, with exponent v? */
static bool exp_terms_share(const Expr* u, const Expr* v) {
    Expr **tu, **tv; size_t nu, nv;
    exp_terms(u, &tu, &nu);
    exp_terms(v, &tv, &nv);
    bool hit = false;
    for (size_t i = 0; i < nu && !hit; i++) {
        Expr *ci, *mi;
        term_coeff(tu[i], &ci, &mi);
        int ki = coeff_class(ci);
        for (size_t j = 0; j < nv && !hit; j++) {
            Expr *cj, *mj;
            term_coeff(tv[j], &cj, &mj);
            int kj = coeff_class(cj);
            if ((ki == kj || ki == 3 || kj == 3) && expr_eq(mi, mj)) hit = true;
            expr_free(cj); expr_free(mj);
        }
        expr_free(ci); expr_free(mi);
    }
    for (size_t i = 0; i < nu; i++) expr_free(tu[i]);
    for (size_t j = 0; j < nv; j++) expr_free(tv[j]);
    free(tu); free(tv);
    return hit;
}

bool expsplit_dependent(const ExpSplitTab* t) {
    for (size_t i = 0; i < t->n; i++)
        for (size_t j = i + 1; j < t->n; j++)
            if (expr_eq(t->base[i], t->base[j]) && exp_terms_share(t->term[i], t->term[j]))
                return true;
    return false;
}

Expr* expsplit_abstract_field(const Expr* e, ExpSplitTab* t) {
    if (getenv("MATHILDA_NO_EXPSPLIT") || !has_symbolic_power(e)) return NULL;
    struct ExpSplitDen D;
    memset(&D, 0, sizeof D);
    /* pass 1: the denominators, over the same abstracted subtrees pass 2
     * meets (a key pass 2 does not find keeps its term whole, and
     * expsplit_dependent then catches the pair) */
    ExpSplitTab s;
    memset(&s, 0, sizeof s);
    s.den = &D; s.den_mode = 1;
    choose_level(&s, e);
    expr_free(abstract_rec(e, &s, false));
    s.den = NULL; s.den_mode = 0;
    expsplit_free(&s);
    t->den = &D; t->den_mode = 2;
    choose_level(t, e);
    Expr* r = eval_and_free(abstract_rec(e, t, false));
    t->den = NULL; t->den_mode = 0;
    den_free(&D);
    return r;
}

int expsplit_index(const ExpSplitTab* t, const Expr* e) {
    if (e->type != EXPR_SYMBOL) return -1;
    for (size_t i = 0; i < t->n; i++)
        if (t->sym[i]->data.symbol.name == e->data.symbol.name) return (int)i;
    return -1;
}

static Expr* restore_rec(const Expr* e, const ExpSplitTab* t);

Expr* expsplit_generator(const ExpSplitTab* t, size_t i) {
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
               (Expr*[]){ restore_rec(t->base[i], t), restore_rec(t->term[i], t) }, 2));
}

/* A fresh copy of e with K^k -> b^(k t) for an integer k, and K -> b^t.
 * Built anew rather than rewritten in place: expr_copy shares nodes, and a
 * shared node already marked evaluated would not be evaluated again (x^e x
 * would stay apart).
 *
 * Only an INTEGER k folds into the exponent: (b^t)^k = b^(k t) for every
 * complex b^t, but for a fractional (or symbolic) k it holds only on part
 * of the plane -- (E^x)^(1/2) is E^(x/2) only where -Pi < Im[x] <= Pi, and
 * -E^(x/2) at x = 3 Pi I.  The field engines treat K as an opaque
 * indeterminate and hand back its radicals (Sqrt[K] for Sqrt[E^x]); reading
 * Sqrt[K] as E^(x/2) made the canonical form of Sqrt[E^x] - E^(x/2) zero, so
 * Simplify "proved" a nonzero expression 0.  Such a K^k reads back as the
 * literal (b^t)^k. */
static Expr* restore_rec(const Expr* e, const ExpSplitTab* t) {
    /* A generator's base and term can hold earlier generators (E^(E^x) is
     * K1 = E^K0 once the inner E^x is K0), so they are restored too. */
    if (e->type == EXPR_SYMBOL) {
        int i = expsplit_index(t, e);
        if (i < 0) return expr_copy((Expr*)e);
        return expr_new_function(expr_new_symbol(SYM_Power),
                   (Expr*[]){ restore_rec(t->base[i], t), restore_rec(t->term[i], t) }, 2);
    }
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    if (is_head(e, SYM_Power) && e->data.function.arg_count == 2 &&
        expr_is_integer_like(e->data.function.args[1])) {
        int i = expsplit_index(t, e->data.function.args[0]);
        if (i >= 0) {
            Expr* k = restore_rec(e->data.function.args[1], t);
            Expr* ex = expr_new_function(expr_new_symbol(SYM_Times),
                           (Expr*[]){ k, restore_rec(t->term[i], t) }, 2);
            return expr_new_function(expr_new_symbol(SYM_Power),
                       (Expr*[]){ restore_rec(t->base[i], t), ex }, 2);
        }
    }
    size_t n = e->data.function.arg_count;
    Expr** a = malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t j = 0; j < n; j++) a[j] = restore_rec(e->data.function.args[j], t);
    Expr* r = expr_new_function(restore_rec(e->data.function.head, t), a, n);
    free(a);
    return r;
}

Expr* expsplit_restore(Expr* e, const ExpSplitTab* t) {
    if (!e) return NULL;
    Expr* r = restore_rec(e, t);
    expr_free(e);
    return eval_and_free(r);
}
