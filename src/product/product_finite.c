/*
 * product_finite.c -- Product`FiniteSpecial: closed forms of finite products
 * whose body is not rational in the index.
 *
 * The body is split into its multiplicative factors, each of which is closed
 * on its own and the results multiplied:
 *
 *   - k-free constant c                 c^count
 *   - Gamma-type factors (Gamma, Factorial, Pochhammer, Binomial of arguments
 *     affine in k with an integer slope, to integer powers): rewritten as
 *     Gamma[k + b]^e and Gamma[b - k]^e (a slope m >= 2 through Gauss's
 *     multiplication theorem), Gamma factors whose shifts differ by an integer
 *     merged (Gamma[k + 2]/Gamma[k + 1] = k + 1), and each remaining one closed
 *     by Barnes G:
 *         prod_{k=a}^{b} Gamma[k + c] = BarnesG[b + c + 1] / BarnesG[a + c],
 *         prod_{k=a}^{b} Gamma[c - k] = BarnesG[c - a + 1] / BarnesG[c - b]
 *     (Product[k!, {k, 1, n}] = BarnesG[n + 2]);
 *   - powers B^E of a rational B with E free of k and not an integer: when
 *     every linear factor k - r of B is positive on the range (numeric lower
 *     bound above every real root), (c prod (k - r)^m)^E = c^E prod (k - r)^(m E)
 *     on the principal branch, so the product is c^(E count) prod
 *     Pochhammer[a - r, count]^(m E) -- Sqrt[-k] gives (-1)^(n/2) Sqrt[n!];
 *     and when B itself is positive on the range and telescopes to a rational
 *     P, the product is simply P^E (((k + 1)/k)^a -> (n + 1)^a);
 *   - powers B^E(k) of such a B with E a polynomial of degree <= 1 in k and
 *     integer roots: prod j^(j^0) = factorial, prod j^(j^1) = Hyperfactorial
 *     (k^k, k^(2k), (k + 1)^(-k), (-k)^k, ...);
 *   - base^E(k) with base free of k: base^Sum[E(k)];
 *   - the classical trigonometric products over 1 <= k <= M with angle
 *     k Pi/N tied to the upper bound (M = N - 1, (N - 1)/2 or N/2 - 1):
 *         prod Sin[k Pi/n], k < n            = n / 2^(n-1),
 *         prod Cos[k Pi/(2n+1)], k <= n      = 2^-n,
 *         prod Tan[k Pi/(2n+1)], k <= n      = Sqrt[2n + 1], ...;
 *     these hold for every integer bound in the natural domain (the range
 *     nonempty or just empty);
 *   - a Viete cosine Cos[g(k)] whose angle doubles or halves each step:
 *         prod_{k=a}^{b} Cos[2^k x] = Sin[2^(b+1) x] / (2^count Sin[2^a x]);
 *   - a finite Cantor factor 1 + y + ... + y^(m-1), y = x^E(k), E(k+1) = m E(k):
 *         prod_{k=a}^{b} = (1 - x^(m E(b))) / (1 - x^E(a));
 *   - anything rational in k is collected into one cofactor and closed by
 *     Product`Telescoping / Product`Rational.
 *
 * A factor that fits none of these makes the stage decline (NULL), as does a
 * body with no non-rational factor at all (the earlier stages own those).
 *
 * Memory contract: takes ownership of res but must not free it; returns an
 * owned closed form or NULL to fall through.
 */

#include "product_internal.h"
#include "symtab.h"
#include "eval.h"
#include "expr.h"
#include "attr.h"
#include "sym_names.h"
#include "arithmetic.h"   /* is_neg_infinity_form */
#include <string.h>
#include <stdlib.h>
#include <stdarg.h>

/* Largest integer shift merged between two Gamma factors (the rational
 * Pochhammer cofactor it creates has that many linear factors). */
#define FIN_GAMMA_SHIFT_MAX 64
/* Largest slope m of a Gamma[m k + b] expanded by the multiplication theorem. */
#define FIN_GAMMA_SLOPE_MAX 8

/* head[args...] from n owned args, evaluated (consumes the args). */
static Expr* ev(const char* head, int n, ...) {
    Expr* a[8];
    va_list ap;
    va_start(ap, n);
    for (int i = 0; i < n && i < 8; i++) a[i] = va_arg(ap, Expr*);
    va_end(ap);
    return prod_eval(head, a, (size_t)n);
}

/* head[args...] from n owned args, NOT evaluated. */
static Expr* mk(const char* head, int n, ...) {
    Expr* a[8];
    va_list ap;
    va_start(ap, n);
    for (int i = 0; i < n && i < 8; i++) a[i] = va_arg(ap, Expr*);
    va_end(ap);
    return expr_new_function(expr_new_symbol(head), a, (size_t)n);
}

static Expr* cp(const Expr* e) { return expr_copy((Expr*)e); }
static Expr* ii(int64_t v) { return expr_new_integer(v); }

static bool is_h(const Expr* e, const char* sym) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == sym;
}

/* Head named by a (non-interned) string literal, e.g. a stage name. */
static bool is_hs(const Expr* e, const char* name) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && strcmp(e->data.function.head->data.symbol.name, name) == 0;
}

static bool is_int_val(const Expr* e, int64_t v) {
    return e && e->type == EXPR_INTEGER && e->data.integer == v;
}

static bool is_true(const Expr* e) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_True;
}

/* Simplify[e] === 0.  Consumes e. */
static bool simp_zero(Expr* e) {
    Expr* s = ev("Simplify", 1, e);
    bool z = is_int_val(s, 0);
    expr_free(s);
    return z;
}

/* a - b, evaluated (copies). */
static Expr* sub(const Expr* a, const Expr* b) {
    return ev("Plus", 2, cp(a), ev("Times", 2, ii(-1), cp(b)));
}

/* NumericQ[e] is True. */
static bool numeric_q(const Expr* e) {
    Expr* r = ev("NumericQ", 1, cp(e));
    bool t = is_true(r);
    expr_free(r);
    return t;
}

/* The numeric truth of the comparison head[a, b] (Less, Greater, ...).
 * Consumes a and b. */
static bool cmp_true(const char* head, Expr* a, Expr* b) {
    Expr* r = ev(head, 2, a, b);
    bool t = is_true(r);
    expr_free(r);
    return t;
}

/* If x is affine in var (x == s var + c, s and c free of var) set owned *s,
 * *c and return true. */
static bool affine_in(const Expr* x, Expr* var, Expr** s, Expr** c) {
    Expr* d = ev("D", 2, cp(x), cp(var));
    if (!prod_free_of(d, var)) { expr_free(d); return false; }
    Expr* zero = ii(0);
    Expr* c0 = prod_subst((Expr*)x, var, zero);
    expr_free(zero);
    bool ok = prod_free_of(c0, var)
              && simp_zero(ev("Plus", 3, cp(x), ev("Times", 3, ii(-1), cp(d), cp(var)),
                              ev("Times", 2, ii(-1), cp(c0))));
    if (!ok) { expr_free(d); expr_free(c0); return false; }
    *s = d;
    *c = c0;
    return true;
}

/* True when e is a rational function of var with no var in an exponent. */
static bool rational_in(Expr* e, Expr* var) {
    if (prod_has_symbolic_power(e, var)) return false;
    Expr* vars = ev("List", 1, cp(var));
    Expr* r = ev("PolynomialQ", 2, ev("Numerator", 1, ev("Together", 1, cp(e))), cp(vars));
    bool ok = is_true(r);
    expr_free(r);
    if (ok) {
        r = ev("PolynomialQ", 2, ev("Denominator", 1, ev("Together", 1, cp(e))), cp(vars));
        ok = is_true(r);
        expr_free(r);
    }
    expr_free(vars);
    return ok;
}

/* ------------------------------------------------------------------ */
/*  Accumulator                                                        */
/* ------------------------------------------------------------------ */

typedef struct {
    Expr* var;
    Expr* imin;
    Expr* imax;
    Expr* count;      /* imax - imin + 1 */
    Expr** out;       /* closed-form contributions */
    size_t nout, cap;
    Expr* cofactor;   /* rational-in-var remainder */
    int special;      /* number of non-rational factors closed */
} FinAcc;

static void acc_push(FinAcc* A, Expr* e) {
    if (A->nout == A->cap) {
        A->cap = A->cap ? 2 * A->cap : 8;
        A->out = realloc(A->out, sizeof(Expr*) * A->cap);
    }
    A->out[A->nout++] = e;
}

static void acc_cofactor(FinAcc* A, Expr* e) {   /* consumes e */
    A->cofactor = ev("Times", 2, A->cofactor, e);
}

/* ------------------------------------------------------------------ */
/*  Gamma-type factors                                                 */
/* ------------------------------------------------------------------ */

typedef struct { Expr* beta; int slope; int e; } GTerm;   /* Gamma[slope k + beta]^e */

typedef struct {
    GTerm* t;
    size_t n, cap;
} GList;

static void gl_push(GList* G, Expr* beta, int slope, int e) {
    if (G->n == G->cap) {
        G->cap = G->cap ? 2 * G->cap : 8;
        G->t = realloc(G->t, sizeof(GTerm) * G->cap);
    }
    G->t[G->n].beta = beta;
    G->t[G->n].slope = slope;
    G->t[G->n].e = e;
    G->n++;
}

/* Record Gamma[x]^e.  x free of var: a constant factor.  x affine with an
 * integer slope s: s = +-1 is kept; s >= 2 is expanded by Gauss's
 * multiplication theorem with z = k + b/s,
 *   Gamma[s z] = (2 Pi)^((1 - s)/2) s^(s z - 1/2) prod_{i=0}^{s-1} Gamma[z + i/s].
 * Returns false when x fits none of these. */
static bool gamma_record(FinAcc* A, GList* G, const Expr* x, int e) {
    if (prod_free_of((Expr*)x, A->var)) {
        acc_push(A, mk(SYM_Power, 2, mk(SYM_Gamma, 1, cp(x)),
                       ev("Times", 2, ii(e), cp(A->count))));
        return true;
    }
    Expr *s = NULL, *b = NULL;
    if (!affine_in(x, A->var, &s, &b)) return false;
    if (s->type != EXPR_INTEGER || s->data.integer == 0
        || s->data.integer < -1 || s->data.integer > FIN_GAMMA_SLOPE_MAX) {
        expr_free(s); expr_free(b);
        return false;
    }
    int64_t m = s->data.integer;
    expr_free(s);
    if (m == 1 || m == -1) { gl_push(G, b, (int)m, e); return true; }
    /* (2 Pi)^(e (1 - m)/2) per factor: count of them */
    acc_push(A, mk(SYM_Power, 2, ev("Times", 2, ii(2), expr_new_symbol(SYM_Pi)),
                   ev("Times", 3, ii(e), cp(A->count),
                      mk(SYM_Rational, 2, ii(1 - m), ii(2)))));
    /* m^(e (m k + b - 1/2)) summed over the range: m^(e (m S1 + (b - 1/2) count)),
     * S1 = (imin + imax) count / 2 */
    Expr* S1 = ev("Times", 3, ev("Plus", 2, cp(A->imin), cp(A->imax)), cp(A->count),
                  mk(SYM_Rational, 2, ii(1), ii(2)));
    Expr* ex = ev("Times", 2, ii(e), ev("Plus", 2, ev("Times", 2, ii(m), S1),
                  ev("Times", 2, ev("Plus", 2, cp(b), mk(SYM_Rational, 2, ii(-1), ii(2))),
                     cp(A->count))));
    acc_push(A, mk(SYM_Power, 2, ii(m), ex));
    for (int64_t i = 0; i < m; i++) {
        Expr* bi = ev("Plus", 2, ev("Times", 2, cp(b), mk(SYM_Rational, 2, ii(1), ii(m))),
                      mk(SYM_Rational, 2, ii(i), ii(m)));
        gl_push(G, bi, 1, e);
    }
    expr_free(b);
    return true;
}

/* Gamma-type head g (Gamma, Factorial, Pochhammer, Binomial) to the power e.
 * Returns false (nothing recorded that matters: the caller declines) when g
 * does not fit. */
static bool gamma_like(FinAcc* A, GList* G, const Expr* g, int e) {
    size_t ac = g->data.function.arg_count;
    Expr** a = g->data.function.args;
    if (is_h(g, SYM_Gamma) && ac == 1) return gamma_record(A, G, a[0], e);
    if (is_h(g, SYM_Factorial) && ac == 1) {
        Expr* x = ev("Plus", 2, cp(a[0]), ii(1));
        bool ok = gamma_record(A, G, x, e);
        expr_free(x);
        return ok;
    }
    if (is_h(g, SYM_Pochhammer) && ac == 2) {   /* Gamma[x + y]/Gamma[x] */
        Expr* xy = ev("Plus", 2, cp(a[0]), cp(a[1]));
        bool ok = gamma_record(A, G, xy, e) && gamma_record(A, G, a[0], -e);
        expr_free(xy);
        return ok;
    }
    if (is_h(g, SYM_Binomial) && ac == 2) {     /* Gamma[x+1]/(Gamma[y+1] Gamma[x-y+1]) */
        Expr* x1 = ev("Plus", 2, cp(a[0]), ii(1));
        Expr* y1 = ev("Plus", 2, cp(a[1]), ii(1));
        Expr* xy1 = ev("Plus", 2, sub(a[0], a[1]), ii(1));
        bool ok = gamma_record(A, G, x1, e) && gamma_record(A, G, y1, -e)
                  && gamma_record(A, G, xy1, -e);
        expr_free(x1); expr_free(y1); expr_free(xy1);
        return ok;
    }
    return false;
}

static bool is_gamma_like(const Expr* g) {
    return is_h(g, SYM_Gamma) || is_h(g, SYM_Factorial)
        || is_h(g, SYM_Pochhammer) || is_h(g, SYM_Binomial);
}

/* Close the recorded Gamma terms.  Terms of one slope whose shifts differ by
 * an integer are merged onto the smallest shift b0,
 *   Gamma[k + b0 + d] = Gamma[k + b0] (k + b0)(k + b0 + 1)...(k + b0 + d - 1),
 *   Gamma[b0 + d - k] = Gamma[b0 - k] (b0 - k)...(b0 - k + d - 1),
 * the polynomial joining the rational cofactor; a net power E != 0 of
 * Gamma[k + b0] (Gamma[b0 - k]) is the Barnes G quotient.  A Gamma pole on
 * the range (the smallest argument a nonpositive integer) declines. */
static bool gamma_close(FinAcc* A, GList* G) {
    bool* used = calloc(G->n ? G->n : 1, sizeof(bool));
    bool ok = true;
    for (size_t i = 0; i < G->n && ok; i++) {
        if (used[i]) continue;
        int slope = G->t[i].slope;
        /* the group of i: same slope, integer shift difference */
        size_t b0 = i;
        for (size_t j = 0; j < G->n; j++) {
            if (used[j] || G->t[j].slope != slope) continue;
            Expr* d = sub(G->t[j].beta, G->t[b0].beta);
            if (d->type == EXPR_INTEGER && d->data.integer < 0) b0 = j;
            expr_free(d);
        }
        int E = 0;
        for (size_t j = 0; j < G->n && ok; j++) {
            if (used[j] || G->t[j].slope != slope) continue;
            Expr* d = sub(G->t[j].beta, G->t[b0].beta);
            if (d->type != EXPR_INTEGER) { expr_free(d); continue; }
            int64_t dd = d->data.integer;
            expr_free(d);
            if (dd < 0 || dd > FIN_GAMMA_SHIFT_MAX) { ok = false; break; }
            used[j] = true;
            E += G->t[j].e;
            if (dd == 0) continue;
            /* the Pochhammer cofactor (z)(z+1)...(z+dd-1), z = slope k + b0 */
            Expr* z = ev("Plus", 2, ev("Times", 2, ii(slope), cp(A->var)), cp(G->t[b0].beta));
            Expr* poly = ii(1);
            for (int64_t t = 0; t < dd; t++)
                poly = ev("Times", 2, poly, ev("Plus", 2, cp(z), ii(t)));
            expr_free(z);
            acc_cofactor(A, ev("Power", 2, poly, ii(G->t[j].e)));
        }
        if (!ok || E == 0) continue;
        Expr* beta = G->t[b0].beta;
        Expr *hi, *lo, *smallest;
        if (slope == 1) {
            smallest = ev("Plus", 2, cp(A->imin), cp(beta));
            hi = ev("Plus", 3, cp(A->imax), cp(beta), ii(1));
            lo = cp(smallest);
        } else {
            smallest = sub(beta, A->imax);
            hi = ev("Plus", 2, sub(beta, A->imin), ii(1));
            lo = cp(smallest);
        }
        bool pole = expr_is_integer_like(smallest)
                    && cmp_true("LessEqual", cp(smallest), ii(0));
        expr_free(smallest);
        if (pole) { expr_free(hi); expr_free(lo); ok = false; break; }
        Expr* q = mk(SYM_Times, 2, mk(SYM_BarnesG, 1, hi),
                     mk(SYM_Power, 2, mk(SYM_BarnesG, 1, lo), ii(-1)));
        acc_push(A, E == 1 ? q : mk(SYM_Power, 2, q, ii(E)));
    }
    free(used);
    return ok;
}

/* ------------------------------------------------------------------ */
/*  Powers of rational bodies                                          */
/* ------------------------------------------------------------------ */

/* Factor the rational B over Q into c prod (var - r_i)^(m_i), m_i < 0 for the
 * denominator.  Every factor must be linear with a rational root.  Owned
 * outputs; false (nothing owned) otherwise. */
static bool linear_split(Expr* B, Expr* var, Expr** c_out,
                         Expr*** r_out, int** m_out, size_t* n_out) {
    Expr* tg = ev("Together", 1, cp(B));
    Expr* num = ev("Numerator", 1, cp(tg));
    Expr* den = ev("Denominator", 1, tg);
    Expr *ln = NULL, *ld = NULL, **rn = NULL, **rd = NULL;
    int *mn = NULL, *md = NULL;
    size_t nn = 0, nd = 0;
    bool aln = false, ald = false;
    bool okn = prod_linear_factors(num, var, &ln, &rn, &mn, &nn, &aln);
    bool okd = okn && prod_linear_factors(den, var, &ld, &rd, &md, &nd, &ald);
    expr_free(num); expr_free(den);
    bool ok = okn && okd && aln && ald;
    for (size_t i = 0; ok && i < nn; i++) ok = prod_free_of(rn[i], var) && numeric_q(rn[i]);
    for (size_t i = 0; ok && i < nd; i++) ok = prod_free_of(rd[i], var) && numeric_q(rd[i]);
    if (!ok) {
        if (okn) { for (size_t i = 0; i < nn; i++) expr_free(rn[i]); free(rn); free(mn); expr_free(ln); }
        if (okd) { for (size_t i = 0; i < nd; i++) expr_free(rd[i]); free(rd); free(md); expr_free(ld); }
        return false;
    }
    size_t n = nn + nd;
    Expr** r = malloc(sizeof(Expr*) * (n ? n : 1));
    int* m = malloc(sizeof(int) * (n ? n : 1));
    for (size_t i = 0; i < nn; i++) { r[i] = rn[i]; m[i] = mn[i]; }
    for (size_t i = 0; i < nd; i++) { r[nn + i] = rd[i]; m[nn + i] = -md[i]; }
    free(rn); free(mn); free(rd); free(md);
    *c_out = prod_div(ln, ld);
    expr_free(ln); expr_free(ld);
    *r_out = r; *m_out = m; *n_out = n;
    return true;
}

static void free_split(Expr* c, Expr** r, int* m, size_t n) {
    expr_free(c);
    for (size_t i = 0; i < n; i++) expr_free(r[i]);
    free(r); free(m);
}

/* Pochhammer[a, count], with Pochhammer[1, x] written x!. */
static Expr* poch_count(Expr* a, const Expr* count) {
    if (is_int_val(a, 1)) { expr_free(a); return mk(SYM_Factorial, 1, cp(count)); }
    return mk(SYM_Pochhammer, 2, a, cp(count));
}

/* B^E, B rational in var (involving it), E free of var and not an integer. */
static bool power_const_exponent(FinAcc* A, Expr* B, Expr* E) {
    if (!expr_is_integer_like(A->imin)) return false;
    Expr* c; Expr** r; int* m; size_t n;
    if (!linear_split(B, A->var, &c, &r, &m, &n)) return false;
    /* every linear factor var - r_i is positive on the range */
    bool pos = true;
    for (size_t i = 0; i < n && pos; i++) pos = cmp_true("Less", cp(r[i]), cp(A->imin));
    if (!pos) { free_split(c, r, m, n); return false; }

    /* B itself positive on the range and telescoping to a rational P: P^E. */
    Expr* b0 = prod_subst(B, A->var, A->imin);
    bool bpos = cmp_true("Greater", b0, ii(0));
    if (bpos) {
        Expr* P = ev("Product`Telescoping", 4, cp(B), cp(A->var), cp(A->imin), cp(A->imax));
        if (!is_hs(P, "Product`Telescoping")) {
            acc_push(A, mk(SYM_Power, 2, P, cp(E)));
            free_split(c, r, m, n);
            return true;
        }
        expr_free(P);
    }
    /* c^(E count) prod Pochhammer[imin - r_i, count]^(m_i E) */
    acc_push(A, mk(SYM_Power, 2, cp(c), ev("Times", 2, cp(E), cp(A->count))));
    for (size_t i = 0; i < n; i++)
        acc_push(A, mk(SYM_Power, 2, poch_count(sub(A->imin, r[i]), A->count),
                       ev("Times", 2, ii(m[i]), cp(E))));
    free_split(c, r, m, n);
    return true;
}

/* prod_{j=lo}^{hi} j^(j^d), lo >= 1, d in {0, 1}: hi!/(lo-1)! or
 * Hyperfactorial[hi]/Hyperfactorial[lo - 1]. */
static Expr* jpow_product(int d, Expr* lo, Expr* hi) {
    const char* h = d == 0 ? SYM_Factorial : SYM_Hyperfactorial;
    Expr* lm1 = ev("Plus", 2, lo, ii(-1));
    return mk(SYM_Times, 2, mk(h, 1, hi), mk(SYM_Power, 2, mk(h, 1, lm1), ii(-1)));
}

/* B^E(var), B rational in var, E a polynomial of degree 1 in var. */
static bool power_poly_exponent(FinAcc* A, Expr* B, Expr* E) {
    if (!expr_is_integer_like(A->imin)) return false;
    Expr *s = NULL, *e0 = NULL;
    if (!affine_in(E, A->var, &s, &e0)) return false;
    Expr* c; Expr** r; int* m; size_t n;
    if (!linear_split(B, A->var, &c, &r, &m, &n)) { expr_free(s); expr_free(e0); return false; }
    /* integer roots below the range: var - r_i runs over j >= 1 */
    bool ok = true;
    for (size_t i = 0; i < n && ok; i++)
        ok = expr_is_integer_like(r[i]) && cmp_true("Less", cp(r[i]), cp(A->imin));
    if (!ok) { free_split(c, r, m, n); expr_free(s); expr_free(e0); return false; }
    /* c^E(k) summed: c^(s S1 + e0 count) */
    Expr* S1 = ev("Times", 3, ev("Plus", 2, cp(A->imin), cp(A->imax)), cp(A->count),
                  mk(SYM_Rational, 2, ii(1), ii(2)));
    if (!is_int_val(c, 1))
        acc_push(A, mk(SYM_Power, 2, cp(c), ev("Plus", 2, ev("Times", 2, cp(s), S1),
                                               ev("Times", 2, cp(e0), cp(A->count)))));
    else
        expr_free(S1);
    /* (var - r)^(m E): with j = var - r, E = s j + (s r + e0);
     * prod j^(m s j) j^(m (s r + e0)) = H^(m s) F^(m (s r + e0)). */
    for (size_t i = 0; i < n; i++) {
        Expr* lo = sub(A->imin, r[i]);
        Expr* hi = sub(A->imax, r[i]);
        Expr* c1 = ev("Times", 2, ii(m[i]), cp(s));
        Expr* c0 = ev("Times", 2, ii(m[i]), ev("Plus", 2, ev("Times", 2, cp(s), cp(r[i])), cp(e0)));
        if (!is_int_val(c1, 0))
            acc_push(A, mk(SYM_Power, 2, jpow_product(1, cp(lo), cp(hi)), cp(c1)));
        if (!is_int_val(c0, 0))
            acc_push(A, mk(SYM_Power, 2, jpow_product(0, cp(lo), cp(hi)), cp(c0)));
        expr_free(lo); expr_free(hi); expr_free(c1); expr_free(c0);
    }
    free_split(c, r, m, n);
    expr_free(s); expr_free(e0);
    return true;
}

/* base^E(var), base free of var: base^Sum[E]. */
static bool power_geometric(FinAcc* A, Expr* base, Expr* E) {
    Expr* spec = mk(SYM_List, 3, cp(A->var), cp(A->imin), cp(A->imax));
    Expr* S = prod_eval_quiet("Sum", (Expr*[]){ cp(E), spec }, 2);
    if (!S || is_h(S, SYM_Sum) || !prod_free_of(S, A->var)) {
        if (S) expr_free(S);
        return false;
    }
    acc_push(A, mk(SYM_Power, 2, cp(base), S));
    return true;
}

/* ------------------------------------------------------------------ */
/*  Trigonometric products                                             */
/* ------------------------------------------------------------------ */

/* Sin/Cos/Tan[theta k] with theta = Pi/N over 1 <= k <= M (Cos also from 0),
 * the upper bound tied to N.  With P_N = prod_{k=1}^{N-1} Sin[k Pi/N]
 * = N/2^(N-1) and the reflection Sin[(N - k) Pi/N] = Sin[k Pi/N]:
 *   M == N - 1:       Sin -> N/2^(N-1),     Cos -> Sin[N Pi/2]/2^(N-1)
 *   2M == N - 1:      Sin -> Sqrt[N]/2^M,   Cos -> 2^-M,          Tan -> Sqrt[N]
 *   2M == N - 2:      Sin -> Sqrt[N/2]/2^M, Cos -> Sqrt[N/2]/2^M, Tan -> 1
 * valid for every integer bound with the range nonempty or just empty. */
static Expr* trig_product(FinAcc* A, const Expr* fac) {
    const char* h = NULL;
    if (is_h(fac, SYM_Sin)) h = SYM_Sin;
    else if (is_h(fac, SYM_Cos)) h = SYM_Cos;
    else if (is_h(fac, SYM_Tan)) h = SYM_Tan;
    if (!h || fac->data.function.arg_count != 1) return NULL;
    if (!(is_int_val(A->imin, 1) || (h == SYM_Cos && is_int_val(A->imin, 0)))) return NULL;
    Expr *th = NULL, *c0 = NULL;
    if (!affine_in(fac->data.function.args[0], A->var, &th, &c0)) return NULL;
    bool lin = is_int_val(c0, 0) && !is_int_val(th, 0);
    expr_free(c0);
    if (!lin) { expr_free(th); return NULL; }
    Expr* N = ev("Simplify", 1, ev("Times", 2, expr_new_symbol(SYM_Pi), ev("Power", 2, th, ii(-1))));
    if (!prod_free_of(N, A->var) || numeric_q(N)) { expr_free(N); return NULL; }
    Expr* M = A->imax;
    Expr* out = NULL;
    if (simp_zero(ev("Plus", 3, cp(M), ii(1), ev("Times", 2, ii(-1), cp(N))))) {
        Expr* den = ev("Power", 2, ii(2), ev("Plus", 2, cp(N), ii(-1)));
        if (h == SYM_Sin)
            out = ev("Times", 2, cp(N), ev("Power", 2, den, ii(-1)));
        else if (h == SYM_Cos)
            out = ev("Times", 2, ev("Sin", 1, ev("Times", 3, expr_new_symbol(SYM_Pi), cp(N),
                                                 mk(SYM_Rational, 2, ii(1), ii(2)))),
                     ev("Power", 2, den, ii(-1)));
        else
            expr_free(den);
    } else if (simp_zero(ev("Plus", 3, ev("Times", 2, ii(2), cp(M)), ii(1),
                            ev("Times", 2, ii(-1), cp(N))))) {
        if (h == SYM_Sin)
            out = ev("Times", 2, ev("Sqrt", 1, cp(N)), ev("Power", 2, ii(2), ev("Times", 2, ii(-1), cp(M))));
        else if (h == SYM_Cos)
            out = ev("Power", 2, ii(2), ev("Times", 2, ii(-1), cp(M)));
        else
            out = ev("Sqrt", 1, cp(N));
    } else if (simp_zero(ev("Plus", 3, ev("Times", 2, ii(2), cp(M)), ii(2),
                            ev("Times", 2, ii(-1), cp(N))))) {
        if (h == SYM_Tan)
            out = ii(1);
        else
            out = ev("Times", 2, ev("Sqrt", 1, ev("Times", 2, cp(N), mk(SYM_Rational, 2, ii(1), ii(2)))),
                     ev("Power", 2, ii(2), ev("Times", 2, ii(-1), cp(M))));
    }
    expr_free(N);
    return out;
}

/* Cos[g(k)] whose angle doubles (g(k+1) = 2 g(k)) or halves each step:
 *   prod_{k=a}^{b} Cos[g(k)] = Sin[2 g(b)] / (2^count Sin[g(a)])    (doubling)
 *                            = Sin[2 g(a)] / (2^count Sin[g(b)])    (halving)
 * from Sin[2y] = 2 Sin[y] Cos[y].  The angle must be generic (not numeric at
 * k = 0): a numeric angle can put Sin[...] = 0 into the denominator. */
static Expr* viete_product(FinAcc* A, const Expr* fac) {
    if (!is_h(fac, SYM_Cos) || fac->data.function.arg_count != 1) return NULL;
    Expr* g = fac->data.function.args[0];
    if (prod_free_of(g, A->var)) return NULL;
    Expr* zero = ii(0);
    Expr* g0 = prod_subst(g, A->var, zero);
    expr_free(zero);
    bool generic = !numeric_q(g0);
    expr_free(g0);
    if (!generic) return NULL;
    Expr* k1 = ev("Plus", 2, cp(A->var), ii(1));
    Expr* g1 = prod_subst(g, A->var, k1);
    expr_free(k1);
    Expr* ratio = ev("Simplify", 1, ev("Times", 2, g1, ev("Power", 2, cp(g), ii(-1))));
    int dir = 0;
    if (is_int_val(ratio, 2)) dir = 1;
    else if (is_h(ratio, SYM_Rational) && is_int_val(ratio->data.function.args[0], 1)
             && is_int_val(ratio->data.function.args[1], 2)) dir = -1;
    expr_free(ratio);
    if (!dir) return NULL;
    Expr* ga = prod_subst(g, A->var, A->imin);
    Expr* gb = prod_subst(g, A->var, A->imax);
    Expr* top = dir > 0 ? gb : ga;
    Expr* bot = dir > 0 ? ga : gb;
    Expr* r = ev("Times", 3, ev("Sin", 1, ev("Times", 2, ii(2), top)),
                 ev("Power", 2, ii(2), ev("Times", 2, ii(-1), cp(A->count))),
                 ev("Power", 2, ev("Sin", 1, bot), ii(-1)));
    return r;
}

/* ------------------------------------------------------------------ */
/*  Finite Cantor products                                             */
/* ------------------------------------------------------------------ */

/* 1 + y + y^2 + ... + y^(m-1) with y = x^E(k) and E(k+1) = m E(k):
 * (1 - y)(1 + ... + y^(m-1)) = 1 - y^m = 1 - y_next, so the product
 * telescopes to (1 - x^(m E(b))) / (1 - x^E(a)).  x must be free of k and
 * not of modulus 1 when numeric (y = 1 would make both sides 0/0). */
static Expr* cantor_product(FinAcc* A, const Expr* fac) {
    if (!is_h(fac, SYM_Plus)) return NULL;
    size_t nt = fac->data.function.arg_count;
    if (nt < 2 || nt > 16) return NULL;
    Expr** t = fac->data.function.args;
    int ones = 0;
    Expr* x = NULL;
    for (size_t i = 0; i < nt; i++) {
        if (is_int_val(t[i], 1)) { ones++; continue; }
        if (!is_h(t[i], SYM_Power) || t[i]->data.function.arg_count != 2) return NULL;
        Expr* xi = t[i]->data.function.args[0];
        if (!prod_free_of(xi, A->var) || prod_free_of(t[i]->data.function.args[1], A->var))
            return NULL;
        if (x && !expr_eq(x, xi)) return NULL;
        x = xi;
    }
    if (ones != 1 || !x) return NULL;
    int64_t m = (int64_t)nt;
    /* the generator y = x^E: the term whose exponent divides all others by 2..m-1 */
    Expr* E = NULL;
    for (size_t i = 0; i < nt && !E; i++) {
        if (is_int_val(t[i], 1)) continue;
        Expr* Ei = t[i]->data.function.args[1];
        bool seen[17] = { false };
        bool ok = true;
        for (size_t j = 0; j < nt && ok; j++) {
            if (is_int_val(t[j], 1) || j == i) continue;
            Expr* q = ev("Simplify", 1, ev("Times", 2, cp(t[j]->data.function.args[1]),
                                          ev("Power", 2, cp(Ei), ii(-1))));
            ok = q->type == EXPR_INTEGER && q->data.integer >= 2 && q->data.integer < m
                 && !seen[q->data.integer];
            if (ok) seen[q->data.integer] = true;
            expr_free(q);
        }
        if (ok) E = Ei;
    }
    if (!E) return NULL;
    Expr* k1 = ev("Plus", 2, cp(A->var), ii(1));
    Expr* E1 = prod_subst(E, A->var, k1);
    expr_free(k1);
    Expr* ratio = ev("Simplify", 1, ev("Times", 2, E1, ev("Power", 2, cp(E), ii(-1))));
    bool step = is_int_val(ratio, m);
    expr_free(ratio);
    if (!step) return NULL;
    if (numeric_q(x)) {
        Expr* ab = ev("Abs", 1, cp(x));
        bool unit = is_int_val(ab, 1) || !cmp_true("Unequal", cp(ab), ii(1));
        expr_free(ab);
        if (unit) return NULL;
    }
    Expr* Ea = prod_subst(E, A->var, A->imin);
    Expr* Eb = prod_subst(E, A->var, A->imax);
    return ev("Times", 2,
              ev("Plus", 2, ii(1), ev("Times", 2, ii(-1),
                 ev("Power", 2, cp(x), ev("Times", 2, ii(m), Eb)))),
              ev("Power", 2, ev("Plus", 2, ii(1), ev("Times", 2, ii(-1),
                 ev("Power", 2, cp(x), Ea))), ii(-1)));
}

/* ------------------------------------------------------------------ */
/*  Driver                                                             */
/* ------------------------------------------------------------------ */

/* Close one multiplicative factor.  Returns false to decline the stage. */
static bool close_factor(FinAcc* A, GList* G, Expr* fac) {
    Expr* var = A->var;
    if (prod_free_of(fac, var)) {
        acc_push(A, mk(SYM_Power, 2, cp(fac), cp(A->count)));
        return true;
    }
    if (is_gamma_like(fac)) { A->special++; return gamma_like(A, G, fac, 1); }
    if (is_h(fac, SYM_Power) && fac->data.function.arg_count == 2) {
        Expr* B = fac->data.function.args[0];
        Expr* E = fac->data.function.args[1];
        bool Bfree = prod_free_of(B, var), Efree = prod_free_of(E, var);
        if (Efree && E->type == EXPR_INTEGER && is_gamma_like(B)) {
            A->special++;
            int64_t e = E->data.integer;
            if (e < -64 || e > 64) return false;
            return gamma_like(A, G, B, (int)e);
        }
        if (Bfree && !Efree) { A->special++; return power_geometric(A, B, E); }
        if (!Bfree && Efree) {
            if (E->type == EXPR_INTEGER) {
                /* an integer power of a closable factor: (prod B)^E */
                Expr* rb = trig_product(A, B);
                if (!rb) rb = viete_product(A, B);
                if (!rb) rb = cantor_product(A, B);
                if (rb) {
                    A->special++;
                    acc_push(A, mk(SYM_Power, 2, rb, cp(E)));
                    return true;
                }
                if (!rational_in(B, var)) return false;
                acc_cofactor(A, cp(fac));
                return true;
            }
            if (!rational_in(B, var)) return false;
            A->special++;
            return power_const_exponent(A, B, E);
        }
        if (!Bfree && !Efree) {
            if (!rational_in(B, var)) return false;
            A->special++;
            return power_poly_exponent(A, B, E);
        }
    }
    Expr* r = trig_product(A, fac);
    if (!r) r = viete_product(A, fac);
    if (!r) r = cantor_product(A, fac);
    if (r) { A->special++; acc_push(A, r); return true; }
    if (rational_in(fac, var)) { acc_cofactor(A, cp(fac)); return true; }
    return false;
}

Expr* builtin_product_finite_special(Expr* res) {
    Expr *f, *var, *imin, *imax;
    bool definite;
    if (!product_stage_args(res, &f, &var, &imin, &imax, &definite)) return NULL;
    if (!definite) return NULL;
    if (imax->type == EXPR_SYMBOL && imax->data.symbol.name == SYM_Infinity) return NULL;
    if (!prod_free_of(imin, var) || !prod_free_of(imax, var)) return NULL;
    if (is_neg_infinity_form(imin)) return NULL;

    FinAcc A = { var, imin, imax, NULL, NULL, 0, 0, ii(1), 0 };
    A.count = ev("Plus", 3, cp(imax), ev("Times", 2, ii(-1), cp(imin)), ii(1));
    GList G = { NULL, 0, 0 };

    bool is_times = is_h(f, SYM_Times);
    size_t fc = is_times ? f->data.function.arg_count : 1;
    bool ok = true;
    for (size_t i = 0; i < fc && ok; i++)
        ok = close_factor(&A, &G, is_times ? f->data.function.args[i] : f);
    if (ok && G.n) ok = gamma_close(&A, &G);
    for (size_t i = 0; i < G.n; i++) expr_free(G.t[i].beta);
    free(G.t);
    if (ok && A.special == 0) ok = false;   /* purely rational: earlier stages */

    if (ok && !is_int_val(A.cofactor, 1)) {
        Expr* r = ev("Product`Telescoping", 4, cp(A.cofactor), cp(var), cp(imin), cp(imax));
        if (is_hs(r, "Product`Telescoping")) {
            expr_free(r);
            r = ev("Product`Rational", 4, cp(A.cofactor), cp(var), cp(imin), cp(imax));
            if (is_hs(r, "Product`Rational")) { expr_free(r); r = NULL; ok = false; }
        }
        if (r) acc_push(&A, r);
    }
    expr_free(A.cofactor);

    Expr* out = NULL;
    if (ok) {
        if (A.nout == 0) acc_push(&A, ii(1));
        Expr* prod = expr_new_function(expr_new_symbol(SYM_Times), A.out, A.nout);
        out = evaluate(prod);
        expr_free(prod);
    } else {
        for (size_t i = 0; i < A.nout; i++) expr_free(A.out[i]);
    }
    free(A.out);
    expr_free(A.count);
    return out;
}

void product_finite_init(void) {
    symtab_add_builtin("Product`FiniteSpecial", builtin_product_finite_special);
    symtab_get_def("Product`FiniteSpecial")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Product`FiniteSpecial",
        "Product`FiniteSpecial[f, i, imin, imax] closes a finite product of a "
        "non-rational body factor by factor: Gamma, Factorial, Pochhammer and "
        "Binomial factors (Barnes G), powers of rational factors with a constant "
        "or linear exponent (factorials, Hyperfactorial), base^p(i), the "
        "classical Sin/Cos/Tan[i Pi/N] products tied to the bound, Viete "
        "cosine products and finite Cantor products. Returns unevaluated "
        "otherwise.");
}
