#include "common.h"      /* alg_thread_call */
#include "expand.h"
#include "eval.h"
#include "symtab.h"
#include "arithmetic.h"
#include "match.h"
#include "sym_names.h"
#include "flint_bridge.h"
#include <string.h>
#include <stdlib.h>
#include <stdio.h>
#include "message.h"   /* mth_message: Quiet/Check funnel */

/* An atomic pattern (a symbol, number or string) matches exactly the
 * subexpressions structurally equal to it, so containment is a plain tree
 * walk -- no MatchEnv, no matcher.  Expand[e, x] asks this at every node of e,
 * and the matcher's per-call environment made the two-argument Expand of an
 * already-expanded 5000-term sum ~7x slower than the one-argument one. */
static bool patt_is_atom(const Expr* p) { return p->type != EXPR_FUNCTION; }

static bool expr_contains_atom(const Expr* e, const Expr* atom) {
    if (e->type == atom->type && expr_eq((Expr*)e, (Expr*)atom)) return true;
    if (e->type != EXPR_FUNCTION) return false;
    if (expr_contains_atom(e->data.function.head, atom)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (expr_contains_atom(e->data.function.args[i], atom)) return true;
    return false;
}

/* Alternatives[a1, a2, ...] of atoms (the pattern Coefficient builds for a
 * multivariate form): true when every alternative is an atom. */
static bool patt_is_atom_alternatives(const Expr* p) {
    if (p->type != EXPR_FUNCTION || p->data.function.head->type != EXPR_SYMBOL ||
        p->data.function.head->data.symbol.name != SYM_Alternatives) return false;
    for (size_t i = 0; i < p->data.function.arg_count; i++)
        if (!patt_is_atom(p->data.function.args[i])) return false;
    return true;
}

static bool expr_contains_patt(Expr* e, Expr* patt) {
    if (!patt) return true; // NULL pattern matches everything
    if (patt_is_atom(patt)) return expr_contains_atom(e, patt);
    if (patt_is_atom_alternatives(patt)) {
        for (size_t i = 0; i < patt->data.function.arg_count; i++)
            if (expr_contains_atom(e, patt->data.function.args[i])) return true;
        return false;
    }

    MatchEnv* env = env_new();
    bool is_match = match(e, patt, env);
    env_free(env);
    if (is_match) return true;
    
    if (e->type == EXPR_FUNCTION) {
        if (expr_contains_patt(e->data.function.head, patt)) return true;
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            if (expr_contains_patt(e->data.function.args[i], patt)) return true;
        }
    }
    return false;
}

/* True iff `e` is a sum, or a sum raised to a positive integer power -- a
 * factor that Expand must distribute. */
static bool expand_is_sum_factor(const Expr* e) {
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL)
        return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h == SYM_Plus) return true;
    if (h == SYM_Power && e->data.function.arg_count == 2) {
        const Expr* b = e->data.function.args[0];
        const Expr* n = e->data.function.args[1];
        return n->type == EXPR_INTEGER && n->data.integer >= 2 &&
               b->type == EXPR_FUNCTION && b->data.function.head->type == EXPR_SYMBOL &&
               b->data.function.head->data.symbol.name == SYM_Plus;
    }
    return false;
}

/* True iff the term `t` (a single summand) carries a sum factor: t itself is
 * one, or t is a Times with one among its factors. */
static bool expand_term_has_sum_factor(const Expr* t) {
    if (expand_is_sum_factor(t)) return true;
    if (t->type != EXPR_FUNCTION || t->data.function.head->type != EXPR_SYMBOL ||
        t->data.function.head->data.symbol.name != SYM_Times) return false;
    for (size_t i = 0; i < t->data.function.arg_count; i++)
        if (expand_is_sum_factor(t->data.function.args[i])) return true;
    return false;
}

static Expr* multiply_two(Expr* a, Expr* b);

/* The product of two summands that carry no sum factor can still evaluate to
 * one: a radical times itself collapses to its radicand, Sqrt[1 - 4 a]^2 ->
 * 1 - 4 a, so 4 Sqrt[1 - 4 a]^2 is Times[4, Plus[1, -4 a]] and (Sqrt[u])^4 is
 * Power[Plus[...], 2] -- or the product IS the radicand, itself possibly
 * unexpanded (Sqrt[(1 - 2 a)^2 - 4 a^2]^2).  The product loop never revisits a term, so that sum
 * was left undistributed and Expand[(1 + Sqrt[1 - 4 a])^4] carried a stray
 * 4 (1 - 4 a): not expanded, and -- worse -- a sum whose terms cancel only
 * after distribution was not recognised as 0 (the shifted denominator of a
 * double pole at a radical location kept a nonzero-looking constant term, so
 * Residue read the pole as an analytic point and returned 0).  Distribute such
 * a freshly created sum factor here.  Consumes `t`.  Only terms whose inputs
 * carried no sum factor are rewritten (`fresh`), so a factor Expand[e, patt]
 * deliberately left intact is never touched. */
static Expr* expand_fresh_sum_term(Expr* t) {
    if (!t || !expand_term_has_sum_factor(t)) return t;
    size_t n = 1;
    Expr** f;
    Expr* one[1];
    bool is_times = t->type == EXPR_FUNCTION &&
                    t->data.function.head->type == EXPR_SYMBOL &&
                    t->data.function.head->data.symbol.name == SYM_Times;
    if (is_times) { n = t->data.function.arg_count; f = t->data.function.args; }
    else          { one[0] = t; f = one; }
    Expr* acc = expr_new_integer(1);
    for (size_t i = 0; i < n; i++) {
        Expr* fi = f[i];
        /* A sum factor is expanded in full: the radicand it came from need not
         * be expanded itself (Solve writes Sqrt[(1 - 2 a)^2 - 4 a^2]), and it
         * is strictly smaller than the product being distributed. */
        Expr* piece = expand_is_sum_factor(fi) ? expr_expand(fi) : expr_copy(fi);
        if (!piece) piece = expr_copy(fi);
        Expr* next = multiply_two(acc, piece);
        expr_free(acc);
        expr_free(piece);
        acc = next;
    }
    expr_free(t);
    return acc;
}

static Expr* multiply_two(Expr* a, Expr* b) {
    bool a_is_plus = (a->type == EXPR_FUNCTION && a->data.function.head->type == EXPR_SYMBOL && a->data.function.head->data.symbol.name == SYM_Plus);
    bool b_is_plus = (b->type == EXPR_FUNCTION && b->data.function.head->type == EXPR_SYMBOL && b->data.function.head->data.symbol.name == SYM_Plus);

    if (a_is_plus && b_is_plus) {
        size_t count = a->data.function.arg_count * b->data.function.arg_count;
        Expr** args = malloc(sizeof(Expr*) * count);
        size_t k = 0;
        for (size_t i = 0; i < a->data.function.arg_count; i++) {
            for (size_t j = 0; j < b->data.function.arg_count; j++) {
                Expr* ai = a->data.function.args[i];
                Expr* bj = b->data.function.args[j];
                Expr* t_args[2] = { expr_copy(ai), expr_copy(bj) };
                Expr* t = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), t_args, 2));
                if (!expand_term_has_sum_factor(ai) && !expand_term_has_sum_factor(bj))
                    t = expand_fresh_sum_term(t);
                args[k++] = t;
            }
        }
        Expr* res = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), args, count));
        free(args);
        return res;
    } else if (a_is_plus) {
        size_t count = a->data.function.arg_count;
        Expr** args = malloc(sizeof(Expr*) * count);
        for (size_t i = 0; i < count; i++) {
            Expr* ai = a->data.function.args[i];
            Expr* t_args[2] = { expr_copy(ai), expr_copy(b) };
            Expr* t = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), t_args, 2));
            if (!expand_term_has_sum_factor(ai) && !expand_term_has_sum_factor(b))
                t = expand_fresh_sum_term(t);
            args[i] = t;
        }
        Expr* res = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), args, count));
        free(args);
        return res;
    } else if (b_is_plus) {
        size_t count = b->data.function.arg_count;
        Expr** args = malloc(sizeof(Expr*) * count);
        for (size_t i = 0; i < count; i++) {
            Expr* bi = b->data.function.args[i];
            Expr* t_args[2] = { expr_copy(a), expr_copy(bi) };
            Expr* t = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), t_args, 2));
            if (!expand_term_has_sum_factor(a) && !expand_term_has_sum_factor(bi))
                t = expand_fresh_sum_term(t);
            args[i] = t;
        }
        Expr* res = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), args, count));
        free(args);
        return res;
    } else {
        Expr* t_args[2] = { expr_copy(a), expr_copy(b) };
        Expr* t = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), t_args, 2));
        if (!expand_term_has_sum_factor(a) && !expand_term_has_sum_factor(b))
            t = expand_fresh_sum_term(t);
        return t;
    }
}

static Expr* multiply_all(Expr** args, size_t start, size_t end) {
    if (start == end) return expr_copy(args[start]);
    if (start + 1 == end) return multiply_two(args[start], args[end]);
    size_t mid = start + (end - start) / 2;
    Expr* left = multiply_all(args, start, mid);
    Expr* right = multiply_all(args, mid + 1, end);
    Expr* res = multiply_two(left, right);
    expr_free(left);
    expr_free(right);
    return res;
}

/* Multiply the already-expanded active factors of a Times.  When `can_flint`
 * and at least two factors are polynomials over Q, their sub-product is handed
 * to FLINT (packed fmpq_mpoly multiply) in one shot and only the remaining
 * non-polynomial factors are multiplied with the generic tree multiplier —
 * so a product like Log[x] (1+y)^45 (1+z)^45 (1+w)^45 no longer distributes the
 * three dense polynomials term-by-term.  The factors are borrowed (freed by the
 * caller); the returned Expr is fresh. */
static Expr* multiply_active(Expr** active, size_t na, bool can_flint) {
    if (na == 0) return expr_new_integer(1);
    if (na == 1) return expr_copy(active[0]);

    if (can_flint) {
        Expr** poly = malloc(sizeof(Expr*) * na);
        Expr** rest = malloc(sizeof(Expr*) * na);
        size_t np = 0, nr = 0;
        for (size_t i = 0; i < na; i++) {
            if (flint_is_polynomial_over_q(active[i])) poly[np++] = active[i];
            else                                       rest[nr++] = active[i];
        }
        if (np >= 2) {
            /* Raw (unevaluated) Times of the polynomial factors: to_mpoly reads
             * the product structure directly, so evaluating it here — which
             * would invoke the generic multiply we are trying to avoid — is
             * neither needed nor wanted. */
            Expr** cp = malloc(sizeof(Expr*) * np);
            for (size_t i = 0; i < np; i++) cp[i] = expr_copy(poly[i]);
            Expr* tmp = expr_new_function(expr_new_symbol(SYM_Times), cp, np);
            free(cp);
            Expr* P = flint_expand_polynomial(tmp);
            expr_free(tmp);
            if (P) {
                Expr* res;
                if (nr == 0) {
                    res = P;
                } else {
                    Expr** all = malloc(sizeof(Expr*) * (nr + 1));
                    all[0] = P;
                    for (size_t i = 0; i < nr; i++) all[i + 1] = rest[i];
                    res = multiply_all(all, 0, nr);
                    free(all);
                    expr_free(P);
                }
                free(poly); free(rest);
                return res;
            }
        }
        free(poly); free(rest);
    }
    return multiply_all(active, 0, na - 1);
}

static Expr* power_expand(Expr* base, int64_t exp) {
    if (exp == 0) return expr_new_integer(1);
    if (exp == 1) return expr_copy(base);
    
    Expr* res = expr_new_integer(1);
    Expr* b = expr_copy(base);
    int64_t e = exp;
    
    while (e > 0) {
        if (e % 2 == 1) {
            Expr* next_res = multiply_two(res, b);
            expr_free(res);
            res = next_res;
        }
        e /= 2;
        if (e > 0) {
            Expr* next_b = multiply_two(b, b);
            expr_free(b);
            b = next_b;
        }
    }
    expr_free(b);
    return res;
}

/* Two ceilings on the estimated monomial count of an expanded integer power.
 * Neither is a mathematical cap on degree or exponent: univariate and
 * low-dimensional expansions of ANY degree pass both, because the estimate
 * below is exact for them.  They differ only in what happens to a genuinely
 * high-dimensional multinomial that would exhaust memory:
 *
 *   EXPAND_FACTOR_CAP   — internal callers (Together, Apart, Cancel, the
 *     integrators, linear algebra, ...) reach `expr_expand` as a helper and
 *     need a *usable* expression back.  Above this modest ceiling the power is
 *     simply left factored, which is a valid, correct input for those
 *     algorithms and avoids needless combinatorial work.
 *
 *   EXPAND_OVERFLOW_CAP — the user-facing `Expand` never declines: it expands
 *     everything that plausibly fits in memory (each result term costs a few
 *     hundred bytes, so tens of millions of terms approach a multi-GB tree).
 *     Only beyond this genuine memory ceiling does it yield `Overflow[]`
 *     instead of an answer.  Heuristic and machine-independent; tune if needed. */
#define EXPAND_FACTOR_CAP   2.0e5
#define EXPAND_OVERFLOW_CAP 5.0e7

/* An upper bound on the size of an expanded (sub)expression, as a Newton-box
 * estimate: `terms` bounds the monomial count, and `deg` records, per distinct
 * kernel (indeterminate), the maximum total degree that kernel reaches.  Any
 * atom that is not a rational coefficient — a symbol, or an opaque head such as
 * Sin[x] or x^(1/2) — is treated as a kernel of degree 1, so the estimate is a
 * true upper bound for ANY expression, not just polynomials over Q. */
typedef struct {
    double     terms;
    struct KDeg { Expr* kernel; uint64_t hash; long deg; } *deg;
    size_t     n, cap;
} SizeEst;

static void se_free(SizeEst* s) { free(s->deg); s->deg = NULL; s->n = s->cap = 0; }

/* Record degree `d` for `kernel`, combining with any existing entry via `f`
 * (fmax for Plus alternatives, addition for Times/Power products). */
static void se_put_h(SizeEst* s, Expr* kernel, uint64_t h, long d, long (*combine)(long, long)) {
    /* The memoized structural hash screens the linear scan, so only a true
     * match (or a 64-bit collision) pays a deep expr_eq: a sum over many
     * distinct kernels -- g[x[i], x[j]] products, issue #112 -- otherwise did a
     * deep compare against every recorded kernel at every node. */
    for (size_t i = 0; i < s->n; i++) {
        if (s->deg[i].hash == h && expr_eq(s->deg[i].kernel, kernel)) {
            s->deg[i].deg = combine(s->deg[i].deg, d);
            return;
        }
    }
    if (s->n == s->cap) { s->cap = s->cap ? s->cap * 2 : 8; s->deg = realloc(s->deg, s->cap * sizeof(*s->deg)); }
    s->deg[s->n].kernel = kernel;
    s->deg[s->n].hash = h;
    s->deg[s->n].deg = d;
    s->n++;
}
static void se_put(SizeEst* s, Expr* kernel, long d, long (*combine)(long, long)) {
    se_put_h(s, kernel, expr_hash(kernel), d, combine);
}
static long comb_max(long a, long b) { return a > b ? a : b; }
static long comb_add(long a, long b) { return a + b; }

/* Bounding-box monomial count prod_kernel (deg + 1), clamped at `cap`. */
static double se_box(const SizeEst* s, double cap) {
    double b = 1.0;
    for (size_t i = 0; i < s->n && b <= cap; i++) b *= (double)s->deg[i].deg + 1.0;
    return b;
}

static SizeEst estimate_terms(const Expr* e, double cap);

/* Term bound for base^n given the base's estimate `c`: the tighter of the
 * multinomial count C(n + m - 1, m - 1) (m = base term count, exact when the
 * base terms are independent) and the bounding box (exact for a true
 * polynomial).  Fills `r`'s degree map with the base degrees scaled by n. */
static double se_power(const SizeEst* c, int64_t n, SizeEst* r, double cap) {
    double multinom = 1.0;                        /* C(n + m - 1, m - 1) */
    for (double i = 1.0; i <= c->terms - 1.0 && multinom <= cap; i += 1.0)
        multinom *= (double)((double)n + i) / i;
    for (size_t j = 0; j < c->n; j++)
        se_put_h(r, c->deg[j].kernel, c->deg[j].hash, (long)n * c->deg[j].deg, comb_max);
    double box = se_box(r, cap);
    return multinom < box ? multinom : box;
}

/* Recursively bound the number of monomials in the fully expanded `e`.  Always
 * returns a valid upper bound: collection during real expansion only reduces
 * the count.  The `cap` clamps intermediate products so the estimate is
 * overflow-safe even for astronomically large results. */
static SizeEst estimate_terms(const Expr* e, double cap) {
    SizeEst r = { 1.0, NULL, 0, 0 };
    if (!e) return r;

    switch (e->type) {
        case EXPR_INTEGER: case EXPR_REAL: case EXPR_BIGINT:
            return r;                                  /* numeric coefficient */
        case EXPR_SYMBOL:
            se_put(&r, (Expr*)e, 1, comb_max);
            return r;
        case EXPR_FUNCTION:
            break;
        default:
            se_put(&r, (Expr*)e, 1, comb_max);         /* opaque atom */
            return r;
    }

    const char* h = (e->data.function.head->type == EXPR_SYMBOL)
        ? e->data.function.head->data.symbol.name : "";
    size_t n = e->data.function.arg_count;

    if (h == SYM_Rational || h == SYM_Complex)
        return r;                                      /* numeric coefficient */

    if (h == SYM_Plus) {
        double sum = 0.0;
        for (size_t i = 0; i < n; i++) {
            SizeEst c = estimate_terms(e->data.function.args[i], cap);
            sum += c.terms; if (sum > cap) sum = cap + 1.0;
            for (size_t j = 0; j < c.n; j++) se_put_h(&r, c.deg[j].kernel, c.deg[j].hash, c.deg[j].deg, comb_max);
            se_free(&c);
        }
        double box = se_box(&r, cap);
        r.terms = sum < box ? sum : box;
        return r;
    }

    if (h == SYM_Times) {
        double prod = 1.0;
        for (size_t i = 0; i < n; i++) {
            SizeEst c = estimate_terms(e->data.function.args[i], cap);
            prod *= c.terms; if (prod > cap) prod = cap + 1.0;
            for (size_t j = 0; j < c.n; j++) se_put_h(&r, c.deg[j].kernel, c.deg[j].hash, c.deg[j].deg, comb_add);
            se_free(&c);
        }
        double box = se_box(&r, cap);
        r.terms = prod < box ? prod : box;
        return r;
    }

    if (h == SYM_Power && n == 2) {
        const Expr* ex = e->data.function.args[1];
        if (ex->type == EXPR_INTEGER && ex->data.integer > 0) {
            SizeEst c = estimate_terms(e->data.function.args[0], cap);
            r.terms = se_power(&c, ex->data.integer, &r, cap);
            se_free(&c);
            return r;
        }
        if (ex->type == EXPR_INTEGER && ex->data.integer == 0)
            return r;                                  /* x^0 -> 1 */
        /* negative / fractional / symbolic exponent: opaque kernel */
        se_put(&r, (Expr*)e, 1, comb_max);
        return r;
    }

    /* any other head (Sin, Log, ...): opaque kernel */
    se_put(&r, (Expr*)e, 1, comb_max);
    return r;
}

/* The plain term-count bound, with no kernel-degree bookkeeping: a sum adds
 * its terms' counts, a product multiplies them, base^n takes the multinomial
 * count, and anything else is one term.  estimate_terms returns the minimum of
 * this same count and a bounding box, so this is never below it -- when it fits
 * under `cap`, so does the refined estimate, and the allocating walk is
 * skipped.  Clamped at cap + 1. */
static double quick_term_bound(const Expr* e, double cap) {
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL)
        return 1.0;
    const char* h = e->data.function.head->data.symbol.name;
    size_t n = e->data.function.arg_count;
    if (h == SYM_Plus) {
        double sum = 0.0;
        for (size_t i = 0; i < n && sum <= cap; i++)
            sum += quick_term_bound(e->data.function.args[i], cap);
        return sum > cap ? cap + 1.0 : sum;
    }
    if (h == SYM_Times) {
        double prod = 1.0;
        for (size_t i = 0; i < n && prod <= cap; i++)
            prod *= quick_term_bound(e->data.function.args[i], cap);
        return prod > cap ? cap + 1.0 : prod;
    }
    if (h == SYM_Power && n == 2) {
        const Expr* x = e->data.function.args[1];
        if (x->type != EXPR_INTEGER || x->data.integer <= 0) return 1.0;
        double m = quick_term_bound(e->data.function.args[0], cap);
        double multinom = 1.0;                    /* C(k + m - 1, m - 1) */
        for (double i = 1.0; i <= m - 1.0 && multinom <= cap; i += 1.0)
            multinom *= ((double)x->data.integer + i) / i;
        return multinom > cap ? cap + 1.0 : multinom;
    }
    return 1.0;
}

/* Upper bound on the expanded monomial count of `e`, clamped at `cap`. */
static double estimate_expand_terms(const Expr* e, double cap) {
    double quick = quick_term_bound(e, cap);
    if (quick <= cap) return quick;
    SizeEst s = estimate_terms(e, cap);
    double t = s.terms;
    se_free(&s);
    return t;
}

/* Core expander.  `overflow_mode` selects the behavior for a power whose
 * expansion is estimated too large: user-facing Expand (true) uses the memory
 * ceiling and yields Overflow[]; internal helpers (false) use the modest factor
 * ceiling and leave the power factored.  The flag is threaded through every
 * recursive call so an oversized subexpression is handled consistently; because
 * Plus/Times absorb Overflow[], an oversized part collapses the whole tree to
 * Overflow[] in user-facing mode. */
static Expr* expr_expand_impl_b(Expr* e, Expr* patt, bool overflow_mode, bool bounded);

static bool is_plus_node(const Expr* e) {
    return e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == SYM_Plus;
}
/* Does expanding `e` multiply sums together -- a power of a sum, or a product
 * with two or more sum factors, anywhere in its Plus/Times/Power skeleton?
 * Only then is the packed kernel expander worth its conversions: distributing
 * one monomial over an already-expanded sum (g[a, b] * <10395 terms>, the Dirac
 * trace's every step) is linear and the classical path keeps the terms in
 * canonical order, where FLINT's output has to be re-sorted. */
static bool expand_needs_multiplication(const Expr* e) {
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    size_t n = e->data.function.arg_count;
    if (h == SYM_Power && n == 2) {
        const Expr* x = e->data.function.args[1];
        if (!(x->type == EXPR_INTEGER && x->data.integer >= 1)) return false;
        if (is_plus_node(e->data.function.args[0])) return x->data.integer >= 2;
        return expand_needs_multiplication(e->data.function.args[0]);
    }
    if (h == SYM_Times) {
        size_t sums = 0;
        for (size_t i = 0; i < n; i++) {
            const Expr* f = e->data.function.args[i];
            if (is_plus_node(f)) { if (++sums >= 2) return true; continue; }
            if (expand_needs_multiplication(f)) return true;
        }
        return false;
    }
    if (h == SYM_Plus) {
        for (size_t i = 0; i < n; i++)
            if (expand_needs_multiplication(e->data.function.args[i])) return true;
        return false;
    }
    return false;
}

/* No user DownValues/UpValues on Plus, Times or Power (Unprotect[Times];
 * Times[a, b] := ...): the kernel expander collects products before any such
 * rule could see them. */
static bool expand_arith_heads_rule_free(void) {
    const char* hs[3] = { SYM_Plus, SYM_Times, SYM_Power };
    for (int i = 0; i < 3; i++) {
        SymbolDef* d = symtab_get_def(hs[i]);
        if (!d || d->down_values || d->sub_values) return false;
#if UP_VALUES
        if (d->up_values) return false;
#endif
    }
    return true;
}

static Expr* expr_expand_impl(Expr* e, Expr* patt, bool overflow_mode) {
    return expr_expand_impl_b(e, patt, overflow_mode, /*bounded=*/false);
}

/* `bounded` is true when an enclosing Plus/Times/Power has already estimated
 * the expansion within the ceiling.  A subexpression's estimate never exceeds
 * its parent's (term counts and kernel degrees only grow going up the tree),
 * so the recursion skips re-estimating: re-running estimate_terms at every
 * level walked each subtree once per ancestor, half the cost of an Expand of a
 * kernel product (issue #112).  FLINT is still tried at each level. */
/* A Times with nothing to distribute: no factor is a Plus or a positive
 * integer power of one.  Expanding it would only multiply the factors back
 * together.  Restricted to a node the evaluator has stamped as a fixed point,
 * so it is already canonical: internal callers also hand raw trees (Times[1, a]
 * from a FLINT conversion) that they rely on Expand to evaluate. */
static bool times_already_expanded(const Expr* e, Expr* patt) {
    if (eval_node_stamp(e) == 0) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        const Expr* f = e->data.function.args[i];
        if (f->type != EXPR_FUNCTION || f->data.function.head->type != EXPR_SYMBOL) continue;
        /* Expand[e, patt] leaves a factor free of patt as it is. */
        if (patt && !expr_contains_patt((Expr*)f, patt)) continue;
        const char* h = f->data.function.head->data.symbol.name;
        if (h == SYM_Plus) return false;
        if (h == SYM_Power && f->data.function.arg_count == 2) {
            const Expr* b = f->data.function.args[0];
            const Expr* x = f->data.function.args[1];
            if (b->type == EXPR_FUNCTION && b->data.function.head->type == EXPR_SYMBOL &&
                b->data.function.head->data.symbol.name == SYM_Plus &&
                x->type == EXPR_INTEGER && x->data.integer > 0)
                return false;
        }
    }
    return true;
}

static Expr* expr_expand_impl_b(Expr* e, Expr* patt, bool overflow_mode, bool bounded) {
    if (!e) return NULL;
    if (patt && !expr_contains_patt(e, patt)) return expr_copy(e);

    if (e->type != EXPR_FUNCTION) return expr_copy(e);

    const char* head = e->data.function.head->type == EXPR_SYMBOL ? e->data.function.head->data.symbol.name : "";

    /* Already expanded: return the node itself, before the FLINT attempt and
     * the classical re-multiplication.  Expanding an expanded sum used to
     * rebuild every product term factor by factor (issue #112: ~6 Times
     * evaluations per term of a 10395-term sum). */
    if (head == SYM_Times && times_already_expanded(e, patt))
        return expr_copy(e);

    /* Fast path: for a plain (single-argument) Expand of an arithmetic head,
     * size-check the result and hand the whole expansion to FLINT, which
     * distributes and collects in packed fmpq_mpoly arithmetic — vastly faster
     * than the generic Expr multiply on dense, high-degree inputs.  The estimate
     * is an upper bound on the monomial count:
     *   - above the ceiling, user-facing Expand yields Overflow[] (it never
     *     silently declines); an internal helper instead falls through to the
     *     classical path, which leaves an oversized power factored — a valid
     *     input for its caller.
     *   - within the ceiling, try FLINT; if it declines (not a polynomial over
     *     Q — a transcendental head, symbolic exponent, inexact coefficient),
     *     fall through to the classical distributor, which still expands the
     *     polynomial parts of a mixed expression via this same fast path on
     *     recursion. */
    double cap = overflow_mode ? EXPAND_OVERFLOW_CAP : EXPAND_FACTOR_CAP;
    /* Plus/Times/Power children are inside this level's estimate; any other
     * head is an opaque kernel to estimate_terms, so it bounds nothing below. */
    bool child_bounded = false;
    if (patt == NULL &&
        (head == SYM_Plus || head == SYM_Times || head == SYM_Power)) {
        double est = bounded ? 0.0 : estimate_expand_terms(e, cap);
        child_bounded = est <= cap;
        if (est > cap) {
            if (overflow_mode)
                return expr_new_function(expr_new_symbol(SYM_Overflow), NULL, 0);
            /* internal mode: fall through to leave oversized powers factored */
        } else if (flint_bridge_available()) {
            Expr* fast = flint_expand_polynomial(e);
            if (fast) return fast;
            /* Field-coefficient polynomials (over one Q(theta), e.g. the
             * ParallelMixedTower ansatz over Q(i) or Q(sqrt d)) are rejected by
             * the rational-only expander above; expand them natively instead of
             * distributing term-by-term through the evaluator. */
            Expr* fastf = flint_expand_polynomial_field(e);
            if (fastf) return fastf;
            /* Opaque kernels (f[1], g[x[i], x[j]], Sin[x]) as generators: the
             * whole expansion in packed arithmetic instead of term-by-term
             * distribution.  Not under user rules for Plus/Times/Power, which
             * the classical path applies product by product.  Evaluated here:
             * internal callers got evaluated forms from the classical path. */
            if (expand_needs_multiplication(e) && expand_arith_heads_rule_free()) {
                Expr* fastk = flint_expand_polynomial_kernels(e);
                if (fastk) return eval_and_free(fastk);
            }
        }
    }

    // Thread over lists, equations, inequalities, logic. Inequality has
    // operator-symbol slots at odd indices that must be passed through.
    if (head == SYM_List || head == SYM_Equal || head == SYM_Less ||
        head == SYM_LessEqual || head == SYM_Greater || head == SYM_GreaterEqual ||
        head == SYM_Inequality ||
        head == SYM_And || head == SYM_Or || head == SYM_Not) {
        bool is_ineq = (head == SYM_Inequality);
        Expr** args = malloc(sizeof(Expr*) * e->data.function.arg_count);
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            if (is_ineq && (i & 1u) == 1) {
                args[i] = expr_copy(e->data.function.args[i]);
            } else {
                args[i] = expr_expand_impl(e->data.function.args[i], patt, overflow_mode);
            }
        }
        Expr* res = eval_and_free(expr_new_function(expr_copy(e->data.function.head), args, e->data.function.arg_count));
        free(args);
        return res;
    }

    if (head == SYM_Plus) {
        Expr** args = malloc(sizeof(Expr*) * e->data.function.arg_count);
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            args[i] = expr_expand_impl_b(e->data.function.args[i], patt, overflow_mode, child_bounded);
        }
        /* Every term came back as itself: the sum is already expanded, so
         * share it rather than re-evaluate an identical Plus (same fixed-point
         * guard as times_already_expanded). */
        if (eval_node_stamp(e) != 0) {
            bool same = true;
            for (size_t i = 0; i < e->data.function.arg_count && same; i++)
                same = args[i] == e->data.function.args[i];
            if (same) {
                for (size_t i = 0; i < e->data.function.arg_count; i++) expr_free(args[i]);
                free(args);
                return expr_copy(e);
            }
        }
        Expr* res = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), args, e->data.function.arg_count));
        free(args);
        return res;
    }

    if (head == SYM_Times) {
        size_t count = e->data.function.arg_count;
        if (count == 0) return expr_new_integer(1);

        /* Two-arg Expand[expr, patt] leaves parts free of patt unexpanded.
         * Partition the factors: pattern-free factors are carried as an
         * atomic coefficient (never distributed into, never expanded), and
         * only pattern-containing factors are expanded and multiplied out.
         * With patt == NULL every factor is active (expr_contains_patt returns
         * true), recovering plain single-arg Expand. */
        Expr** active = malloc(sizeof(Expr*) * count);
        Expr** freef  = malloc(sizeof(Expr*) * count);
        size_t na = 0, nf = 0;
        for (size_t i = 0; i < count; i++) {
            Expr* arg = e->data.function.args[i];
            if (patt && !expr_contains_patt(arg, patt)) {
                freef[nf++] = expr_copy(arg);
            } else {
                active[na++] = expr_expand_impl_b(arg, patt, overflow_mode, child_bounded);
            }
        }

        /* FLINT the polynomial sub-product only in the plain single-argument
         * case (patt == NULL), where the whole-expression size was already
         * bounded by the top-level fast path; the two-argument selective Expand
         * keeps the generic multiplier. */
        Expr* active_result = multiply_active(active, na,
                                              patt == NULL && flint_bridge_available());
        for (size_t i = 0; i < na; i++) expr_free(active[i]);
        free(active);

        if (nf == 0) {
            free(freef);
            return active_result;
        }

        /* Build the unexpanded free coefficient (a single Times of the
         * pattern-free factors). */
        Expr* free_coeff;
        if (nf == 1) {
            free_coeff = freef[0]; /* take ownership */
        } else {
            free_coeff = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), freef, nf));
        }
        free(freef);

        /* Distribute the free coefficient over each summand of the expanded
         * active part, keeping the coefficient itself unexpanded. */
        Expr* ret;
        if (active_result->type == EXPR_FUNCTION
            && active_result->data.function.head->type == EXPR_SYMBOL
            && active_result->data.function.head->data.symbol.name == SYM_Plus) {
            size_t k = active_result->data.function.arg_count;
            Expr** terms = malloc(sizeof(Expr*) * k);
            for (size_t i = 0; i < k; i++) {
                Expr* t_args[2] = { expr_copy(free_coeff),
                                    expr_copy(active_result->data.function.args[i]) };
                terms[i] = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), t_args, 2));
            }
            ret = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), terms, k));
            free(terms);
        } else {
            Expr* t_args[2] = { expr_copy(free_coeff), expr_copy(active_result) };
            ret = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), t_args, 2));
        }
        expr_free(free_coeff);
        expr_free(active_result);
        return ret;
    }

    if (head == SYM_Power && e->data.function.arg_count == 2) {
        Expr* base = e->data.function.args[0];
        Expr* exp = e->data.function.args[1];
        if (exp->type == EXPR_INTEGER && exp->data.integer > 0) {
            int64_t n = exp->data.integer;
            Expr* exp_base = expr_expand_impl_b(base, patt, overflow_mode, child_bounded);
            /* Nothing to distribute: a power of a non-sum that expanded to
             * itself (x^k, Sin[x]^2) is already expanded, as a stamped fixed
             * point.  Rebuilding it multiplied x by itself k times. */
            if (exp_base == base && eval_node_stamp(e) != 0 &&
                !(base->type == EXPR_FUNCTION && base->data.function.head->type == EXPR_SYMBOL &&
                  base->data.function.head->data.symbol.name == SYM_Plus)) {
                expr_free(exp_base);
                return expr_copy(e);
            }
            /* Reached only when the top-level FLINT fast path did not handle
             * this power (FLINT absent, a non-polynomial base, or a
             * pattern-restricted Expand).  Gate on the estimated result size and
             * fall back to the generic distributor. */
            double pcap = overflow_mode ? EXPAND_OVERFLOW_CAP : EXPAND_FACTOR_CAP;
            SizeEst be = estimate_terms(exp_base, pcap);
            SizeEst pe = { 0.0, NULL, 0, 0 };
            double est = se_power(&be, n, &pe, pcap);
            se_free(&be); se_free(&pe);
            if (est <= pcap) {
                Expr* res = power_expand(exp_base, n);
                expr_free(exp_base);
                return res;
            }
            expr_free(exp_base);
            if (overflow_mode)
                return expr_new_function(expr_new_symbol(SYM_Overflow), NULL, 0);
            return expr_copy(e); /* internal: leave factored */
        }
        // For negative integer or non-integer power, we still don't go into subexpressions
        return expr_copy(e);
    }

    // Default: do not go into subexpressions
    return expr_copy(e);
}

/* Internal expander (public API).  Leaves an oversized power factored rather
 * than yielding Overflow[], so callers such as Together/Cancel/Apart and the
 * integrators always receive a usable expression. */
Expr* expr_expand_patt(Expr* e, Expr* patt) {
    return expr_expand_impl(e, patt, /*overflow_mode=*/false);
}

Expr* expr_expand(Expr* e) {
    return expr_expand_impl(e, NULL, /*overflow_mode=*/false);
}

/* User-facing Expand[]: never silently declines — an expansion too large to fit
 * in memory yields Overflow[]. */
/* The trailing options of Expand / ExpandAll[expr, (patt,) opts]: Trig ->
 * True|False and Modulus -> m (0 or a positive integer).  *argc is cut back
 * to the positional count; false for any other setting, which leaves the
 * call as it stands rather than answered as if it were the default. */
static Expr* expr_expand_all_impl(Expr* e, Expr* patt, bool overflow_mode);

static bool expand_read_options(Expr* res, size_t* argc, bool* trig, Expr** modulus) {
    while ((*argc) > 1) {
        Expr* o = res->data.function.args[(*argc) - 1];
        if (!(o->type == EXPR_FUNCTION && o->data.function.arg_count == 2 &&
              (head_is(o, SYM_Rule) || head_is(o, SYM_RuleDelayed)) &&
              o->data.function.args[0]->type == EXPR_SYMBOL))
            break;
        const char* name = o->data.function.args[0]->data.symbol.name;
        Expr* v = o->data.function.args[1];
        if (name == SYM_Trig) {
            if (v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_True) *trig = true;
            else if (!(v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_False)) return false;
        } else if (name == SYM_Modulus) {
            if (v->type == EXPR_INTEGER && v->data.integer == 0) *modulus = NULL;
            else if ((v->type == EXPR_INTEGER && v->data.integer > 0) ||
                     (v->type == EXPR_BIGINT && mpz_sgn(v->data.bigint) > 0)) *modulus = v;
            else return false;
        } else {
            break;                                     /* not an option: a pattern */
        }
        (*argc)--;
    }
    return true;
}

/* Does `e` hold the Overflow[] sentinel anywhere? */
static bool expand_has_overflow(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Overflow &&
        e->data.function.arg_count == 0)
        return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (expand_has_overflow(e->data.function.args[i])) return true;
    return false;
}

/* Expand (all = false) or ExpandAll (all = true) of `subject` under the
 * options read by expand_read_options.
 *
 * Overflow[] past the memory ceiling is an answer for the user only.  A call
 * from inside another builtin (Simplify's trig-rational pass, Together's and
 * Cancel's helpers, the integrators: ~70 sites in src/simp alone reach Expand
 * through the evaluator) needs a value: Overflow[] there is not one, yet it
 * enters the caller's arithmetic, and Overflow[]/Overflow[] is Indeterminate.
 * That is how Simplify answered Indeterminate for a 1152-leaf algebraic
 * derivative (its denominator rationalisation multiplied a 530k-leaf
 * denominator by its conjugate).  Such a call gets its subject back,
 * unexpanded: the same value, so every identity the caller then applies stays
 * an identity, and the caller's own size gates judge the result. */
static Expr* expand_with_options_impl(Expr* subject, Expr* patt, bool trig, Expr* modulus, bool all);

static Expr* expand_with_options(Expr* subject, Expr* patt, bool trig, Expr* modulus, bool all) {
    Expr* ret = expand_with_options_impl(subject, patt, trig, modulus, all);
    if (ret && eval_builtin_depth() > 1 && expand_has_overflow(ret) && !expand_has_overflow(subject)) {
        expr_free(ret);
        return expr_copy(subject);
    }
    return ret;
}

static Expr* expand_with_options_impl(Expr* subject, Expr* patt, bool trig, Expr* modulus, bool all) {
    Expr* expanded_trig = NULL;
    if (trig) {
        Expr* a[1] = { expr_copy(subject) };
        expanded_trig = eval_and_free(expr_new_function(expr_new_symbol(SYM_TrigExpand), a, 1));
        subject = expanded_trig;
    }
    Expr* ret = all ? expr_expand_all_impl(subject, patt, /*overflow_mode=*/true)
                    : expr_expand_impl(subject, patt, /*overflow_mode=*/true);
    if (expanded_trig) expr_free(expanded_trig);
    if (ret && modulus) {
        Expr* a[2] = { ret, expr_copy(modulus) };
        Expr* red = eval_and_free(expr_new_function(expr_new_symbol(SYM_PolynomialMod), a, 2));
        if (!red || head_is(red, SYM_PolynomialMod)) {
            if (red) expr_free(red);
            return NULL;
        }
        ret = red;
    }
    return ret;
}

Expr* builtin_expand(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 1 || res->data.function.arg_count > 4) return NULL;
    /* Expand[x -> (a + b)^2] is x -> a^2 + 2 a b + b^2: a Rule, relation or
     * logical connective threads, as in the reference. */
    {
        Expr* t = alg_thread_call(res);
        if (t) return t;
    }
    /* Expand[expr, opts] / Expand[expr, patt, opts]: a trailing Rule whose
     * left side is one of Expand's option names is an option, never the
     * pattern -- read as patt, Trig -> False made every part "free of the
     * pattern" and nothing expanded.
     *
     * Trig -> True first expands trigonometric functions of sums and multiples
     * (TrigExpand), so Expand[Cos[x + y], Trig -> True] is
     * Cos[x] Cos[y] - Sin[x] Sin[y]; Modulus -> m (a positive integer) reduces
     * the expanded coefficients modulo m, so Expand[(1 + x)^3, Modulus -> 2] is
     * 1 + x + x^2 + x^3 (audit Expand#2/#3).  Any other setting is left as it
     * stands rather than answered as if it were the default. */
    size_t argc = res->data.function.arg_count;
    bool trig = false;
    Expr* modulus = NULL;
    if (!expand_read_options(res, &argc, &trig, &modulus)) return NULL;
    if (argc > 2) return NULL;
    Expr* patt = NULL;
    if (argc == 2) patt = res->data.function.args[1];
    return expand_with_options(res->data.function.args[0], patt, trig, modulus, false);
}

/* A negative integer exponent of any size (ExpandNumerator's denominator
 * test: (1 + x)^(-10^20) is a denominator too; audit ExpandNumerator#1). */
static bool is_negative_integer_exp(const Expr* exp) {
    return (exp->type == EXPR_INTEGER && exp->data.integer < 0) ||
           (exp->type == EXPR_BIGINT && mpz_sgn(exp->data.bigint) < 0);
}

/* Returns true when e has the form Power[base, k] with k a negative integer. */
static bool is_negative_int_power(Expr* e) {
    if (e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type != EXPR_SYMBOL) return false;
    if (e->data.function.head->data.symbol.name != SYM_Power) return false;
    if (e->data.function.arg_count != 2) return false;
    Expr* exp = e->data.function.args[1];
    return exp->type == EXPR_INTEGER && exp->data.integer < 0;
}

/* Threading head test: ExpandNumerator/ExpandDenominator descend into List,
 * Equal, Unequal, Less, LessEqual, Greater, GreaterEqual, Inequality, And,
 * Or, Not, and Plus. (Plus is handled because the operations apply
 * per-summand.) */
static bool is_thread_head(const char* head) {
    return head == SYM_List || head == SYM_Equal ||
           head == SYM_Unequal || head == SYM_Less ||
           head == SYM_LessEqual || head == SYM_Greater ||
           head == SYM_GreaterEqual || head == SYM_Inequality ||
           head == SYM_And ||
           head == SYM_Or || head == SYM_Not ||
           head == SYM_Xor || head == SYM_Implies || head == SYM_Rule ||
           head == SYM_Plus;
}

Expr* expr_expand_numerator(Expr* e) {
    if (!e) return NULL;
    if (e->type != EXPR_FUNCTION) return expr_copy(e);

    const char* head = (e->data.function.head->type == EXPR_SYMBOL)
        ? e->data.function.head->data.symbol.name : "";

    if (is_thread_head(head)) {
        bool is_ineq = (head == SYM_Inequality);
        size_t n = e->data.function.arg_count;
        Expr** args = malloc(sizeof(Expr*) * (n > 0 ? n : 1));
        for (size_t i = 0; i < n; i++) {
            if (is_ineq && (i & 1u) == 1)
                args[i] = expr_copy(e->data.function.args[i]);
            else
                args[i] = expr_expand_numerator(e->data.function.args[i]);
        }
        Expr* ret = eval_and_free(expr_new_function(expr_copy(e->data.function.head), args, n));
        free(args);
        return ret;
    }

    if (head == SYM_Times) {
        size_t n = e->data.function.arg_count;
        Expr** num_args = malloc(sizeof(Expr*) * (n > 0 ? n : 1));
        Expr** den_args = malloc(sizeof(Expr*) * (n > 0 ? n : 1));
        size_t nc = 0, dc = 0;
        for (size_t i = 0; i < n; i++) {
            Expr* arg = e->data.function.args[i];
            if (head_is(arg, SYM_Power) && arg->data.function.arg_count == 2 &&
                is_negative_integer_exp(arg->data.function.args[1])) {
                den_args[dc++] = expr_copy(arg);
            } else {
                num_args[nc++] = expr_copy(arg);
            }
        }

        Expr* num;
        if (nc == 0) {
            num = expr_new_integer(1);
        } else if (nc == 1) {
            num = num_args[0]; /* takes ownership */
        } else {
            num = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), num_args, nc));
        }
        free(num_args);

        Expr* expanded_num = expr_expand(num);
        expr_free(num);

        if (dc == 0) {
            free(den_args);
            return expanded_num;
        }

        Expr** result_args = malloc(sizeof(Expr*) * (dc + 1));
        result_args[0] = expanded_num;
        for (size_t i = 0; i < dc; i++) result_args[i + 1] = den_args[i];
        free(den_args);
        Expr* ret = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), result_args, dc + 1));
        free(result_args);
        return ret;
    }

    if (head == SYM_Power && e->data.function.arg_count == 2) {
        Expr* exp = e->data.function.args[1];
        if (is_negative_integer_exp(exp)) {
            /* Pure denominator: ExpandNumerator leaves it unchanged. */
            return expr_copy(e);
        }
        /* Positive integer power (or symbolic): try to expand at the top level. */
        return expr_expand(e);
    }

    return expr_copy(e);
}

Expr* expr_expand_denominator(Expr* e) {
    if (!e) return NULL;
    if (e->type != EXPR_FUNCTION) return expr_copy(e);

    const char* head = (e->data.function.head->type == EXPR_SYMBOL)
        ? e->data.function.head->data.symbol.name : "";

    if (is_thread_head(head)) {
        bool is_ineq = (head == SYM_Inequality);
        size_t n = e->data.function.arg_count;
        Expr** args = malloc(sizeof(Expr*) * (n > 0 ? n : 1));
        for (size_t i = 0; i < n; i++) {
            if (is_ineq && (i & 1u) == 1)
                args[i] = expr_copy(e->data.function.args[i]);
            else
                args[i] = expr_expand_denominator(e->data.function.args[i]);
        }
        Expr* ret = eval_and_free(expr_new_function(expr_copy(e->data.function.head), args, n));
        free(args);
        return ret;
    }

    if (head == SYM_Times) {
        size_t n = e->data.function.arg_count;
        Expr** num_args = malloc(sizeof(Expr*) * (n > 0 ? n : 1));
        Expr** den_pos = malloc(sizeof(Expr*) * (n > 0 ? n : 1));
        size_t nc = 0, dc = 0;
        for (size_t i = 0; i < n; i++) {
            Expr* arg = e->data.function.args[i];
            if (is_negative_int_power(arg)) {
                Expr* base = arg->data.function.args[0];
                int64_t k = -arg->data.function.args[1]->data.integer; /* k > 0 */
                den_pos[dc++] = eval_and_free(expr_new_function(
                    expr_new_symbol(SYM_Power),
                    (Expr*[]){expr_copy(base), expr_new_integer(k)}, 2));
            } else {
                num_args[nc++] = expr_copy(arg);
            }
        }

        if (dc == 0) {
            for (size_t i = 0; i < nc; i++) expr_free(num_args[i]);
            free(num_args);
            free(den_pos);
            return expr_copy(e);
        }

        Expr* den_product;
        if (dc == 1) {
            den_product = den_pos[0];
        } else {
            den_product = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), den_pos, dc));
        }
        free(den_pos);

        Expr* expanded_den = expr_expand(den_product);
        expr_free(den_product);

        Expr* den_inv = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
            (Expr*[]){expanded_den, expr_new_integer(-1)}, 2));

        Expr** result_args = malloc(sizeof(Expr*) * (nc + 1));
        for (size_t i = 0; i < nc; i++) result_args[i] = num_args[i];
        result_args[nc] = den_inv;
        free(num_args);
        Expr* ret = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), result_args, nc + 1));
        free(result_args);
        return ret;
    }

    if (head == SYM_Power && e->data.function.arg_count == 2) {
        Expr* exp = e->data.function.args[1];
        if (exp->type == EXPR_INTEGER && exp->data.integer < 0) {
            int64_t k = -exp->data.integer;
            Expr* base = e->data.function.args[0];
            Expr* pos = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
                (Expr*[]){expr_copy(base), expr_new_integer(k)}, 2));
            Expr* expanded = expr_expand(pos);
            expr_free(pos);
            Expr* ret = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
                (Expr*[]){expanded, expr_new_integer(-1)}, 2));
            return ret;
        }
        return expr_copy(e);
    }

    return expr_copy(e);
}

/* ------------------------------------------------------------------------- *
 *  ExpandAll — expand products and integer powers in EVERY part of expr.
 *
 *  Where Expand only distributes at the top level, ExpandAll recurses into
 *  every subexpression (function heads and arguments, exponents, and the bases
 *  of denominators), applying Expand (and ExpandDenominator) at each node.  It
 *  is a thin driver over expr_expand_impl: the recursion reaches the parts that
 *  a top-level Expand leaves untouched, and expr_expand_impl does the actual
 *  distribution once the children are already expanded.
 * ------------------------------------------------------------------------- */
/* Does a term of `e` (a Times, or each summand of a Plus) carry two or more
 * reciprocal factors with a compound base?  Only those need their
 * denominators combined. */
static bool expand_term_reciprocals(const Expr* t) {
    if (!head_is((Expr*)t, SYM_Times)) return false;
    size_t k = 0;
    for (size_t i = 0; i < t->data.function.arg_count; i++) {
        const Expr* f = t->data.function.args[i];
        if (head_is((Expr*)f, SYM_Power) && f->data.function.arg_count == 2 &&
            f->data.function.args[1]->type == EXPR_INTEGER &&
            f->data.function.args[1]->data.integer < 0 &&
            f->data.function.args[0]->type == EXPR_FUNCTION) k++;
    }
    return k >= 2;
}

static bool expand_has_compound_reciprocals(const Expr* e) {
    if (head_is((Expr*)e, SYM_Plus)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (expand_term_reciprocals(e->data.function.args[i])) return true;
        return false;
    }
    return expand_term_reciprocals(e);
}

static Expr* expr_expand_all_impl(Expr* e, Expr* patt, bool overflow_mode) {
    if (!e) return NULL;
    /* Two-arg ExpandAll[expr, patt]: leave parts free of patt untouched. */
    if (patt && !expr_contains_patt(e, patt)) return expr_copy(e);
    if (e->type != EXPR_FUNCTION) return expr_copy(e);

    size_t n = e->data.function.arg_count;
    const char* head = (e->data.function.head->type == EXPR_SYMBOL)
        ? e->data.function.head->data.symbol.name : "";

    /* Denominator factor: Power[base, negative-integer].  Recurse into the base,
     * expand it to the positive power, and keep the reciprocal, mirroring
     * ExpandDenominator.  A surrounding Times later distributes the numerator
     * across the expanded denominator.  patt is honoured by the recursive guard
     * on the base (base free of patt returns unchanged). */
    if (head == SYM_Power && n == 2 &&
        e->data.function.args[1]->type == EXPR_INTEGER &&
        e->data.function.args[1]->data.integer < 0) {
        Expr* base = e->data.function.args[0];
        int64_t k = -e->data.function.args[1]->data.integer;   /* k > 0 */
        Expr* ib = expr_expand_all_impl(base, patt, overflow_mode);
        Expr* pos = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
                        (Expr*[]){ ib, expr_new_integer(k) }, 2));
        Expr* pos_ex = expr_expand_impl(pos, patt, overflow_mode);
        expr_free(pos);
        Expr* ret = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
                        (Expr*[]){ pos_ex, expr_new_integer(-1) }, 2));
        return ret;
    }

    /* Bottom-up: ExpandAll the head and every argument, rebuild, then Expand
     * this level.  Inequality carries operator-symbol slots at odd indices that
     * must be passed through untouched. */
    bool is_ineq = (head == SYM_Inequality);
    /* Held positions are passed through: expanding inside HoldForm[x] would
     * rebuild and evaluate x; held parts stay untouched. */
    uint32_t hattr = (e->data.function.head->type == EXPR_SYMBOL)
        ? get_attributes(e->data.function.head->data.symbol.name) : 0;
    bool hold_all  = (hattr & (ATTR_HOLDALL | ATTR_HOLDALLCOMPLETE)) != 0;
    /* The logical connectives hold their operands only to short-circuit, not
     * to keep them unexpanded: ExpandAll[f[(x + y)^2] && g[(x + y)^2]] expands
     * inside both (audit ExpandAll#2). */
    if (head == SYM_And || head == SYM_Or) { hold_all = false; hattr = 0; }
    Expr* new_head = expr_expand_all_impl(e->data.function.head, patt, overflow_mode);
    Expr** args = malloc(sizeof(Expr*) * (n > 0 ? n : 1));
    for (size_t i = 0; i < n; i++) {
        bool held = hold_all || (i == 0 && (hattr & ATTR_HOLDFIRST)) ||
                    (i > 0 && (hattr & ATTR_HOLDREST));
        if ((is_ineq && (i & 1u) == 1) || held)
            args[i] = expr_copy(e->data.function.args[i]);
        else
            args[i] = expr_expand_all_impl(e->data.function.args[i], patt, overflow_mode);
    }
    Expr* rebuilt = eval_and_free(expr_new_function(new_head, args, n));
    free(args);

    Expr* result = expr_expand_impl(rebuilt, patt, overflow_mode);
    expr_free(rebuilt);
    /* A product of reciprocals is ONE denominator, expanded too:
     * ExpandAll[1/((x + 1)(x + 2))] is 1/(2 + 3 x + x^2) (audit ExpandAll#1;
     * each reciprocal factor was expanded on its own, and nothing combined
     * them). */
    if (!patt && result && (head_is(result, SYM_Times) || head_is(result, SYM_Plus)) &&
        expand_has_compound_reciprocals(result)) {
        Expr* d = expr_expand_denominator(result);
        if (d) { expr_free(result); result = d; }
    }
    return result;
}

/* Internal ExpandAll (public API): leaves oversized powers factored. */
Expr* expr_expand_all_patt(Expr* e, Expr* patt) {
    return expr_expand_all_impl(e, patt, /*overflow_mode=*/false);
}

Expr* expr_expand_all(Expr* e) {
    return expr_expand_all_impl(e, NULL, /*overflow_mode=*/false);
}

/* Print `ExpandAll::argt: ExpandAll called with N arguments; 1 or 2 arguments
 * are expected.` to stderr, matching Mathematica's variable-arity diagnostic. */
static Expr* expand_all_emit_argt(size_t argc) {
    mth_message("ExpandAll", "argt", "ExpandAll called with %zu argument%s; 1 or 2 arguments are expected.", argc, argc == 1 ? "" : "s");
    return NULL;
}

/* User-facing ExpandAll[]: like Expand, an expansion too large to fit in memory
 * yields Overflow[] rather than silently declining. */
Expr* builtin_expand_all(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    bool trig = false;
    Expr* modulus = NULL;
    /* ExpandAll[expr, Modulus -> 2] reads its options as Expand does; the
     * rule was taken for the pattern (audit ExpandAll#3). */
    if (argc >= 2 && !expand_read_options(res, &argc, &trig, &modulus)) return NULL;
    if (argc < 1 || argc > 2) return expand_all_emit_argt(argc);
    Expr* patt = (argc == 2) ? res->data.function.args[1] : NULL;
    return expand_with_options(res->data.function.args[0], patt, trig, modulus, true);
}

Expr* builtin_expand_numerator(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    return expr_expand_numerator(res->data.function.args[0]);
}

Expr* builtin_expand_denominator(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    return expr_expand_denominator(res->data.function.args[0]);
}

void expand_init(void) {
    symtab_add_builtin("Expand", builtin_expand);
    symtab_get_def("Expand")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("ExpandNumerator", builtin_expand_numerator);
    symtab_get_def("ExpandNumerator")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("ExpandDenominator", builtin_expand_denominator);
    symtab_get_def("ExpandDenominator")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("ExpandAll", builtin_expand_all);
    symtab_get_def("ExpandAll")->attributes |= ATTR_PROTECTED;
}
