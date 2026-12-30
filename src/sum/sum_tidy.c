/*
 * sum_tidy.c -- presentation of a closed form in the summation bounds' symbols.
 *
 * A definite sum to a symbolic bound, Sum[f, {k, 0, n}], is a function of the
 * integer n.  The hypergeometric theorems and the recurrence solver hand back
 * that function in the raw shape of their own derivation:
 *
 *     binomial theorem   (1 + p/q)^n q^n                 -> (p + q)^n
 *     Chu-Vandermonde    Gamma[1 + 2 n]/Gamma[1 + n]^2   -> Binomial[2 n, n]
 *     Pochhammer ratio   Gamma[1 + n]/Gamma[2 + n]       -> 1/(1 + n)
 *
 * Each rewrite below is an identity for INTEGER values of the bound symbols
 * (the only values the sum is defined at) -- generic in every other symbol:
 *
 *   1. Power merge.  b1^(c1 n + d1) b2^(c2 n + d2) ... with integer c_i, d_i
 *      is (b1^c1 b2^c2 ...)^n b1^d1 b2^d2 ... -- (x y)^n = x^n y^n and
 *      x^(c n) = (x^c)^n hold for every complex x, y once n is an integer.
 *      The merged base is put over a common denominator (Together).
 *   2. Gamma[x] -> (x - 1)! for an argument with integer coefficients in
 *      symbols (Gamma[1 + m + n] = (m + n)!); Simplify then cancels factorial
 *      ratios that differ by an integer shift ((n + 1)!/n! = n + 1).
 *   3. A!/(B! C!) with A == B + C -> Binomial[A, B].
 *
 * The tidied form is kept only when it is no larger (LeafCount) than the
 * input; otherwise the input is returned unchanged.  Nothing here can change a
 * value at an integer point of the bound symbols.
 */

#include "sum_internal.h"
#include "sym_names.h"
#include "eval.h"
#include "expr.h"
#include "arithmetic.h"   /* expr_is_numeric_zero */
#include <string.h>
#include <stdlib.h>
#include <stdint.h>

static bool st_head(const Expr* e, const char* h) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == h;
}

static int64_t st_leaf(Expr* e) {
    Expr* l = sum_eval("LeafCount", (Expr*[]){ expr_copy(e) }, 1);
    int64_t n = (l && l->type == EXPR_INTEGER) ? l->data.integer : INT64_MAX;
    if (l) expr_free(l);
    return n;
}

/* e (evaluated) == c v + d with machine-integer c, d?  Read off by
 * substitution: d = e(v = 0), c = e(v = 1) - d, then e - c v - d must be 0. */
static bool st_int_linear(Expr* e, Expr* v, int64_t* c, int64_t* d) {
    if (e->type == EXPR_INTEGER) { *c = 0; *d = e->data.integer; return true; }
    Expr* z = sum_int(0);
    Expr* o = sum_int(1);
    Expr* e0 = sum_subst(e, v, z);
    Expr* e1 = sum_subst(e, v, o);
    expr_free(z); expr_free(o);
    bool ok = e0->type == EXPR_INTEGER && e1->type == EXPR_INTEGER;
    if (ok) {
        *d = e0->data.integer;
        *c = e1->data.integer - *d;
        Expr* chk = sum_eval("Expand", (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Plus),
                        (Expr*[]){ expr_copy(e),
                                   expr_new_function(expr_new_symbol(SYM_Times),
                                       (Expr*[]){ sum_int(-*c), expr_copy(v) }, 2),
                                   sum_int(-*d) }, 3) }, 1);
        ok = chk->type == EXPR_INTEGER && chk->data.integer == 0;
        expr_free(chk);
    }
    expr_free(e0); expr_free(e1);
    return ok;
}

/* Step 1 on one product (r borrowed; returns owned). */
static Expr* st_merge_powers_in(Expr* r, Expr* v) {
    size_t nf = st_head(r, SYM_Times) ? r->data.function.arg_count : 1;
    Expr* const* f = st_head(r, SYM_Times) ? r->data.function.args : &r;
    Expr** cs = malloc(sizeof(Expr*) * nf);   /* b^c pieces */
    Expr** ds = malloc(sizeof(Expr*) * nf);   /* b^d pieces */
    Expr** rest = malloc(sizeof(Expr*) * (nf + 2));   /* + base^v, lin */
    size_t nc = 0, nd = 0, nr = 0, nmerged = 0;
    for (size_t i = 0; i < nf; i++) {
        int64_t c, d;
        if (st_head(f[i], SYM_Power) && f[i]->data.function.arg_count == 2
            && !sum_free_of(f[i]->data.function.args[1], v)
            && !expr_is_numeric_zero(f[i]->data.function.args[0])   /* 0^0 */
            && st_int_linear(f[i]->data.function.args[1], v, &c, &d)) {
            Expr* b = f[i]->data.function.args[0];
            cs[nc++] = expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ expr_copy(b), sum_int(c) }, 2);
            ds[nd++] = expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ expr_copy(b), sum_int(d) }, 2);
            nmerged++;
        } else {
            rest[nr++] = expr_copy(f[i]);
        }
    }
    if (nmerged < 1) {
        for (size_t i = 0; i < nr; i++) expr_free(rest[i]);
        free(cs); free(ds); free(rest);
        return expr_copy(r);
    }
    Expr* base = sum_eval("Together", (Expr*[]){ sum_eval("Times", cs, nc) }, 1);
    Expr* lin = sum_eval("Together", (Expr*[]){ sum_eval("Times", ds, nd) }, 1);
    free(cs); free(ds);
    rest[nr++] = expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ base, expr_copy(v) }, 2);
    rest[nr++] = lin;
    Expr* out = sum_eval("Times", rest, nr);
    free(rest);
    return out;
}

/* Step 1 over the expression: every product (and the top-level one). */
static Expr* st_merge_powers(Expr* e, Expr* v) {
    if (e->type != EXPR_FUNCTION) return expr_copy(e);
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = st_merge_powers(e->data.function.args[i], v);
    Expr* rebuilt = eval_and_free(expr_new_function(expr_copy(e->data.function.head), a, n));
    free(a);
    if (!st_head(rebuilt, SYM_Times) && !st_head(rebuilt, SYM_Power)) return rebuilt;
    Expr* m = st_merge_powers_in(rebuilt, v);
    expr_free(rebuilt);
    return m;
}

/* Is x (evaluated) an integer combination of symbols plus an integer?  Every
 * partial derivative must be an integer (no products, no powers, integer
 * coefficients) and x at the origin an integer. */
static bool st_integer_affine(Expr* x) {
    if (x->type == EXPR_INTEGER) return true;
    Expr* vars = sum_eval("Variables", (Expr*[]){ expr_copy(x) }, 1);
    bool ok = st_head(vars, SYM_List) && vars->data.function.arg_count > 0;
    Expr* at0 = expr_copy(x);
    for (size_t i = 0; ok && i < vars->data.function.arg_count; i++) {
        Expr* v = vars->data.function.args[i];
        if (v->type != EXPR_SYMBOL) { ok = false; break; }
        Expr* dv = sum_eval("D", (Expr*[]){ expr_copy(x), expr_copy(v) }, 2);
        ok = dv->type == EXPR_INTEGER;
        expr_free(dv);
        Expr* z = sum_int(0);
        Expr* nx = sum_subst(at0, v, z);
        expr_free(z);
        expr_free(at0);
        at0 = nx;
    }
    ok = ok && at0->type == EXPR_INTEGER;
    expr_free(at0);
    expr_free(vars);
    return ok;
}

/* Step 2: Gamma[x] -> Factorial[x - 1] for integer-affine x. */
static Expr* st_gamma_to_factorial(Expr* e) {
    if (e->type != EXPR_FUNCTION) return expr_copy(e);
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = st_gamma_to_factorial(e->data.function.args[i]);
    Expr* out = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    if (st_head(out, SYM_Gamma) && n == 1) {
        Expr* x = sum_eval("Expand", (Expr*[]){ expr_copy(out->data.function.args[0]) }, 1);
        if (st_integer_affine(x)) {
            Expr* fx = expr_new_function(expr_new_symbol(SYM_Factorial), (Expr*[]){
                sum_eval("Plus", (Expr*[]){ x, sum_int(-1) }, 2) }, 1);
            expr_free(out);
            return fx;
        }
        /* Gamma[m + 1/2] = Sqrt[Pi] (2 m)!/(4^m m!) (Legendre's duplication
         * formula), m integer-affine: Gamma[1/2 + n]/(Sqrt[Pi] n!) is
         * Binomial[2 n, n]/4^n. */
        Expr* m = sum_eval("Expand", (Expr*[]){ sum_eval("Plus", (Expr*[]){
                      expr_copy(x), expr_new_function(expr_new_symbol(SYM_Rational),
                          (Expr*[]){ sum_int(-1), sum_int(2) }, 2) }, 2) }, 1);
        expr_free(x);
        if (m->type != EXPR_INTEGER && st_integer_affine(m)) {
            Expr* g = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
                expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){
                    expr_new_symbol(SYM_Pi), expr_new_function(expr_new_symbol(SYM_Rational),
                        (Expr*[]){ sum_int(1), sum_int(2) }, 2) }, 2),
                expr_new_function(expr_new_symbol(SYM_Factorial), (Expr*[]){
                    expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ sum_int(2), expr_copy(m) }, 2) }, 1),
                expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){
                    sum_int(4), expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ sum_int(-1), expr_copy(m) }, 2) }, 2),
                expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){
                    expr_new_function(expr_new_symbol(SYM_Factorial), (Expr*[]){ expr_copy(m) }, 1),
                    sum_int(-1) }, 2) }, 4);
            expr_free(m);
            expr_free(out);
            return g;
        }
        expr_free(m);
    }
    return out;
}

/* Binomial[A, B] -> Binomial[A, A - B] when A - B is the smaller (the two are
 * equal by the definition Gamma[A+1]/(Gamma[B+1] Gamma[A-B+1])):
 * Binomial[a + b, a + b - n] is Binomial[a + b, n]. */
static Expr* st_binomial_symmetry(Expr* e) {
    if (e->type != EXPR_FUNCTION) return expr_copy(e);
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = st_binomial_symmetry(e->data.function.args[i]);
    Expr* out = eval_and_free(expr_new_function(expr_copy(e->data.function.head), a, n));
    free(a);
    if (st_head(out, SYM_Binomial) && out->data.function.arg_count == 2) {
        Expr* A = out->data.function.args[0];
        Expr* B = out->data.function.args[1];
        Expr* C = sum_eval("Expand", (Expr*[]){ sum_sub(A, B) }, 1);
        if (st_leaf(C) < st_leaf(B)) {
            Expr* nb = sum_eval("Binomial", (Expr*[]){ expr_copy(A), C }, 2);
            expr_free(out);
            return nb;
        }
        expr_free(C);
    }
    return out;
}

/* Step 3: in a product, A!^1 over B!^1 C!^1 with A == B + C -> Binomial[A, B]
 * (B the smaller of the two by LeafCount).  r borrowed; returns owned. */
static Expr* st_binomials(Expr* r) {
    if (!st_head(r, SYM_Times)) return expr_copy(r);
    size_t nf = r->data.function.arg_count;
    Expr** f = malloc(sizeof(Expr*) * nf);
    for (size_t i = 0; i < nf; i++) f[i] = expr_copy(r->data.function.args[i]);
    bool changed = true;
    while (changed) {
        changed = false;
        for (size_t i = 0; i < nf && !changed; i++) {
            if (!f[i] || !st_head(f[i], SYM_Factorial)) continue;
            Expr* A = f[i]->data.function.args[0];
            for (size_t j = 0; j < nf && !changed; j++) {
                if (!f[j] || !st_head(f[j], SYM_Power) || f[j]->data.function.arg_count != 2
                    || f[j]->data.function.args[1]->type != EXPR_INTEGER
                    || f[j]->data.function.args[1]->data.integer > -1
                    || !st_head(f[j]->data.function.args[0], SYM_Factorial)) continue;
                for (size_t k = j; k < nf && !changed; k++) {
                    if (!f[k] || !st_head(f[k], SYM_Power) || f[k]->data.function.arg_count != 2
                        || f[k]->data.function.args[1]->type != EXPR_INTEGER
                        || f[k]->data.function.args[1]->data.integer > -1
                        || !st_head(f[k]->data.function.args[0], SYM_Factorial)) continue;
                    if (k == j && f[j]->data.function.args[1]->data.integer > -2) continue;
                    Expr* B = f[j]->data.function.args[0]->data.function.args[0];
                    Expr* C = f[k]->data.function.args[0]->data.function.args[0];
                    Expr* chk = sum_eval("Expand", (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Plus),
                                    (Expr*[]){ expr_copy(A),
                                               expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ sum_int(-1), expr_copy(B) }, 2),
                                               expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ sum_int(-1), expr_copy(C) }, 2) }, 3) }, 1);
                    bool hit = chk->type == EXPR_INTEGER && chk->data.integer == 0;
                    expr_free(chk);
                    if (!hit) continue;
                    Expr* lower = st_leaf(C) < st_leaf(B) ? C : B;
                    Expr* bin = expr_new_function(expr_new_symbol(SYM_Binomial),
                                    (Expr*[]){ expr_copy(A), expr_copy(lower) }, 2);
                    /* remove one power from each of j and k */
                    Expr* rj = sum_eval("Times", (Expr*[]){ expr_copy(f[j]), expr_copy(f[j]->data.function.args[0]) }, 2);
                    expr_free(f[j]); f[j] = rj;
                    Expr* rk = sum_eval("Times", (Expr*[]){ expr_copy(f[k]), expr_copy(f[k]->data.function.args[0]) }, 2);
                    expr_free(f[k]); f[k] = rk;
                    expr_free(f[i]); f[i] = bin;
                    changed = true;
                }
            }
        }
        if (changed) {
            /* re-normalise the product so the factor scan sees fresh powers */
            Expr* p = sum_eval("Times", f, nf);
            size_t m = st_head(p, SYM_Times) ? p->data.function.arg_count : 1;
            free(f);
            f = malloc(sizeof(Expr*) * m);
            for (size_t i = 0; i < m; i++)
                f[i] = expr_copy(st_head(p, SYM_Times) ? p->data.function.args[i] : p);
            expr_free(p);
            nf = m;
        }
    }
    Expr* out = sum_eval("Times", f, nf);
    free(f);
    return out;
}

/* Indeterminate / ComplexInfinity anywhere: a rewrite that produced one is
 * discarded (the input is kept). */
static bool st_singular(const Expr* e) {
    if (!e) return true;
    if (e->type == EXPR_SYMBOL)
        return e->data.symbol.name == SYM_Indeterminate || e->data.symbol.name == SYM_ComplexInfinity;
    if (e->type != EXPR_FUNCTION) return false;
    if (st_head(e, SYM_DirectedInfinity)) return true;
    if (st_singular(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (st_singular(e->data.function.args[i])) return true;
    return false;
}

Expr* sum_tidy_closed_form(Expr* r, Expr* boundvars) {
    if (!r) return NULL;
    if (!st_head(boundvars, SYM_List) || boundvars->data.function.arg_count != 1) return r;
    Expr* v = boundvars->data.function.args[0];
    if (v->type != EXPR_SYMBOL) return r;
    int64_t l0 = st_leaf(r);
    if (l0 > 400) return r;   /* presentation only: never churn a big form */

    Expr* g = st_gamma_to_factorial(r);
    Expr* s = sum_eval("Simplify", (Expr*[]){ g }, 1);
    Expr* b0 = st_binomials(s);
    expr_free(s);
    Expr* b = st_binomial_symmetry(b0);
    expr_free(b0);
    /* The merge sees products only, so also offer it the distributed form:
     * q^n (-1 + ((p + q)/q)^n) merges as -q^n + (p + q)^n. */
    Expr* m = st_merge_powers(b, v);
    Expr* bx = sum_eval("Expand", (Expr*[]){ expr_copy(b) }, 1);
    Expr* mx = st_merge_powers(bx, v);
    expr_free(bx);
    expr_free(b);
    if (st_leaf(mx) < st_leaf(m)) { expr_free(m); m = mx; } else expr_free(mx);
    if (st_leaf(m) <= l0 && !st_singular(m)) { expr_free(r); return m; }
    expr_free(m);
    return r;
}

/* ------------------------------------------------------------------ */
/*  Binomial contraction                                               */
/* ------------------------------------------------------------------ */

/* The six neighbours of Binomial[x, y] and their ratios to it, identities of
 * rational functions (Binomial = Gamma[x+1]/(Gamma[y+1] Gamma[x-y+1])):
 *
 *     Binomial[x, y+1]   = Binomial[x, y] (x - y)/(y + 1)
 *     Binomial[x, y-1]   = Binomial[x, y] y/(x - y + 1)
 *     Binomial[x+1, y]   = Binomial[x, y] (x + 1)/(x - y + 1)
 *     Binomial[x-1, y]   = Binomial[x, y] (x - y)/x
 *     Binomial[x+1, y+1] = Binomial[x, y] (x + 1)/(y + 1)
 *     Binomial[x-1, y-1] = Binomial[x, y] y/x
 *
 * dx, dy: the shift; the ratio is built from x and y. */
static Expr* st_binomial_ratio(int dx, int dy, Expr* x, Expr* y) {
    Expr* xmy = sum_sub(x, y);
    Expr* x1 = sum_eval("Plus", (Expr*[]){ expr_copy(x), sum_int(1) }, 2);
    Expr* y1 = sum_eval("Plus", (Expr*[]){ expr_copy(y), sum_int(1) }, 2);
    Expr* xmy1 = sum_eval("Plus", (Expr*[]){ expr_copy(xmy), sum_int(1) }, 2);
    Expr *num, *den;
    if (dx == 0 && dy == 1)       { num = expr_copy(xmy); den = expr_copy(y1); }
    else if (dx == 0 && dy == -1) { num = expr_copy(y);   den = expr_copy(xmy1); }
    else if (dx == 1 && dy == 0)  { num = expr_copy(x1);  den = expr_copy(xmy1); }
    else if (dx == -1 && dy == 0) { num = expr_copy(xmy); den = expr_copy(x); }
    else if (dx == 1 && dy == 1)  { num = expr_copy(x1);  den = expr_copy(y1); }
    else                          { num = expr_copy(y);   den = expr_copy(x); }
    expr_free(xmy); expr_free(x1); expr_free(y1); expr_free(xmy1);
    return sum_eval("Times", (Expr*[]){ num, sum_eval("Power", (Expr*[]){ den, sum_int(-1) }, 2) }, 2);
}

/* One product c Binomial[x, y] (a single Binomial factor, power 1): the
 * smallest (LeafCount) of it and c/rho Binomial[x', y'] over the six
 * neighbours, repeated while it shrinks.  t borrowed; returns owned. */
static Expr* st_contract_term(Expr* t) {
    Expr* best = sum_eval("Factor", (Expr*[]){ expr_copy(t) }, 1);
    int64_t best_leaf = st_leaf(best);
    static const int shifts[6][2] = { {0, 1}, {0, -1}, {1, 0}, {-1, 0}, {1, 1}, {-1, -1} };
    for (int round = 0; round < 4; round++) {
        /* locate the single Binomial factor */
        Expr* bin = NULL;
        size_t nb = 0;
        if (st_head(best, SYM_Binomial)) { bin = best; nb = 1; }
        else if (st_head(best, SYM_Times))
            for (size_t i = 0; i < best->data.function.arg_count; i++)
                if (st_head(best->data.function.args[i], SYM_Binomial)) { bin = best->data.function.args[i]; nb++; }
        if (nb != 1 || bin->data.function.arg_count != 2) break;
        Expr* x = bin->data.function.args[0];
        Expr* y = bin->data.function.args[1];
        Expr* c = sum_eval("Times", (Expr*[]){ expr_copy(best),
                      sum_eval("Power", (Expr*[]){ expr_copy(bin), sum_int(-1) }, 2) }, 2);
        Expr* winner = NULL;
        int64_t win_leaf = best_leaf;
        for (int s = 0; s < 6; s++) {
            Expr* rho = st_binomial_ratio(shifts[s][0], shifts[s][1], x, y);
            Expr* c2 = sum_eval("Factor", (Expr*[]){ sum_eval("Together", (Expr*[]){
                           sum_eval("Times", (Expr*[]){ expr_copy(c),
                               sum_eval("Power", (Expr*[]){ rho, sum_int(-1) }, 2) }, 2) }, 1) }, 1);
            Expr* nb2 = expr_new_function(expr_new_symbol(SYM_Binomial), (Expr*[]){
                            sum_eval("Plus", (Expr*[]){ expr_copy(x), sum_int(shifts[s][0]) }, 2),
                            sum_eval("Plus", (Expr*[]){ expr_copy(y), sum_int(shifts[s][1]) }, 2) }, 2);
            Expr* cand = sum_eval("Times", (Expr*[]){ c2, nb2 }, 2);
            int64_t l = st_leaf(cand);
            if (!st_singular(cand) && l < win_leaf) {
                if (winner) expr_free(winner);
                winner = cand; win_leaf = l;
            } else {
                expr_free(cand);
            }
        }
        expr_free(c);
        if (!winner) break;
        expr_free(best);
        best = winner; best_leaf = win_leaf;
    }
    return best;
}

Expr* sum_binomial_contract(Expr* e) {
    if (!e) return NULL;
    Expr* f = sum_eval("Factor", (Expr*[]){ expr_copy(e) }, 1);
    Expr* out;
    if (st_head(f, SYM_Plus)) {
        size_t n = f->data.function.arg_count;
        Expr** a = malloc(sizeof(Expr*) * n);
        for (size_t i = 0; i < n; i++) a[i] = st_contract_term(f->data.function.args[i]);
        out = sum_eval("Plus", a, n);
        free(a);
    } else {
        out = st_contract_term(f);
    }
    expr_free(f);
    if (st_singular(out) || st_leaf(out) >= st_leaf(e)) { expr_free(out); return expr_copy(e); }
    return out;
}
