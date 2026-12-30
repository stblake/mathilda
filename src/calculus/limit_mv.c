/*
 * limit_mv.c -- certification layer for multivariate joint limits.
 *
 * See limit_mv.h for the contract.  Everything here is a sufficient
 * condition: each rule either produces a value it has PROVED to be the joint
 * limit over a punctured neighbourhood of the origin, or declines.  The
 * caller (run_multivariate in limit.c) refutes separately, by exhibiting two
 * paths with provably different limits, and leaves the limit unevaluated
 * when neither side succeeds.
 *
 * Why not the polar radial limit?  Limit[f(r Cos t, r Sin t), r -> 0+] at
 * each fixed t only proves convergence along straight lines: x^2 y/(x^4 +
 * y^2) is 0 on every line and 1/2 on y = x^2.  A polar argument is a proof
 * only with a bound |f - L| <= g(r), g -> 0, g free of t.  The norm majorant
 * below is exactly that bound, written without trigonometry: with rho =
 * |(x1, ..., xn)|, every |xi| <= rho, so a bound built from |xi| <= rho holds
 * for every direction at once, in any dimension.
 *
 * The recursive certifier mvc_lim(e) returns the joint limit of a
 * sub-expression e, trying in order:
 *
 *   1. structure: e free of the variables; a variable (-> 0); Plus/Times of
 *      certified pieces; b^p with b -> B != 0 or B = 0 and p > 0; a
 *      continuous head (Sin, Exp, Log, ArcTan, ...) of a certified argument
 *      at which it is finite (heads with a branch cut only for a real
 *      argument, which reaches the cut along the real line, where the
 *      principal branch is continuous);
 *      Times with a factor of limit 0 and the remaining factors globally
 *      bounded (|Sin u| <= 1 for real u, ...): the squeeze, -> 0;
 *   2. radial: e is a function of S = x1^2 + ... + xn^2 alone -> the
 *      one-variable limit in rho = Sqrt[S] -> 0+;
 *   3. two-variable rational e = N/D: when the lowest homogeneous part D_m
 *      has no real zero direction, |D| >= c rho^m near 0, so e -> 0 when
 *      ord N > m, and e -> N_m/D_m when that quotient is constant;
 *   4. a removable reduction e = g(u), u a polynomial linear in one variable
 *      v with a monomial coefficient (x y, x + y, x^2 + y): substituting
 *      v = (w - b)/a leaves g(w) free of the variables; then e -> L =
 *      Limit[g(w), w -> u(0)] provided g(u(0)) is undefined (a hole) or
 *      equals L, and the hyperplanes a = 0 (where the substitution is not
 *      available) are holes of e;
 *   5. the norm majorant: |e| <= B(rho) with B(rho) -> 0, so e -> 0; for a
 *      quotient R/S^k with S a sum of nonnegative terms, also with S
 *      replaced by one term T (S >= T) or by Sqrt[T1 T2] (S >= 2 Sqrt[T1 T2]):
 *      x^2 y^2/(x^2 + y^4) <= y^2, |x^2 y z|/(x^4 + y^2 + z^2) <= |z|.
 *
 *   In a product whose factors fail separately, a factor h(u) with u -> 0
 *   and h(u) = u (1 + o(1)) (Sin, Tan, ArcTan, Sinh, ..., E^u - 1; Csc and
 *   Cot as 1/u; 1 - Cos[u] as u^2/2; Log[v] as v - 1 for v -> 1) is replaced
 *   by its first-order term: the ratio tends to 1, so the limit is unchanged.
 *
 *   At the top level only, a divergence is certified: a radial e with a
 *   real infinite radial limit, or a sign-definite real e with a minorant
 *   lb(e) -> Infinity (1/(x^2 + y^4) >= 1/(rho^2 + rho^4)).
 *
 * The majorant ub(e) and the minorant lb(e) (a positive lower bound of |e|)
 * are free of the variables; they may contain rho.  Rules (u real where
 * stated, which is checked structurally):
 *
 *   ub(xi) = rho                    ub(c) = |c|           ub(S) = S (S free)
 *   ub(a + b) = ub(a) + ub(b)       ub(a b) = ub(a) ub(b)
 *   ub(b^p) = ub(b)^p (p > 0),      lb(b)^p (p < 0)
 *   ub(Sin u) = ub(u) if ub(u) -> 0, else 1  (Tanh, ArcTan, Erf likewise)
 *   ub(Cos u) = 1, ub(Sech u) = 1, ub(ArcCot u) = Pi/2
 *   ub(E^u) = E^sup(u)              sup(-X) = -lb(X) for X >= 0
 *   lb(a b) = lb(a) lb(b),  lb(b^p) = lb(b)^p (p > 0), ub(b)^p (p < 0)
 *   lb(sum of nonnegative terms) = (its variable-free terms) +
 *         kappa min(c_i) rho^p when it contains c_i |xi|^p for every
 *         variable (one p; kappa = 1 for p <= 2, n^(1 - p/2) for p > 2)
 *   ub(a b) is taken after rewriting each variable power by its magnitude
 *         (x y/Abs[x] -> Abs[y])
 *   lb(S0 + R) = |S0(0)|/2 when S0 -> S0(0) != 0 and ub(R) -> 0
 *   lb(Cos u) = 1/2 when ub(u) -> 0,  lb(E^u) = E^-ub(u),  lb(Sec u) = 1
 *
 * A bound B -> 0 is checked by expanding it into a sum of products of
 * nonnegative factors and taking each product's one-variable limit, with
 * Abs stripped from the factors (|P| -> 0 iff P -> 0); a sum of nonnegative
 * terms tends to 0 iff each term does.
 */
#include "limit_mv.h"
#include "expr.h"
#include "eval.h"
#include "common.h"
#include "arithmetic.h"
#include "numeric.h"
#include "sym_names.h"

#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#define MV_MAX_DEPTH 24
#define MV_MAX_CANDIDATES 8

typedef struct {
    Expr** vars;       /* borrowed; tend to 0 */
    size_t n;
    Expr*  rho;        /* the norm symbol (owned) */
    LimitMvUniFn uni;
    void*  uctx;
    int    depth;
} MvCtx;

/* ---------------------------------------------------------------------- */
/* Builders and predicates                                                 */
/* ---------------------------------------------------------------------- */

static Expr* mk_int(int64_t v)     { return expr_new_integer(v); }
static Expr* mk_sym(const char* s) { return expr_new_symbol(s); }
static Expr* mk_fn1(const char* h, Expr* a) {
    Expr* args[1] = { a };
    return expr_new_function(mk_sym(h), args, 1);
}
static Expr* mk_fn2(const char* h, Expr* a, Expr* b) {
    Expr* args[2] = { a, b };
    return expr_new_function(mk_sym(h), args, 2);
}
static Expr* mk_times(Expr* a, Expr* b) { return mk_fn2("Times", a, b); }
static Expr* mk_plus(Expr* a, Expr* b)  { return mk_fn2("Plus", a, b); }
static Expr* mk_pow(Expr* a, Expr* b)   { return mk_fn2("Power", a, b); }

static Expr* simp(Expr* e) {
    if (!e) return NULL;
    Expr* r = evaluate(e);
    expr_free(e);
    return r;
}

static bool is_sym(const Expr* e, const char* s) {
    return e && e->type == EXPR_SYMBOL && strcmp(e->data.symbol.name, s) == 0;
}

static bool is_zero(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER) return e->data.integer == 0;
    if (e->type == EXPR_REAL)    return e->data.real == 0.0;
    if (e->type == EXPR_BIGINT)  return mpz_sgn(e->data.bigint) == 0;
    return false;
}

static bool contains(const Expr* e, const Expr* t) {
    if (!e) return false;
    if (expr_eq((Expr*)e, (Expr*)t)) return true;
    if (e->type == EXPR_FUNCTION) {
        if (contains(e->data.function.head, t)) return true;
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (contains(e->data.function.args[i], t)) return true;
    }
    return false;
}

static bool free_of_vars(const Expr* e, const MvCtx* C) {
    for (size_t i = 0; i < C->n; i++) if (contains(e, C->vars[i])) return false;
    return true;
}

static bool is_var(const Expr* e, const MvCtx* C) {
    for (size_t i = 0; i < C->n; i++) if (expr_eq((Expr*)e, C->vars[i])) return true;
    return false;
}

/* Any infinity, Indeterminate, or Interval (an envelope, not a value). */
static bool bad_value(const Expr* e) {
    if (!e) return true;
    if (e->type == EXPR_SYMBOL)
        return is_sym(e, "Infinity") || is_sym(e, "ComplexInfinity") ||
               is_sym(e, "Indeterminate");
    if (e->type == EXPR_FUNCTION) {
        if (head_is(e, SYM_DirectedInfinity) || head_is(e, SYM_Interval)) return true;
        if (bad_value(e->data.function.head)) return true;
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (bad_value(e->data.function.args[i])) return true;
    }
    return false;
}

/* Sign of a numeric real: +1, -1, 0; 2 when not a numeric real.  Borrows. */
static int num_sign(const Expr* v) {
    if (!v || !expr_is_numeric_quantity(v)) return 2;
    Expr* n = simp(mk_fn1("N", expr_copy((Expr*)v)));
    int r = 2;
    if (n && n->type == EXPR_INTEGER) r = n->data.integer > 0 ? 1 : n->data.integer < 0 ? -1 : 0;
    else if (n && n->type == EXPR_REAL) r = n->data.real > 0 ? 1 : n->data.real < 0 ? -1 : 0;
    if (n) expr_free(n);
    return r;
}

static bool is_pos_num(const Expr* v) { return num_sign(v) == 1; }

static const char* head_name(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return NULL;
    return e->data.function.head->data.symbol.name;
}

static bool head1(const Expr* e, const char* sym) {
    return head_is(e, sym) && e->data.function.arg_count == 1;
}

/* e is real-valued at every real point of its domain near the origin (the
 * variables and rho are real).  Structural and conservative. */
static bool is_real(const Expr* e, const MvCtx* C);
static bool is_nonneg(const Expr* e, const MvCtx* C);

static bool is_real(const Expr* e, const MvCtx* C) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER || e->type == EXPR_REAL || e->type == EXPR_BIGINT) return true;
    if (e->type == EXPR_SYMBOL)
        return is_var(e, C) || expr_eq((Expr*)e, C->rho) ||
               is_sym(e, "Pi") || is_sym(e, "E") || is_sym(e, "EulerGamma") ||
               is_sym(e, "Catalan") || is_sym(e, "GoldenRatio") || is_sym(e, "Degree");
    if (e->type != EXPR_FUNCTION) return false;
    const char* h = head_name(e);
    size_t n = e->data.function.arg_count;
    if (!h) return false;
    if (h == SYM_Rational) return true;
    if (h == SYM_Plus || h == SYM_Times) {
        for (size_t i = 0; i < n; i++) if (!is_real(e->data.function.args[i], C)) return false;
        return true;
    }
    if (h == SYM_Power && n == 2) {
        Expr* b = e->data.function.args[0];
        Expr* p = e->data.function.args[1];
        if (is_sym(b, "E")) return is_real(p, C);
        if (p->type == EXPR_INTEGER || p->type == EXPR_BIGINT) return is_real(b, C);
        return is_nonneg(b, C) && is_real(p, C);
    }
    if (h == SYM_Abs) return n == 1;
    if (n != 1) return false;
    Expr* a = e->data.function.args[0];
    if (h == SYM_Sin || h == SYM_Cos || h == SYM_Tan || h == SYM_Cot || h == SYM_Sec ||
        h == SYM_Csc || h == SYM_Sinh || h == SYM_Cosh || h == SYM_Tanh || h == SYM_Sech ||
        h == SYM_Csch || h == SYM_Coth || h == SYM_ArcTan || h == SYM_ArcCot ||
        h == SYM_ArcSinh || h == SYM_Erf || h == SYM_Exp)
        return is_real(a, C);
    if (h == SYM_Log) return is_nonneg(a, C) && is_real(a, C);
    return false;
}

static bool is_nonneg(const Expr* e, const MvCtx* C) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) {
        if (expr_eq((Expr*)e, C->rho)) return true;
        int s = num_sign(e);
        return s == 1 || s == 0;
    }
    if (e->type == EXPR_INTEGER || e->type == EXPR_REAL || e->type == EXPR_BIGINT ||
        head_is(e, SYM_Rational)) {
        int s = num_sign(e);
        return s == 1 || s == 0;
    }
    if (e->type != EXPR_FUNCTION) return false;
    const char* h = head_name(e);
    size_t n = e->data.function.arg_count;
    if (!h) return false;
    if (h == SYM_Abs) return true;
    if (h == SYM_Plus || h == SYM_Times) {
        for (size_t i = 0; i < n; i++) if (!is_nonneg(e->data.function.args[i], C)) return false;
        return true;
    }
    if (h == SYM_Power && n == 2) {
        Expr* b = e->data.function.args[0];
        Expr* p = e->data.function.args[1];
        if (is_sym(b, "E")) return is_real(p, C);
        if (p->type == EXPR_INTEGER && (p->data.integer % 2) == 0) return is_real(b, C);
        return is_nonneg(b, C) && is_real(p, C);
    }
    if ((h == SYM_Cosh || h == SYM_Sech) && n == 1) return is_real(e->data.function.args[0], C);
    if (expr_is_numeric_quantity(e)) { int s = num_sign(e); return s == 1 || s == 0; }
    return false;
}

/* ---------------------------------------------------------------------- */
/* The norm pass: x1^2 + ... + xn^2 inside any Plus becomes rho^2          */
/* ---------------------------------------------------------------------- */

/* The coefficient k of v^2 when t is v^2 or k v^2 (k numeric), else NULL
 * (borrowed pointer into t, or the shared `one`). */
static const Expr* sq_coeff(const Expr* t, const Expr* v, const Expr* one) {
    if (head_is(t, SYM_Power) && t->data.function.arg_count == 2 &&
        expr_eq(t->data.function.args[0], (Expr*)v) &&
        t->data.function.args[1]->type == EXPR_INTEGER && t->data.function.args[1]->data.integer == 2)
        return one;
    if (head_is(t, SYM_Times) && t->data.function.arg_count == 2 &&
        expr_is_numeric_quantity(t->data.function.args[0]) &&
        sq_coeff(t->data.function.args[1], v, one) == one)
        return t->data.function.args[0];
    return NULL;
}

static Expr* norm_pass(const Expr* e, const MvCtx* C) {
    if (!e || e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    size_t n = e->data.function.arg_count;
    Expr** a = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = norm_pass(e->data.function.args[i], C);
    Expr* out = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    if (head_is(out, SYM_Plus) && n >= C->n) {
        Expr* one = mk_int(1);
        const Expr* k = NULL;
        size_t* idx = (size_t*)malloc(C->n * sizeof(size_t));
        bool ok = true;
        for (size_t v = 0; v < C->n && ok; v++) {
            bool found = false;
            for (size_t i = 0; i < n && !found; i++) {
                const Expr* kk = sq_coeff(out->data.function.args[i], C->vars[v], one);
                if (!kk) continue;
                if (k && !expr_eq((Expr*)k, (Expr*)kk)) continue;
                k = kk; idx[v] = i; found = true;
            }
            ok = found;
        }
        if (ok) {
            Expr* kc = expr_copy((Expr*)k);
            Expr** b = (Expr**)malloc((n + 1) * sizeof(Expr*));
            size_t m = 0;
            for (size_t i = 0; i < n; i++) {
                bool used = false;
                for (size_t v = 0; v < C->n; v++) if (idx[v] == i) used = true;
                if (!used) b[m++] = expr_copy(out->data.function.args[i]);
            }
            b[m++] = mk_times(kc, mk_pow(expr_copy(C->rho), mk_int(2)));
            Expr* np = simp(expr_new_function(mk_sym("Plus"), b, m));
            free(b);
            expr_free(out);
            out = np;
        }
        free(idx);
        expr_free(one);
    }
    return out;
}

/* ---------------------------------------------------------------------- */
/* B(rho) -> 0                                                             */
/* ---------------------------------------------------------------------- */

static Expr* strip_abs_factor(const Expr* f) {
    if (head1(f, SYM_Abs)) return expr_copy(f->data.function.args[0]);
    if (head_is(f, SYM_Power) && f->data.function.arg_count == 2 && head1(f->data.function.args[0], SYM_Abs))
        return mk_pow(expr_copy(f->data.function.args[0]->data.function.args[0]),
                      expr_copy(f->data.function.args[1]));
    return expr_copy((Expr*)f);
}

/* One term (a product of nonnegative factors) tends to 0 as rho -> 0+. */
static bool term_to_zero(const Expr* t, MvCtx* C) {
    if (!contains(t, C->rho)) return is_zero(t);
    Expr* s;
    if (head_is(t, SYM_Times)) {
        size_t n = t->data.function.arg_count;
        Expr** a = (Expr**)malloc(n * sizeof(Expr*));
        for (size_t i = 0; i < n; i++) a[i] = strip_abs_factor(t->data.function.args[i]);
        s = simp(expr_new_function(mk_sym("Times"), a, n));
        free(a);
    } else {
        s = simp(strip_abs_factor(t));
    }
    Expr* zero = mk_int(0);
    Expr* L = C->uni(s, C->rho, zero, true, C->uctx);
    expr_free(zero); expr_free(s);
    bool ok = L && is_zero(L);
    if (L) expr_free(L);
    return ok;
}

/* B is a nonnegative bound free of the variables. */
static bool bound_to_zero(const Expr* B, MvCtx* C) {
    if (!B || bad_value(B)) return false;
    if (!contains(B, C->rho)) return is_zero(B);
    Expr* ex = simp(mk_fn1("Expand", expr_copy((Expr*)B)));
    bool ok = true;
    if (head_is(ex, SYM_Plus)) {
        for (size_t i = 0; i < ex->data.function.arg_count && ok; i++)
            ok = term_to_zero(ex->data.function.args[i], C);
    } else ok = term_to_zero(ex, C);
    expr_free(ex);
    return ok;
}

/* ---------------------------------------------------------------------- */
/* Majorant / minorant                                                      */
/* ---------------------------------------------------------------------- */

static Expr* ub(const Expr* e, MvCtx* C);
static Expr* lb(const Expr* e, MvCtx* C);

/* |e| for e free of the variables (it may contain rho). */
static Expr* abs_of_free(const Expr* e, const MvCtx* C) {
    if (bad_value(e)) return NULL;
    if (is_nonneg(e, C)) return expr_copy((Expr*)e);
    return simp(mk_fn1("Abs", expr_copy((Expr*)e)));
}

/* A signed upper bound of the real e (free of the variables). */
static Expr* sup_bound(const Expr* e, MvCtx* C) {
    if (free_of_vars(e, C)) return bad_value(e) ? NULL : expr_copy((Expr*)e);
    if (head_is(e, SYM_Plus)) {
        size_t n = e->data.function.arg_count;
        Expr** a = (Expr**)malloc(n * sizeof(Expr*));
        for (size_t i = 0; i < n; i++) {
            a[i] = sup_bound(e->data.function.args[i], C);
            if (!a[i]) { for (size_t j = 0; j < i; j++) expr_free(a[j]); free(a); return NULL; }
        }
        Expr* r = simp(expr_new_function(mk_sym("Plus"), a, n));
        free(a);
        return r;
    }
    if (head_is(e, SYM_Times) && e->data.function.arg_count >= 2) {
        /* c R with c < 0 numeric and R >= 0: sup = c lb(R). */
        Expr* c = e->data.function.args[0];
        if (num_sign(c) == -1) {
            size_t n = e->data.function.arg_count;
            Expr** a = (Expr**)malloc(n * sizeof(Expr*));
            for (size_t i = 1; i < n; i++) a[i - 1] = expr_copy(e->data.function.args[i]);
            Expr* R = simp(expr_new_function(mk_sym("Times"), a, n - 1));
            free(a);
            Expr* out = NULL;
            if (is_nonneg(R, C)) {
                Expr* l = lb(R, C);
                if (l) out = simp(mk_times(expr_copy(c), l));
            }
            expr_free(R);
            if (out) return out;
        }
    }
    return ub(e, C);
}

/* ub of the argument when it tends to 0, else NULL. */
static Expr* ub_small(const Expr* u, MvCtx* C) {
    Expr* b = ub(u, C);
    if (b && bound_to_zero(b, C)) return b;
    if (b) expr_free(b);
    return NULL;
}

/* The magnitude of a variable power: |v^a| = Abs[v]^a, |(v^a)^p| =
 * Abs[v]^(a p) for real a, p; NULL when f is not of that shape. */
static Expr* mag_factor(const Expr* f, MvCtx* C) {
    if (is_var(f, C)) return mk_fn1("Abs", expr_copy((Expr*)f));
    if (head_is(f, SYM_Power) && f->data.function.arg_count == 2) {
        Expr* b = f->data.function.args[0];
        Expr* p = f->data.function.args[1];
        if (!free_of_vars(p, C) || num_sign(p) == 2) return NULL;
        if (is_var(b, C)) return mk_pow(mk_fn1("Abs", expr_copy(b)), expr_copy(p));
        if (head_is(b, SYM_Power) && b->data.function.arg_count == 2 && is_var(b->data.function.args[0], C) &&
            free_of_vars(b->data.function.args[1], C) && num_sign(b->data.function.args[1]) != 2)
            return mk_pow(mk_fn1("Abs", expr_copy(b->data.function.args[0])),
                          mk_times(expr_copy(b->data.function.args[1]), expr_copy(p)));
        if (head_is(b, SYM_Times)) {
            /* (u w)^p = u^p w^p in magnitude. */
            size_t k = b->data.function.arg_count;
            Expr** a = (Expr**)malloc(k * sizeof(Expr*));
            for (size_t i = 0; i < k; i++) {
                Expr* pf = mk_pow(expr_copy(b->data.function.args[i]), expr_copy(p));
                Expr* mf = mag_factor(pf, C);
                if (!mf) {
                    Expr* ab = mk_fn1("Abs", expr_copy(b->data.function.args[i]));
                    mf = mk_pow(ab, expr_copy(p));
                }
                expr_free(pf);
                a[i] = mf;
            }
            Expr* r = expr_new_function(mk_sym("Times"), a, k);
            free(a);
            return r;
        }
    }
    return NULL;
}

/* Times with every variable power replaced by its magnitude (evaluated). */
static Expr* magnitude_form(const Expr* e, MvCtx* C) {
    size_t n = e->data.function.arg_count;
    Expr** a = (Expr**)malloc(n * sizeof(Expr*));
    bool changed = false;
    for (size_t i = 0; i < n; i++) {
        Expr* m = mag_factor(e->data.function.args[i], C);
        if (m) changed = true;
        a[i] = m ? m : expr_copy(e->data.function.args[i]);
    }
    if (!changed) {
        for (size_t i = 0; i < n; i++) expr_free(a[i]);
        free(a);
        return expr_copy((Expr*)e);
    }
    Expr* r = simp(expr_new_function(mk_sym("Times"), a, n));
    free(a);
    return r;
}

static Expr* ub_product(const Expr* e, MvCtx* C) {
    size_t n = e->data.function.arg_count;
    Expr** a = (Expr**)malloc(n * sizeof(Expr*));
    bool ok = true;
    for (size_t i = 0; i < n; i++) {
        a[i] = ok ? ub(e->data.function.args[i], C) : NULL;
        if (!a[i]) ok = false;
    }
    Expr* out = NULL;
    if (ok) out = simp(expr_new_function(mk_sym("Times"), a, n));
    else for (size_t i = 0; i < n; i++) if (a[i]) expr_free(a[i]);
    free(a);
    return out;
}

static Expr* ub(const Expr* e, MvCtx* C) {
    if (!e) return NULL;
    if (C->depth > MV_MAX_DEPTH) return NULL;
    if (free_of_vars(e, C)) return abs_of_free(e, C);
    if (is_var(e, C)) return expr_copy(C->rho);
    if (e->type != EXPR_FUNCTION) return NULL;
    const char* h = head_name(e);
    size_t n = e->data.function.arg_count;
    if (!h) return NULL;
    C->depth++;
    Expr* out = NULL;
    if (h == SYM_Times) {
        /* |x^a ... Abs[x]^b| = Abs[x]^(a + b) ...: rewriting each variable
         * power by its magnitude first lets x y/Abs[x] cancel to Abs[y]. */
        Expr* M = magnitude_form(e, C);
        if (M && !expr_eq(M, (Expr*)e) && !head_is(M, SYM_Times)) {
            out = ub(M, C);
            expr_free(M);
            C->depth--;
            return out;
        }
        if (M && !expr_eq(M, (Expr*)e)) {
            Expr* r = ub_product(M, C);
            expr_free(M);
            C->depth--;
            return r;
        }
        if (M) expr_free(M);
        out = ub_product(e, C);
    } else if (h == SYM_Plus) {
        Expr** a = (Expr**)malloc(n * sizeof(Expr*));
        bool ok = true;
        for (size_t i = 0; i < n; i++) {
            a[i] = ok ? ub(e->data.function.args[i], C) : NULL;
            if (!a[i]) ok = false;
        }
        if (ok) out = simp(expr_new_function(mk_sym("Plus"), a, n));
        else for (size_t i = 0; i < n; i++) if (a[i]) expr_free(a[i]);
        free(a);
    } else if (h == SYM_Power && n == 2) {
        Expr* b = e->data.function.args[0];
        Expr* p = e->data.function.args[1];
        if (is_sym(b, "E")) {
            if (is_real(p, C)) {
                Expr* s = sup_bound(p, C);
                if (s) out = simp(mk_pow(mk_sym("E"), s));
            }
        } else if (free_of_vars(p, C) && expr_is_numeric_quantity(p)) {
            Expr* rp = simp(mk_fn1("Re", expr_copy(p)));
            int sg = num_sign(rp);
            expr_free(rp);
            /* |b^p| = |b|^Re(p) for a numeric real p only (complex p adds a
             * bounded e^(-Im p Arg b) factor; skip it). */
            Expr* ip = simp(mk_fn1("Im", expr_copy(p)));
            bool realp = is_zero(ip);
            expr_free(ip);
            if (realp && sg == 1) {
                Expr* bb = ub(b, C);
                if (bb) out = simp(mk_pow(bb, expr_copy(p)));
            } else if (realp && sg == -1) {
                Expr* bb = lb(b, C);
                if (bb) out = simp(mk_pow(bb, expr_copy(p)));
            }
        }
    } else if (n == 1) {
        Expr* u = e->data.function.args[0];
        bool ur = is_real(u, C);
        if (h == SYM_Abs) out = ub(u, C);
        else if (ur && (h == SYM_Sin || h == SYM_Tanh)) {
            out = ub_small(u, C);
            if (!out) out = mk_int(1);
        } else if (ur && h == SYM_ArcTan) {
            out = ub_small(u, C);
            if (!out) out = simp(mk_times(mk_fn2("Rational", mk_int(1), mk_int(2)), mk_sym("Pi")));
        } else if (ur && h == SYM_Erf) {
            Expr* s = ub_small(u, C);
            out = s ? simp(mk_times(mk_times(mk_int(2), mk_pow(mk_sym("Pi"), mk_fn2("Rational", mk_int(-1), mk_int(2)))), s))
                    : mk_int(1);
        } else if (ur && (h == SYM_Cos || h == SYM_Sech)) {
            out = mk_int(1);
        } else if (ur && h == SYM_ArcCot) {
            out = simp(mk_times(mk_fn2("Rational", mk_int(1), mk_int(2)), mk_sym("Pi")));
        } else if (ur && h == SYM_Sinh) {
            Expr* s = ub_small(u, C);
            if (s) out = simp(mk_fn1("Sinh", s));
        } else if (ur && h == SYM_ArcSin) {
            Expr* s = ub_small(u, C);
            if (s) out = simp(mk_times(mk_times(mk_fn2("Rational", mk_int(1), mk_int(2)), mk_sym("Pi")), s));
        } else if (ur && h == SYM_Cosh) {
            Expr* s = ub_small(u, C);
            if (s) out = simp(mk_fn1("Cosh", s));
        }
    }
    C->depth--;
    return out;
}

/* lb of a Plus whose terms are all nonnegative: the variable-free terms,
 * plus min(c) rho^2 when terms c_v v^2 cover every variable. */
/* t = c |v|^p (c > 0 numeric, p > 0): v^p with p even, Abs[v]^p, Abs[v],
 * or c times one of those.  Sets *c (borrowed or the shared `one`) and *p
 * (borrowed or `one`). */
static bool power_term(const Expr* t, const Expr* v, const Expr* one, const Expr** c, const Expr** p) {
    if (head_is(t, SYM_Times) && t->data.function.arg_count == 2 &&
        is_pos_num(t->data.function.args[0]) &&
        power_term(t->data.function.args[1], v, one, c, p) && *c == one) {
        *c = t->data.function.args[0];
        return true;
    }
    *c = one;
    if (head1(t, SYM_Abs) && expr_eq(t->data.function.args[0], (Expr*)v)) { *p = one; return true; }
    if (head_is(t, SYM_Power) && t->data.function.arg_count == 2) {
        Expr* b = t->data.function.args[0];
        Expr* q = t->data.function.args[1];
        if (expr_eq(b, (Expr*)v) && q->type == EXPR_INTEGER && q->data.integer > 0 &&
            q->data.integer % 2 == 0) { *p = q; return true; }
        if (head1(b, SYM_Abs) && expr_eq(b->data.function.args[0], (Expr*)v) && is_pos_num(q)) {
            *p = q; return true;
        }
    }
    return false;
}

/* lb of a Plus whose terms are all nonnegative: the variable-free terms,
 * plus a multiple of rho^p when terms c_v |v|^p (one common p) cover every
 * variable: sum |v|^p >= rho^p for p <= 2 and >= n^(1 - p/2) rho^p for
 * p >= 2 (the power-mean inequality). */
static Expr* lb_nonneg_sum(const Expr* e, MvCtx* C) {
    size_t n = e->data.function.arg_count;
    Expr* one = mk_int(1);
    Expr** fr = (Expr**)malloc((n + 1) * sizeof(Expr*));
    size_t m = 0;
    for (size_t i = 0; i < n; i++)
        if (free_of_vars(e->data.function.args[i], C)) fr[m++] = expr_copy(e->data.function.args[i]);
    Expr* kmin = NULL;
    const Expr* pw = NULL;
    bool cover = true;
    for (size_t v = 0; v < C->n && cover; v++) {
        const Expr* best = NULL;
        for (size_t i = 0; i < n && !best; i++) {
            const Expr *c = NULL, *p = NULL;
            if (!power_term(e->data.function.args[i], C->vars[v], one, &c, &p)) continue;
            if (pw && !expr_eq((Expr*)pw, (Expr*)p)) continue;
            pw = p; best = c;
        }
        if (!best) { cover = false; break; }
        if (!kmin) kmin = expr_copy((Expr*)best);
        else kmin = simp(mk_fn2("Min", kmin, expr_copy((Expr*)best)));
    }
    if (cover && kmin && pw) {
        Expr* big = simp(mk_plus(expr_copy((Expr*)pw), mk_int(-2)));
        Expr* kappa = (num_sign(big) == 1)
            ? mk_pow(mk_int((int64_t)C->n), mk_plus(mk_int(1), mk_times(mk_fn2("Rational", mk_int(-1), mk_int(2)), expr_copy((Expr*)pw))))
            : mk_int(1);
        expr_free(big);
        fr[m++] = mk_times(mk_times(kmin, kappa), mk_pow(expr_copy(C->rho), expr_copy((Expr*)pw)));
    } else if (kmin) expr_free(kmin);
    expr_free(one);
    Expr* out = NULL;
    if (m > 0) {
        out = simp(expr_new_function(mk_sym("Plus"), fr, m));
        if (is_zero(out) || bad_value(out)) { expr_free(out); out = NULL; }
    }
    free(fr);
    return out;
}

static Expr* lb(const Expr* e, MvCtx* C) {
    if (!e) return NULL;
    if (C->depth > MV_MAX_DEPTH) return NULL;
    if (free_of_vars(e, C)) {
        if (is_zero(e)) return NULL;
        return abs_of_free(e, C);
    }
    if (e->type != EXPR_FUNCTION) return NULL;
    const char* h = head_name(e);
    size_t n = e->data.function.arg_count;
    if (!h) return NULL;
    C->depth++;
    Expr* out = NULL;
    if (h == SYM_Times) {
        Expr** a = (Expr**)malloc(n * sizeof(Expr*));
        bool ok = true;
        for (size_t i = 0; i < n; i++) {
            a[i] = ok ? lb(e->data.function.args[i], C) : NULL;
            if (!a[i]) ok = false;
        }
        if (ok) out = simp(expr_new_function(mk_sym("Times"), a, n));
        else for (size_t i = 0; i < n; i++) if (a[i]) expr_free(a[i]);
        free(a);
    } else if (h == SYM_Plus) {
        bool allnn = true;
        for (size_t i = 0; i < n && allnn; i++) allnn = is_nonneg(e->data.function.args[i], C);
        if (allnn) out = lb_nonneg_sum(e, C);
        if (!out) {
            /* S0 + R with S0 -> c != 0 and ub(R) -> 0: |e| >= |c|/2. */
            Expr** f0 = (Expr**)malloc(n * sizeof(Expr*));
            Expr** rr = (Expr**)malloc(n * sizeof(Expr*));
            size_t m0 = 0, mr = 0;
            for (size_t i = 0; i < n; i++) {
                Expr* t = e->data.function.args[i];
                if (free_of_vars(t, C)) f0[m0++] = expr_copy(t); else rr[mr++] = expr_copy(t);
            }
            if (m0 > 0 && mr > 0) {
                Expr* S0 = simp(expr_new_function(mk_sym("Plus"), f0, m0));
                Expr* R = simp(expr_new_function(mk_sym("Plus"), rr, mr));
                Expr* c = NULL;
                if (contains(S0, C->rho)) {
                    Expr* zero = mk_int(0);
                    c = C->uni(S0, C->rho, zero, true, C->uctx);
                    expr_free(zero);
                } else c = expr_copy(S0);
                if (c && !bad_value(c) && expr_is_numeric_quantity(c)) {
                    Expr* ac = simp(mk_fn1("Abs", expr_copy(c)));
                    if (is_pos_num(ac)) {
                        Expr* bR = ub_small(R, C);
                        if (bR) {
                            expr_free(bR);
                            out = simp(mk_times(mk_fn2("Rational", mk_int(1), mk_int(2)), expr_copy(ac)));
                        }
                    }
                    expr_free(ac);
                }
                if (c) expr_free(c);
                expr_free(S0); expr_free(R);
            } else {
                for (size_t i = 0; i < m0; i++) expr_free(f0[i]);
                for (size_t i = 0; i < mr; i++) expr_free(rr[i]);
            }
            free(f0); free(rr);
        }
    } else if (h == SYM_Power && n == 2) {
        Expr* b = e->data.function.args[0];
        Expr* p = e->data.function.args[1];
        if (is_sym(b, "E")) {
            if (is_real(p, C)) {
                Expr* s = ub(p, C);
                if (s) out = simp(mk_pow(mk_sym("E"), mk_times(mk_int(-1), s)));
            }
        } else if (free_of_vars(p, C) && expr_is_numeric_quantity(p)) {
            Expr* ip = simp(mk_fn1("Im", expr_copy(p)));
            bool realp = is_zero(ip);
            expr_free(ip);
            int sg = realp ? num_sign(p) : 2;
            if (sg == 1) {
                Expr* bb = lb(b, C);
                if (bb) out = simp(mk_pow(bb, expr_copy(p)));
            } else if (sg == -1) {
                Expr* bb = ub(b, C);
                if (bb && !is_zero(bb)) out = simp(mk_pow(bb, expr_copy(p)));
                else if (bb) expr_free(bb);
            }
        }
    } else if (n == 1) {
        Expr* u = e->data.function.args[0];
        bool ur = is_real(u, C);
        if (h == SYM_Abs) out = lb(u, C);
        else if (ur && (h == SYM_Sec || h == SYM_Csc || h == SYM_Cosh)) out = mk_int(1);
        else if (ur && h == SYM_Cos) {
            Expr* s = ub_small(u, C);
            if (s) { expr_free(s); out = mk_fn2("Rational", mk_int(1), mk_int(2)); out = simp(out); }
        }
    }
    C->depth--;
    if (out && (bad_value(out) || is_zero(out))) { expr_free(out); out = NULL; }
    return out;
}

/* ---------------------------------------------------------------------- */
/* Globally bounded factors (for the squeeze)                               */
/* ---------------------------------------------------------------------- */

static bool is_bounded(const Expr* e, MvCtx* C) {
    if (free_of_vars(e, C)) return !bad_value(e);
    if (e->type != EXPR_FUNCTION) return false;
    const char* h = head_name(e);
    size_t n = e->data.function.arg_count;
    if (!h) return false;
    if (h == SYM_Times || h == SYM_Plus) {
        for (size_t i = 0; i < n; i++) if (!is_bounded(e->data.function.args[i], C)) return false;
        return true;
    }
    if (h == SYM_Power && n == 2) {
        Expr* p = e->data.function.args[1];
        if (is_sym(e->data.function.args[0], "E")) {
            /* E^u with u real and bounded above: here, u bounded. */
            return is_real(p, C) && is_bounded(p, C);
        }
        return p->type == EXPR_INTEGER && p->data.integer > 0 && is_bounded(e->data.function.args[0], C);
    }
    if (n != 1) return false;
    Expr* u = e->data.function.args[0];
    if (h == SYM_Abs) return is_bounded(u, C);
    if (h == SYM_Sin || h == SYM_Cos || h == SYM_ArcTan || h == SYM_Tanh || h == SYM_Sech ||
        h == SYM_ArcCot || h == SYM_Erf)
        return is_real(u, C);
    return false;
}

/* ---------------------------------------------------------------------- */
/* The recursive certifier                                                  */
/* ---------------------------------------------------------------------- */

static Expr* mvc_lim(const Expr* e, MvCtx* C);

/* Heads continuous at every point where they are finite, for a real
 * argument (a cut, if any, is then reached along the real line, where the
 * principal branch is continuous).  `cut` marks the heads with a branch cut
 * that a complex-valued argument could cross. */
static bool continuous_head(const char* h, bool* cut) {
    *cut = false;
    if (h == SYM_Sin || h == SYM_Cos || h == SYM_Tan || h == SYM_Cot || h == SYM_Sec ||
        h == SYM_Csc || h == SYM_Sinh || h == SYM_Cosh || h == SYM_Tanh || h == SYM_Sech ||
        h == SYM_Csch || h == SYM_Coth || h == SYM_Exp || h == SYM_Erf || h == SYM_Abs)
        return true;
    if (h == SYM_Log || h == SYM_ArcTan || h == SYM_ArcCot || h == SYM_ArcSin ||
        h == SYM_ArcCos || h == SYM_ArcSinh || h == SYM_ArcCosh || h == SYM_ArcTanh ||
        h == SYM_ArcCoth || h == SYM_ArcSec || h == SYM_ArcCsc) {
        *cut = true;
        return true;
    }
    return false;
}

/* h(u) = u (1 + o(1)) as u -> 0 for these heads (Log: Log[v] = (v - 1)(1 +
 * o(1)) as v -> 1).  The quotient h(u)/u extends continuously by 1, so a
 * factor h(u)^k of a product may be replaced by u^k (resp. (v - 1)^k, and
 * u^-k for the reciprocals Csc, Cot, Csch, Coth) without changing the limit: e = e' * (h(u)/u)^k and the last factor -> 1.
 * Where u = 0 exactly, e and e' are both 0 (k > 0) or both undefined. */
static bool first_order_head(const char* h) {
    return h == SYM_Sin || h == SYM_Tan || h == SYM_ArcSin || h == SYM_ArcTan ||
           h == SYM_Sinh || h == SYM_Tanh || h == SYM_ArcSinh || h == SYM_ArcTanh ||
           h == SYM_Log || h == SYM_Csc || h == SYM_Cot || h == SYM_Csch || h == SYM_Coth;
}

/* The reciprocal heads: Csc[u] = 1/Sin[u] ~ 1/u, Cot[u] ~ 1/u, ... */
static bool first_order_recip(const char* h) {
    return h == SYM_Csc || h == SYM_Cot || h == SYM_Csch || h == SYM_Coth;
}

/* The replacement u (or v - 1) for a factor base h(u) whose argument
 * tends to the head's zero, else NULL. */
static Expr* first_order_arg(const Expr* b, MvCtx* C) {
    /* E^u - 1 = u (1 + o(1)) and 1 - Cos[u] = u^2/2 (1 + o(1)), u -> 0. */
    if (head_is(b, SYM_Plus) && b->data.function.arg_count == 2) {
        Expr* c0 = b->data.function.args[0];
        Expr* t1 = b->data.function.args[1];
        Expr* u = NULL;
        bool cosine = false;
        if (c0->type == EXPR_INTEGER && c0->data.integer == -1 && head_is(t1, SYM_Power) &&
            t1->data.function.arg_count == 2 && is_sym(t1->data.function.args[0], "E"))
            u = t1->data.function.args[1];
        else if (c0->type == EXPR_INTEGER && c0->data.integer == 1 && head_is(t1, SYM_Times) &&
                 t1->data.function.arg_count == 2 && t1->data.function.args[0]->type == EXPR_INTEGER &&
                 t1->data.function.args[0]->data.integer == -1 && head1(t1->data.function.args[1], SYM_Cos)) {
            u = t1->data.function.args[1]->data.function.args[0];
            cosine = true;
        }
        if (!u || free_of_vars(u, C)) return NULL;
        Expr* Lu = mvc_lim(u, C);
        bool ok = Lu && is_zero(Lu);
        if (Lu) expr_free(Lu);
        if (!ok) return NULL;
        return cosine ? simp(mk_times(mk_fn2("Rational", mk_int(1), mk_int(2)), mk_pow(expr_copy(u), mk_int(2))))
                      : expr_copy(u);
    }
    const char* h = head_name(b);
    if (!h || b->data.function.arg_count != 1 || !first_order_head(h)) return NULL;
    Expr* u = b->data.function.args[0];
    if (free_of_vars(u, C)) return NULL;
    Expr* Lu = mvc_lim(u, C);
    if (!Lu) return NULL;
    bool ok = (h == SYM_Log) ? (Lu->type == EXPR_INTEGER && Lu->data.integer == 1) : is_zero(Lu);
    expr_free(Lu);
    if (!ok) return NULL;
    if (h == SYM_Log) return simp(mk_plus(expr_copy(u), mk_int(-1)));
    if (first_order_recip(h)) return simp(mk_pow(expr_copy(u), mk_int(-1)));
    return expr_copy(u);
}

static Expr* mvc_first_order(const Expr* e, MvCtx* C) {
    size_t n = e->data.function.arg_count;
    Expr** a = (Expr**)malloc(n * sizeof(Expr*));
    bool changed = false;
    for (size_t i = 0; i < n; i++) {
        Expr* fi = e->data.function.args[i];
        Expr* r = NULL;
        if (head_is(fi, SYM_Power) && fi->data.function.arg_count == 2 &&
            fi->data.function.args[1]->type == EXPR_INTEGER) {
            Expr* u = first_order_arg(fi->data.function.args[0], C);
            if (u) r = mk_pow(u, expr_copy(fi->data.function.args[1]));
        } else {
            r = first_order_arg(fi, C);
        }
        if (r) changed = true;
        a[i] = r ? r : expr_copy(fi);
    }
    Expr* e2 = simp(expr_new_function(mk_sym("Times"), a, n));
    free(a);
    Expr* out = NULL;
    if (changed && !expr_eq(e2, (Expr*)e)) out = mvc_lim(e2, C);
    expr_free(e2);
    return out;
}

static Expr* mvc_structural(const Expr* e, MvCtx* C) {
    const char* h = head_name(e);
    size_t n = e->data.function.arg_count;
    if (!h) return NULL;
    if (h == SYM_Plus) {
        Expr** a = (Expr**)malloc(n * sizeof(Expr*));
        for (size_t i = 0; i < n; i++) {
            a[i] = mvc_lim(e->data.function.args[i], C);
            if (!a[i]) { for (size_t j = 0; j < i; j++) expr_free(a[j]); free(a); return NULL; }
        }
        Expr* r = simp(expr_new_function(mk_sym("Plus"), a, n));
        free(a);
        if (bad_value(r)) { expr_free(r); return NULL; }
        return r;
    }
    if (h == SYM_Times) {
        Expr** lim = (Expr**)calloc(n, sizeof(Expr*));
        size_t nfail = 0;
        for (size_t i = 0; i < n; i++) {
            lim[i] = mvc_lim(e->data.function.args[i], C);
            if (!lim[i]) nfail++;
        }
        Expr* out = NULL;
        if (nfail == 0) {
            out = simp(expr_new_function(mk_sym("Times"), lim, n));
            free(lim);
            if (bad_value(out)) { expr_free(out); out = NULL; }
            return out;
        }
        /* Group the failed factors: bounded ones (no limit needed) and the
         * rest, whose product P is certified as a whole. */
        Expr** pf = (Expr**)malloc(n * sizeof(Expr*));
        Expr** lv = (Expr**)malloc(n * sizeof(Expr*));
        Expr** nb = (Expr**)malloc(n * sizeof(Expr*));   /* all but the bounded */
        size_t np = 0, nl = 0, nnb = 0;
        bool have_bounded = false;
        for (size_t i = 0; i < n; i++) {
            Expr* fi = e->data.function.args[i];
            if (lim[i]) { lv[nl++] = lim[i]; lim[i] = NULL; nb[nnb++] = expr_copy(fi); continue; }
            if (is_bounded(fi, C)) have_bounded = true;
            else { pf[np++] = expr_copy(fi); nb[nnb++] = expr_copy(fi); }
        }
        free(lim);
        Expr* Lp = NULL;
        bool okp = true;
        if (np > 0) {
            /* Only when something was split off: otherwise P is e itself. */
            if (np < n) {
                Expr* P = simp(expr_new_function(mk_sym("Times"), pf, np));
                Lp = mvc_lim(P, C);
                expr_free(P);
                okp = Lp != NULL;
            } else {
                for (size_t i = 0; i < np; i++) expr_free(pf[i]);
                okp = false;
            }
        }
        free(pf);
        if (!okp && have_bounded && nl > 0 && np > 0) {
            /* P failed alone; certify it together with the factors that
             * have limits (x^2 y^2/(x^2 + y^4) Sin[1/x]: the bounded Sin
             * aside, the rest tends to 0). */
            Expr* P2 = simp(expr_new_function(mk_sym("Times"), nb, nnb));
            nnb = 0;
            Expr* L2 = mvc_lim(P2, C);
            expr_free(P2);
            if (L2 && is_zero(L2)) out = L2;
            else if (L2) expr_free(L2);
        }
        for (size_t i = 0; i < nnb; i++) expr_free(nb[i]);
        free(nb);
        if (okp) {
            Expr** prod = (Expr**)malloc((nl + 1) * sizeof(Expr*));
            for (size_t i = 0; i < nl; i++) prod[i] = lv[i];
            size_t m = nl;
            if (Lp) { prod[m++] = Lp; Lp = NULL; }
            Expr* L = m ? simp(expr_new_function(mk_sym("Times"), prod, m)) : mk_int(1);
            free(prod);
            nl = 0;
            if (bad_value(L)) { expr_free(L); L = NULL; }
            if (L && have_bounded) {
                /* The squeeze: (-> 0) x bounded -> 0; otherwise unknown. */
                if (is_zero(L)) out = L; else expr_free(L);
            } else out = L;
        }
        for (size_t i = 0; i < nl; i++) expr_free(lv[i]);
        free(lv);
        if (Lp) expr_free(Lp);
        if (!out) out = mvc_first_order(e, C);
        return out;
    }
    if (h == SYM_Power && n == 2) {
        Expr* b = e->data.function.args[0];
        Expr* p = e->data.function.args[1];
        if (free_of_vars(p, C)) {
            if (is_sym(b, "E")) return bad_value(p) ? NULL : expr_copy((Expr*)e);
            Expr* Lb = mvc_lim(b, C);
            if (!Lb) return NULL;
            Expr* out = NULL;
            bool integer_p = p->type == EXPR_INTEGER || p->type == EXPR_BIGINT;
            if (is_zero(Lb)) {
                Expr* rp = simp(mk_fn1("Re", expr_copy(p)));
                if (expr_is_numeric_quantity(p) && is_pos_num(rp)) out = mk_int(0);
                expr_free(rp);
            } else if (integer_p || is_real(b, C) || is_pos_num(Lb)) {
                /* Off 0: b^p is continuous along the real line for a real
                 * base, and everywhere off the cut for a base tending to a
                 * positive value. */
                out = simp(mk_pow(expr_copy(Lb), expr_copy(p)));
                if (bad_value(out)) { expr_free(out); out = NULL; }
            }
            expr_free(Lb);
            return out;
        }
        /* A variable exponent: b^p = E^(p Log b) for b > 0 near the point. */
        if (is_sym(b, "E") || (free_of_vars(b, C) && is_pos_num(b))) {
            Expr* Lp = mvc_lim(p, C);
            if (!Lp) return NULL;
            Expr* out = simp(mk_pow(expr_copy(b), Lp));
            if (bad_value(out)) { expr_free(out); out = NULL; }
            return out;
        }
        if (is_nonneg(b, C) && is_real(b, C) && is_real(p, C)) {
            Expr* g = simp(mk_times(expr_copy(p), mk_fn1("Log", expr_copy(b))));
            Expr* Lg = mvc_lim(g, C);
            expr_free(g);
            if (!Lg) return NULL;
            Expr* out = simp(mk_pow(mk_sym("E"), Lg));
            if (bad_value(out)) { expr_free(out); out = NULL; }
            return out;
        }
        return NULL;
    }
    if (n == 1) {
        bool cut = false;
        if (!continuous_head(h, &cut)) return NULL;
        Expr* u = e->data.function.args[0];
        if (cut && !is_real(u, C)) return NULL;
        Expr* Lu = mvc_lim(u, C);
        if (!Lu) return NULL;
        Expr* out = simp(expr_new_function(expr_copy(e->data.function.head), &Lu, 1));
        if (bad_value(out) || !free_of_vars(out, C)) { expr_free(out); out = NULL; }
        /* An entire head is continuous at a symbolic value too; any other
         * head left inert must sit at a numeric point (where finiteness was
         * checked), not at a symbol that might be a singularity. */
        bool entire = h == SYM_Sin || h == SYM_Cos || h == SYM_Sinh || h == SYM_Cosh ||
                      h == SYM_Erf || h == SYM_Abs;
        if (out && !entire && head_is(out, h)) {
            Expr* a0 = out->data.function.arg_count == 1 ? out->data.function.args[0] : NULL;
            if (!a0 || !expr_is_numeric_quantity(a0)) { expr_free(out); out = NULL; }
        }
        return out;
    }
    return NULL;
}

/* 2. Radial: e a function of x1^2 + ... + xn^2 alone. */
static Expr* mvc_radial(const Expr* e, MvCtx* C) {
    Expr* np = norm_pass(e, C);
    Expr* out = NULL;
    if (free_of_vars(np, C) && contains(np, C->rho)) {
        Expr* zero = mk_int(0);
        out = C->uni(np, C->rho, zero, true, C->uctx);
        expr_free(zero);
        if (out && (bad_value(out) || contains(out, C->rho))) { expr_free(out); out = NULL; }
    }
    expr_free(np);
    return out;
}

/* The lowest-degree homogeneous part of the polynomial p in (x, y). */
static Expr* lowest_part(const Expr* p, Expr* x, Expr* y, int* deg) {
    Expr* s = mk_sym("$LimitMVcs$");
    Expr* rules = mk_fn2("List", mk_fn2("Rule", expr_copy(x), mk_times(expr_copy(s), expr_copy(x))),
                                  mk_fn2("Rule", expr_copy(y), mk_times(expr_copy(s), expr_copy(y))));
    Expr* ps = simp(mk_fn1("Expand", mk_fn2("ReplaceAll", expr_copy((Expr*)p), rules)));
    Expr* cl = simp(mk_fn2("CoefficientList", ps, expr_copy(s)));
    expr_free(s);
    Expr* out = NULL;
    if (head_is(cl, SYM_List))
        for (size_t i = 0; i < cl->data.function.arg_count; i++)
            if (!is_zero(cl->data.function.args[i])) {
                out = expr_copy(cl->data.function.args[i]); *deg = (int)i; break;
            }
    expr_free(cl);
    return out;
}

static bool is_true(Expr* e) { bool t = is_sym(e, "True"); expr_free(e); return t; }

/* 3. Two-variable rational functions with a definite lowest denominator part. */
static Expr* mvc_rational2(const Expr* e, MvCtx* C) {
    if (C->n != 2) return NULL;
    Expr* x = C->vars[0];
    Expr* y = C->vars[1];
    Expr* tog = simp(mk_fn1("Together", expr_copy((Expr*)e)));
    Expr* num = simp(mk_fn1("Numerator", expr_copy(tog)));
    Expr* den = simp(mk_fn1("Denominator", tog));
    Expr* vl = mk_fn2("List", expr_copy(x), expr_copy(y));
    bool rational = is_true(simp(mk_fn2("PolynomialQ", expr_copy(num), expr_copy(vl)))) &&
                    is_true(simp(mk_fn2("PolynomialQ", expr_copy(den), expr_copy(vl))));
    expr_free(vl);
    Expr* out = NULL;
    if (rational) {
        int m = 0, nn = 0;
        Expr* Dm = lowest_part(den, x, y, &m);
        Expr* Nn = is_zero(num) ? NULL : lowest_part(num, x, y, &nn);
        if (Dm) {
            Expr* l = mk_sym("$LimitMVcl$");
            Expr* d1 = simp(mk_fn1("Expand", mk_fn2("ReplaceAll", expr_copy(Dm),
                         mk_fn2("List", mk_fn2("Rule", expr_copy(x), mk_int(1)),
                                        mk_fn2("Rule", expr_copy(y), expr_copy(l))))));
            Expr* d0 = simp(mk_fn2("ReplaceAll", expr_copy(Dm),
                         mk_fn2("List", mk_fn2("Rule", expr_copy(x), mk_int(0)),
                                        mk_fn2("Rule", expr_copy(y), mk_int(1)))));
            bool definite = !is_zero(d0);
            if (definite && contains(d1, l)) {
                Expr* cr = simp(mk_fn2("CountRoots", expr_copy(d1), expr_copy(l)));
                definite = cr->type == EXPR_INTEGER && cr->data.integer == 0;
                expr_free(cr);
            }
            if (definite) {
                if (!Nn || nn > m) out = mk_int(0);
                else if (nn == m) {
                    Expr* q = simp(mk_fn1("Together", mk_times(expr_copy(Nn), mk_pow(expr_copy(Dm), mk_int(-1)))));
                    if (free_of_vars(q, C) && !bad_value(q)) out = q; else expr_free(q);
                }
            }
            expr_free(l); expr_free(d1); expr_free(d0); expr_free(Dm);
        }
        if (Nn) expr_free(Nn);
    }
    expr_free(num); expr_free(den);
    return out;
}

/* Is the polynomial a a nonzero constant times a monomial in the vars?
 * Collects the variables occurring in it. */
static bool monomial_coeff(const Expr* a, const MvCtx* C, bool* used) {
    if (free_of_vars(a, C)) return !is_zero(a) && expr_is_numeric_quantity(a);
    if (is_var(a, C)) {
        for (size_t i = 0; i < C->n; i++) if (expr_eq((Expr*)a, C->vars[i])) used[i] = true;
        return true;
    }
    if (head_is(a, SYM_Power) && a->data.function.arg_count == 2 && is_var(a->data.function.args[0], C) &&
        a->data.function.args[1]->type == EXPR_INTEGER && a->data.function.args[1]->data.integer > 0)
        return monomial_coeff(a->data.function.args[0], C, used);
    if (head_is(a, SYM_Times)) {
        for (size_t i = 0; i < a->data.function.arg_count; i++)
            if (!monomial_coeff(a->data.function.args[i], C, used)) return false;
        return true;
    }
    return false;
}

static void collect_candidates(const Expr* e, MvCtx* C, Expr** cand, size_t* nc) {
    if (!e || e->type != EXPR_FUNCTION || *nc >= MV_MAX_CANDIDATES) return;
    if (!head_is(e, SYM_List)) {
        size_t nv = 0;
        for (size_t i = 0; i < C->n; i++) if (contains(e, C->vars[i])) nv++;
        if (nv >= 2) {
            Expr** va = (Expr**)malloc(C->n * sizeof(Expr*));
            for (size_t i = 0; i < C->n; i++) va[i] = expr_copy(C->vars[i]);
            Expr* vl = expr_new_function(mk_sym("List"), va, C->n);
            free(va);
            bool poly = is_true(simp(mk_fn2("PolynomialQ", expr_copy((Expr*)e), vl)));
            if (poly) {
                bool dup = false;
                for (size_t i = 0; i < *nc && !dup; i++) dup = expr_eq(cand[i], (Expr*)e);
                if (!dup) cand[(*nc)++] = expr_copy((Expr*)e);
                return;
            }
        }
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        collect_candidates(e->data.function.args[i], C, cand, nc);
}

static Expr* subst_all_zero(const Expr* e, const MvCtx* C) {
    Expr** r = (Expr**)malloc(C->n * sizeof(Expr*));
    for (size_t i = 0; i < C->n; i++) r[i] = mk_fn2("Rule", expr_copy(C->vars[i]), mk_int(0));
    Expr* rl = expr_new_function(mk_sym("List"), r, C->n);
    free(r);
    return simp(mk_fn2("ReplaceAll", expr_copy((Expr*)e), rl));
}

static Expr* subst1(const Expr* e, const Expr* v, Expr* val /* consumed */) {
    return simp(mk_fn2("ReplaceAll", expr_copy((Expr*)e), mk_fn2("Rule", expr_copy((Expr*)v), val)));
}

/* Is a provably equal to b (numerically, both finite)? */
static bool same_value(const Expr* a, const Expr* b) {
    if (expr_eq((Expr*)a, (Expr*)b)) return true;
    Expr* d = simp(mk_fn1("Simplify", mk_plus(expr_copy((Expr*)a), mk_times(mk_int(-1), expr_copy((Expr*)b)))));
    bool z = is_zero(d);
    expr_free(d);
    return z;
}

/* 4. The removable reduction e = g(u). */
static Expr* mvc_reduce(const Expr* e, MvCtx* C) {
    Expr* cand[MV_MAX_CANDIDATES];
    size_t nc = 0;
    collect_candidates(e, C, cand, &nc);
    Expr* out = NULL;
    Expr* w = mk_sym("$LimitMVw$");
    for (size_t ci = 0; ci < nc && !out; ci++) {
        Expr* u = cand[ci];
        for (size_t vi = 0; vi < C->n && !out; vi++) {
            Expr* v = C->vars[vi];
            if (!contains(u, v)) continue;
            Expr* ex = simp(mk_fn2("Exponent", expr_copy(u), expr_copy(v)));
            bool lin = ex->type == EXPR_INTEGER && ex->data.integer == 1;
            expr_free(ex);
            if (!lin) continue;
            /* u = a v + b, a a monomial in the other variables. */
            Expr* a = simp(mk_fn2("Coefficient", expr_copy(u), expr_copy(v)));
            Expr* b = simp(mk_fn1("Expand", mk_plus(expr_copy(u),
                          mk_times(mk_int(-1), mk_times(expr_copy(a), expr_copy(v))))));
            bool* used = (bool*)calloc(C->n, sizeof(bool));
            bool ok = !contains(a, v) && !contains(b, v) && monomial_coeff(a, C, used);
            Expr* g = NULL;
            if (ok) {
                Expr* sol = simp(mk_times(mk_plus(expr_copy(w), mk_times(mk_int(-1), expr_copy(b))),
                                          mk_pow(expr_copy(a), mk_int(-1))));
                g = subst1(e, v, sol);
                /* Together, not Simplify: the cancellation needed here is
                 * rational (Sin[w] y/(w y)), and Simplify at every failing
                 * node of a large f dominated the run time. */
                if (!free_of_vars(g, C)) g = simp(mk_fn1("Together", g));
                ok = g && free_of_vars(g, C) && contains(g, w) && !bad_value(g);
            }
            if (ok) {
                Expr* w0 = subst_all_zero(u, C);
                Expr* L = C->uni(g, w, w0, false, C->uctx);
                ok = L && !bad_value(L) && !contains(L, w) && free_of_vars(L, C);
                if (ok) {
                    /* Where u = u(0), e = g(u(0)): a hole, or the value L. */
                    Expr* gv = subst1(g, w, expr_copy(w0));
                    if (gv && !bad_value(gv)) ok = same_value(gv, L);
                    if (gv) expr_free(gv);
                }
                /* The hyperplanes a = 0 must be holes of e. */
                for (size_t k = 0; k < C->n && ok; k++) {
                    if (!used[k]) continue;
                    Expr* r = subst1(e, C->vars[k], mk_int(0));
                    ok = !r || bad_value(r);
                    if (r) expr_free(r);
                }
                expr_free(w0);
                if (ok) out = L;
                else if (L) expr_free(L);
            }
            if (g) expr_free(g);
            free(used);
            expr_free(a); expr_free(b);
        }
    }
    for (size_t i = 0; i < nc; i++) expr_free(cand[i]);
    expr_free(w);
    return out;
}

static bool majorant_to_zero(const Expr* e, MvCtx* C) {
    Expr* B = ub(e, C);
    bool z = B && bound_to_zero(B, C);
    if (B) expr_free(B);
    return z;
}

/* 5. The norm majorant: |e| <= B(rho) -> 0.  A quotient R/S^k with S a sum
 * of nonnegative terms is also bounded by R/T^k for any one term T of S
 * (S >= T >= 0): x^2 y^2/(x^2 + y^4) <= y^2, though x^2 + y^4 has no lower
 * bound c rho^m. */
static Expr* mvc_bound(const Expr* e, MvCtx* C) {
    Expr* np = norm_pass(e, C);
    bool z = majorant_to_zero(np, C);
    if (!z && head_is(np, SYM_Times)) {
        size_t n = np->data.function.arg_count;
        for (size_t i = 0; i < n && !z; i++) {
            Expr* fi = np->data.function.args[i];
            if (!head_is(fi, SYM_Power) || fi->data.function.arg_count != 2) continue;
            Expr* S = fi->data.function.args[0];
            Expr* k = fi->data.function.args[1];
            if (!head_is(S, SYM_Plus) || !free_of_vars(k, C) || num_sign(k) != -1) continue;
            if (!is_nonneg(S, C)) continue;
            size_t ns = S->data.function.arg_count;
            /* One term T (S >= T), or two terms (S >= T1 + T2 >= 2 Sqrt[T1 T2]
             * >= Sqrt[T1 T2], so S^k <= (T1 T2)^(k/2) for k < 0). */
            for (size_t j = 0; j < ns && !z; j++)
                for (size_t j2 = j; j2 < ns && !z; j2++) {
                    Expr* T = S->data.function.args[j];
                    Expr* T2 = S->data.function.args[j2];
                    if (free_of_vars(T, C) || free_of_vars(T2, C)) continue;
                    Expr* rep;
                    if (j2 == j) rep = mk_pow(expr_copy(T), expr_copy(k));
                    else {
                        Expr* hk = mk_times(mk_fn2("Rational", mk_int(1), mk_int(2)), expr_copy(k));
                        rep = mk_times(mk_pow(expr_copy(T), expr_copy(hk)), mk_pow(expr_copy(T2), hk));
                    }
                    Expr** a = (Expr**)malloc(n * sizeof(Expr*));
                    for (size_t q = 0; q < n; q++)
                        a[q] = (q == i) ? rep : expr_copy(np->data.function.args[q]);
                    Expr* alt = simp(expr_new_function(mk_sym("Times"), a, n));
                    free(a);
                    z = majorant_to_zero(alt, C);
                    expr_free(alt);
                }
        }
    }
    expr_free(np);
    return z ? mk_int(0) : NULL;
}

static bool is_rational_in_vars(const Expr* e, const MvCtx* C) {
    if (free_of_vars(e, C) || is_var(e, C)) return true;
    if (e->type != EXPR_FUNCTION) return false;
    if (head_is(e, SYM_Plus) || head_is(e, SYM_Times)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!is_rational_in_vars(e->data.function.args[i], C)) return false;
        return true;
    }
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2)
        return e->data.function.args[1]->type == EXPR_INTEGER &&
               is_rational_in_vars(e->data.function.args[0], C);
    return false;
}

static Expr* mvc_lim(const Expr* e, MvCtx* C) {
    if (!e) return NULL;
    if (free_of_vars(e, C)) return bad_value(e) ? NULL : expr_copy((Expr*)e);
    if (is_var(e, C)) return mk_int(0);
    if (e->type != EXPR_FUNCTION || C->depth > MV_MAX_DEPTH) return NULL;
    C->depth++;
    Expr* out = mvc_structural(e, C);
    if (!out) out = mvc_radial(e, C);
    if (!out && is_rational_in_vars(e, C)) out = mvc_rational2(e, C);
    if (!out) out = mvc_reduce(e, C);
    if (!out) out = mvc_bound(e, C);
    C->depth--;
    if (out && (bad_value(out) || !free_of_vars(out, C))) { expr_free(out); out = NULL; }
    return out;
}

/* B (a nonnegative minorant free of the variables) -> +Infinity. */
static bool bound_to_infinity(const Expr* B, MvCtx* C) {
    if (!B || !contains(B, C->rho)) return false;
    Expr* ex = simp(mk_fn1("Expand", expr_copy((Expr*)B)));
    bool inf = false;
    size_t m = head_is(ex, SYM_Plus) ? ex->data.function.arg_count : 1;
    for (size_t i = 0; i < m && !inf; i++) {
        const Expr* t = head_is(ex, SYM_Plus) ? ex->data.function.args[i] : ex;
        if (!contains(t, C->rho)) continue;
        Expr* st;
        if (head_is(t, SYM_Times)) {
            size_t k = t->data.function.arg_count;
            Expr** a = (Expr**)malloc(k * sizeof(Expr*));
            for (size_t j = 0; j < k; j++) a[j] = strip_abs_factor(t->data.function.args[j]);
            st = simp(expr_new_function(mk_sym("Times"), a, k));
            free(a);
        } else st = simp(strip_abs_factor(t));
        Expr* zero = mk_int(0);
        Expr* L = C->uni(st, C->rho, zero, true, C->uctx);
        expr_free(zero); expr_free(st);
        /* |term| -> oo for a nonnegative term means term -> +oo. */
        if (L && !contains(L, C->rho) &&
            (is_sym(L, "Infinity") || is_sym(L, "ComplexInfinity") || head_is(L, SYM_DirectedInfinity) ||
             (head_is(L, SYM_Times) && bad_value(L) && !head_is(L, SYM_Interval))))
            inf = true;
        if (L) expr_free(L);
    }
    expr_free(ex);
    return inf;
}

/* A divergent joint limit, proved: a radial function with a real infinite
 * radial limit, or a sign-definite real f with a minorant of |f| -> oo. */
static Expr* mvc_divergent(const Expr* f, MvCtx* C) {
    Expr* np = norm_pass(f, C);
    Expr* out = NULL;
    if (free_of_vars(np, C) && contains(np, C->rho)) {
        Expr* zero = mk_int(0);
        Expr* L = C->uni(np, C->rho, zero, true, C->uctx);
        expr_free(zero);
        if (L && (is_sym(L, "Infinity") ||
                  (head_is(L, SYM_Times) && L->data.function.arg_count == 2 &&
                   L->data.function.args[0]->type == EXPR_INTEGER &&
                   L->data.function.args[0]->data.integer == -1 &&
                   is_sym(L->data.function.args[1], "Infinity"))))
            out = L;
        else if (L) expr_free(L);
    }
    if (!out && is_real(f, C)) {
        int sign = is_nonneg(f, C) ? 1 : 0;
        Expr* neg = NULL;
        if (!sign) {
            neg = simp(mk_times(mk_int(-1), expr_copy((Expr*)f)));
            if (is_nonneg(neg, C)) sign = -1;
        }
        if (sign) {
            /* The form as given, then its Together form (a sum of
             * reciprocals has a minorant only over a common denominator). */
            Expr* g = sign == 1 ? expr_copy((Expr*)f) : expr_copy(neg);
            for (int k = 0; k < 2 && !out; k++) {
                if (k == 1) {
                    Expr* tg = simp(mk_fn1("Together", expr_copy(g)));
                    bool same = expr_eq(tg, g);
                    expr_free(g); g = tg;
                    if (same || !is_nonneg(g, C)) break;
                }
                Expr* npp = norm_pass(g, C);
                Expr* B = lb(npp, C);
                if (B && bound_to_infinity(B, C))
                    out = sign == 1 ? mk_sym("Infinity") : simp(mk_times(mk_int(-1), mk_sym("Infinity")));
                if (B) expr_free(B);
                expr_free(npp);
            }
            expr_free(g);
        }
        if (neg) expr_free(neg);
    }
    expr_free(np);
    return out;
}

Expr* limit_mv_certify(Expr* f, Expr** vars, size_t n, LimitMvUniFn uni, void* uctx) {
    if (!f || !vars || n < 2 || !uni) return NULL;
    MvCtx C = { vars, n, mk_sym("$LimitMVrho$"), uni, uctx, 0 };
    Expr* out = mvc_lim(f, &C);
    if (!out) out = mvc_divergent(f, &C);
    expr_free(C.rho);
    return out;
}
