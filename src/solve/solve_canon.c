/*
 * solve_canon.c
 *
 * The canonical spelling of an equation that Solve (and Reduce, for its
 * Element conditions) dispatch on.  Equivalent spellings -- the sides
 * swapped, everything on one side, a constant factor distributed or
 * factored out at any depth ((1 + Erf[s])/2 == 1/4 against
 * 1/2 + Erf[s]/2 == 1/4), the equation scaled by a nonzero constant
 * (3 (Log[x] + Log[1 + x]) == 3 Log[6], (2 + Sqrt[3]) (x^2 + y^2) ==
 * 25 (2 + Sqrt[3])), a polynomial in one kernel written factored or expanded
 * ((E^x - 1) (E^x - 2) == 0 against E^(2 x) - 3 E^x + 2 == 0) -- reach the
 * same spelling, so the specialists downstream see one input whatever the
 * user wrote.  See docs/design/solve_canonical_form.md for the definition,
 * why it is well-defined, the soundness of each step and the cost.
 *
 * The form of lhs == rhs in the variables V:
 *
 *   1. Affine flattening.  The residual R = lhs - rhs is read as a sum of
 *      terms c * t, c free of V and t a product of V-dependent factors,
 *      distributing c over a sum whenever a term is c * (p + q + ...) with a
 *      single V-dependent factor -- at every depth, so c (d (p + q) + r)
 *      flattens too.  Terms with the same t are merged.  A t that is a
 *      product of several V-dependent factors (x Sin[x], (x - 1) (x - 2)) is
 *      kept whole: the zero-product split and the polynomial factoriser use
 *      that structure.
 *   2. Kernel expansion.  When every V-dependence of R is through ONE
 *      non-variable kernel -- one exponential generator E^(g) (exponentials
 *      whose V-dependent exponents are rational multiples of each other are
 *      one generator: E^(x/2), E^x, E^(-x)), or one other V-dependent
 *      subexpression H[...] -- and R is a polynomial in it, each t is
 *      expanded, so a factored polynomial in the kernel becomes the expanded
 *      one.  The degree of the expansion is that of the input polynomial, so
 *      its size is bounded by the expression itself.  A polynomial in the
 *      variables themselves is never expanded (its factorisation is kept for
 *      the polynomial specialist).  A residual with several kernels is
 *      instead factored over them (x Sin[x] - Sin[x] -> (x - 1) Sin[x]),
 *      when that gives two or more factors that can vanish.
 *   3. Scale normalisation.  One variable term c1 t is isolated: t ==
 *      -c0/c1.  Otherwise the pivot is the term whose t is first in the
 *      canonical order; every coefficient is divided by the pivot's (the
 *      ratios r_i are independent of any constant scale of the equation).
 *      When every r_i is rational the coefficients are made the primitive
 *      integer vector with a positive pivot; when they are numbers but not
 *      all rational (Sqrt[2], Log[6]) the pivot coefficient is made 1; when
 *      a parameter enters, only the non-numeric factors common to every
 *      coefficient and the rational content are divided out.  Division by a symbolic c1 in the
 *      isolated spelling is the generic-solution reading Solve uses; with
 *      `generic` false only a nonzero NUMERIC scale is divided out.
 *   4. The result is spelled  sum_{t_i != 1} c_i t_i == -c_0.
 *
 * Every step is an identity of the residual up to a nonzero variable-free
 * factor, so the solution set is unchanged (generic in the parameters for a
 * symbolic pivot).  Each step is idempotent and depends on the residual only
 * through its terms and ratios, so the spelling is invariant under the
 * rewritings above.
 */

#include "solve_canon.h"

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "common.h"
#include "eval.h"
#include "expr.h"
#include "sym_names.h"

/* ------------------------------------------------------------------ *
 *  Small helpers                                                      *
 * ------------------------------------------------------------------ */

static Expr* sc_fn1(const char* h, Expr* a) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a }, 1);
}
static Expr* sc_fn2(const char* h, Expr* a, Expr* b) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a, b }, 2);
}

static bool sc_is(const Expr* e, const char* h) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == h;
}

/* Does e mention one of the variables? */
static bool sc_has_var(const Expr* e, Expr* const* vs, size_t nv) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) {
        for (size_t i = 0; i < nv; i++)
            if (vs[i]->type == EXPR_SYMBOL && vs[i]->data.symbol.name == e->data.symbol.name)
                return true;
        return false;
    }
    if (e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < nv; i++)
        if (expr_eq(e, vs[i])) return true;
    if (sc_has_var(e->data.function.head, vs, nv)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (sc_has_var(e->data.function.args[i], vs, nv)) return true;
    return false;
}

static bool sc_is_exact_zero(const Expr* e) {
    return e && e->type == EXPR_INTEGER && e->data.integer == 0;
}

/* An exact rational number: Integer, BigInt or Rational[n, d]. */
static bool sc_is_rational_number(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT) return true;
    return sc_is(e, SYM_Rational) && e->data.function.arg_count == 2;
}

/* ------------------------------------------------------------------ *
 *  Step 1: affine flattening into terms c * t                         *
 * ------------------------------------------------------------------ */

typedef struct {
    Expr* coef;    /* owned, evaluated, free of the variables          */
    Expr* vpart;   /* owned; NULL for the variable-free term (t = 1)   */
} SCTerm;

typedef struct {
    SCTerm* t;
    size_t n, cap;
} SCTerms;

static void sc_terms_free(SCTerms* ts) {
    for (size_t i = 0; i < ts->n; i++) {
        expr_free(ts->t[i].coef);
        expr_free(ts->t[i].vpart);
    }
    free(ts->t);
    ts->t = NULL; ts->n = ts->cap = 0;
}

/* Merge c * t into the term list (both consumed). */
static void sc_add_term(SCTerms* ts, Expr* coef, Expr* vpart) {
    for (size_t i = 0; i < ts->n; i++) {
        bool same = (!vpart && !ts->t[i].vpart)
                 || (vpart && ts->t[i].vpart && expr_eq(vpart, ts->t[i].vpart));
        if (same) {
            ts->t[i].coef = eval_and_free(sc_fn2(SYM_Plus, ts->t[i].coef, coef));
            expr_free(vpart);
            return;
        }
    }
    if (ts->n == ts->cap) {
        ts->cap = ts->cap ? 2 * ts->cap : 8;
        ts->t = (SCTerm*)realloc(ts->t, ts->cap * sizeof(SCTerm));
    }
    ts->t[ts->n].coef = coef;
    ts->t[ts->n].vpart = vpart;
    ts->n++;
}

/* coef * e into terms (coef borrowed, evaluated). */
static void sc_collect(const Expr* e, const Expr* coef, Expr* const* vs, size_t nv,
                       SCTerms* ts) {
    if (sc_is(e, SYM_Plus)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            sc_collect(e->data.function.args[i], coef, vs, nv, ts);
        return;
    }
    if (!sc_has_var(e, vs, nv)) {
        sc_add_term(ts, eval_and_free(sc_fn2(SYM_Times, expr_copy((Expr*)coef),
                                             expr_copy((Expr*)e))), NULL);
        return;
    }
    if (sc_is(e, SYM_Times)) {
        size_t n = e->data.function.arg_count, nf = 0, nvf = 0;
        Expr** fs = (Expr**)malloc((n + 1) * sizeof(Expr*));
        Expr** vfs = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
        fs[nf++] = expr_copy((Expr*)coef);
        for (size_t i = 0; i < n; i++) {
            Expr* a = e->data.function.args[i];
            if (sc_has_var(a, vs, nv)) vfs[nvf++] = a;
            else fs[nf++] = expr_copy(a);
        }
        Expr* c = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), fs, nf));
        free(fs);
        if (nvf == 1 && sc_is(vfs[0], SYM_Plus)) {
            /* c * (p + q + ...): distribute over this layer, recursively. */
            sc_collect(vfs[0], c, vs, nv, ts);
            expr_free(c);
        } else {
            Expr* vp;
            if (nvf == 1) vp = expr_copy(vfs[0]);
            else {
                Expr** cp = (Expr**)malloc(nvf * sizeof(Expr*));
                for (size_t i = 0; i < nvf; i++) cp[i] = expr_copy(vfs[i]);
                vp = expr_new_function(expr_new_symbol(SYM_Times), cp, nvf);
                free(cp);
            }
            sc_add_term(ts, c, vp);
        }
        free(vfs);
        return;
    }
    sc_add_term(ts, expr_copy((Expr*)coef), expr_copy((Expr*)e));
}

/* Drop the terms whose coefficient cancelled to an exact 0. */
static void sc_drop_zero_terms(SCTerms* ts) {
    size_t w = 0;
    for (size_t i = 0; i < ts->n; i++) {
        if (sc_is_exact_zero(ts->t[i].coef)) {
            expr_free(ts->t[i].coef);
            expr_free(ts->t[i].vpart);
            continue;
        }
        ts->t[w++] = ts->t[i];
    }
    ts->n = w;
}

static void sc_flatten(const Expr* r, Expr* const* vs, size_t nv, SCTerms* ts) {
    Expr* one = expr_new_integer(1);
    sc_collect(r, one, vs, nv, ts);
    expr_free(one);
    sc_drop_zero_terms(ts);
}

/* sum c_i t_i over the terms (the variable-free term included unless
 * skip_const). Owned, evaluated. */
static Expr* sc_rebuild(const SCTerms* ts, bool skip_const) {
    Expr** parts = (Expr**)malloc((ts->n ? ts->n : 1) * sizeof(Expr*));
    size_t np = 0;
    for (size_t i = 0; i < ts->n; i++) {
        if (!ts->t[i].vpart) {
            if (!skip_const) parts[np++] = expr_copy(ts->t[i].coef);
            continue;
        }
        parts[np++] = sc_fn2(SYM_Times, expr_copy(ts->t[i].coef), expr_copy(ts->t[i].vpart));
    }
    Expr* out = (np == 0) ? expr_new_integer(0)
              : eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), parts, np));
    free(parts);
    return out;
}

/* ------------------------------------------------------------------ *
 *  Step 2: kernel expansion                                           *
 * ------------------------------------------------------------------ */

/* The kernels of a V-dependent expression: the variables themselves, the
 * exponential generators, and every other maximal V-dependent subexpression
 * that is not a sum, a product or an integer power of a V-dependent base.
 * `poly` turns false when some kernel sits under a negative or fractional
 * power (R is then no polynomial in its kernels). */
typedef struct {
    Expr** exp_gen;     /* exponential generators: the V-dependent exponent part */
    size_t n_exp, cap_exp;
    Expr** other;       /* other kernels (whole subexpression) */
    size_t n_other, cap_other;
    bool has_var;       /* a bare variable occurs outside every kernel */
    bool poly;
} SCKernels;

static void sc_kernels_free(SCKernels* k) {
    for (size_t i = 0; i < k->n_exp; i++) expr_free(k->exp_gen[i]);
    for (size_t i = 0; i < k->n_other; i++) expr_free(k->other[i]);
    free(k->exp_gen); free(k->other);
}

static void sc_push(Expr*** arr, size_t* n, size_t* cap, Expr* e) {
    for (size_t i = 0; i < *n; i++)
        if (expr_eq((*arr)[i], e)) { expr_free(e); return; }
    if (*n == *cap) {
        *cap = *cap ? 2 * *cap : 4;
        *arr = (Expr**)realloc(*arr, *cap * sizeof(Expr*));
    }
    (*arr)[(*n)++] = e;
}

/* The V-dependent part of an exponent: the sum of its V-dependent summands
 * (an additive constant is a constant factor of the exponential). */
static Expr* sc_exponent_var_part(const Expr* e, Expr* const* vs, size_t nv) {
    if (!sc_is(e, SYM_Plus)) return expr_copy((Expr*)e);
    size_t n = e->data.function.arg_count, k = 0;
    Expr** parts = (Expr**)malloc(n * sizeof(Expr*));
    for (size_t i = 0; i < n; i++)
        if (sc_has_var(e->data.function.args[i], vs, nv))
            parts[k++] = expr_copy(e->data.function.args[i]);
    Expr* out = (k == 1) ? parts[0]
              : eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), parts, k));
    free(parts);
    return out;
}

static void sc_kernel_walk(const Expr* e, Expr* const* vs, size_t nv, SCKernels* k) {
    if (!sc_has_var(e, vs, nv)) return;
    if (e->type == EXPR_SYMBOL) { k->has_var = true; return; }
    if (e->type != EXPR_FUNCTION) return;
    for (size_t i = 0; i < nv; i++)
        if (expr_eq(e, vs[i])) { k->has_var = true; return; }
    if (sc_is(e, SYM_Plus) || sc_is(e, SYM_Times)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            sc_kernel_walk(e->data.function.args[i], vs, nv, k);
        return;
    }
    if (sc_is(e, SYM_Power) && e->data.function.arg_count == 2) {
        const Expr* b = e->data.function.args[0];
        const Expr* x = e->data.function.args[1];
        bool bv = sc_has_var(b, vs, nv), xv = sc_has_var(x, vs, nv);
        if (bv && !xv && (x->type == EXPR_INTEGER || x->type == EXPR_BIGINT)) {
            if (x->type == EXPR_BIGINT || x->data.integer < 0) k->poly = false;
            sc_kernel_walk(b, vs, nv, k);
            return;
        }
        if (!bv && xv) {
            /* b^x = E^(x Log[b]); E^x itself has x as its exponent. */
            Expr* lx = (b->type == EXPR_SYMBOL && b->data.symbol.name == SYM_E)
                     ? expr_copy((Expr*)x)
                     : eval_and_free(sc_fn2(SYM_Times, expr_copy((Expr*)x),
                                            sc_fn1(SYM_Log, expr_copy((Expr*)b))));
            Expr* g = sc_exponent_var_part(lx, vs, nv);
            expr_free(lx);
            sc_push(&k->exp_gen, &k->n_exp, &k->cap_exp, g);
            return;
        }
    }
    /* A circular or hyperbolic function of g is a rational function of
     * E^(I g) or E^g (TrigToExp): its generator, so Sin[x] and Cos[2 x] --
     * and E^(I x) itself -- are one kernel. */
    if (e->data.function.arg_count == 1 && e->data.function.head->type == EXPR_SYMBOL) {
        const char* h = e->data.function.head->data.symbol.name;
        bool circ = h == SYM_Sin || h == SYM_Cos || h == SYM_Tan || h == SYM_Cot
                 || h == SYM_Sec || h == SYM_Csc;
        bool hyp = h == SYM_Sinh || h == SYM_Cosh || h == SYM_Tanh || h == SYM_Coth
                || h == SYM_Sech || h == SYM_Csch;
        if (circ || hyp) {
            Expr* a = expr_copy(e->data.function.args[0]);
            if (circ) a = eval_and_free(sc_fn2(SYM_Times, expr_new_symbol(SYM_I), a));
            Expr* g = sc_exponent_var_part(a, vs, nv);
            expr_free(a);
            sc_push(&k->exp_gen, &k->n_exp, &k->cap_exp, g);
            return;
        }
    }
    sc_push(&k->other, &k->n_other, &k->cap_other, expr_copy((Expr*)e));
}

/* Are all exponential generators rational multiples of the first? */
static bool sc_one_exp_generator(const SCKernels* k) {
    for (size_t i = 1; i < k->n_exp; i++) {
        Expr* q = eval_and_free(sc_fn1(SYM_Together, sc_fn2(SYM_Times,
                      expr_copy(k->exp_gen[i]),
                      sc_fn2(SYM_Power, expr_copy(k->exp_gen[0]), expr_new_integer(-1)))));
        bool ok = sc_is_rational_number(q);
        expr_free(q);
        if (!ok) return false;
    }
    return true;
}

/* Does `e` contain a sum outside every kernel (so that Expand changes it)? */
static bool sc_has_outer_sum(const Expr* e, Expr* const* vs, size_t nv) {
    if (!sc_has_var(e, vs, nv)) return false;
    if (sc_is(e, SYM_Plus)) return true;
    if (sc_is(e, SYM_Times)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (sc_has_outer_sum(e->data.function.args[i], vs, nv)) return true;
        return false;
    }
    if (sc_is(e, SYM_Power) && e->data.function.arg_count == 2
        && sc_has_var(e->data.function.args[0], vs, nv))
        return sc_has_outer_sum(e->data.function.args[0], vs, nv);
    return false;
}

/* How the residual depends on the variables, read off its kernels. */
enum { SC_POLY,      /* a polynomial or rational function of the variables */
       SC_SINGLE,    /* through one non-variable kernel only */
       SC_MULTI };   /* through several kernels (the variables included) */

/* Expand the terms over their kernel when R is a polynomial in exactly one
 * non-variable kernel.  *kind_out reports the dependence class.  Returns
 * true when the terms were rewritten. */
static bool sc_kernel_expand(SCTerms* ts, Expr* const* vs, size_t nv, int* kind_out) {
    SCKernels k = { NULL, 0, 0, NULL, 0, 0, false, true };
    bool need = false;
    for (size_t i = 0; i < ts->n; i++) {
        if (!ts->t[i].vpart) continue;
        sc_kernel_walk(ts->t[i].vpart, vs, nv, &k);
        if (sc_has_outer_sum(ts->t[i].vpart, vs, nv)) need = true;
    }
    bool one = !k.has_var
            && ((k.n_exp > 0 && k.n_other == 0 && sc_one_exp_generator(&k))
                || (k.n_exp == 0 && k.n_other == 1));
    *kind_out = (k.n_exp == 0 && k.n_other == 0) ? SC_POLY : one ? SC_SINGLE : SC_MULTI;
    bool single = need && k.poly && one;
    sc_kernels_free(&k);
    if (!single) return false;
    for (size_t i = 0; i < ts->n; i++) {
        if (!ts->t[i].vpart || !sc_has_outer_sum(ts->t[i].vpart, vs, nv)) continue;
        Expr* ex = eval_and_free(sc_fn1(SYM_Expand, ts->t[i].vpart));
        ts->t[i].vpart = ex;
    }
    /* Re-flatten: the expanded monomials merge with the existing ones. */
    Expr* r = sc_rebuild(ts, false);
    sc_terms_free(ts);
    sc_flatten(r, vs, nv, ts);
    expr_free(r);
    return true;
}

/* Step 2b, several kernels: the residual factored over its kernels.  When
 * Factor (which reads each kernel as an indeterminate) splits R into two or
 * more factors that can vanish, R is replaced by the product of its
 * variable-dependent factors, so y^2 Cos[y] - Cos[y] and (y^2 - 1) Cos[y]
 * reach the zero-product split alike.  A factor b^u with a variable-free
 * base never vanishes and does not count; it, and any denominator, is kept
 * in the product (dropping a denominator would add its zeros). */
static bool sc_zero_carrying(const Expr* f, Expr* const* vs, size_t nv) {
    if (!sc_has_var(f, vs, nv)) return false;
    if (sc_is(f, SYM_Power) && f->data.function.arg_count == 2) {
        const Expr* b = f->data.function.args[0];
        const Expr* x = f->data.function.args[1];
        if (!sc_has_var(b, vs, nv)) return false;                  /* b^u != 0 */
        if (sc_is_rational_number(x)) {
            bool neg = (x->type == EXPR_INTEGER && x->data.integer < 0)
                    || (sc_is(x, SYM_Rational) && x->data.function.args[0]->type == EXPR_INTEGER
                        && x->data.function.args[0]->data.integer < 0);
            if (neg) return false;                                  /* a denominator */
        }
    }
    return true;
}

static void sc_factor_split(SCTerms* ts, Expr* const* vs, size_t nv) {
    size_t nvar = 0;
    for (size_t i = 0; i < ts->n; i++) if (ts->t[i].vpart) nvar++;
    if (nvar < 2 && ts->n < 2) return;          /* one term: already a product */
    Expr* r = sc_rebuild(ts, false);
    Expr* f = eval_and_free(sc_fn1(SYM_Factor, r));
    if (!sc_is(f, SYM_Times)) { expr_free(f); return; }
    size_t n = f->data.function.arg_count, nz = 0, nvf = 0;
    for (size_t i = 0; i < n; i++) {
        if (sc_zero_carrying(f->data.function.args[i], vs, nv)) nz++;
        if (sc_has_var(f->data.function.args[i], vs, nv)) nvf++;
    }
    if (nz < 2) { expr_free(f); return; }
    Expr** fs = (Expr**)malloc(nvf * sizeof(Expr*));
    size_t k = 0;
    for (size_t i = 0; i < n; i++)
        if (sc_has_var(f->data.function.args[i], vs, nv))
            fs[k++] = expr_copy(f->data.function.args[i]);
    Expr* prod = expr_new_function(expr_new_symbol(SYM_Times), fs, k);
    free(fs);
    expr_free(f);
    sc_terms_free(ts);
    sc_add_term(ts, expr_new_integer(1), prod);
}

/* ------------------------------------------------------------------ *
 *  Step 3: scale normalisation                                        *
 * ------------------------------------------------------------------ */

/* Is `e` a nonzero number known exactly (or numerically) to be nonzero? */
static bool sc_numeric_nonzero(const Expr* e) {
    if (sc_is_rational_number(e)) return !sc_is_exact_zero(e);
    Expr* q = eval_and_free(sc_fn1(SYM_PossibleZeroQ, expr_copy((Expr*)e)));
    Expr* nq = eval_and_free(sc_fn1(SYM_NumericQ, expr_copy((Expr*)e)));
    bool ok = q && q->type == EXPR_SYMBOL && q->data.symbol.name == SYM_False
           && nq && nq->type == EXPR_SYMBOL && nq->data.symbol.name == SYM_True;
    expr_free(q); expr_free(nq);
    return ok;
}

/* The factors of a coefficient: its Times arguments, or itself. */
static void sc_factor_list(const Expr* c, Expr* const** fs, size_t* n) {
    if (sc_is(c, SYM_Times)) { *fs = c->data.function.args; *n = c->data.function.arg_count; }
    else { *fs = NULL; *n = 0; }
}

static bool sc_has_factor(const Expr* c, const Expr* f) {
    if (expr_eq(c, f)) return true;
    Expr* const* fs; size_t n;
    sc_factor_list(c, &fs, &n);
    for (size_t i = 0; i < n; i++) if (expr_eq(fs[i], f)) return true;
    return false;
}

/* Divide every coefficient by the non-numeric factors they all share, and by
 * their rational content with the sign of the pivot's (3 (x + y) == 3 a is
 * x + y == a; E^x + y == z, not -E^x - y == -z; 3 Log[t] - Log[u] == C[1]
 * keeps its integer coefficients). */
static void sc_divide_common_factors(SCTerms* ts, size_t piv) {
    if (ts->n == 0) return;
    const Expr* c0 = ts->t[0].coef;
    Expr* const* fs; size_t nf;
    sc_factor_list(c0, &fs, &nf);
    Expr* const* cand = fs;
    size_t ncand = nf;
    if (nf == 0) { cand = (Expr* const*)&ts->t[0].coef; ncand = 1; }
    Expr** common = (Expr**)malloc((ncand ? ncand : 1) * sizeof(Expr*));
    size_t nc = 0;
    for (size_t k = 0; k < ncand; k++) {
        const Expr* f = cand[k];
        if (sc_is_rational_number(f)) continue;
        bool all = true;
        for (size_t i = 1; i < ts->n && all; i++) all = sc_has_factor(ts->t[i].coef, f);
        if (all) common[nc++] = expr_copy((Expr*)f);
    }
    {
        /* the rational content: the GCD of the coefficients' numeric
         * factors, with the sign of the pivot's */
        Expr** qs = (Expr**)malloc(ts->n * sizeof(Expr*));
        for (size_t i = 0; i < ts->n; i++) {
            const Expr* c = ts->t[i].coef;
            const Expr* q = sc_is_rational_number(c) ? c
                          : (sc_is(c, SYM_Times) && c->data.function.arg_count > 0
                             && sc_is_rational_number(c->data.function.args[0]))
                            ? c->data.function.args[0] : NULL;
            qs[i] = q ? expr_copy((Expr*)q) : expr_new_integer(1);
        }
        bool neg = (qs[piv]->type == EXPR_INTEGER && qs[piv]->data.integer < 0)
                || (qs[piv]->type == EXPR_BIGINT && mpz_sgn(qs[piv]->data.bigint) < 0)
                || (sc_is(qs[piv], SYM_Rational) && qs[piv]->data.function.args[0]->type == EXPR_INTEGER
                    && qs[piv]->data.function.args[0]->data.integer < 0);
        Expr* G = eval_and_free(expr_new_function(expr_new_symbol(SYM_GCD), qs, ts->n));
        free(qs);
        if (neg) G = eval_and_free(sc_fn2(SYM_Times, expr_new_integer(-1), G));
        if (sc_is_rational_number(G) && !sc_is_exact_zero(G)) {
            common = (Expr**)realloc(common, (nc + 1) * sizeof(Expr*));
            common[nc++] = G;
        } else {
            expr_free(G);
        }
    }
    if (nc > 0) {
        Expr* g = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), common, nc));
        Expr* inv = eval_and_free(sc_fn2(SYM_Power, g, expr_new_integer(-1)));
        for (size_t i = 0; i < ts->n; i++)
            ts->t[i].coef = eval_and_free(sc_fn2(SYM_Times, ts->t[i].coef, expr_copy(inv)));
        expr_free(inv);
    }
    free(common);
}

static void sc_normalize_scale(SCTerms* ts, bool generic) {
    size_t piv = ts->n;
    for (size_t i = 0; i < ts->n; i++) {
        if (!ts->t[i].vpart) continue;
        if (piv == ts->n || expr_compare(ts->t[i].vpart, ts->t[piv].vpart) < 0) piv = i;
    }
    if (piv == ts->n) return;
    Expr* pc = ts->t[piv].coef;
    if (!generic && !sc_numeric_nonzero(pc)) return;
    /* Fast path: every coefficient already an exact rational. */
    bool all_rat_coef = true;
    for (size_t i = 0; i < ts->n && all_rat_coef; i++)
        all_rat_coef = sc_is_rational_number(ts->t[i].coef);

    Expr** r = (Expr**)malloc(ts->n * sizeof(Expr*));
    bool all_rat = true;
    for (size_t i = 0; i < ts->n; i++) {
        Expr* q = sc_fn2(SYM_Times, expr_copy(ts->t[i].coef),
                         sc_fn2(SYM_Power, expr_copy(pc), expr_new_integer(-1)));
        r[i] = all_rat_coef ? eval_and_free(q) : eval_and_free(sc_fn1(SYM_Together, q));
        if (!sc_is_rational_number(r[i])) all_rat = false;
    }
    Expr* scale = NULL;
    if (all_rat) {
        /* primitive integer vector, positive pivot: times LCM of the
         * denominators, over GCD of the numerators */
        Expr** dens = (Expr**)malloc(ts->n * sizeof(Expr*));
        for (size_t i = 0; i < ts->n; i++)
            dens[i] = sc_fn1(SYM_Denominator, expr_copy(r[i]));
        Expr* L = eval_and_free(expr_new_function(expr_new_symbol(SYM_LCM), dens, ts->n));
        free(dens);
        Expr** nums = (Expr**)malloc(ts->n * sizeof(Expr*));
        for (size_t i = 0; i < ts->n; i++)
            nums[i] = sc_fn2(SYM_Times, expr_copy(r[i]), expr_copy(L));
        Expr* G = eval_and_free(expr_new_function(expr_new_symbol(SYM_GCD), nums, ts->n));
        free(nums);
        scale = eval_and_free(sc_fn2(SYM_Times, L, sc_fn2(SYM_Power, G, expr_new_integer(-1))));
    } else {
        bool numeric = true;
        for (size_t i = 0; i < ts->n && numeric; i++) {
            Expr* nq = eval_and_free(sc_fn1(SYM_NumericQ, expr_copy(r[i])));
            numeric = nq && nq->type == EXPR_SYMBOL && nq->data.symbol.name == SYM_True;
            expr_free(nq);
        }
        if (!numeric || (!generic && !sc_numeric_nonzero(pc))) {
            /* Parameters in the ratios: divide out only the factors common to
             * every coefficient ((2 + Sqrt[3]) (a x + b) loses 2 + Sqrt[3]);
             * clearing parametric denominators would rewrite a user's
             * parametric equation into a larger one (and the answers with
             * it). */
            for (size_t i = 0; i < ts->n; i++) expr_free(r[i]);
            free(r);
            sc_divide_common_factors(ts, piv);
            return;
        }
        /* Numeric (irrational) ratios: pivot coefficient 1. */
        scale = expr_new_integer(1);
    }
    for (size_t i = 0; i < ts->n; i++) {
        Expr* c = sc_fn2(SYM_Times, r[i], expr_copy(scale));
        c = all_rat ? eval_and_free(c) : eval_and_free(sc_fn1(SYM_Together, c));
        expr_free(ts->t[i].coef);
        ts->t[i].coef = c;
    }
    expr_free(scale);
    free(r);
}

/* ------------------------------------------------------------------ *
 *  Public entry points                                                *
 * ------------------------------------------------------------------ */

Expr* solve_canon_equation(const Expr* eq, Expr* const* vs, size_t nv, bool generic) {
    if (!sc_is(eq, SYM_Equal) || eq->data.function.arg_count != 2 || nv == 0) return NULL;
    if (!sc_has_var(eq, vs, nv)) return NULL;
    Expr* r = eval_and_free(sc_fn2(SYM_Plus, expr_copy(eq->data.function.args[0]),
        sc_fn2(SYM_Times, expr_new_integer(-1), expr_copy(eq->data.function.args[1]))));
    SCTerms ts = { NULL, 0, 0 };
    sc_flatten(r, vs, nv, &ts);
    expr_free(r);
    bool any_var = false;
    for (size_t i = 0; i < ts.n; i++) if (ts.t[i].vpart) any_var = true;
    if (!any_var) { sc_terms_free(&ts); return NULL; }
    int kind = SC_POLY;
    sc_kernel_expand(&ts, vs, nv, &kind);
    if (kind == SC_MULTI) sc_factor_split(&ts, vs, nv);
    /* One variable term c1 t (+ c0): the isolated spelling t == -c0/c1
     * (Sin[x] == 1/2, Sinh[x] == 1/a, Erf[s] == b c - a), the shape the
     * inverse-function peels and the Reals parameter conditions read; the
     * right side is (-c0) / c1 with -c0 distributed, as a user spells it. */
    {
        size_t nvar = 0, iv = 0;
        Expr* c0 = NULL;
        for (size_t i = 0; i < ts.n; i++) {
            if (ts.t[i].vpart) { nvar++; iv = i; } else c0 = ts.t[i].coef;
        }
        if (nvar == 1 && (generic || sc_numeric_nonzero(ts.t[iv].coef))) {
            Expr* lhs = expr_copy(ts.t[iv].vpart);
            Expr* rhs = c0 ? eval_and_free(sc_fn2(SYM_Times,
                                 eval_and_free(sc_fn2(SYM_Times, expr_new_integer(-1), expr_copy(c0))),
                                 sc_fn2(SYM_Power, expr_copy(ts.t[iv].coef), expr_new_integer(-1))))
                           : expr_new_integer(0);
            sc_terms_free(&ts);
            return expr_new_function(expr_new_symbol(SYM_Equal), (Expr*[]){ lhs, rhs }, 2);
        }
    }
    sc_normalize_scale(&ts, generic);
    Expr* lhs = sc_rebuild(&ts, true);
    Expr* c0 = NULL;
    for (size_t i = 0; i < ts.n; i++) if (!ts.t[i].vpart) c0 = ts.t[i].coef;
    Expr* rhs = c0 ? eval_and_free(sc_fn2(SYM_Times, expr_new_integer(-1), expr_copy(c0)))
                   : expr_new_integer(0);
    sc_terms_free(&ts);
    return expr_new_function(expr_new_symbol(SYM_Equal), (Expr*[]){ lhs, rhs }, 2);
}

/* The variables of `vars` (a symbol or a List): *vs points into the List, or
 * at *holder, which the caller owns for as long as *vs is used. */
/* The canonical spelling of an inequality lhs op rhs (op one of Less,
 * Greater, LessEqual, GreaterEqual, two arguments): the residual flattened as
 * for an equation, and divided by its pivot coefficient when that is a
 * nonzero real NUMBER of known sign (the relation flipped when it is
 * negative) -- 3 n > 0 is n > 0, (5 + n)/2 > 5/2 is n > 0, (2 + Sqrt[3]) n
 * < 30 (2 + Sqrt[3]) is n < 30.  NULL when not applicable. */
static const char* sc_flip_rel(const char* h) {
    if (h == SYM_Less) return SYM_Greater;
    if (h == SYM_Greater) return SYM_Less;
    if (h == SYM_LessEqual) return SYM_GreaterEqual;
    if (h == SYM_GreaterEqual) return SYM_LessEqual;
    return h;
}

static Expr* sc_canon_inequality(const Expr* rel, Expr* const* vs, size_t nv) {
    if (rel->type != EXPR_FUNCTION || rel->data.function.arg_count != 2
        || rel->data.function.head->type != EXPR_SYMBOL) return NULL;
    const char* h = rel->data.function.head->data.symbol.name;
    if (h != SYM_Less && h != SYM_Greater && h != SYM_LessEqual && h != SYM_GreaterEqual)
        return NULL;
    if (!sc_has_var(rel, vs, nv)) return NULL;
    Expr* r = eval_and_free(sc_fn2(SYM_Plus, expr_copy(rel->data.function.args[0]),
        sc_fn2(SYM_Times, expr_new_integer(-1), expr_copy(rel->data.function.args[1]))));
    SCTerms ts = { NULL, 0, 0 };
    sc_flatten(r, vs, nv, &ts);
    expr_free(r);
    size_t piv = ts.n;
    for (size_t i = 0; i < ts.n; i++) {
        if (!ts.t[i].vpart) continue;
        if (piv == ts.n || expr_compare(ts.t[i].vpart, ts.t[piv].vpart) < 0) piv = i;
    }
    if (piv == ts.n) { sc_terms_free(&ts); return NULL; }
    Expr* pc = ts.t[piv].coef;
    Expr* pos = eval_and_free(sc_fn2(SYM_Greater, expr_copy(pc), expr_new_integer(0)));
    int sign = (pos && pos->type == EXPR_SYMBOL && pos->data.symbol.name == SYM_True) ? 1
             : (pos && pos->type == EXPR_SYMBOL && pos->data.symbol.name == SYM_False
                && sc_numeric_nonzero(pc)) ? -1 : 0;
    expr_free(pos);
    if (sign == 0) { sc_terms_free(&ts); return NULL; }
    Expr* inv = eval_and_free(sc_fn2(SYM_Power, expr_copy(pc), expr_new_integer(-1)));
    for (size_t i = 0; i < ts.n; i++) {
        Expr* c = (i == piv) ? expr_new_integer(1)
                : eval_and_free(sc_fn2(SYM_Times, expr_copy(ts.t[i].coef), expr_copy(inv)));
        expr_free(ts.t[i].coef);
        ts.t[i].coef = c;
    }
    expr_free(inv);
    Expr* lhs = sc_rebuild(&ts, true);
    Expr* c0 = NULL;
    for (size_t i = 0; i < ts.n; i++) if (!ts.t[i].vpart) c0 = ts.t[i].coef;
    Expr* rhs = c0 ? eval_and_free(sc_fn2(SYM_Times, expr_new_integer(-1), expr_copy(c0)))
                   : expr_new_integer(0);
    sc_terms_free(&ts);
    return expr_new_function(expr_new_symbol(sign > 0 ? h : sc_flip_rel(h)),
                             (Expr*[]){ lhs, rhs }, 2);
}

Expr* solve_canon_flatten(const Expr* r, Expr* const* vs, size_t nv) {
    SCTerms ts = { NULL, 0, 0 };
    sc_flatten(r, vs, nv, &ts);
    Expr* out = sc_rebuild(&ts, false);
    sc_terms_free(&ts);
    return out;
}

static void sc_var_array(const Expr* vars, const Expr** holder, Expr* const** vs, size_t* nv) {
    if (sc_is(vars, SYM_List)) {
        *vs = vars->data.function.args;
        *nv = vars->data.function.arg_count;
    } else {
        *holder = vars;
        *vs = (Expr* const*)holder;
        *nv = 1;
    }
}

Expr* solve_canon_statement(const Expr* stmt, const Expr* vars, bool generic, bool* changed) {
    *changed = false;
    if (!stmt || !vars) return expr_copy((Expr*)stmt);
    const Expr* holder = NULL;
    Expr* const* vs;
    size_t nv;
    sc_var_array(vars, &holder, &vs, &nv);
    if (sc_is(stmt, SYM_Equal)) {
        Expr* c = solve_canon_equation(stmt, vs, nv, generic);
        if (!c) return expr_copy((Expr*)stmt);
        if (expr_eq(c, stmt)) { expr_free(c); return expr_copy((Expr*)stmt); }
        *changed = true;
        return c;
    }
    if (sc_is(stmt, SYM_List) || sc_is(stmt, SYM_And)) {
        size_t n = stmt->data.function.arg_count;
        Expr** a = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
        bool mixed = false;
        for (size_t i = 0; i < n; i++) {
            bool ch = false;
            const Expr* s = stmt->data.function.args[i];
            if (sc_is(s, SYM_Equal)) {
                a[i] = solve_canon_statement(s, vars, generic, &ch);
            } else {
                Expr* ci = sc_canon_inequality(s, vs, nv);
                if (ci && !expr_eq(ci, s)) { a[i] = ci; ch = true; }
                else { expr_free(ci); a[i] = expr_copy((Expr*)s); }
                mixed = true;
            }
            if (ch) *changed = true;
        }
        /* A list that mixes equations with other relations is their
         * conjunction: {x^2 == 1, x > 0} is x^2 == 1 && x > 0. */
        const char* head = (mixed && sc_is(stmt, SYM_List)) ? SYM_And
                         : stmt->data.function.head->data.symbol.name;
        if (head != stmt->data.function.head->data.symbol.name) *changed = true;
        Expr* out = expr_new_function(expr_new_symbol(head), a, n);
        free(a);
        return out;
    }
    return expr_copy((Expr*)stmt);
}

/* ------------------------------------------------------------------ *
 *  Poles cancelled between the two sides                              *
 * ------------------------------------------------------------------ */

static bool sc_negative_rational(const Expr* e) {
    if (e->type == EXPR_INTEGER) return e->data.integer < 0;
    if (sc_is(e, SYM_Rational) && e->data.function.arg_count == 2)
        e = e->data.function.args[0];
    if (e->type == EXPR_INTEGER) return e->data.integer < 0;
    return e->type == EXPR_BIGINT && mpz_sgn(e->data.bigint) < 0;
}

static void sc_singular_walk(const Expr* e, Expr* const* vs, size_t nv,
                             Expr*** out, size_t* n, size_t* cap) {
    if (!e || e->type != EXPR_FUNCTION || !sc_has_var(e, vs, nv)) return;
    const Expr* b = NULL;
    if (sc_is(e, SYM_Power) && e->data.function.arg_count == 2
        && sc_negative_rational(e->data.function.args[1])) b = e->data.function.args[0];
    else if (sc_is(e, SYM_Log) && e->data.function.arg_count == 1) b = e->data.function.args[0];
    if (b && sc_has_var(b, vs, nv)) {
        bool seen = false;
        for (size_t i = 0; i < *n && !seen; i++) seen = expr_eq((*out)[i], b);
        if (!seen) sc_push(out, n, cap, expr_copy((Expr*)b));
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        sc_singular_walk(e->data.function.args[i], vs, nv, out, n, cap);
}

Expr* solve_canon_singular_bases(const Expr* e, const Expr* vars) {
    const Expr* holder = NULL;
    Expr* const* vs;
    size_t nv, n = 0, cap = 0;
    Expr** a = NULL;
    sc_var_array(vars, &holder, &vs, &nv);
    sc_singular_walk(e, vs, nv, &a, &n, &cap);
    Expr* l = expr_new_function(expr_new_symbol(SYM_List), a, n);
    free(a);
    return l;
}

Expr* solve_canon_keep_poles(const Expr* stmt, const Expr* vars, bool keep_zero) {
    if (!stmt || !vars) return NULL;
    bool conj = sc_is(stmt, SYM_List) || sc_is(stmt, SYM_And);
    if (!conj && !sc_is(stmt, SYM_Equal)) return NULL;
    size_t m = conj ? stmt->data.function.arg_count : 1;
    Expr** a = NULL;
    size_t n = 0, cap = 0;
    bool lost = false;
    for (size_t i = 0; i < m; i++) {
        const Expr* s = conj ? stmt->data.function.args[i] : stmt;
        if (sc_is(s, SYM_List)) {            /* a nested list is no system */
            lost = false;
            break;
        }
        Expr* before = (sc_is(s, SYM_Equal) && s->data.function.arg_count == 2)
                     ? solve_canon_singular_bases(s, vars) : NULL;
        if (!before || before->data.function.arg_count == 0) {
            expr_free(before);
            sc_push(&a, &n, &cap, expr_copy((Expr*)s));
            continue;
        }
        Expr* r = eval_and_free(sc_fn2(SYM_Plus, expr_copy(s->data.function.args[0]),
            sc_fn2(SYM_Times, expr_new_integer(-1), expr_copy(s->data.function.args[1]))));
        Expr* after = solve_canon_singular_bases(r, vars);
        size_t n0 = n;
        if (keep_zero || !sc_is_exact_zero(r)) {
            for (size_t j = 0; j < before->data.function.arg_count; j++) {
                const Expr* b = before->data.function.args[j];
                bool kept = false;
                for (size_t k = 0; k < after->data.function.arg_count && !kept; k++)
                    kept = expr_eq(after->data.function.args[k], b);
                if (!kept) sc_push(&a, &n, &cap, sc_fn2(SYM_Unequal, expr_copy((Expr*)b),
                                                        expr_new_integer(0)));
            }
        }
        if (n > n0) {
            lost = true;
            sc_push(&a, &n, &cap, sc_fn2(SYM_Equal, r, expr_new_integer(0)));
        } else {
            expr_free(r);
            sc_push(&a, &n, &cap, expr_copy((Expr*)s));
        }
        expr_free(before);
        expr_free(after);
    }
    Expr* out = NULL;
    if (lost) out = expr_new_function(expr_new_symbol(SYM_And), a, n);
    else for (size_t i = 0; i < n; i++) expr_free(a[i]);
    free(a);
    return out;
}

/* ------------------------------------------------------------------ *
 *  Element conditions as the domain                                   *
 * ------------------------------------------------------------------ */

static void sc_conjuncts(const Expr* e, const Expr*** out, size_t* n, size_t* cap) {
    if (sc_is(e, SYM_List) || sc_is(e, SYM_And)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            sc_conjuncts(e->data.function.args[i], out, n, cap);
        return;
    }
    if (*n == *cap) {
        *cap = *cap ? 2 * *cap : 8;
        *out = (const Expr**)realloc((void*)*out, *cap * sizeof(Expr*));
    }
    (*out)[(*n)++] = e;
}

/* Element[w, D] naming only variables: mark them covered, report D. */
static bool sc_element_of_vars(const Expr* c, Expr* const* vs, size_t nv,
                               bool* covered, const char** dname) {
    if (!sc_is(c, SYM_Element) || c->data.function.arg_count != 2
        || c->data.function.args[1]->type != EXPR_SYMBOL) return false;
    const char* d = c->data.function.args[1]->data.symbol.name;
    if (d != SYM_Reals && d != SYM_Integers && d != SYM_Complexes) return false;
    const Expr* w = c->data.function.args[0];
    size_t nw = 1;
    Expr* const* ws = (Expr* const*)&w;
    if (sc_is(w, SYM_List) || sc_is(w, SYM_Alternatives)) {
        nw = w->data.function.arg_count;
        ws = w->data.function.args;
    }
    if (nw == 0) return false;
    for (size_t i = 0; i < nw; i++) {
        bool hit = false;
        for (size_t j = 0; j < nv; j++)
            if (expr_eq(ws[i], vs[j])) hit = true;
        if (!hit) return false;
    }
    for (size_t i = 0; i < nw; i++)
        for (size_t j = 0; j < nv; j++)
            if (expr_eq(ws[i], vs[j])) covered[j] = true;
    *dname = d;
    return true;
}

/* Heads whose value is real at every real argument where it is defined. */
static bool sc_real_head(const char* h) {
    return h == SYM_Plus || h == SYM_Times || h == SYM_Sin || h == SYM_Cos
        || h == SYM_Tan || h == SYM_Cot || h == SYM_Sec || h == SYM_Csc
        || h == SYM_Sinh || h == SYM_Cosh || h == SYM_Tanh || h == SYM_Coth
        || h == SYM_Sech || h == SYM_Csch || h == SYM_ArcTan || h == SYM_ArcCot
        || h == SYM_ArcSinh || h == SYM_Erf || h == SYM_Erfc || h == SYM_Abs
        || h == SYM_Sign || h == SYM_UnitStep || h == SYM_Max || h == SYM_Min
        || h == SYM_Floor || h == SYM_Ceiling || h == SYM_Round
        || h == SYM_Equal || h == SYM_Unequal || h == SYM_Less || h == SYM_Greater
        || h == SYM_LessEqual || h == SYM_GreaterEqual || h == SYM_Inequality
        || h == SYM_And || h == SYM_Or || h == SYM_Not || h == SYM_List;
}

/* Is every value of `e` real whenever the variables are real?  Variable-free
 * subexpressions must be real numeric constants (a free parameter is not:
 * the Reals domain would restrict it too); integer powers and exponentials
 * of a positive real base are real. */
static bool sc_real_closed(const Expr* e, Expr* const* vs, size_t nv) {
    if (!sc_has_var(e, vs, nv)) {
        if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT || e->type == EXPR_REAL)
            return true;
        if (e->type == EXPR_SYMBOL) {
            const char* n = e->data.symbol.name;
            return n == SYM_Less || n == SYM_Greater || n == SYM_LessEqual
                || n == SYM_GreaterEqual || n == SYM_Equal || n == SYM_Unequal
                || n == SYM_Pi || n == SYM_E || n == SYM_EulerGamma
                || n == SYM_True || n == SYM_False;
        }
        Expr* nq = eval_and_free(sc_fn1(SYM_NumericQ, expr_copy((Expr*)e)));
        bool num = nq && nq->type == EXPR_SYMBOL && nq->data.symbol.name == SYM_True;
        expr_free(nq);
        if (!num) return false;
        Expr* im = eval_and_free(sc_fn1(SYM_Im, expr_copy((Expr*)e)));
        bool real = sc_is_exact_zero(im);
        expr_free(im);
        return real;
    }
    if (e->type == EXPR_SYMBOL) return true;          /* a variable */
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    for (size_t i = 0; i < nv; i++) if (expr_eq(e, vs[i])) return true;
    const char* h = e->data.function.head->data.symbol.name;
    if (h == SYM_Power && e->data.function.arg_count == 2) {
        const Expr* b = e->data.function.args[0];
        const Expr* x = e->data.function.args[1];
        if (sc_has_var(b, vs, nv)) {
            if (x->type != EXPR_INTEGER && x->type != EXPR_BIGINT) return false;
            return sc_real_closed(b, vs, nv);
        }
        /* b^x with b var-free: real for real x when b > 0 */
        bool pos = (b->type == EXPR_SYMBOL && (b->data.symbol.name == SYM_E
                                               || b->data.symbol.name == SYM_Pi))
                || (b->type == EXPR_INTEGER && b->data.integer > 0)
                || (sc_is(b, SYM_Rational) && b->data.function.args[0]->type == EXPR_INTEGER
                    && b->data.function.args[0]->data.integer > 0);
        return pos && sc_real_closed(x, vs, nv);
    }
    if (!sc_real_head(h)) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!sc_real_closed(e->data.function.args[i], vs, nv)) return false;
    return true;
}

bool solve_canon_element_domain(const Expr* stmt, const Expr* vars, const Expr* dom,
                                Expr** stmt_out, Expr** dom_out, bool* real_filter) {
    *stmt_out = NULL; *dom_out = NULL; *real_filter = false;
    if (!stmt || !vars) return false;
    if (!(sc_is(stmt, SYM_And) || sc_is(stmt, SYM_List))) return false;
    const Expr* holder = NULL;
    Expr* const* vs;
    size_t nv;
    sc_var_array(vars, &holder, &vs, &nv);
    if (nv == 0) return false;
    for (size_t i = 0; i < nv; i++) if (vs[i]->type != EXPR_SYMBOL) return false;
    const Expr** cj = NULL;
    size_t n = 0, cap = 0;
    sc_conjuncts(stmt, &cj, &n, &cap);
    bool* covered = (bool*)calloc(nv, sizeof(bool));
    bool* drop = (bool*)calloc(n ? n : 1, sizeof(bool));
    const char* d = NULL;
    bool ok = true;
    size_t ndrop = 0;
    for (size_t i = 0; i < n && ok; i++) {
        const char* di = NULL;
        if (sc_element_of_vars(cj[i], vs, nv, covered, &di)) {
            if (d && di != d) ok = false;
            d = di; drop[i] = true; ndrop++;
        }
    }
    for (size_t j = 0; j < nv && ok; j++) ok = covered[j];
    ok = ok && ndrop > 0 && ndrop < n;
    if (ok && dom) {
        const char* dn = dom->type == EXPR_SYMBOL ? dom->data.symbol.name : NULL;
        ok = dn == d || dn == SYM_Complexes;
    }
    Expr* rest = NULL;
    if (ok) {
        Expr** keep = (Expr**)malloc(n * sizeof(Expr*));
        size_t nk = 0;
        for (size_t i = 0; i < n; i++) if (!drop[i]) keep[nk++] = expr_copy((Expr*)cj[i]);
        rest = (nk == 1) ? keep[0]
             : expr_new_function(expr_new_symbol(sc_is(stmt, SYM_List) ? SYM_List : SYM_And),
                                 keep, nk);
        free(keep);
        /* Over the Reals the domain argument also makes every function value
         * and parameter real: the same statement only when that is implied;
         * otherwise the caller filters the Complexes answer. */
        if (d == SYM_Reals && !sc_real_closed(rest, vs, nv)) *real_filter = true;
    }
    free((void*)cj); free(covered); free(drop);
    if (!ok) { expr_free(rest); return false; }
    *stmt_out = rest;
    if (!*real_filter) *dom_out = expr_new_symbol(d);
    return true;
}
