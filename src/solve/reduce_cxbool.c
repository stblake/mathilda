/*
 * reduce_cxbool.c
 *
 * Reduce over the Complexes for a Boolean combination of univariate polynomial
 * equations and inequations.  See reduce_cxbool.h for the algorithm.
 *
 * The polynomial arithmetic (Expand, PolynomialGCD with Extension ->
 * Automatic, PolynomialQuotient/Remainder, Resultant) goes through the
 * evaluator; the formula itself is evaluated here, once per gcd-free basis
 * element and once at a generic point.
 */
#include "reduce_cxbool.h"

#include "eval.h"
#include "sym_names.h"

#include <stdbool.h>
#include <stdlib.h>

/* ------------------------------------------------------------------ *
 *  Small helpers                                                      *
 * ------------------------------------------------------------------ */

static bool is_sym(const Expr* e, const char* name) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == name;
}

static bool is_head(const Expr* e, const char* name) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == name;
}

/* Does `e` mention the symbol `x`? */
static bool mentions(const Expr* e, const Expr* x) {
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == x->data.symbol.name;
    if (e->type != EXPR_FUNCTION) return false;
    if (mentions(e->data.function.head, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (mentions(e->data.function.args[i], x)) return true;
    return false;
}

/* Does `e` contain an inexact number? */
static bool has_inexact(const Expr* e) {
    if (e->type == EXPR_REAL) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    if (e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_inexact(e->data.function.args[i])) return true;
    return false;
}

/* Is the exact numeric constant `e` algebraic by construction (rationals,
 * I, rational powers, Root, AlgebraicNumber, combined by Plus/Times)?  Over
 * such coefficients the gcd computed with Extension -> Automatic is exact. */
static bool is_algebraic_const(const Expr* e) {
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT) return true;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == SYM_I;
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h == SYM_Root || h == SYM_AlgebraicNumber) return true;
    if (h == SYM_Rational || h == SYM_Complex || h == SYM_Plus || h == SYM_Times) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!is_algebraic_const(e->data.function.args[i])) return false;
        return true;
    }
    if (h == SYM_Power && e->data.function.arg_count == 2) {
        const Expr* q = e->data.function.args[1];
        bool rat_exp = q->type == EXPR_INTEGER || is_head(q, SYM_Rational);
        return rat_exp && is_algebraic_const(e->data.function.args[0]);
    }
    return false;
}

static Expr* call1(const char* h, Expr* a) {
    return eval_and_free(expr_new_function(expr_new_symbol(h), (Expr*[]){ a }, 1));
}
static Expr* call2(const char* h, Expr* a, Expr* b) {
    return eval_and_free(expr_new_function(expr_new_symbol(h), (Expr*[]){ a, b }, 2));
}
static Expr* call3(const char* h, Expr* a, Expr* b, Expr* c) {
    return eval_and_free(expr_new_function(expr_new_symbol(h), (Expr*[]){ a, b, c }, 3));
}

static Expr* xcopy(const Expr* e) { return expr_copy((Expr*)e); }

/* True iff evaluating Head[e] gives True. */
static bool test1(const char* h, const Expr* e) {
    Expr* r = call1(h, xcopy(e));
    bool t = is_sym(r, SYM_True);
    expr_free(r);
    return t;
}

/* Degree of `p` in x; -1 for the zero polynomial or a failure. */
static int degree_in(const Expr* p, const Expr* x) {
    Expr* d = call2(SYM_Exponent, xcopy(p), xcopy(x));
    int r = (d->type == EXPR_INTEGER && d->data.integer >= 0 && d->data.integer < 1000000)
          ? (int)d->data.integer : -1;
    expr_free(d);
    return r;
}

static Expr* poly_gcd(const Expr* a, const Expr* b) {
    Expr* ext = expr_new_function(expr_new_symbol(SYM_Rule),
        (Expr*[]){ expr_new_symbol(SYM_Extension), expr_new_symbol(SYM_Automatic) }, 2);
    return call3(SYM_PolynomialGCD, xcopy(a), xcopy(b), ext);
}

/* Exact quotient a / b (b divides a), expanded. */
static Expr* poly_div(const Expr* a, const Expr* b, const Expr* x) {
    return call1(SYM_Expand, call3(SYM_PolynomialQuotient, xcopy(a), xcopy(b), xcopy(x)));
}

/* Is every coefficient of the polynomial `p` (in x) zero? */
static bool poly_is_zero(const Expr* p, const Expr* x) {
    if (p->type == EXPR_INTEGER && p->data.integer == 0) return true;
    Expr* cl = call2(SYM_CoefficientList, xcopy(p), xcopy(x));
    bool z = is_head(cl, SYM_List);
    for (size_t i = 0; z && i < cl->data.function.arg_count; i++)
        z = test1(SYM_PossibleZeroQ, cl->data.function.args[i]);
    expr_free(cl);
    return z;
}

/* `p` monic (divided by its leading coefficient), then cleared of integer
 * denominators: x - 1/2 is -1 + 2 x.  The display form of a basis element. */
static Expr* poly_normal(const Expr* p, const Expr* x) {
    Expr* cl = call2(SYM_CoefficientList, xcopy(p), xcopy(x));
    if (!is_head(cl, SYM_List) || cl->data.function.arg_count == 0) {
        expr_free(cl);
        return xcopy(p);
    }
    Expr* lc = xcopy(cl->data.function.args[cl->data.function.arg_count - 1]);
    expr_free(cl);
    Expr* m = call1(SYM_Expand, call2(SYM_Times, xcopy(p),
                    call2(SYM_Power, lc, expr_new_integer(-1))));
    Expr* cm = call2(SYM_CoefficientList, xcopy(m), xcopy(x));
    if (!is_head(cm, SYM_List)) { expr_free(cm); return m; }
    size_t k = cm->data.function.arg_count;
    Expr** dens = malloc((k ? k : 1) * sizeof(Expr*));
    bool all_int = true;
    for (size_t i = 0; i < k; i++) {
        dens[i] = call1(SYM_Denominator, xcopy(cm->data.function.args[i]));
        if (dens[i]->type != EXPR_INTEGER && dens[i]->type != EXPR_BIGINT) all_int = false;
    }
    expr_free(cm);
    Expr* out = m;
    if (all_int && k > 0) {
        Expr* L = eval_and_free(expr_new_function(expr_new_symbol(SYM_LCM), dens, k));
        if (!(L->type == EXPR_INTEGER && L->data.integer == 1))
            out = call1(SYM_Expand, call2(SYM_Times, L, m));
        else expr_free(L);
    } else {
        for (size_t i = 0; i < k; i++) expr_free(dens[i]);
    }
    free(dens);
    return out;
}

/* ------------------------------------------------------------------ *
 *  The formula: connectives over atoms                                *
 * ------------------------------------------------------------------ */

typedef struct {
    const Expr* node;   /* the Equal / Unequal in the formula (borrowed) */
    bool is_eq;         /* Equal (true) or Unequal */
    int poly;           /* index into the polynomial list, or -1 (constant) */
    bool cval;          /* the constant atom's value */
} Atom;

typedef struct {
    Atom* a; int n, cap;
    Expr** p; int np, pcap;   /* nonconstant atom polynomials (owned) */
    bool algebraic;           /* every coefficient algebraic */
} Atoms;

static bool is_connective(const Expr* f) {
    return is_head(f, SYM_And) || is_head(f, SYM_Or) || is_head(f, SYM_Not)
        || is_head(f, SYM_Implies) || is_head(f, SYM_Xor) || is_head(f, SYM_Xnor)
        || is_head(f, SYM_Equivalent) || is_head(f, SYM_Nand) || is_head(f, SYM_Nor);
}

/* Read the atoms of `f` into A; false when `f` is not a Boolean combination of
 * univariate polynomial (in)equations with exact numeric coefficients. */
static bool collect_atoms(const Expr* f, const Expr* x, Atoms* A) {
    if (is_sym(f, SYM_True) || is_sym(f, SYM_False)) return true;
    if (is_connective(f)) {
        if (is_head(f, SYM_Not) && f->data.function.arg_count != 1) return false;
        if (is_head(f, SYM_Implies) && f->data.function.arg_count != 2) return false;
        for (size_t i = 0; i < f->data.function.arg_count; i++)
            if (!collect_atoms(f->data.function.args[i], x, A)) return false;
        return true;
    }
    if (!(is_head(f, SYM_Equal) || is_head(f, SYM_Unequal)) || f->data.function.arg_count != 2)
        return false;
    Expr* d = call1(SYM_Expand, call2(SYM_Plus, xcopy(f->data.function.args[0]),
                    call2(SYM_Times, expr_new_integer(-1), xcopy(f->data.function.args[1]))));
    Atom at = { f, is_head(f, SYM_Equal), -1, false };
    bool ok = !has_inexact(d);
    if (ok && !mentions(d, x)) {
        /* A constant atom: decided, or the statement is not ours. */
        ok = test1(SYM_NumericQ, d);
        if (ok) {
            Expr* z = call2(SYM_Equal, xcopy(d), expr_new_integer(0));
            if (is_sym(z, SYM_True) || is_sym(z, SYM_False))
                at.cval = (is_sym(z, SYM_True) == at.is_eq);
            else ok = false;
            expr_free(z);
        }
        expr_free(d);
        d = NULL;
    } else if (ok) {
        Expr* pq = call2(SYM_PolynomialQ, xcopy(d), xcopy(x));
        ok = is_sym(pq, SYM_True);
        expr_free(pq);
        if (ok) {
            Expr* cl = call2(SYM_CoefficientList, xcopy(d), xcopy(x));
            ok = is_head(cl, SYM_List);
            for (size_t i = 0; ok && i < cl->data.function.arg_count; i++) {
                const Expr* c = cl->data.function.args[i];
                ok = test1(SYM_NumericQ, c);
                if (ok && !is_algebraic_const(c)) A->algebraic = false;
            }
            expr_free(cl);
        }
    }
    if (!ok) { if (d) expr_free(d); return false; }
    if (d) {
        if (A->np == A->pcap) {
            A->pcap = A->pcap ? 2 * A->pcap : 8;
            A->p = realloc(A->p, (size_t)A->pcap * sizeof(Expr*));
        }
        at.poly = A->np;
        A->p[A->np++] = d;
    }
    if (A->n == A->cap) {
        A->cap = A->cap ? 2 * A->cap : 8;
        A->a = realloc(A->a, (size_t)A->cap * sizeof(Atom));
    }
    A->a[A->n++] = at;
    return true;
}

/* The truth value of `f` where atom polynomial i vanishes iff zero[i]. */
static bool eval_formula(const Expr* f, const Atoms* A, const bool* zero) {
    if (is_sym(f, SYM_True)) return true;
    if (is_sym(f, SYM_False)) return false;
    size_t n = f->type == EXPR_FUNCTION ? f->data.function.arg_count : 0;
    if (is_head(f, SYM_And) || is_head(f, SYM_Nand)) {
        bool v = true;
        for (size_t i = 0; i < n && v; i++) v = eval_formula(f->data.function.args[i], A, zero);
        return is_head(f, SYM_And) ? v : !v;
    }
    if (is_head(f, SYM_Or) || is_head(f, SYM_Nor)) {
        bool v = false;
        for (size_t i = 0; i < n && !v; i++) v = eval_formula(f->data.function.args[i], A, zero);
        return is_head(f, SYM_Or) ? v : !v;
    }
    if (is_head(f, SYM_Not)) return !eval_formula(f->data.function.args[0], A, zero);
    if (is_head(f, SYM_Implies))
        return !eval_formula(f->data.function.args[0], A, zero)
            || eval_formula(f->data.function.args[1], A, zero);
    if (is_head(f, SYM_Xor) || is_head(f, SYM_Xnor)) {
        bool v = false;
        for (size_t i = 0; i < n; i++) v ^= eval_formula(f->data.function.args[i], A, zero);
        return is_head(f, SYM_Xor) ? v : !v;
    }
    if (is_head(f, SYM_Equivalent)) {
        if (n == 0) return true;
        bool v0 = eval_formula(f->data.function.args[0], A, zero);
        for (size_t i = 1; i < n; i++)
            if (eval_formula(f->data.function.args[i], A, zero) != v0) return false;
        return true;
    }
    for (int i = 0; i < A->n; i++) {
        if (A->a[i].node != f) continue;
        if (A->a[i].poly < 0) return A->a[i].cval;
        return zero[A->a[i].poly] == A->a[i].is_eq;
    }
    return false;   /* unreachable: every leaf was collected */
}

/* ------------------------------------------------------------------ *
 *  The gcd-free basis                                                 *
 * ------------------------------------------------------------------ */

typedef struct { Expr** b; int n, cap; } Basis;

static void basis_push(Basis* B, Expr* p) {
    if (B->n == B->cap) {
        B->cap = B->cap ? 2 * B->cap : 8;
        B->b = realloc(B->b, (size_t)B->cap * sizeof(Expr*));
    }
    B->b[B->n++] = p;
}

static void basis_free(Basis* B) {
    for (int i = 0; i < B->n; i++) expr_free(B->b[i]);
    free(B->b);
}

/* Refine the gcd-free basis B by the squarefree polynomial p (owned):
 * every b becomes gcd(b, p) and b / gcd(b, p), and what is left of p joins. */
static bool basis_refine(Basis* B, Expr* p, const Expr* x) {
    Basis out = { NULL, 0, 0 };
    for (int i = 0; i < B->n; i++) {
        Expr* b = B->b[i];
        B->b[i] = NULL;
        if (degree_in(p, x) <= 0) { basis_push(&out, b); continue; }
        Expr* g = poly_gcd(b, p);
        int dg = degree_in(g, x);
        if (dg < 0) { expr_free(g); expr_free(b); expr_free(p); basis_free(&out); return false; }
        if (dg == 0) { expr_free(g); basis_push(&out, b); continue; }
        Expr* q = poly_div(b, g, x);
        Expr* r = poly_div(p, g, x);
        expr_free(b);
        expr_free(p);
        p = r;
        if (degree_in(q, x) > 0) basis_push(&out, q); else expr_free(q);
        basis_push(&out, g);
    }
    if (degree_in(p, x) > 0) basis_push(&out, p); else expr_free(p);
    free(B->b);
    *B = out;
    return true;
}

/* ------------------------------------------------------------------ *
 *  The core: a Boolean combination wholly in x                        *
 * ------------------------------------------------------------------ */

static Expr* cxb_core(const Expr* f, const Expr* x) {
    Atoms A = { NULL, 0, 0, NULL, 0, 0, true };
    Basis B = { NULL, 0, 0 };
    Expr* out = NULL;
    bool* zero = NULL;
    bool* exc = NULL;
    if (!collect_atoms(f, x, &A)) goto done;

    /* The gcd-free basis of the squarefree parts. */
    for (int i = 0; i < A.np; i++) {
        Expr* p = A.p[i];
        Expr* dp = call2(SYM_D, xcopy(p), xcopy(x));
        Expr* g = poly_gcd(p, dp);
        expr_free(dp);
        int dg = degree_in(g, x);
        Expr* sq = dg > 0 ? poly_div(p, g, x) : xcopy(p);
        expr_free(g);
        if (dg < 0) { expr_free(sq); goto done; }
        /* The power of x splits off, as in a squarefree factorization:
         * x^3 - x contributes x and -1 + x^2. */
        if (degree_in(sq, x) > 1) {
            Expr* cl = call2(SYM_CoefficientList, xcopy(sq), xcopy(x));
            bool mono = is_head(cl, SYM_List) && cl->data.function.arg_count > 0
                     && test1(SYM_PossibleZeroQ, cl->data.function.args[0]);
            expr_free(cl);
            if (mono) {
                Expr* q = poly_div(sq, x, x);
                expr_free(sq);
                if (!basis_refine(&B, xcopy(x), x)) { expr_free(q); goto done; }
                sq = q;
            }
        }
        if (!basis_refine(&B, sq, x)) goto done;
    }
    for (int j = 0; j < B.n; j++) {
        Expr* nb = poly_normal(B.b[j], x);
        expr_free(B.b[j]);
        B.b[j] = nb;
    }

    /* The truth value at the generic point and on each basis element.  Each
     * verdict "b_j divides p_i" is an exact zero remainder; "coprime" is the
     * basis invariant, certified by a nonzero resultant when the coefficients
     * are not all algebraic. */
    zero = calloc((size_t)A.np + 1, sizeof(bool));
    bool generic = eval_formula(f, &A, zero);
    exc = calloc((size_t)B.n + 1, sizeof(bool));
    int nexc = 0;
    for (int j = 0; j < B.n; j++) {
        for (int i = 0; i < A.np; i++) {
            Expr* rem = call3(SYM_PolynomialRemainder, xcopy(A.p[i]), xcopy(B.b[j]), xcopy(x));
            zero[i] = poly_is_zero(rem, x);
            expr_free(rem);
            if (!zero[i] && !A.algebraic) {
                Expr* res = call3(SYM_Resultant, xcopy(A.p[i]), xcopy(B.b[j]), xcopy(x));
                Expr* pz = call1(SYM_PossibleZeroQ, res);
                bool certified = is_sym(pz, SYM_False);
                expr_free(pz);
                if (!certified) goto done;
            }
        }
        exc[j] = eval_formula(f, &A, zero) != generic;
        if (exc[j]) nexc++;
    }

    if (nexc == 0) {
        out = expr_new_symbol(generic ? SYM_True : SYM_False);
    } else if (generic) {
        /* The generic set minus the roots of the exceptional elements. */
        Expr** fac = malloc((size_t)nexc * sizeof(Expr*));
        int k = 0;
        for (int j = 0; j < B.n; j++) if (exc[j]) fac[k++] = xcopy(B.b[j]);
        Expr* prod = k == 1 ? fac[0]
                   : eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), fac, (size_t)k));
        free(fac);
        out = call2(SYM_Unequal, prod, expr_new_integer(0));
    } else {
        /* The roots of the elements where the formula holds, x == r each,
         * in canonical order. */
        Expr** roots = NULL;
        size_t nr = 0, cap = 0;
        bool ok = true;
        for (int j = 0; j < B.n && ok; j++) {
            if (!exc[j]) continue;
            Expr* r = call2(SYM_Reduce, call2(SYM_Equal, xcopy(B.b[j]), expr_new_integer(0)), xcopy(x));
            size_t m = is_head(r, SYM_Or) ? r->data.function.arg_count : 1;
            for (size_t t = 0; t < m && ok; t++) {
                const Expr* q = is_head(r, SYM_Or) ? r->data.function.args[t] : r;
                ok = is_head(q, SYM_Equal) && q->data.function.arg_count == 2
                  && q->data.function.args[0]->type == EXPR_SYMBOL
                  && q->data.function.args[0]->data.symbol.name == x->data.symbol.name
                  && !mentions(q->data.function.args[1], x);
                if (!ok) break;
                if (nr == cap) { cap = cap ? 2 * cap : 8; roots = realloc(roots, cap * sizeof(Expr*)); }
                roots[nr++] = xcopy(q);
            }
            expr_free(r);
        }
        if (ok && nr > 0) {
            Expr* sorted = call1(SYM_Sort, expr_new_function(expr_new_symbol(SYM_List), roots, nr));
            nr = 0;
            if (is_head(sorted, SYM_List)) {
                size_t m = sorted->data.function.arg_count;
                if (m == 1) out = xcopy(sorted->data.function.args[0]);
                else {
                    Expr** parts = malloc(m * sizeof(Expr*));
                    for (size_t t = 0; t < m; t++) parts[t] = xcopy(sorted->data.function.args[t]);
                    out = expr_new_function(expr_new_symbol(SYM_Or), parts, m);
                    free(parts);
                }
            }
            expr_free(sorted);
        }
        for (size_t t = 0; t < nr; t++) expr_free(roots[t]);
        free(roots);
    }

done:
    free(zero);
    free(exc);
    basis_free(&B);
    for (int i = 0; i < A.np; i++) expr_free(A.p[i]);
    free(A.p);
    free(A.a);
    return out;
}

/* ------------------------------------------------------------------ *
 *  Entry: split off the parameter part of a top-level And / Or        *
 * ------------------------------------------------------------------ */

/* A statement free of x, reduced over its own symbols when Reduce can
 * (y - 2 == 0 is y == 2), else as it stands.  Owned. */
static Expr* cxb_param(Expr* P /*owned*/) {
    Expr* r = call1(SYM_Reduce, xcopy(P));
    if (is_head(r, SYM_Reduce)) { expr_free(r); return P; }
    expr_free(P);
    return r;
}

Expr* reduce_cx_boolean(const Expr* expr, const Expr* vars) {
    const Expr* x = vars;
    if (is_head(vars, SYM_List) && vars->data.function.arg_count == 1) x = vars->data.function.args[0];
    if (!x || x->type != EXPR_SYMBOL) return NULL;
    /* A list of statements is their conjunction. */
    if (is_head(expr, SYM_List) && expr->data.function.arg_count > 0) {
        size_t n = expr->data.function.arg_count;
        Expr** parts = malloc(n * sizeof(Expr*));
        for (size_t i = 0; i < n; i++) parts[i] = xcopy(expr->data.function.args[i]);
        Expr* conj = expr_new_function(expr_new_symbol(SYM_And), parts, n);
        free(parts);
        Expr* r = n == 1 ? reduce_cx_boolean(conj->data.function.args[0], vars)
                         : reduce_cx_boolean(conj, vars);
        expr_free(conj);
        return r;
    }
    /* A single equation is the polynomial-equation engine's. */
    if (!is_connective(expr) && !is_head(expr, SYM_Unequal)) return NULL;
    if (!mentions(expr, x)) return NULL;

    bool conj = is_head(expr, SYM_And), disj = is_head(expr, SYM_Or);
    if (!conj && !disj) return cxb_core(expr, x);

    size_t n = expr->data.function.arg_count;
    Expr** dep = malloc(n * sizeof(Expr*));
    Expr** fre = malloc(n * sizeof(Expr*));
    size_t nd = 0, nf = 0;
    for (size_t i = 0; i < n; i++) {
        Expr* a = expr->data.function.args[i];
        if (mentions(a, x)) dep[nd++] = a; else fre[nf++] = a;
    }
    Expr* out = NULL;
    if (nf == 0) {
        out = cxb_core(expr, x);
    } else {
        const char* h = conj ? SYM_And : SYM_Or;
        Expr* F = NULL;
        if (nd == 1) F = xcopy(dep[0]);
        else {
            for (size_t i = 0; i < nd; i++) dep[i] = xcopy(dep[i]);
            F = expr_new_function(expr_new_symbol(h), dep, nd);
        }
        Expr* core = cxb_core(F, x);
        expr_free(F);
        if (core) {
            bool absorbing = is_sym(core, conj ? SYM_False : SYM_True);
            bool neutral   = is_sym(core, conj ? SYM_True : SYM_False);
            if (absorbing) out = core;
            else {
                Expr* P;
                if (nf == 1) P = xcopy(fre[0]);
                else {
                    for (size_t i = 0; i < nf; i++) fre[i] = xcopy(fre[i]);
                    P = expr_new_function(expr_new_symbol(h), fre, nf);
                }
                P = cxb_param(P);
                if (neutral) { expr_free(core); out = P; }
                else out = eval_and_free(expr_new_function(expr_new_symbol(h),
                                                           (Expr*[]){ P, core }, 2));
            }
        }
    }
    free(dep);
    free(fre);
    return out;
}
