/*
 * hypergeopfq.c -- HypergeometricPFQ for Mathilda.
 *
 * HypergeometricPFQ[{a1,...,ap}, {b1,...,bq}, z] is the generalized
 * hypergeometric function pFq(a;b;z) with series
 *
 *     pFq(a;b;z) = Sum_{k>=0}  ( prod_i (a_i)_k / prod_j (b_j)_k ) z^k / k!
 *
 * where (x)_k is the Pochhammer (rising-factorial) symbol.  The evaluation
 * order in builtin_hypergeometric_pfq is:
 *
 *   1. validate (arity 3; first two args are Lists);
 *   2. thread over a List third argument;
 *   3. cancel parameters common to the upper and lower lists (generic case);
 *   4. z == 0 -> 1;
 *   5. terminate to an explicit polynomial when an upper parameter is a
 *      non-positive integer (exact, symbolic-z capable);
 *   6. numeric evaluation by direct series summation (machine / MPFR /
 *      complex) in the convergent regime;
 *   7. otherwise return NULL (stay unevaluated).
 *
 * The convergence regime is: p<=q (entire, all finite z); p==q+1 (|z|<1).
 * For p==q+1 with |z|>=1 and for p>q+1 (asymptotic only) the series is not
 * summed directly -- the call stays unevaluated.  Analytic continuation is a
 * deliberate follow-on (see docs/spec).
 *
 * Memory contract: builtin takes ownership of res but must not free it.
 */

#include "infinity_rules.h"   /* infinity_direction */
#include "hypergeopfq.h"
#include "ndarray.h"
#include "ndarray_internal.h" /* nd_parallel_for_grain */
#include "sf_machine.h"    /* NDArray buffer path for the elementwise argument */
#include "sf_machine_hyper.h" /* complex twins of the machine kernels */
#include "sf_scalar.h"     /* sf_machine_scalar_args, sf_machine_leaf */
#include "symtab.h"
#include "attr.h"
#include "eval.h"
#include "expr.h"
#include "sym_names.h"
#include "arithmetic.h"   /* is_rational, is_complex, make_complex */
#include "numeric.h"      /* numeric_combined_bits, get_approx_mpfr, ... */
#include "flint_num_bridge.h" /* flint_num_hyp2f1: the arbitrary-precision 2F1 */
#include "parse.h"        /* parse_expression: closed-form templates */
#include "simp_sf_engine.h" /* sf_contains_head */
#ifdef USE_MPFR
#include "numeric_complex.h"
#include <mpfr.h>
#endif
#include <complex.h>
#include <math.h>
#ifndef M_LN2
#define M_LN2 0.69314718055994530942
#endif
#include <stdbool.h>
#include <stdlib.h>
#include <limits.h>
#include <float.h>
#include <string.h>

/* Hard caps on the number of series terms summed before giving up. */
#define HGPFQ_MACHINE_MAX_TERMS 200000
#define HGPFQ_MPFR_MAX_TERMS    1000000
/* Largest terminating series expanded to an explicit polynomial (try_terminate):
 * the LegendreP cap for symbolic parameters, the HarmonicNumber one for exact
 * numbers. */
#define HGPFQ_TERMINATE_MAX_SYMBOLIC 2000L
#define HGPFQ_TERMINATE_MAX_NUMERIC  100000L

/* ------------------------------------------------------------------ */
/*  Small structural helpers                                           */
/* ------------------------------------------------------------------ */

static bool is_list(const Expr* e) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List;
}

/* True if e is a non-positive integer (..., -2, -1, 0); fills *neg with
 * its magnitude n>=0 (param == -n) when true. */
static bool is_nonpos_int(const Expr* e, long* neg) {
    /* INT64_MIN has no negation: not a usable order (it is far past every
     * expansion cap anyway). */
    if (e && e->type == EXPR_INTEGER && e->data.integer <= 0
        && e->data.integer > -(int64_t)LONG_MAX) {
        if (neg) *neg = (long)(-e->data.integer);
        return true;
    }
    return false;
}

/* Build HypergeometricPFQ[a, b, z] from owned arguments and evaluate. */
static Expr* rebuild_eval(Expr* a, Expr* b, Expr* z) {
    Expr* args[3] = { a, b, z };
    Expr* call = expr_new_function(expr_new_symbol(SYM_HypergeometricPFQ), args, 3);
    Expr* r = evaluate(call);
    expr_free(call);
    return r;
}

/* Pochhammer product (x)_k = x (x+1) ... (x+k-1) as a symbolic Times,
 * or Integer 1 when k == 0.  `x` is copied. */
static Expr* poch_product(Expr* x, long k) {
    if (k <= 0) return expr_new_integer(1);
    Expr** fac = malloc(sizeof(Expr*) * (size_t)k);
    for (long i = 0; i < k; i++) {
        if (i == 0) {
            fac[i] = expr_copy(x);
        } else {
            Expr* pa[2] = { expr_copy(x), expr_new_integer(i) };
            fac[i] = expr_new_function(expr_new_symbol(SYM_Plus), pa, 2);
        }
    }
    Expr* t = expr_new_function(expr_new_symbol(SYM_Times), fac, (size_t)k);
    free(fac);
    return t;
}

/* ------------------------------------------------------------------ */
/*  Parameter cancellation (generic): drop one element common to the   */
/*  upper and lower lists, unless it is a non-positive integer (which   */
/*  makes the series terminate and must be kept).                       */
/* ------------------------------------------------------------------ */

static Expr* try_cancel(Expr* a, Expr* b, Expr* z) {
    size_t p = a->data.function.arg_count;
    size_t q = b->data.function.arg_count;
    for (size_t i = 0; i < p; i++) {
        Expr* ai = a->data.function.args[i];
        long dummy;
        if (is_nonpos_int(ai, &dummy)) continue;   /* keep terminating params */
        for (size_t j = 0; j < q; j++) {
            if (!expr_eq(ai, b->data.function.args[j])) continue;
            /* Build new lists with element i (upper) / j (lower) removed. */
            Expr** na = malloc(sizeof(Expr*) * (p - 1));
            Expr** nb = malloc(sizeof(Expr*) * (q - 1));
            size_t w = 0;
            for (size_t k = 0; k < p; k++)
                if (k != i) na[w++] = expr_copy(a->data.function.args[k]);
            w = 0;
            for (size_t k = 0; k < q; k++)
                if (k != j) nb[w++] = expr_copy(b->data.function.args[k]);
            Expr* nal = expr_new_function(expr_new_symbol(SYM_List), na, p - 1);
            Expr* nbl = expr_new_function(expr_new_symbol(SYM_List), nb, q - 1);
            free(na); free(nb);
            return rebuild_eval(nal, nbl, expr_copy(z));
        }
    }
    return NULL;
}

/* ------------------------------------------------------------------ */
/*  Native builders for the closed-form stages below.  Each hg_* call  */
/*  builder takes ownership of its Expr arguments.                     */
/* ------------------------------------------------------------------ */

static Expr* hg_fn(const char* head, Expr** args, size_t n) {
    return expr_new_function(expr_new_symbol(head), args, n);
}
static Expr* hg_plus(Expr* x, Expr* y)  { return hg_fn(SYM_Plus,  (Expr*[]){ x, y }, 2); }
static Expr* hg_times(Expr* x, Expr* y) { return hg_fn(SYM_Times, (Expr*[]){ x, y }, 2); }
static Expr* hg_neg(Expr* x)            { return hg_times(expr_new_integer(-1), x); }
static Expr* hg_half(Expr* x)           { return hg_times(make_rational(1, 2), x); }
static Expr* hg_inv(Expr* x) {
    return hg_fn(SYM_Power, (Expr*[]){ x, expr_new_integer(-1) }, 2);
}
static Expr* hg_gamma(Expr* x) { return hg_fn(SYM_Gamma, (Expr*[]){ x }, 1); }
#define HG_CP(x) expr_copy((Expr*)(x))

/* Evaluate e and free it. */
static Expr* hg_eval(Expr* e) {
    Expr* r = evaluate(e);
    expr_free(e);
    return r;
}

/* u - v, expanded: parameters arrive in either distributed (1 + a/2) or
 * factored (1/2 (2 + a)) form, and Plus alone does not distribute. */
static Expr* hg_diff(const Expr* u, const Expr* v) {
    return hg_eval(hg_fn(SYM_Expand, (Expr*[]){ hg_plus(HG_CP(u), hg_neg(HG_CP(v))) }, 1));
}

/* True iff u - v is exactly 0.  Classical parameter relations are linear in
 * the parameters (1 + a - b, a/2, ...), so the expanded difference decides
 * them; no Simplify is needed. */
static bool hg_eq(const Expr* u, const Expr* v) {
    if (expr_eq(u, v)) return true;
    Expr* d = hg_diff(u, v);
    bool z = d && d->type == EXPR_INTEGER && d->data.integer == 0;
    if (d) expr_free(d);
    return z;
}

/* The sign of Re(e): 1 if e is a numeric quantity with Re(e) > 0, 0 if it is
 * numeric with Re(e) <= 0, -1 if e is symbolic (undecided: the theorem is
 * then the formal value, as for symbolic parameters). */
static int hg_re_positive(const Expr* e) {
    if (!expr_is_numeric_quantity(e)) return -1;
#ifndef USE_MPFR
    /* No-MPFR build: decide on the machine value's real part. */
    Expr* mv = numericalize_machine_unplanned(e);
    const Expr* r = mv;
    if (r && r->type == EXPR_FUNCTION && r->data.function.arg_count == 2
        && r->data.function.head->type == EXPR_SYMBOL
        && r->data.function.head->data.symbol.name == SYM_Complex)
        r = r->data.function.args[0];
    int ms = -1;
    if (r && r->type == EXPR_REAL)    ms = r->data.real > 0.0 ? 1 : 0;
    if (r && r->type == EXPR_INTEGER) ms = r->data.integer > 0 ? 1 : 0;
    if (mv) expr_free(mv);
    return ms;
#else
    mpfr_t re, im;
    mpfr_init2(re, 128); mpfr_init2(im, 128);
    bool inexact = false;
    Expr* nv = NULL;
    bool ok = get_approx_mpfr(e, re, im, &inexact);
    if (!ok) {
        nv = numericalize_machine_unplanned(e);
        ok = nv && get_approx_mpfr(nv, re, im, &inexact);
    }
    int s = ok ? (mpfr_sgn(re) > 0 ? 1 : 0) : -1;
    mpfr_clear(re); mpfr_clear(im);
    if (nv) expr_free(nv);
    return s;
#endif
}

/* Gate a closed form on the convergence condition Re(s) > 0, s owned. */
static bool hg_converges(Expr* s) {
    Expr* v = hg_eval(s);
    bool ok = v && hg_re_positive(v) != 0;
    if (v) expr_free(v);
    return ok;
}

/* L with the element at index skip removed, as a new List. */
static Expr* hg_delete(const Expr* l, size_t skip) {
    size_t n = l->data.function.arg_count;
    Expr** v = malloc(sizeof(Expr*) * (n ? n : 1));
    size_t w = 0;
    for (size_t k = 0; k < n; k++)
        if (k != skip) v[w++] = expr_copy(l->data.function.args[k]);
    Expr* r = hg_fn(SYM_List, v, w);
    free(v);
    return r;
}

/* ------------------------------------------------------------------ */
/*  Integer-shifted parameter pair: an upper a_i = b_j + n (n a        */
/*  positive integer) against a lower b_j.                             */
/*                                                                     */
/*  (b+n)_k/(b)_k = P(k) = prod_{m<n} (k+b+m)/(b+m) is a polynomial    */
/*  in k of degree n, and k z^k = theta z^k with theta = z d/dz, so    */
/*      pFq[U + {b+n}, L + {b}, z] = P(theta) pFq[U, L, z].            */
/*  Applied only when the reduced series has a closed form (it is      */
/*  evaluated at a fresh symbol t first): 2F2[{2,2},{1,1},z] ->        */
/*  e^z (1 + 3z + z^2), the Dobinski/Touchard sums Sum k^m z^k/k!,     */
/*  2F1[{a, c+1},{c},z] -> (1-z)^(-a-1) (1 - z + a z/c).  A pair whose */
/*  lower b is a non-positive integer is a pole, never reduced.        */
/*                                                                     */
/*  P's coefficients are the elementary symmetric functions of the     */
/*  b+m, built by the recurrence e_d <- e_{d-1} + (b+m) e_d.           */
/* ------------------------------------------------------------------ */
#define HG_SHIFT_MAX 12

static Expr* hg_shift_apply(const Expr* a, const Expr* b, const Expr* z,
                            size_t i, size_t j, int64_t n) {
    Expr* t = expr_new_symbol("Hyp`t");
    Expr* F = rebuild_eval(hg_delete(a, i), hg_delete(b, j), HG_CP(t));
    if (!F || sf_contains_head(F, SYM_HypergeometricPFQ)) {
        if (F) expr_free(F);
        expr_free(t);
        return NULL;
    }
    const Expr* bj = b->data.function.args[j];
    Expr* e[HG_SHIFT_MAX + 1];            /* e[d] = coefficient of k^d */
    e[0] = expr_new_integer(1);
    for (int64_t d = 1; d <= n; d++) e[d] = expr_new_integer(0);
    Expr* norm = expr_new_integer(1);     /* prod (b+m) */
    for (int64_t m = 0; m < n; m++) {
        Expr* cm = hg_eval(hg_plus(HG_CP(bj), expr_new_integer(m)));
        for (int64_t d = m + 1; d >= 1; d--)
            e[d] = hg_eval(hg_plus(e[d - 1] ? HG_CP(e[d - 1]) : expr_new_integer(0),
                                   hg_times(HG_CP(cm), e[d])));
        e[0] = hg_eval(hg_times(HG_CP(cm), e[0]));
        norm = hg_eval(hg_times(norm, cm));
    }
    /* sum_d e[d] theta^d F / norm */
    Expr** terms = malloc(sizeof(Expr*) * (size_t)(n + 1));
    Expr* G = F;
    for (int64_t d = 0; d <= n; d++) {
        terms[d] = hg_times(e[d], HG_CP(G));
        if (d < n) {
            Expr* dG = hg_eval(hg_fn(SYM_D, (Expr*[]){ HG_CP(G), HG_CP(t) }, 2));
            expr_free(G);
            G = hg_eval(hg_times(HG_CP(t), dG));
        }
    }
    expr_free(G);
    Expr* sum = hg_times(hg_fn(SYM_Plus, terms, (size_t)(n + 1)), hg_inv(norm));
    free(terms);
    Expr* fac = hg_eval(hg_fn(SYM_Factor, (Expr*[]){ sum }, 1));
    Expr* rule = hg_fn(SYM_Rule, (Expr*[]){ t, HG_CP(z) }, 2);
    return hg_eval(hg_fn(SYM_ReplaceAll, (Expr*[]){ fac, rule }, 2));
}

static Expr* try_shift_pair(Expr* a, Expr* b, Expr* z) {
    size_t p = a->data.function.arg_count, q = b->data.function.arg_count;
    for (size_t i = 0; i < p; i++) {
        for (size_t j = 0; j < q; j++) {
            long dummy;
            if (is_nonpos_int(b->data.function.args[j], &dummy)) continue;
            Expr* d = hg_diff(a->data.function.args[i], b->data.function.args[j]);
            bool ok = d && d->type == EXPR_INTEGER && d->data.integer >= 1
                   && d->data.integer <= HG_SHIFT_MAX;
            int64_t n = ok ? d->data.integer : 0;
            if (d) expr_free(d);
            if (!ok) continue;
            Expr* r = hg_shift_apply(a, b, z, i, j, n);
            if (r) return r;
        }
    }
    return NULL;
}

/* ------------------------------------------------------------------ */
/*  Classical summation theorems at z = 1 and z = -1.                  */
/*                                                                     */
/*  Gauss     2F1(a, b; c; 1)            = G(c)G(c-a-b)/(G(c-a)G(c-b))  */
/*            (Re(c-a-b) > 0)                                           */
/*  Kummer    2F1(a, b; 1+a-b; -1)       = G(1+a-b)G(1+a/2)/            */
/*            (Re b < 1)                   (G(1+a)G(1+a/2-b))           */
/*  Pfaff-Saalschutz (terminating, balanced)                            */
/*            3F2(a, b, -n; c, 1+a+b-c-n; 1) = (c-a)_n (c-b)_n/         */
/*                                         ((c)_n (c-a-b)_n)            */
/*  Dixon     3F2(a, b, c; 1+a-b, 1+a-c; 1)   (Re(1+a/2-b-c) > 0)       */
/*  Dougall   5F4(a, 1+a/2, b, c, d; a/2, 1+a-b, 1+a-c, 1+a-d; 1)       */
/*            (very-well-poised; Ramanujan's quarter series;            */
/*             Re(1+a-b-c-d) > 0)                                       */
/*                                                                     */
/*  Parameters are matched up to permutation by exact comparison of     */
/*  the linear relations (hg_eq): an upper parameter is chosen for each */
/*  role and the lower list is checked against the relations, so the    */
/*  work is O(p^2 q) differences, not O(p! q!) Simplify calls.  A       */
/*  numeric parameter set outside the region of convergence is          */
/*  declined; symbolic parameters give the formal value.                */
/* ------------------------------------------------------------------ */

/* 1 + a - x, unevaluated. */
static Expr* hg_1pa_m(const Expr* a, const Expr* x) {
    return hg_fn(SYM_Plus, (Expr*[]){ expr_new_integer(1), HG_CP(a), hg_neg(HG_CP(x)) }, 3);
}
/* Gamma-ratio  prod Gamma(num) / prod Gamma(den), all owned, evaluated. */
static Expr* hg_gamma_ratio(Expr** num, size_t nn, Expr** den, size_t nd) {
    Expr* f[8];
    size_t w = 0;
    for (size_t k = 0; k < nn; k++) f[w++] = hg_gamma(num[k]);
    for (size_t k = 0; k < nd; k++) f[w++] = hg_inv(hg_gamma(den[k]));
    return hg_eval(hg_fn(SYM_Times, f, w));
}

static Expr* hg_gauss(const Expr* a, const Expr* b, const Expr* c) {
    Expr* s = hg_fn(SYM_Plus, (Expr*[]){ HG_CP(c), hg_neg(HG_CP(a)), hg_neg(HG_CP(b)) }, 3);
    if (!hg_converges(expr_copy(s))) {
        /* c - a - b <= 0 with positive rational a, b, c: every term of the
         * series is positive and it diverges, to Infinity
         * (Hypergeometric2F1[1, 2, 3, 1], Hypergeometric2F1#3) */
        int64_t n, d;
        bool pos = true;
        const Expr* ps[3] = { a, b, c };
        for (int i = 0; i < 3 && pos; i++)
            pos = is_rational(ps[i], &n, &d) && n > 0;
        Expr* sv = hg_eval(s);                 /* consumes s */
        bool nonpos = sv && is_rational(sv, &n, &d) && n <= 0;
        if (sv) expr_free(sv);
        return (pos && nonpos) ? expr_new_symbol(SYM_Infinity) : NULL;
    }
    return hg_gamma_ratio((Expr*[]){ HG_CP(c), s }, 2,
        (Expr*[]){ hg_plus(HG_CP(c), hg_neg(HG_CP(a))),
                   hg_plus(HG_CP(c), hg_neg(HG_CP(b))) }, 2);
}

static Expr* hg_kummer(const Expr* A, const Expr* c) {
    for (size_t i = 0; i < 2; i++) {
        const Expr* a = A->data.function.args[i];
        const Expr* b = A->data.function.args[1 - i];
        Expr* rel = hg_1pa_m(a, b);
        bool m = hg_eq(c, rel);
        expr_free(rel);
        if (!m) continue;
        if (!hg_converges(hg_plus(expr_new_integer(1), hg_neg(HG_CP(b))))) continue;
        Expr* ha = hg_plus(expr_new_integer(1), hg_half(HG_CP(a)));
        return hg_gamma_ratio(
            (Expr*[]){ hg_1pa_m(a, b), expr_copy(ha) }, 2,
            (Expr*[]){ hg_plus(expr_new_integer(1), HG_CP(a)),
                       hg_plus(ha, hg_neg(HG_CP(b))) }, 2);
    }
    return NULL;
}

/* -u is a non-negative integer or a bare symbol: the series terminates at
 * the (possibly symbolic) degree n = -u. */
static bool hg_terminating(const Expr* u) {
    if (u->type == EXPR_INTEGER) return u->data.integer <= 0;
    return u->type == EXPR_FUNCTION && u->data.function.head->type == EXPR_SYMBOL
        && u->data.function.head->data.symbol.name == SYM_Times
        && u->data.function.arg_count == 2
        && u->data.function.args[0]->type == EXPR_INTEGER
        && u->data.function.args[0]->data.integer == -1
        && u->data.function.args[1]->type == EXPR_SYMBOL;
}

static Expr* hg_poch(Expr* x, Expr* n) { return hg_fn(SYM_Pochhammer, (Expr*[]){ x, n }, 2); }

static Expr* hg_saalschutz(const Expr* A, const Expr* B) {
    for (size_t k = 0; k < 3; k++) {
        const Expr* u = A->data.function.args[k];
        if (!hg_terminating(u)) continue;
        const Expr* a = A->data.function.args[(k + 1) % 3];
        const Expr* b = A->data.function.args[(k + 2) % 3];
        for (size_t j = 0; j < 2; j++) {
            const Expr* c = B->data.function.args[j];
            Expr* rel = hg_fn(SYM_Plus, (Expr*[]){ expr_new_integer(1), HG_CP(a), HG_CP(b),
                                                   hg_neg(HG_CP(c)), HG_CP(u) }, 5);
            bool m = hg_eq(B->data.function.args[1 - j], rel);
            expr_free(rel);
            if (!m) continue;
            Expr* n = hg_eval(hg_neg(HG_CP(u)));
            Expr* ca = hg_plus(HG_CP(c), hg_neg(HG_CP(a)));
            Expr* cb = hg_plus(HG_CP(c), hg_neg(HG_CP(b)));
            Expr* cab = hg_fn(SYM_Plus, (Expr*[]){ HG_CP(c), hg_neg(HG_CP(a)), hg_neg(HG_CP(b)) }, 3);
            Expr* r = hg_eval(hg_fn(SYM_Times, (Expr*[]){
                hg_poch(ca, HG_CP(n)), hg_poch(cb, HG_CP(n)),
                hg_inv(hg_poch(HG_CP(c), HG_CP(n))), hg_inv(hg_poch(cab, HG_CP(n))) }, 4));
            expr_free(n);
            return r;
        }
    }
    return NULL;
}

static Expr* hg_dixon(const Expr* A, const Expr* B) {
    for (size_t k = 0; k < 3; k++) {
        const Expr* a = A->data.function.args[k];
        for (size_t s = 0; s < 2; s++) {
            const Expr* b = A->data.function.args[(k + 1 + s) % 3];
            const Expr* c = A->data.function.args[(k + 2 - s) % 3];
            Expr* r1 = hg_1pa_m(a, b), *r2 = hg_1pa_m(a, c);
            bool m = hg_eq(B->data.function.args[0], r1) && hg_eq(B->data.function.args[1], r2);
            expr_free(r1); expr_free(r2);
            if (!m) continue;
            Expr* ha = hg_plus(expr_new_integer(1), hg_half(HG_CP(a)));
            Expr* hbc = hg_fn(SYM_Plus, (Expr*[]){ expr_copy(ha), hg_neg(HG_CP(b)), hg_neg(HG_CP(c)) }, 3);
            if (!hg_converges(expr_copy(hbc))) { expr_free(ha); expr_free(hbc); return NULL; }
            return hg_gamma_ratio(
                (Expr*[]){ expr_copy(ha), hg_1pa_m(a, b), hg_1pa_m(a, c), hbc }, 4,
                (Expr*[]){ hg_plus(expr_new_integer(1), HG_CP(a)),
                           hg_plus(expr_copy(ha), hg_neg(HG_CP(b))),
                           hg_plus(ha, hg_neg(HG_CP(c))),
                           hg_fn(SYM_Plus, (Expr*[]){ expr_new_integer(1), HG_CP(a),
                                 hg_neg(HG_CP(b)), hg_neg(HG_CP(c)) }, 4) }, 4);
        }
    }
    return NULL;
}

static Expr* hg_dougall(const Expr* A, const Expr* B) {
    for (size_t ia = 0; ia < 5; ia++) {
        const Expr* a = A->data.function.args[ia];
        if (a->type == EXPR_INTEGER && a->data.integer == 0) continue;
        Expr* ha = hg_plus(expr_new_integer(1), hg_half(HG_CP(a)));
        Expr* a2 = hg_half(HG_CP(a));
        for (size_t ih = 0; ih < 5; ih++) {
            if (ih == ia || !hg_eq(A->data.function.args[ih], ha)) continue;
            size_t ub[3], w = 0;
            for (size_t k = 0; k < 5; k++) if (k != ia && k != ih) ub[w++] = k;
            for (size_t jl = 0; jl < 4; jl++) {
                if (!hg_eq(B->data.function.args[jl], a2)) continue;
                bool used[3] = { false, false, false }, all = true;
                for (size_t l = 0; l < 4 && all; l++) {
                    if (l == jl) continue;
                    bool found = false;
                    for (size_t u = 0; u < 3 && !found; u++) {
                        if (used[u]) continue;
                        Expr* rel = hg_1pa_m(a, A->data.function.args[ub[u]]);
                        if (hg_eq(B->data.function.args[l], rel)) used[u] = found = true;
                        expr_free(rel);
                    }
                    all = found;
                }
                if (!all) continue;
                const Expr* b = A->data.function.args[ub[0]];
                const Expr* c = A->data.function.args[ub[1]];
                const Expr* d = A->data.function.args[ub[2]];
                expr_free(ha); expr_free(a2);
                Expr* s = hg_fn(SYM_Plus, (Expr*[]){ expr_new_integer(1), HG_CP(a),
                          hg_neg(HG_CP(b)), hg_neg(HG_CP(c)), hg_neg(HG_CP(d)) }, 5);
                if (!hg_converges(expr_copy(s))) { expr_free(s); return NULL; }
                #define HG_1A(x, y) hg_fn(SYM_Plus, (Expr*[]){ expr_new_integer(1), HG_CP(a), \
                                        hg_neg(HG_CP(x)), hg_neg(HG_CP(y)) }, 4)
                Expr* r = hg_gamma_ratio(
                    (Expr*[]){ hg_1pa_m(a, b), hg_1pa_m(a, c), hg_1pa_m(a, d), s }, 4,
                    (Expr*[]){ hg_plus(expr_new_integer(1), HG_CP(a)),
                               HG_1A(c, d), HG_1A(b, d), HG_1A(b, c) }, 4);
                #undef HG_1A
                return r;
            }
        }
        expr_free(ha); expr_free(a2);
    }
    return NULL;
}

static Expr* try_classical_sum(Expr* a, Expr* b, Expr* z) {
    bool z1 = z->type == EXPR_INTEGER && z->data.integer == 1;
    bool zm1 = z->type == EXPR_INTEGER && z->data.integer == -1;
    if (!z1 && !zm1) return NULL;
    size_t p = a->data.function.arg_count, q = b->data.function.arg_count;
    const Expr* const* A = (const Expr* const*)a->data.function.args;
    if (p == 2 && q == 1)
        return z1 ? hg_gauss(A[0], A[1], b->data.function.args[0])
                  : hg_kummer(a, b->data.function.args[0]);
    if (!z1) return NULL;
    if (p == 3 && q == 2) {
        Expr* r = hg_saalschutz(a, b);
        return r ? r : hg_dixon(a, b);
    }
    if (p == 5 && q == 4) return hg_dougall(a, b);
    return NULL;
}

/* ------------------------------------------------------------------ */
/*  Termination to a polynomial                                        */
/* ------------------------------------------------------------------ */

/* An exact rational as an mpq (Integer, BigInt, Rational of those). */
static bool hg_to_mpq(const Expr* e, mpq_t out) {
    if (expr_is_integer_like(e)) {
        expr_to_mpz(e, mpq_numref(out));
        mpz_set_ui(mpq_denref(out), 1);
        return true;
    }
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Rational &&
        e->data.function.arg_count == 2 &&
        expr_is_integer_like(e->data.function.args[0]) &&
        expr_is_integer_like(e->data.function.args[1])) {
        expr_to_mpz(e->data.function.args[0], mpq_numref(out));
        expr_to_mpz(e->data.function.args[1], mpq_denref(out));
        if (mpz_sgn(mpq_denref(out)) == 0) return false;
        mpq_canonicalize(out);
        return true;
    }
    return false;
}

static Expr* hg_mpq_to_expr(const mpq_t q) {
    return make_rational_mpz(mpq_numref(q), mpq_denref(q));
}

/* The terminating series of an all-exact numeric call -- rational parameters,
 * z a rational or a Gaussian rational -- summed directly in GMP integer
 * arithmetic. With a_i = an_i/ad_i, b_j = bn_j/bd_j, z = (zr + i zi)/zd the
 * term ratio is P_k z / Q_k,
 *   P_k = prod (an_i + k ad_i) prod bd_j,
 *   Q_k = prod (bn_j + k bd_j) prod ad_i (k + 1) zd,
 * and Horner's rule from the top, S_k = 1 + (P_k / Q_k) z S_(k+1), is carried
 * as an unreduced Gaussian integer over an integer, (Ur + i Ui) / V:
 *   Ur <- V Q_k + P_k (zr Ur - zi Ui),  Ui <- P_k (zr Ui + zi Ur),  V <- V Q_k,
 * with ONE gcd at the end -- multiplications of a growing integer by a small
 * one, no per-term canonicalisation. The same exact value the symbolic
 * expansion below evaluates to, without building and evaluating an n-term
 * expression tree of Pochhammer products: N[2F1(-700, 3/2; 5/2; 2 + I), 30]
 * spent 1.5 s there (16 s at degree 993 with a complex z). NULL when a
 * parameter is not an exact rational. */
static Expr* hg_terminate_exact(const Expr* a, const Expr* b, const Expr* z, long n) {
    size_t p = a->data.function.arg_count, q = b->data.function.arg_count;
    Expr *zre_e = NULL, *zim_e = NULL;
    bool zc = is_complex((Expr*)z, &zre_e, &zim_e);
    mpq_t qr, qi, t;
    mpq_init(qr); mpq_init(qi); mpq_init(t);
    mpq_t* A = malloc(sizeof(mpq_t) * (p ? p : 1));
    mpq_t* B = malloc(sizeof(mpq_t) * (q ? q : 1));
    for (size_t i = 0; i < p; i++) mpq_init(A[i]);
    for (size_t j = 0; j < q; j++) mpq_init(B[j]);
    Expr* out = NULL;
    bool ok = zc ? (hg_to_mpq(zre_e, qr) && hg_to_mpq(zim_e, qi)) : hg_to_mpq(z, qr);
    for (size_t i = 0; i < p && ok; i++) ok = hg_to_mpq(a->data.function.args[i], A[i]);
    for (size_t j = 0; j < q && ok; j++) ok = hg_to_mpq(b->data.function.args[j], B[j]);
    if (ok) {
        mpz_t zr, zi, zd, ur, ui, v, P, Q, c, x, y;
        mpz_inits(zr, zi, zd, ur, ui, v, P, Q, c, x, y, NULL);
        /* z = (zr + i zi)/zd over the common denominator */
        mpz_lcm(zd, mpq_denref(qr), mpq_denref(qi));
        mpz_divexact(c, zd, mpq_denref(qr)); mpz_mul(zr, mpq_numref(qr), c);
        mpz_divexact(c, zd, mpq_denref(qi)); mpz_mul(zi, mpq_numref(qi), c);
        mpz_set_ui(ur, 1); mpz_set_ui(ui, 0); mpz_set_ui(v, 1);
        for (long k = n - 1; k >= 0 && ok; k--) {
            mpz_set_ui(P, 1);
            for (size_t i = 0; i < p; i++) {            /* an_i + k ad_i */
                mpz_mul_ui(c, mpq_denref(A[i]), (unsigned long)k);
                mpz_add(c, c, mpq_numref(A[i]));
                mpz_mul(P, P, c);
            }
            for (size_t j = 0; j < q; j++) mpz_mul(P, P, mpq_denref(B[j]));
            mpz_set(Q, zd);
            mpz_mul_ui(Q, Q, (unsigned long)(k + 1));
            for (size_t i = 0; i < p; i++) mpz_mul(Q, Q, mpq_denref(A[i]));
            for (size_t j = 0; j < q; j++) {            /* bn_j + k bd_j */
                mpz_mul_ui(c, mpq_denref(B[j]), (unsigned long)k);
                mpz_add(c, c, mpq_numref(B[j]));
                if (mpz_sgn(c) == 0) { ok = false; break; }
                mpz_mul(Q, Q, c);
            }
            if (!ok) break;
            /* x = zr Ur - zi Ui, y = zr Ui + zi Ur */
            mpz_mul(x, zr, ur); mpz_submul(x, zi, ui);
            mpz_mul(y, zr, ui); mpz_addmul(y, zi, ur);
            mpz_mul(ur, v, Q); mpz_addmul(ur, P, x);
            mpz_mul(ui, P, y);
            mpz_mul(v, v, Q);
        }
        if (ok) {
            mpq_set_num(t, ur); mpq_set_den(t, v); mpq_canonicalize(t);
            out = hg_mpq_to_expr(t);
            if (mpz_sgn(ui) != 0) {
                mpq_set_num(t, ui); mpq_set_den(t, v); mpq_canonicalize(t);
                out = make_complex(out, hg_mpq_to_expr(t));
            }
        }
        mpz_clears(zr, zi, zd, ur, ui, v, P, Q, c, x, y, NULL);
    }
    for (size_t i = 0; i < p; i++) mpq_clear(A[i]);
    for (size_t j = 0; j < q; j++) mpq_clear(B[j]);
    free(A); free(B);
    mpq_clear(qr); mpq_clear(qi); mpq_clear(t);
    return out;
}

/* If any upper parameter is a non-positive integer -n, the series truncates
 * at k = n (the smallest such n).  Returns the explicit Sum_{k=0}^{n} c_k z^k
 * evaluated, or NULL when termination does not apply or a lower non-positive
 * integer would force a 0 denominator inside the truncation range. */
static Expr* try_terminate(Expr* a, Expr* b, Expr* z) {
    size_t p = a->data.function.arg_count;
    size_t q = b->data.function.arg_count;

    long n = -1;
    for (size_t i = 0; i < p; i++) {
        long m;
        if (is_nonpos_int(a->data.function.args[i], &m)) {
            if (n < 0 || m < n) n = m;
        }
    }
    if (n < 0) return NULL;   /* no terminating upper parameter */

    /* The polynomial has n + 1 terms, each a product of Pochhammer symbols
     * of length k: O(n^2) work for symbolic parameters.  Past the cap the call
     * stays symbolic (HypergeometricPFQ[{-10^8, a}, {b}, z] ran until killed);
     * the summation theorems and the numeric kernels below still apply.  An
     * all-numeric call sums exact numbers and gets the larger cap. */
    {
        bool all_num = expr_is_numeric_quantity(z);
        for (size_t i = 0; all_num && i < p; i++)
            all_num = expr_is_numeric_quantity(a->data.function.args[i]);
        for (size_t j = 0; all_num && j < q; j++)
            all_num = expr_is_numeric_quantity(b->data.function.args[j]);
        if (n > (all_num ? HGPFQ_TERMINATE_MAX_NUMERIC : HGPFQ_TERMINATE_MAX_SYMBOLIC))
            return NULL;
    }

    /* A lower non-positive integer -m gives (b_j)_k == 0 for k > m; if m < n
     * the denominator vanishes inside the range -> undefined.  Bail. */
    for (size_t j = 0; j < q; j++) {
        long m;
        if (is_nonpos_int(b->data.function.args[j], &m) && m < n) return NULL;
    }

    /* Exact numbers throughout: the direct GMP sum. */
    { Expr* r = hg_terminate_exact(a, b, z, n); if (r) return r; }

    Expr** terms = malloc(sizeof(Expr*) * (size_t)(n + 1));
    for (long k = 0; k <= n; k++) {
        /* numerator: prod_i (a_i)_k */
        size_t nfac = p + 2;                 /* uppers + denom-power + z-power */
        Expr** mul = malloc(sizeof(Expr*) * nfac);
        size_t w = 0;
        for (size_t i = 0; i < p; i++)
            mul[w++] = poch_product(a->data.function.args[i], k);

        /* denominator: prod_j (b_j)_k * k!  -> Power[Times[...], -1] */
        size_t nden = q + 1;
        Expr** den = malloc(sizeof(Expr*) * nden);
        size_t dw = 0;
        for (size_t j = 0; j < q; j++)
            den[dw++] = poch_product(b->data.function.args[j], k);
        den[dw++] = expr_new_function(expr_new_symbol(SYM_Factorial),
                        (Expr*[]){ expr_new_integer(k) }, 1);
        Expr* denom = expr_new_function(expr_new_symbol(SYM_Times), den, nden);
        free(den);
        mul[w++] = expr_new_function(expr_new_symbol(SYM_Power),
                        (Expr*[]){ denom, expr_new_integer(-1) }, 2);

        /* z^k */
        mul[w++] = expr_new_function(expr_new_symbol(SYM_Power),
                        (Expr*[]){ expr_copy(z), expr_new_integer(k) }, 2);

        terms[k] = expr_new_function(expr_new_symbol(SYM_Times), mul, w);
        free(mul);
    }
    Expr* sum = expr_new_function(expr_new_symbol(SYM_Plus), terms, (size_t)(n + 1));
    free(terms);
    Expr* r = evaluate(sum);
    expr_free(sum);
    return r;
}

/* ------------------------------------------------------------------ */
/*  Symbolic reductions to elementary functions                        */
/* ------------------------------------------------------------------ */

static bool is_int_val(const Expr* e, int64_t v) {
    return e && e->type == EXPR_INTEGER && e->data.integer == v;
}
/* True if e == odd/2 (half-odd-integer); fills *twice with the numerator. */
static bool is_half_int(const Expr* e, int64_t* twice) {
    int64_t n, d;
    if (is_rational((Expr*)e, &n, &d) && d == 2) { if (twice) *twice = n; return true; }
    return false;
}

/* 1 - z as Plus[1, Times[-1, z]]. */
static Expr* one_minus(Expr* z) {
    Expr* neg = expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ expr_new_integer(-1), expr_copy(z) }, 2);
    return expr_new_function(expr_new_symbol(SYM_Plus),
                    (Expr*[]){ expr_new_integer(1), neg }, 2);
}
/* Sqrt[z] as Power[z, 1/2]. */
static Expr* sqrt_of(Expr* z) {
    return expr_new_function(expr_new_symbol(SYM_Power),
               (Expr*[]){ expr_copy(z), make_rational(1, 2) }, 2);
}

/* 0F1(; 1/2; z) and 0F1(; 3/2; z) at an exact rational z, written straight
 * into their final form: with s = 2 Sqrt[|z|],
 *     b = 1/2:  Cosh[s] (z > 0),     Cos[s] (z < 0)
 *     b = 3/2:  Sinh[s]/s (z > 0),   Sin[s]/s (z < 0)
 * and, regularized, times 1/Gamma(b) = 1/Sqrt[Pi] or 2/Sqrt[Pi]. The same
 * values try_reduce gives (Cosh[2 Sqrt[z]], Sinh[2 Sqrt[z]]/(2 Sqrt[z])), but
 * without the generic route there -- the PFQ rebuild, the cancellation, shift,
 * termination and classical-sum passes, Sqrt of a negative rational turned
 * into I Sqrt[-z], Sinh[I x] into I Sin[x], and for the regularized head a
 * second Times over the finished form -- which cost 4-5x the arithmetic
 * itself (0F1R(3/2; -2001/2) 105 us -> ~25 us). NULL when the call is not of
 * this shape (z = 0, a negative big integer, a symbolic z: the generic path). */
static Expr* hg_0f1_halfint_exact(const Expr* b, const Expr* z, int reg) {
    int64_t tw;
    if (!is_half_int(b, &tw) || (tw != 1 && tw != 3)) return NULL;
    Expr* az;                                   /* |z| */
    int sgn;
    int64_t n, d;
    if (z->type == EXPR_INTEGER) {
        if (z->data.integer == 0 || z->data.integer == INT64_MIN) return NULL;
        sgn = z->data.integer > 0 ? 1 : -1;
        az = expr_new_integer(z->data.integer > 0 ? z->data.integer : -z->data.integer);
    } else if (z->type == EXPR_BIGINT) {
        if (mpz_sgn(z->data.bigint) <= 0) return NULL;
        sgn = 1;
        az = expr_copy((Expr*)z);
    } else if (is_rational(z, &n, &d)) {
        if (n == INT64_MIN) return NULL;
        sgn = n > 0 ? 1 : -1;
        az = make_rational(n > 0 ? n : -n, d);
    } else {
        return NULL;
    }
    /* s = 2 Sqrt[|z|], evaluated once and shared by the numerator and 1/s */
    Expr* s = hg_eval(hg_times(expr_new_integer(2), sqrt_of(az)));
    expr_free(az);
    const char* fh = tw == 1 ? (sgn > 0 ? SYM_Cosh : SYM_Cos)
                             : (sgn > 0 ? SYM_Sinh : SYM_Sin);
    Expr* fac[4];
    size_t nf = 0;
    if (tw == 3) fac[nf++] = hg_inv(expr_copy(s));
    fac[nf++] = hg_fn(fh, (Expr*[]){ s }, 1);
    if (reg) {
        fac[nf++] = hg_fn(SYM_Power, (Expr*[]){ expr_new_symbol(SYM_Pi), make_rational(-1, 2) }, 2);
        if (tw == 3) fac[nf++] = expr_new_integer(2);
    }
    if (nf == 1) return hg_eval(fac[0]);
    return hg_eval(hg_fn(SYM_Times, fac, nf));
}

/* Recognise a handful of closed forms that need no new function heads.
 * Returns the evaluated elementary expression, or NULL if no rule matches.
 * Valid as analytic continuations for all z, so safe to run before the
 * numeric series. */
/* Does e equal the (reduced) rational num/den? */
static bool hg_is_rat(Expr* e, int64_t num, int64_t den) {
    Expr* r = make_rational(num, den);
    bool ok = expr_eq(e, r);
    expr_free(r);
    return ok;
}

/* `fn` -- the source of a pure function of one argument, e.g.
 * "ArcTan[Sqrt[#]]/Sqrt[#] &" -- applied to a copy of z, UNevaluated (the
 * caller of try_reduce evaluates its result). Templates keep the closed forms
 * below readable; they are parsed only when a shape has already matched. */
static Expr* hg_apply_tmpl(const char* fn, const Expr* z) {
    Expr* f = parse_expression(fn);
    if (!f) return NULL;
    return expr_new_function(f, (Expr*[]){ expr_copy((Expr*)z) }, 1);
}

/* Is z syntactically a negated quantity (a negative real number, or a
 * product with a negative numeric coefficient)? Picks between the two
 * equally valid spellings of an even-in-Sqrt[z] closed form -- Erf[Sqrt[-z]]
 * versus Erfi[Sqrt[z]], ArcTan versus ArcTanh -- so the printed form is the
 * real-looking one: 1F1(1/2;3/2;-x) -> Erf[Sqrt[x]], not Erfi[Sqrt[-x]]. */
static bool hg_negated(const Expr* z) {
    if (z->type == EXPR_INTEGER) return z->data.integer < 0;
    if (z->type == EXPR_REAL) return z->data.real < 0;
    int64_t n, d;
    if (is_rational((Expr*)z, &n, &d)) return n < 0;
    if (z->type == EXPR_FUNCTION && z->data.function.head->type == EXPR_SYMBOL &&
        z->data.function.head->data.symbol.name == SYM_Times &&
        z->data.function.arg_count >= 1)
        return hg_negated(z->data.function.args[0]);
    return false;
}

/* l - u evaluated equals the integer `v` exactly. */
static bool hg_diff_is(const Expr* l, const Expr* u, int64_t v) {
    Expr* neg = expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ expr_new_integer(-1), expr_copy((Expr*)u) }, 2);
    Expr* d = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
                    (Expr*[]){ expr_copy((Expr*)l), neg }, 2));
    bool ok = is_int_val(d, v);
    expr_free(d);
    return ok;
}

/* 1F1(a; a+1; z) for a half-integer or a positive integer, a = n/d.
 *
 * F_a(z) = 1F1(a; a+1; z) = a z^-a Int_0^z t^(a-1) e^t dt, and integrating
 * by parts gives the two-term recurrence
 *     F_(a+1) = (a+1) (E^z - F_a) / z,      F_(a-1) = E^z - z F_a / a,
 * so every half-integer a reaches F_(1/2) = Sqrt[Pi] Erfi[Sqrt[z]]/(2 Sqrt[z])
 * (written Erf[Sqrt[-z]] when z is a negated quantity) and every positive
 * integer reaches F_1 = (E^z - 1)/z. These match the reference system's
 * forms (1F1(-1/2;1/2;z) = E^z - Sqrt[Pi] Sqrt[z] Erfi[Sqrt[z]]).
 *
 * Other a are declined: the general closed form a (-z)^-a Gamma[a, 0, -z]
 * is correct but Gamma[a, w] has no numerics on its cut w < 0, so it would
 * turn a summable series at real z > 0 into an expression N cannot evaluate.
 * Evaluated and owned, or NULL. */
#define HG_1F1_MAX_STEPS 24
static Expr* hg_1f1_a_ap1(const Expr* a, const Expr* z) {
    int64_t n, d;
    if (!is_rational((Expr*)a, &n, &d)) return NULL;
    Expr* F;
    Expr* cur;                      /* the parameter F currently belongs to */
    int64_t steps;
    if (d == 2) {
        F = hg_negated(z)
            ? hg_apply_tmpl("(Sqrt[Pi] Erf[Sqrt[-#]]/(2 Sqrt[-#]))&", z)
            : hg_apply_tmpl("(Sqrt[Pi] Erfi[Sqrt[#]]/(2 Sqrt[#]))&", z);
        cur = make_rational(1, 2);
        steps = (n - 1) / 2;        /* n odd: a = 1/2 + steps */
    } else if (d == 1 && n >= 1) {
        F = hg_apply_tmpl("((E^# - 1)/#)&", z);
        cur = expr_new_integer(1);
        steps = n - 1;
    } else {
        return NULL;
    }
    if (!F || steps > HG_1F1_MAX_STEPS || steps < -HG_1F1_MAX_STEPS) {
        expr_free(F); expr_free(cur);
        return NULL;
    }
    F = eval_and_free(F);
    for (int64_t k = 0; k != steps; k += (steps > 0 ? 1 : -1)) {
        const char* rec = steps > 0 ? "((#1 + 1) (E^#3 - #2)/#3)&"      /* up   */
                                    : "(E^#3 - #3 #2/#1)&";              /* down */
        Expr* f = parse_expression(rec);
        Expr* call = expr_new_function(f, (Expr*[]){ expr_copy(cur), F, expr_copy((Expr*)z) }, 3);
        F = eval_and_free(call);
        Expr* nc = expr_new_function(expr_new_symbol(SYM_Plus),
                       (Expr*[]){ cur, expr_new_integer(steps > 0 ? 1 : -1) }, 2);
        cur = eval_and_free(nc);
    }
    expr_free(cur);
    return F;
}

static Expr* try_reduce(Expr* a, Expr* b, Expr* z) {
    size_t p = a->data.function.arg_count;
    size_t q = b->data.function.arg_count;
    Expr** au = a->data.function.args;
    Expr** bl = b->data.function.args;
    Expr* out = NULL;

    if (p == 0 && q == 0) {
        /* 0F0(;;z) = E^z */
        out = expr_new_function(expr_new_symbol(SYM_Exp), (Expr*[]){ expr_copy(z) }, 1);
    } else if (p == 1 && q == 0) {
        /* 1F0(a;;z) = (1 - z)^(-a) */
        Expr* nega = expr_new_function(expr_new_symbol(SYM_Times),
                         (Expr*[]){ expr_new_integer(-1), expr_copy(au[0]) }, 2);
        out = expr_new_function(expr_new_symbol(SYM_Power),
                  (Expr*[]){ one_minus(z), nega }, 2);
    } else if (p == 0 && q == 1) {
        int64_t tw;
        if (is_half_int(bl[0], &tw) && tw == 1) {
            /* 0F1(;1/2;z) = Cosh[2 Sqrt[z]] */
            Expr* arg = expr_new_function(expr_new_symbol(SYM_Times),
                            (Expr*[]){ expr_new_integer(2), sqrt_of(z) }, 2);
            out = expr_new_function(expr_new_symbol(SYM_Cosh), (Expr*[]){ arg }, 1);
        } else if (is_half_int(bl[0], &tw) && tw == 3) {
            /* 0F1(;3/2;z) = Sinh[2 Sqrt[z]] / (2 Sqrt[z]) */
            Expr* twosq = expr_new_function(expr_new_symbol(SYM_Times),
                              (Expr*[]){ expr_new_integer(2), sqrt_of(z) }, 2);
            Expr* sinh = expr_new_function(expr_new_symbol(SYM_Sinh),
                             (Expr*[]){ expr_copy(twosq) }, 1);
            Expr* inv = expr_new_function(expr_new_symbol(SYM_Power),
                            (Expr*[]){ twosq, expr_new_integer(-1) }, 2);
            out = expr_new_function(expr_new_symbol(SYM_Times),
                      (Expr*[]){ sinh, inv }, 2);
        }
    } else if (p == 1 && q == 1) {
        /* 1F1(1;2;z) = (E^z - 1) / z */
        if (is_int_val(au[0], 1) && is_int_val(bl[0], 2)) {
            Expr* em1 = expr_new_function(expr_new_symbol(SYM_Plus),
                            (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Exp),
                                           (Expr*[]){ expr_copy(z) }, 1),
                                       expr_new_integer(-1) }, 2);
            Expr* invz = expr_new_function(expr_new_symbol(SYM_Power),
                             (Expr*[]){ expr_copy(z), expr_new_integer(-1) }, 2);
            out = expr_new_function(expr_new_symbol(SYM_Times),
                      (Expr*[]){ em1, invz }, 2);
        } else if (hg_diff_is(bl[0], au[0], 1) && !is_nonpos_int(au[0], NULL)) {
            /* 1F1(a; a+1; z): incomplete gamma / error function. */
            out = hg_1f1_a_ap1(au[0], z);
        } else if (is_int_val(au[0], 1) && !is_nonpos_int(bl[0], NULL)) {
            /* Kummer: 1F1(1; c; z) = E^z 1F1(c-1; c; -z), the family above
             * with a = c - 1 (c = 2 was handled first; c - 1 a non-positive
             * integer would be a terminating series on the right but not on
             * the left, and is excluded with c itself). */
            Expr* cm1 = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
                            (Expr*[]){ expr_copy(bl[0]), expr_new_integer(-1) }, 2));
            Expr* mz = expr_new_function(expr_new_symbol(SYM_Times),
                            (Expr*[]){ expr_new_integer(-1), expr_copy(z) }, 2);
            Expr* mze = eval_and_free(mz);
            if (!is_nonpos_int(cm1, NULL)) {
                Expr* inner = hg_1f1_a_ap1(cm1, mze);
                if (inner)
                    out = expr_new_function(expr_new_symbol(SYM_Times),
                              (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Exp),
                                             (Expr*[]){ expr_copy(z) }, 1), inner }, 2);
            }
            expr_free(cm1); expr_free(mze);
        }
    } else if (p == 2 && q == 1) {
        int64_t tw;
        bool u11 = is_int_val(au[0], 1) && is_int_val(au[1], 1);
        bool u12 = (is_int_val(au[0], 1) && is_int_val(au[1], 2)) ||
                   (is_int_val(au[0], 2) && is_int_val(au[1], 1));
        int64_t gn, gd;
        bool rat3 = is_int_val(z, 1) && is_rational(au[0], &gn, &gd) &&
                    is_rational(au[1], &gn, &gd) && is_rational(bl[0], &gn, &gd) &&
                    !is_nonpos_int(bl[0], NULL);
        Expr* excess = NULL;
        if (rat3) {
            /* Gauss: 2F1(a,b;c;1) = G(c) G(c-a-b) / (G(c-a) G(c-b)) for
             * c - a - b > 0 (rational parameters, as the reference system
             * sums it; symbolic ones stay). */
            Expr* t = parse_expression("(#3 - #1 - #2)&");
            excess = eval_and_free(expr_new_function(t,
                         (Expr*[]){ expr_copy(au[0]), expr_copy(au[1]), expr_copy(bl[0]) }, 3));
            int64_t en, ed;
            if (!(is_rational(excess, &en, &ed) && en > 0)) rat3 = false;
            expr_free(excess);
        }
        if (rat3) {
            Expr* f = parse_expression(
                "(Gamma[#3] Gamma[#3 - #1 - #2] / (Gamma[#3 - #1] Gamma[#3 - #2]))&");
            out = expr_new_function(f, (Expr*[]){ expr_copy(au[0]), expr_copy(au[1]),
                                                  expr_copy(bl[0]) }, 3);
        } else if (u11 && is_int_val(bl[0], 2)) {
            /* 2F1(1,1;2;z) = -Log[1 - z] / z */
            Expr* lg = expr_new_function(expr_new_symbol(SYM_Log),
                           (Expr*[]){ one_minus(z) }, 1);
            Expr* invz = expr_new_function(expr_new_symbol(SYM_Power),
                             (Expr*[]){ expr_copy(z), expr_new_integer(-1) }, 2);
            out = expr_new_function(expr_new_symbol(SYM_Times),
                      (Expr*[]){ expr_new_integer(-1), lg, invz }, 3);
        } else if (u11 && is_half_int(bl[0], &tw) && tw == 1) {
            /* 2F1(1,1;1/2;z) = 1/(1-z) + Sqrt[z] ArcSin[Sqrt[z]] / (1-z)^(3/2).
             * (Central-binomial family, e.g. Sum[2^k/Binomial[2k,k],{k,0,Inf}].) */
            Expr* t1 = expr_new_function(expr_new_symbol(SYM_Power),
                           (Expr*[]){ one_minus(z), expr_new_integer(-1) }, 2);
            Expr* asin = expr_new_function(expr_new_symbol(SYM_ArcSin),
                             (Expr*[]){ sqrt_of(z) }, 1);
            Expr* omz32 = expr_new_function(expr_new_symbol(SYM_Power),
                              (Expr*[]){ one_minus(z), make_rational(-3, 2) }, 2);
            Expr* t2 = expr_new_function(expr_new_symbol(SYM_Times),
                           (Expr*[]){ sqrt_of(z), asin, omz32 }, 3);
            out = expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){ t1, t2 }, 2);
        } else if (u11 && is_half_int(bl[0], &tw) && tw == 3) {
            /* 2F1(1,1;3/2;z) = ArcSin[Sqrt[z]] / (Sqrt[z] Sqrt[1-z]). */
            Expr* asin = expr_new_function(expr_new_symbol(SYM_ArcSin),
                             (Expr*[]){ sqrt_of(z) }, 1);
            Expr* invsq = expr_new_function(expr_new_symbol(SYM_Power),
                              (Expr*[]){ sqrt_of(z), expr_new_integer(-1) }, 2);
            Expr* invomz = expr_new_function(expr_new_symbol(SYM_Power),
                               (Expr*[]){ one_minus(z), make_rational(-1, 2) }, 2);
            out = expr_new_function(expr_new_symbol(SYM_Times),
                      (Expr*[]){ asin, invsq, invomz }, 3);
        } else if (u12 && is_half_int(bl[0], &tw) && tw == 3) {
            /* 2F1(2,1;3/2;z) = 1/(2(1-z)) + ArcSin[Sqrt[z]] / (2 Sqrt[z] (1-z)^(3/2)).
             * (e.g. Sum[2^k/Binomial[2k,k],{k,1,Inf}] = 1 + Pi/2.) */
            Expr* t1 = expr_new_function(expr_new_symbol(SYM_Times),
                           (Expr*[]){ make_rational(1, 2),
                                      expr_new_function(expr_new_symbol(SYM_Power),
                                          (Expr*[]){ one_minus(z), expr_new_integer(-1) }, 2) }, 2);
            Expr* asin = expr_new_function(expr_new_symbol(SYM_ArcSin),
                             (Expr*[]){ sqrt_of(z) }, 1);
            Expr* invsq = expr_new_function(expr_new_symbol(SYM_Power),
                              (Expr*[]){ sqrt_of(z), expr_new_integer(-1) }, 2);
            Expr* omz32 = expr_new_function(expr_new_symbol(SYM_Power),
                              (Expr*[]){ one_minus(z), make_rational(-3, 2) }, 2);
            Expr* t2 = expr_new_function(expr_new_symbol(SYM_Times),
                           (Expr*[]){ make_rational(1, 2), asin, invsq, omz32 }, 4);
            out = expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){ t1, t2 }, 2);
        } else if (is_half_int(bl[0], &tw) && tw == 3 &&
                   ((hg_is_rat(au[0], 1, 2) && is_int_val(au[1], 1)) ||
                    (is_int_val(au[0], 1) && hg_is_rat(au[1], 1, 2)))) {
            /* 2F1(1/2, 1; 3/2; z) = ArcTanh[Sqrt[z]]/Sqrt[z]
             *                     = ArcTan[Sqrt[-z]]/Sqrt[-z]  (even in Sqrt). */
            out = hg_negated(z) ? hg_apply_tmpl("(ArcTan[Sqrt[-#]]/Sqrt[-#])&", z)
                                : hg_apply_tmpl("(ArcTanh[Sqrt[#]]/Sqrt[#])&", z);
        } else if (is_half_int(bl[0], &tw) && tw == 3 &&
                   hg_is_rat(au[0], 1, 2) && hg_is_rat(au[1], 1, 2)) {
            /* 2F1(1/2, 1/2; 3/2; z) = ArcSin[Sqrt[z]]/Sqrt[z]
             *                       = ArcSinh[Sqrt[-z]]/Sqrt[-z]. */
            out = hg_negated(z) ? hg_apply_tmpl("(ArcSinh[Sqrt[-#]]/Sqrt[-#])&", z)
                                : hg_apply_tmpl("(ArcSin[Sqrt[#]]/Sqrt[#])&", z);
        }
    } else if (p == 4 && q == 3) {
        /* Very-well-poised Ramanujan 1/Pi series (table-backed; general 1/Pi
         * summation is an open problem).  The classic central-binomial-cubed
         * family Sum[(4k+1) Binomial[2k,k]^3/(-64)^k] maps to
         *     4F3({1/2,1/2,1/2,5/4}, {1/4,1,1}, -1) = 2/Pi.
         * Matched as a multiset (parameter order is not canonical). */
        if (is_int_val(z, -1)) {
            int c_half = 0, c_54 = 0, other_u = 0;
            for (size_t i = 0; i < 4; i++) {
                if (hg_is_rat(au[i], 1, 2))      c_half++;
                else if (hg_is_rat(au[i], 5, 4)) c_54++;
                else                             other_u++;
            }
            int c_14 = 0, c_1 = 0, other_l = 0;
            for (size_t j = 0; j < 3; j++) {
                if (hg_is_rat(bl[j], 1, 4))   c_14++;
                else if (is_int_val(bl[j], 1)) c_1++;
                else                           other_l++;
            }
            if (c_half == 3 && c_54 == 1 && other_u == 0
                && c_14 == 1 && c_1 == 2 && other_l == 0) {
                out = expr_new_function(expr_new_symbol(SYM_Times),
                          (Expr*[]){ expr_new_integer(2),
                                     expr_new_function(expr_new_symbol(SYM_Power),
                                         (Expr*[]){ expr_new_symbol(SYM_Pi),
                                                    expr_new_integer(-1) }, 2) }, 2);
            }
        }
    }

    if (!out) return NULL;
    Expr* r = evaluate(out);
    expr_free(out);
    return r;
}

/* ------------------------------------------------------------------ */
/*  Numeric: machine double-complex                                    */
/* ------------------------------------------------------------------ */

/* Machine-precision numeric approximation of e into *out; sets *inexact if
 * any contributing leaf was inexact (Real / MPFR).  Returns false if e is
 * not a concrete number. */
static bool approx_machine(const Expr* e, double complex* out, bool* inexact) {
    if (e->type == EXPR_INTEGER) { *out = (double)e->data.integer; return true; }
    if (e->type == EXPR_BIGINT)  { *out = mpz_get_d(e->data.bigint); return true; }
    if (e->type == EXPR_REAL)    { *out = e->data.real; if (inexact) *inexact = true; return true; }
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR)    { *out = mpfr_get_d(e->data.mpfr, MPFR_RNDN);
                                   if (inexact) *inexact = true;
                                   return true; }
#endif
    int64_t nn, dd;
    if (is_rational((Expr*)e, &nn, &dd)) { *out = (double)nn / (double)dd; return true; }
    Expr *re, *im;
    if (is_complex((Expr*)e, &re, &im)) {
        double complex r, i;
        if (approx_machine(re, &r, inexact) && approx_machine(im, &i, inexact)) {
            *out = creal(r) + creal(i) * I;
            return true;
        }
    }
    return false;
}

/* ------------------------------------------------------------------ */
/*  Lower-parameter poles and the boundary point z = 1                 */
/* ------------------------------------------------------------------ */

#define HGPFQ_UNIT_MAXP 32

/* True when the number e is exactly zero: Integer 0, a Real / MPFR zero. */
static bool hg_is_zero_number(const Expr* e) {
    if (e->type == EXPR_INTEGER) return e->data.integer == 0;
    if (e->type == EXPR_REAL) return e->data.real == 0.0;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return mpfr_zero_p(e->data.mpfr) != 0;
#endif
    return false;
}

/* True when the parameter e HAS the value of a non-positive integer, exact or
 * inexact: Integer -n, a machine Real or MPFR whose value is integral and
 * <= 0, or a Complex of such with an exactly zero imaginary part. *v gets the
 * integer. The test is equality, not nearness: -1.0000001 is no pole (its
 * series has huge but finite terms), -1. is one, as -1 is. */
static bool hg_value_nonpos_int(const Expr* e, int64_t* v) {
    if (e->type == EXPR_INTEGER) {
        if (e->data.integer > 0) return false;
        *v = e->data.integer; return true;
    }
    if (e->type == EXPR_REAL) {
        double x = e->data.real;
        if (!(x <= 0.0) || x != floor(x) || x < -9.0e15) return false;
        *v = (int64_t)x; return true;
    }
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) {
        if (!mpfr_integer_p(e->data.mpfr) || mpfr_sgn(e->data.mpfr) > 0 ||
            mpfr_cmp_d(e->data.mpfr, -9.0e15) < 0) return false;
        *v = (int64_t)mpfr_get_d(e->data.mpfr, MPFR_RNDN); return true;
    }
#endif
    Expr *re, *im;
    if (is_complex((Expr*)e, &re, &im) && hg_is_zero_number(im))
        return hg_value_nonpos_int(re, v);
    return false;
}

/* A lower parameter at a non-positive integer -n is a pole of the series:
 * the coefficient of z^(n+1) divides by (b)_(n+1) = 0 -- unless an upper
 * parameter -m with m <= n ends the series first (a polynomial, summed by
 * the termination step or the numeric kernels). The rule is the same for an
 * exact and an inexact parameter (Hypergeometric1F1[1, 0, z] and
 * Hypergeometric2F1[1, 1, -2., 0.5] are ComplexInfinity, audit
 * Hypergeometric1F1#2 / 2F1#3), and the same for every p and q. The value at
 * z = 0 is still 1. NULL when there is no unterminated pole. */
static Expr* hg_lower_pole(const Expr* a, const Expr* b, const Expr* z) {
    if (hg_is_zero_number(z)) return NULL;
    int64_t worst = 1, v;                 /* the pole nearest 0: the first zero */
    for (size_t j = 0; j < b->data.function.arg_count; j++)
        if (hg_value_nonpos_int(b->data.function.args[j], &v) && (worst == 1 || v > worst))
            worst = v;
    if (worst > 0) return NULL;
    for (size_t i = 0; i < a->data.function.arg_count; i++)
        if (hg_value_nonpos_int(a->data.function.args[i], &v) && v >= worst)
            return NULL;                  /* terminates at or before the pole */
    return expr_new_symbol(SYM_ComplexInfinity);
}

/* Sign of the real part and zero-ness of the imaginary part of a number
 * (Integer, BigInt, Rational, Real, MPFR, or Complex of those). */
static bool hg_number_parts(Expr* v, int* re_sign, bool* im_zero) {
    Expr *re, *im;
    if (is_complex(v, &re, &im)) {
        bool dummy;
        if (!hg_number_parts(re, re_sign, &dummy)) return false;
        int is; bool d2;
        if (!hg_number_parts(im, &is, &d2)) return false;
        *im_zero = (is == 0);
        return true;
    }
    *im_zero = true;
    int64_t n, d;
    if (v->type == EXPR_INTEGER) { *re_sign = (v->data.integer > 0) - (v->data.integer < 0); return true; }
    if (v->type == EXPR_BIGINT)  { *re_sign = mpz_sgn(v->data.bigint); return true; }
    if (v->type == EXPR_REAL)    { *re_sign = (v->data.real > 0.0) - (v->data.real < 0.0); return true; }
#ifdef USE_MPFR
    if (v->type == EXPR_MPFR)    { *re_sign = mpfr_sgn(v->data.mpfr); return true; }
#endif
    if (is_rational(v, &n, &d))  { *re_sign = (n > 0) - (n < 0); return true; }
    return false;
}

/* Sign of Gamma(x) for a real x that is not a pole: + for x > 0, and
 * (-1)^(floor(-x) + 1) on (-n-1, -n). */
static int hg_gamma_sign(double x) {
    if (x > 0.0) return 1;
    return ((long long)floor(-x) % 2 == 0) ? -1 : 1;
}

/* p+1Fp at z = 1 where its series diverges: s = sum b - sum a with Re s <= 0
 * and no terminating upper parameter (a lower pole was answered before).
 * The terms are c_n ~ K n^(-s-1), K = prod Gamma(b) / prod Gamma(a) != 0, and
 * F(z) ~ K Gamma(-s) (1 - z)^s as z -> 1 (log(1/(1-z)) for s = 0), so:
 *   Re s < 0, or s = 0:   |F| -> Infinity. When every term is real (each
 *       non-real parameter has its conjugate on the same side) the partial
 *       sums run to sign(K) Infinity; otherwise ComplexInfinity.
 *   Re s = 0, s != 0:     the partial sums (and F(z) as z -> 1) stay bounded
 *       and oscillate like n^(-i Im s): there is no limit, Indeterminate.
 * The same answer for an exact 1 and an inexact 1, exact or inexact
 * parameters, every p: the analysis needs only s and K's sign. NULL when Re s
 * > 0 (the series converges), the parameters are not numbers, or the call is
 * not p+1Fp at z = 1. */
static Expr* hg_unit_point(const Expr* a, const Expr* b, const Expr* z) {
    size_t p = a->data.function.arg_count, q = b->data.function.arg_count;
    if (p != q + 1) return NULL;
    bool one = (z->type == EXPR_INTEGER && z->data.integer == 1) ||
               (z->type == EXPR_REAL && z->data.real == 1.0);
#ifdef USE_MPFR
    one = one || (z->type == EXPR_MPFR && mpfr_cmp_ui(z->data.mpfr, 1) == 0);
#endif
    if (!one || p > HGPFQ_UNIT_MAXP) return NULL;
    double complex pa[HGPFQ_UNIT_MAXP], pb[HGPFQ_UNIT_MAXP];
    int64_t v;
    for (size_t i = 0; i < p; i++) {
        if (!approx_machine(a->data.function.args[i], &pa[i], NULL)) return NULL;
        if (hg_value_nonpos_int(a->data.function.args[i], &v)) return NULL;   /* polynomial */
    }
    for (size_t j = 0; j < q; j++)
        if (!approx_machine(b->data.function.args[j], &pb[j], NULL)) return NULL;
    /* s, evaluated (exactly for exact parameters, at the parameters' own
     * precision otherwise): Re s = 0 must be decided exactly. */
    Expr** terms = malloc(sizeof(Expr*) * (p + q));
    for (size_t j = 0; j < q; j++) terms[j] = HG_CP(b->data.function.args[j]);
    for (size_t i = 0; i < p; i++) terms[q + i] = hg_neg(HG_CP(a->data.function.args[i]));
    Expr* s = hg_eval(hg_fn(SYM_Plus, terms, p + q));
    free(terms);
    int re_sign; bool im_zero;
    bool known = hg_number_parts(s, &re_sign, &im_zero);
    expr_free(s);
    if (!known || re_sign > 0) return NULL;
    /* Are all terms real? Pair every non-real parameter with its conjugate. */
    bool real_terms = true;
    int sign = 1;
    for (int side = 0; side < 2 && real_terms; side++) {
        double complex* x = side ? pb : pa;
        size_t cnt = side ? q : p;
        bool used[HGPFQ_UNIT_MAXP] = { false };
        for (size_t i = 0; i < cnt && real_terms; i++) {
            if (used[i]) continue;
            if (cimag(x[i]) == 0.0) { sign *= hg_gamma_sign(creal(x[i])); continue; }
            bool found = false;
            for (size_t j = i + 1; j < cnt && !found; j++)
                if (!used[j] && creal(x[j]) == creal(x[i]) && cimag(x[j]) == -cimag(x[i]))
                    used[j] = found = true;       /* Gamma(x) Gamma(conj x) > 0 */
            real_terms = found;
        }
    }
    if (re_sign == 0 && !im_zero) return expr_new_symbol(SYM_Indeterminate);
    if (!real_terms) return expr_new_symbol(SYM_ComplexInfinity);
    if (sign > 0) return expr_new_symbol(SYM_Infinity);
    return hg_fn(SYM_Times, (Expr*[]){ expr_new_integer(-1), expr_new_symbol(SYM_Infinity) }, 2);
}

/* True if z is (near) a non-positive integer -- a lower-parameter pole. */
static bool near_nonpos_int(double complex z) {
    if (fabs(cimag(z)) > 1e-9) return false;
    double r = creal(z);
    return r <= 1e-9 && fabs(r - round(r)) < 1e-9;
}

static Expr* machine_sum(double complex zc,
                         const double complex* ac, size_t p,
                         const double complex* bc, size_t q,
                         bool all_real, double* lost_bits) {
    double complex term = 1.0, sum = 1.0;
    double maxmag = 1.0;
    int settled = 0;
    bool converged = false;
    *lost_bits = 0.0;
    for (long k = 0; k < HGPFQ_MACHINE_MAX_TERMS; k++) {
        double complex fac = zc / (double)(k + 1);
        for (size_t i = 0; i < p; i++) fac *= (ac[i] + (double)k);
        for (size_t j = 0; j < q; j++) {
            double complex d = bc[j] + (double)k;
            if (cabs(d) < 1e-300) return NULL;   /* denominator pole */
            fac /= d;
        }
        term *= fac;
        double tm = cabs(term);
        if (tm > maxmag) maxmag = tm;
        sum += term;
        if (cabs(term) <= cabs(sum) * 1e-16 || term == 0.0) {
            if (++settled >= 2 || term == 0.0) { converged = true; break; }
        } else {
            settled = 0;
        }
        if (!isfinite(creal(sum)) || !isfinite(cimag(sum))) return NULL;
    }
    /* A sum cut off at the term cap is not the value (2F1 at 1 - 2^-23 needs
     * ~10^8 terms): no answer, rather than the partial sum. */
    if (!converged) return NULL;
    /* How much of the double's precision this summation has already destroyed.
     * The series is alternating for negative real z, so its terms grow far past
     * the value they sum to (|term|_max ~ e^|z| for the confluent cases); every
     * bit of that excess magnitude is a bit of the answer that cancelled away
     * and cannot be recovered by summing more carefully in the same precision.
     * The caller re-sums in MPFR when this is large -- reporting it here rather
     * than guessing from |z| keeps the estimate exact for every p, q and every
     * parameter set, including the ones where no cancellation happens at all. */
    double as = cabs(sum);
    if (as > 0.0 && maxmag > as) *lost_bits = log2(maxmag / as);

    if (all_real && cimag(sum) == 0.0) return expr_new_real(creal(sum));
    return make_complex(expr_new_real(creal(sum)), expr_new_real(cimag(sum)));
}

/* ------------------------------------------------------------------ */
/*  Numeric: MPFR (real & complex via (re,im) pairs)                   */
/* ------------------------------------------------------------------ */

#ifdef USE_MPFR
typedef struct { mpfr_t re, im; } cpx_t;

static void cpx_init(cpx_t* c, mpfr_prec_t bits) { mpfr_init2(c->re, bits); mpfr_init2(c->im, bits); }
static void cpx_clear(cpx_t* c) { mpfr_clear(c->re); mpfr_clear(c->im); }
static void cpx_set(cpx_t* d, const cpx_t* s) {
    mpfr_set(d->re, s->re, MPFR_RNDN); mpfr_set(d->im, s->im, MPFR_RNDN);
}
static void cpx_add(cpx_t* o, const cpx_t* x, const cpx_t* y) {
    mpfr_add(o->re, x->re, y->re, MPFR_RNDN);
    mpfr_add(o->im, x->im, y->im, MPFR_RNDN);
}
/* o = x * y  (o must not alias x or y) */
static void cpx_mul(cpx_t* o, const cpx_t* x, const cpx_t* y, mpfr_prec_t bits) {
    mpfr_t t1, t2;
    mpfr_init2(t1, bits); mpfr_init2(t2, bits);
    mpfr_mul(t1, x->re, y->re, MPFR_RNDN);
    mpfr_mul(t2, x->im, y->im, MPFR_RNDN);
    mpfr_sub(t1, t1, t2, MPFR_RNDN);          /* re = xr*yr - xi*yi */
    mpfr_mul(o->im, x->re, y->im, MPFR_RNDN);
    mpfr_mul(t2, x->im, y->re, MPFR_RNDN);
    mpfr_add(o->im, o->im, t2, MPFR_RNDN);    /* im = xr*yi + xi*yr */
    mpfr_set(o->re, t1, MPFR_RNDN);
    mpfr_clear(t1); mpfr_clear(t2);
}
/* o = x / y */
static void cpx_div(cpx_t* o, const cpx_t* x, const cpx_t* y) {
    mpfr_complex_div(o->re, o->im, x->re, x->im, y->re, y->im);
}
/* magnitude proxy max(|re|,|im|) into m */
static void cpx_absmax(mpfr_t m, const cpx_t* x) {
    mpfr_abs(m, x->re, MPFR_RNDN);
    mpfr_t t; mpfr_init2(t, mpfr_get_prec(m));
    mpfr_abs(t, x->im, MPFR_RNDN);
    if (mpfr_cmp(t, m) > 0) mpfr_set(m, t, MPFR_RNDN);
    mpfr_clear(t);
}

/* Extract e into a cpx pair at `bits` precision; false if not numeric. */
static bool cpx_from_expr(const Expr* e, cpx_t* c, mpfr_prec_t bits) {
    cpx_init(c, bits);
    bool inexact = false;
    if (!get_approx_mpfr(e, c->re, c->im, &inexact)) { cpx_clear(c); return false; }
    return true;
}

/* The series summed at target_bits + guard working bits. The guard must cover
 * the cancellation, log2(max |term| / |sum|) bits, which is not known until
 * the sum is done: an alternating series at large |z| loses far more than the
 * default 64 (0F1(; 2; -10^10) loses ~290000), and a sum that kept its rounding
 * as the answer came back with no correct digit and a full precision tag
 * (audit Hypergeometric0F1#1). So the peak term is tracked, and a loss beyond
 * the guard re-sums once with a guard that covers it, or -- past
 * HGPFQ_MPFR_MAX_LOSS bits, where that re-sum would cost too much -- declines
 * (NULL): no value rather than a wrong one. */
#define HGPFQ_MPFR_MAX_LOSS 4096
static Expr* hgpfq_mpfr_sum_g(const Expr* z, Expr* a, Expr* b,
                              size_t p, size_t q, long target_bits, long guard);
static Expr* hgpfq_mpfr_sum(const Expr* z, Expr* a, Expr* b,
                            size_t p, size_t q, long target_bits) {
    return hgpfq_mpfr_sum_g(z, a, b, p, q, target_bits, 64);
}
static Expr* hgpfq_mpfr_sum_g(const Expr* z, Expr* a, Expr* b,
                              size_t p, size_t q, long target_bits, long guard) {
    mpfr_prec_t work = (mpfr_prec_t)(target_bits + guard);

    cpx_t zc, *ac = NULL, *bc = NULL;
    if (!cpx_from_expr(z, &zc, work)) return NULL;
    if (p) ac = malloc(sizeof(cpx_t) * p);
    if (q) bc = malloc(sizeof(cpx_t) * q);
    bool ok = true;
    /* Track how many entries were successfully initialised; a failing
     * cpx_from_expr clears its own slot, so on the error path we must clear
     * exactly the prior survivors (else their mpfr_t limbs leak). */
    size_t na = 0, nb = 0;
    for (size_t i = 0; i < p && ok; i++) {
        ok = cpx_from_expr(a->data.function.args[i], &ac[i], work);
        if (ok) na++;
    }
    for (size_t j = 0; j < q && ok; j++) {
        ok = cpx_from_expr(b->data.function.args[j], &bc[j], work);
        if (ok) nb++;
    }
    if (!ok) {
        cpx_clear(&zc);
        for (size_t i = 0; i < na; i++) cpx_clear(&ac[i]);
        for (size_t j = 0; j < nb; j++) cpx_clear(&bc[j]);
        free(ac); free(bc);
        return NULL;
    }

    cpx_t term, sum, fac, tmp, num;
    cpx_init(&term, work); cpx_init(&sum, work);
    cpx_init(&fac, work);  cpx_init(&tmp, work); cpx_init(&num, work);
    mpfr_set_ui(term.re, 1, MPFR_RNDN); mpfr_set_ui(term.im, 0, MPFR_RNDN);
    mpfr_set_ui(sum.re, 1, MPFR_RNDN);  mpfr_set_ui(sum.im, 0, MPFR_RNDN);

    mpfr_t tmag, smag, thr, peak;
    mpfr_init2(tmag, work); mpfr_init2(smag, work); mpfr_init2(thr, work);
    mpfr_init2(peak, 64);
    mpfr_set_ui(peak, 1, MPFR_RNDN);                  /* the k = 0 term */

    bool failed = false;
    int settled = 0;
    long k = 0;
    /* A cap the series cannot reach is decided up front: if the term ratio
     * |z|/(K+1) prod|a_i + K| / prod|b_j + K| is still >= 1 at K = the cap,
     * the terms are still growing there and the sum cannot settle, so the
     * 10^6 MPFR iterations would only end in the same NULL (HermiteH[-1.*^308,
     * 10.] spent 13 s here: numeric-tower review G10). A terminating series (an
     * upper parameter a non-positive integer above -K) is exempt. */
    {
        double K = (double)HGPFQ_MPFR_MAX_TERMS, r;
        bool terminating = false;
        r = hypot(mpfr_get_d(zc.re, MPFR_RNDN), mpfr_get_d(zc.im, MPFR_RNDN)) / (K + 1.0);
        for (size_t i = 0; i < p; i++) {
            double ar = mpfr_get_d(ac[i].re, MPFR_RNDN), ai = mpfr_get_d(ac[i].im, MPFR_RNDN);
            if (ai == 0.0 && ar <= 0.0 && ar == floor(ar) && -ar < K) terminating = true;
            r *= hypot(ar + K, ai);
        }
        for (size_t j = 0; j < q; j++)
            r /= hypot(mpfr_get_d(bc[j].re, MPFR_RNDN) + K, mpfr_get_d(bc[j].im, MPFR_RNDN));
        if (!terminating && !(r < 1.0)) failed = true;
        /* The same for the cancellation.  For p <= q the terms peak at
         * k* ~ |z|^(1/nu), nu = q - p + 1, near 2^(nu k* / ln 2), and the value
         * grows only like exp(nu Re z^(1/nu)) (or algebraically when that
         * is negative), so ~ nu |z|^(1/nu) (1 - max(0, cos(arg z/nu)))/ln 2
         * bits cancel: 5818 for 2F2(1/2, 1/2; 3/2, 3/2; -4033) (measured
         * ~5800).  Past the arb ladder's last rung (NB_PFQ_MAX_WP = 65536
         * working bits) neither the MPFR series (capped at
         * HGPFQ_MPFR_MAX_LOSS) nor arb can carry it, and the arb ladder would
         * climb four rungs of ~k* terms first: 16 s to decline 2F2(1/2, 1/2;
         * 3/2, 3/2; -17^4) (estimate 120500 bits), so PossibleZeroQ of the
         * Erf[x^2]/x antiderivative x^2 2F2(..; -x^4) spent a minute on its
         * samples.  Decline at once. */
        if (!terminating && !failed && p <= q) {
            double zr = mpfr_get_d(zc.re, MPFR_RNDN), zi = mpfr_get_d(zc.im, MPFR_RNDN);
            double nu = (double)(q - p + 1);
            double c = cos(atan2(zi, zr) / nu);
            double loss = nu * pow(hypot(zr, zi), 1.0 / nu) * (1.0 - (c > 0.0 ? c : 0.0)) / M_LN2;
            if (loss > 65536.0) failed = true;
        }
    }
    for (; k < HGPFQ_MPFR_MAX_TERMS && !failed; k++) {
        /* fac = z / (k+1) * prod(a_i + k) / prod(b_j + k) */
        cpx_set(&fac, &zc);
        mpfr_div_ui(fac.re, fac.re, (unsigned long)(k + 1), MPFR_RNDN);
        mpfr_div_ui(fac.im, fac.im, (unsigned long)(k + 1), MPFR_RNDN);
        for (size_t i = 0; i < p; i++) {
            cpx_set(&tmp, &ac[i]);
            mpfr_add_ui(tmp.re, tmp.re, (unsigned long)k, MPFR_RNDN);
            cpx_mul(&num, &fac, &tmp, work);
            cpx_set(&fac, &num);
        }
        for (size_t j = 0; j < q; j++) {
            cpx_set(&tmp, &bc[j]);
            mpfr_add_ui(tmp.re, tmp.re, (unsigned long)k, MPFR_RNDN);
            cpx_div(&num, &fac, &tmp);
            cpx_set(&fac, &num);
            if (mpfr_nan_p(fac.re) || mpfr_inf_p(fac.re) ||
                mpfr_nan_p(fac.im) || mpfr_inf_p(fac.im)) { failed = true; break; }
        }
        if (failed) break;
        cpx_mul(&num, &term, &fac, work);   /* term *= fac */
        cpx_set(&term, &num);
        cpx_add(&sum, &sum, &term);

        cpx_absmax(tmag, &term);
        if (mpfr_cmp(tmag, peak) > 0) mpfr_set(peak, tmag, MPFR_RNDU);
        cpx_absmax(smag, &sum);
        mpfr_mul_2si(thr, smag, -(long)work, MPFR_RNDN);   /* |sum| * 2^-work */
        if (mpfr_cmp(tmag, thr) <= 0) { if (++settled >= 2) break; }
        else settled = 0;
    }

    Expr* result = NULL;
    long lost = 0;
    if (!failed && k < HGPFQ_MPFR_MAX_TERMS) {
        cpx_absmax(smag, &sum);
        if (mpfr_zero_p(smag)) lost = HGPFQ_MPFR_MAX_LOSS + 1;
        else {
            long ep = mpfr_get_exp(peak), es = mpfr_get_exp(smag);
            lost = ep > es ? ep - es + 1 : 0;
        }
        if (lost > guard - 16) failed = true;          /* re-sum below */
    }
    if (!failed && k < HGPFQ_MPFR_MAX_TERMS) {
        mpfr_t orr, oii;
        mpfr_init2(orr, (mpfr_prec_t)target_bits);
        mpfr_init2(oii, (mpfr_prec_t)target_bits);
        mpfr_set(orr, sum.re, MPFR_RNDN);
        mpfr_set(oii, sum.im, MPFR_RNDN);
        result = numeric_mpfr_make_complex(orr, oii);
        mpfr_clear(orr); mpfr_clear(oii);
    }

    mpfr_clear(tmag); mpfr_clear(smag); mpfr_clear(thr); mpfr_clear(peak);
    cpx_clear(&term); cpx_clear(&sum); cpx_clear(&fac); cpx_clear(&tmp); cpx_clear(&num);
    cpx_clear(&zc);
    for (size_t i = 0; i < p; i++) cpx_clear(&ac[i]);
    for (size_t j = 0; j < q; j++) cpx_clear(&bc[j]);
    free(ac); free(bc);
    if (!result && lost > guard - 16) {
        /* The measured loss is exact only when the sum kept some correct bits.
         * When the cancellation swallowed the whole working precision, the sum
         * is rounding noise ~ peak 2^-work and the measurement reads ~ work:
         * a lower bound, not the loss.  Re-summing at lost + 64 then climbed by
         * ~ target bits a pass -- 17 passes, 1.4 s, before 2F2(1/2, 1/2; 3/2,
         * 3/2; -4033) (true loss ~ 5800 bits) declined, and every evaluator
         * pass over the unevaluated head paid it again.  So such a guard at
         * least doubles (a handful of passes, the last one dominating), clamped
         * to the HGPFQ_MPFR_MAX_LOSS pass that decides the decline. */
        long next = lost + 64;
        if (lost >= (long)work - 16 && next < 2 * guard) next = 2 * guard;
        /* A deep cancellation goes to arb first, once (from the first pass):
         * its rigorous ball needs no loss measurement, its summation is ~100x
         * faster at thousands of bits, and it is not capped at
         * HGPFQ_MPFR_MAX_LOSS -- that 2F2 takes ~30 ms.  The lower-parameter
         * poles were excluded by the caller. */
        if (guard == 64 && next > 256) {
            Expr* v = flint_num_pfq((const Expr* const*)a->data.function.args, p,
                                    (const Expr* const*)b->data.function.args, q,
                                    z, target_bits, target_bits + next);
            if (v) return v;
        }
        if (lost > HGPFQ_MPFR_MAX_LOSS || guard >= HGPFQ_MPFR_MAX_LOSS + 64) return NULL;
        if (next > HGPFQ_MPFR_MAX_LOSS + 64) next = HGPFQ_MPFR_MAX_LOSS + 64;
        return hgpfq_mpfr_sum_g(z, a, b, p, q, target_bits, next);
    }
    return result;
}
/* Round a high-precision sum back down to machine precision, preserving the
 * shape (bare real, or Complex[re, im]).  Returns NULL if `e` is not one of
 * those forms, in which case the caller keeps the plain machine result. */
static double hgpfq_num_to_d(const Expr* e) {
    switch (e->type) {
        case EXPR_REAL:    return e->data.real;
        case EXPR_INTEGER: return (double)e->data.integer;
        case EXPR_MPFR:    return mpfr_get_d(e->data.mpfr, MPFR_RNDN);
        default:           return 0.0;
    }
}
static bool hgpfq_is_num(const Expr* e) {
    return e->type == EXPR_REAL || e->type == EXPR_INTEGER || e->type == EXPR_MPFR;
}
static Expr* hgpfq_demote_to_machine(Expr* e) {
    if (hgpfq_is_num(e)) return expr_new_real(hgpfq_num_to_d(e));
    Expr *re = NULL, *im = NULL;
    if (is_complex(e, &re, &im) && hgpfq_is_num(re) && hgpfq_is_num(im))
        return make_complex(expr_new_real(hgpfq_num_to_d(re)),
                            expr_new_real(hgpfq_num_to_d(im)));
    return NULL;
}
#endif /* USE_MPFR */

/* ------------------------------------------------------------------ */
/*  Numeric dispatch                                                   */
/* ------------------------------------------------------------------ */

#ifdef USE_FLINT
#define HG_HAVE_CERTIFIED 1
#else
#define HG_HAVE_CERTIFIED 0
#endif

/* True when every leaf of the call is a number (Integer, BigInt, Rational,
 * Real, MPFR, or a Complex of those) and at least one is inexact: a NUMERIC
 * call, which only the numeric evaluator may answer. The symbolic rewrites
 * (the terminating polynomial, the closed forms) evaluated at an inexact point
 * are numerically unsound -- the explicit degree-700 polynomial of issue #195
 * summed in double precision returned 4.8*10^337 for -2.9*10^102 -- so a
 * numeric call never reaches them. */
static bool hg_numeric_inexact_call(const Expr* a, const Expr* b, const Expr* z) {
    double complex v;
    bool inexact = false;
    if (!approx_machine(z, &v, &inexact)) return false;
    for (size_t i = 0; i < a->data.function.arg_count; i++)
        if (!approx_machine(a->data.function.args[i], &v, &inexact)) return false;
    for (size_t j = 0; j < b->data.function.arg_count; j++)
        if (!approx_machine(b->data.function.args[j], &v, &inexact)) return false;
    return inexact;
}

static Expr* try_numeric(Expr* a, Expr* b, Expr* z, int reg) {
    size_t p = a->data.function.arg_count;
    size_t q = b->data.function.arg_count;

    /* The certified evaluator (arb, src/flint_num_bridge.c): every numeric
     * shape, at the governing precision of the arguments, with the working
     * precision raised until the ball certifies it -- a machine call answers
     * a machine number correct to the last bits, an MPFR call that many
     * correct bits. NULL means no certified value exists: the call stays
     * unevaluated rather than printing digits nobody computed. */
    if (HG_HAVE_CERTIFIED) {
        Expr* v = flint_num_hyp_certified(FLINT_HYP_PFQ, reg,
                                          (const Expr* const*)a->data.function.args, p,
                                          (const Expr* const*)b->data.function.args, q, z);
        if (v) return v;
#ifdef USE_MPFR
        /* A real z so large that 0F1 ~ e^(2 Sqrt[z]) leaves even the MPFR
         * exponent range: Overflow[], announced, as Exp[2.*^150] is -- not an
         * unevaluated PFQ (Hypergeometric0F1#4 of the 2026-11 audit). */
        if (p == 0 && q == 1 && !reg) {
            double zd = NAN;
            if (z->type == EXPR_REAL) zd = z->data.real;
            else if (z->type == EXPR_MPFR) zd = mpfr_get_d(z->data.mpfr, MPFR_RNDN);
            if (zd > 0.0 && 2.0 * sqrt(zd) / M_LN2 > (double)mpfr_get_emax()) {
                Expr* inf = expr_new_mpfr_bits(53);
                mpfr_set_inf(inf->data.mpfr, 1);
                return numeric_sanitize_nonfinite(inf);
            }
        }
#endif
        return NULL;
    }
    /* Without FLINT: the series and MPFR re-sums below (no regularized form). */
    if (reg) return NULL;

    /* Machine extraction of z and all parameters: gating + machine path. */
    double complex zc; bool inexact = false;
    if (!approx_machine(z, &zc, &inexact)) return NULL;

    double complex* ac = p ? malloc(sizeof(double complex) * p) : NULL;
    double complex* bc = q ? malloc(sizeof(double complex) * q) : NULL;
    bool all_real = (cimag(zc) == 0.0);
    bool ok = true;
    for (size_t i = 0; i < p && ok; i++) {
        ok = approx_machine(a->data.function.args[i], &ac[i], &inexact);
        if (ok && cimag(ac[i]) != 0.0) all_real = false;
    }
    for (size_t j = 0; j < q && ok; j++) {
        ok = approx_machine(b->data.function.args[j], &bc[j], &inexact);
        if (ok && cimag(bc[j]) != 0.0) all_real = false;
        if (ok && near_nonpos_int(bc[j])) ok = false;   /* lower-parameter pole */
    }
    if (!ok || !inexact) { free(ac); free(bc); return NULL; }

#ifdef USE_MPFR
    /* 2F1 at arbitrary precision OUTSIDE the unit disc: arb's kernel is the
     * principal-branch analytic continuation. On the cut (1, Infinity) it is
     * continuous from below -- the convention the machine kernel and the
     * reference use (2F1(1/2 + I/10, 1/2; 1; 2) equals the value at 2 - 0 I,
     * checked against 2 -+ 10^-13 I) -- so the cut is taken too: a complex
     * parameter with z > 1 stayed unevaluated (Hypergeometric2F1#2 of the
     * 2026-11 audit). The machine twin covers real parameters (hg_machine_pfq);
     * without this, N[2F1(...; -1), 20] stayed unevaluated where the machine N
     * gave a number. */
    if (p == 2 && q == 1 && cabs(zc) >= 1.0 - 1e-12) {
        long gov = numeric_min_inexact_bits(z);
        for (size_t i = 0; i < p; i++) {
            long bi = numeric_min_inexact_bits(a->data.function.args[i]);
            if (bi > 0 && (gov == 0 || bi < gov)) gov = bi;
        }
        long bj = numeric_min_inexact_bits(b->data.function.args[0]);
        if (bj > 0 && (gov == 0 || bj < gov)) gov = bj;
        Expr* v = flint_num_hyp2f1(a->data.function.args[0], a->data.function.args[1],
                                   b->data.function.args[0], z);
        /* A machine-precision call (the machine kernel declined it, e.g. a
         * complex parameter) still answers a machine number. */
        if (v && gov <= 53) {
            Expr* dn = hgpfq_demote_to_machine(v);
            expr_free(v);
            v = dn;
        }
        if (v) { free(ac); free(bc); return v; }
    }
#endif

    /* 0F1 through arb (acb_hypgeom_0f1: Bessel asymptotics at large |z|), at
     * every precision: the series below cancels ~2 sqrt|z| / ln 2 bits for
     * z < 0 (audit Hypergeometric0F1#1). A machine call answers a machine
     * number while the value fits a double, else the extended-exponent
     * number arb returned (the machine-overflow convention). */
#ifdef USE_MPFR
    if (p == 0 && q == 1) {
        long gov = numeric_min_inexact_bits(z);
        long bj = numeric_min_inexact_bits(b->data.function.args[0]);
        if (bj > 0 && (gov == 0 || bj < gov)) gov = bj;
        Expr* v = flint_num_hyp0f1(b->data.function.args[0], z);
        if (v && gov <= 53) {
            Expr* dn = hgpfq_demote_to_machine(v);
            Expr *dre = NULL, *dim = NULL;
            bool fits = dn != NULL;
            if (fits && dn->type == EXPR_REAL)
                fits = isfinite(dn->data.real) && dn->data.real != 0.0;
            else if (fits && is_complex(dn, &dre, &dim))
                fits = isfinite(dre->data.real) && isfinite(dim->data.real) &&
                       (dre->data.real != 0.0 || dim->data.real != 0.0);
            if (fits) { expr_free(v); v = dn; }
            else expr_free(dn);
        }
        if (v) { free(ac); free(bc); return v; }
        /* A real z so large that 0F1 ~ e^(2 Sqrt[z]) leaves even the MPFR
         * exponent range (arb declines there): Overflow[], announced, as
         * Exp[2.*^150] is -- not an unevaluated PFQ (Hypergeometric0F1#4). */
        {
            double zd = NAN;
            if (z->type == EXPR_REAL) zd = z->data.real;
            else if (z->type == EXPR_MPFR) zd = mpfr_get_d(z->data.mpfr, MPFR_RNDN);
            if (zd > 0.0 && 2.0 * sqrt(zd) / M_LN2 > (double)mpfr_get_emax()) {
                Expr* inf = expr_new_mpfr_bits(53);
                mpfr_set_inf(inf->data.mpfr, 1);
                free(ac); free(bc);
                return numeric_sanitize_nonfinite(inf);
            }
        }
    }
#endif

    /* p+1Fp, p >= 2, on or outside the unit circle: the analytic continuation
     * (flint_num_pfq_continued -- the 1/z connection formula, Taylor
     * continuation of the ODE near |z| = 1, the Hurwitz-zeta tail at z = 1),
     * principal branch with the cut from below as for 2F1 above. A machine
     * call that reached here (the machine kernel declined: e.g. an MPFR
     * parameter beside a machine z) answers a machine number. z = 1 with
     * Re(sum b - sum a) <= 0 never reaches here (hg_unit_point). */
#ifdef USE_MPFR
    if (p == q + 1 && q >= 2 && cabs(zc) >= 1.0 - 1e-12) {
        long gov = numeric_min_inexact_bits(z);
        for (size_t i = 0; i < p; i++) {
            long bi = numeric_min_inexact_bits(a->data.function.args[i]);
            if (bi > 0 && (gov == 0 || bi < gov)) gov = bi;
        }
        for (size_t j = 0; j < q; j++) {
            long bj = numeric_min_inexact_bits(b->data.function.args[j]);
            if (bj > 0 && (gov == 0 || bj < gov)) gov = bj;
        }
        Expr* v = flint_num_pfq_continued((const Expr* const*)a->data.function.args, p,
                                          (const Expr* const*)b->data.function.args, z);
        if (v && gov <= 53) {
            Expr* dn = hgpfq_demote_to_machine(v);
            if (dn) { expr_free(v); v = dn; }
        }
        if (v) { free(ac); free(bc); return v; }
    }
#endif

    /* Convergence gate (radius of convergence by p vs q). */
    double az = cabs(zc);
    if (p > q + 1) { free(ac); free(bc); return NULL; }        /* divergent */
    if (p == q + 1 && az >= 1.0 - 1e-12) { free(ac); free(bc); return NULL; }

    Expr* result = NULL;
#ifdef USE_MPFR
    /* Precision contagion: the governing precision is the MINIMUM among the
     * inexact (Real/MPFR) leaves of z and every parameter. A machine-precision
     * argument forces the machine path even when others are high-precision
     * MPFR (matching Mathematica). Only when every inexact argument exceeds
     * machine precision do we take the arbitrary-precision MPFR sum. */
    {
        long gov = numeric_min_inexact_bits(z);
        for (size_t i = 0; i < p; i++) {
            long bi = numeric_min_inexact_bits(a->data.function.args[i]);
            if (bi > 0 && (gov == 0 || bi < gov)) gov = bi;
        }
        for (size_t j = 0; j < q; j++) {
            long bj = numeric_min_inexact_bits(b->data.function.args[j]);
            if (bj > 0 && (gov == 0 || bj < gov)) gov = bj;
        }
        if (gov > 53) {
            /* 2F1 inside the unit disc: arb's transformation-based kernel,
             * not the direct series, whose term count blows up as |z| -> 1
             * (the convergence gate above has already excluded |z| >= 1). */
            if (p == 2 && q == 1) {
                result = flint_num_hyp2f1(a->data.function.args[0], a->data.function.args[1],
                                          b->data.function.args[0], z);
                if (result) { free(ac); free(bc); return result; }
            }
            result = hgpfq_mpfr_sum(z, a, b, p, q, gov);
            free(ac); free(bc);
            return result;
        }
    }
#endif
    double lost = 0.0;
    result = machine_sum(zc, ac, p, bc, q, all_real, &lost);
#ifdef USE_MPFR
    /* Machine-precision arguments must still give a machine-precision ANSWER,
     * and a doubles-only sum of a badly cancelling series does not: 1F1(1;2;-40)
     * came back with 5e-2 relative error because its largest term is ~2e17 times
     * the result.  Re-sum with enough working precision to absorb the loss and
     * round back, so the argument precision -- not the conditioning of the
     * series -- decides the output type. */
    if (result && lost > 4.0 && lost < 4096.0) {
        Expr* hi = hgpfq_mpfr_sum(z, a, b, p, q, 53 + (long)lost + 16);
        if (hi) {
            Expr* dn = hgpfq_demote_to_machine(hi);
            expr_free(hi);
            if (dn) { expr_free(result); result = dn; }
        }
    }
#endif
    free(ac); free(bc);
    return result;
}

/* ------------------------------------------------------------------ */
/*  Machine-precision fast path (scalar and buffer)                    */
/* ------------------------------------------------------------------ */

#define HG_MAXPARAMS 16

/* One argument as a machine (re, im) pair: a machine-scalar leaf (Real,
 * Integer, BigInt, Rational) or Complex[] of two such. *inexact is OR-ed. */
static bool hg_leaf(const Expr* e, double* re, double* im, bool* inexact, bool* cplx) {
    bool ix = false;
    if (sf_machine_leaf(e, re, &ix)) { *im = 0.0; *inexact |= ix; return true; }
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Complex &&
        e->data.function.arg_count == 2) {
        bool ia = false, ib = false;
        if (!sf_machine_leaf(e->data.function.args[0], re, &ia) ||
            !sf_machine_leaf(e->data.function.args[1], im, &ib)) return false;
        *inexact |= (ia || ib);
        *cplx = true;
        return true;
    }
    return false;
}

typedef struct {
    size_t p, q;
    double ar[HG_MAXPARAMS], ai[HG_MAXPARAMS], br[HG_MAXPARAMS], bi[HG_MAXPARAMS];
    bool inexact, cplx;
    int reg;                       /* HypergeometricPFQRegularized */
} HgParams;

static bool hg_params(const Expr* a, const Expr* b, HgParams* hp) {
    hp->p = a->data.function.arg_count;
    hp->q = b->data.function.arg_count;
    if (hp->p > HG_MAXPARAMS || hp->q > HG_MAXPARAMS) return false;
    hp->inexact = false; hp->cplx = false; hp->reg = 0;
    for (size_t i = 0; i < hp->p; i++)
        if (!hg_leaf(a->data.function.args[i], &hp->ar[i], &hp->ai[i],
                     &hp->inexact, &hp->cplx)) return false;
    for (size_t j = 0; j < hp->q; j++)
        if (!hg_leaf(b->data.function.args[j], &hp->br[j], &hp->bi[j],
                     &hp->inexact, &hp->cplx)) return false;
    return true;
}

/* Evaluate one point. Real parameters and a real z use the real kernel; for
 * any p+1Fp on its cut (real z > 1) the value is complex and comes from the
 * complex kernel as the limit from below (zi = -0).
 * *is_c reports whether the result is complex. */
static bool hg_point(const HgParams* hp, double zr, double zi, bool zc,
                     double* rr, double* ri, bool* is_c) {
    /* sf_hyp_pfq_point: the double kernel where it can vouch for its value,
     * the certified arb value everywhere else -- the same helper as the
     * buffer and Compile[] surfaces. A complex parameter makes the value
     * complex-typed even when its imaginary part comes out 0. */
    if (!sf_hyp_pfq_point(hp->ar, hp->ai, hp->p, hp->br, hp->bi, hp->q, zr, zi, zc,
                          hp->reg, rr, ri, is_c)) return false;
    if (hp->cplx || zc) *is_c = true;
    return true;
}

/* The scalar machine gate: every parameter and z a machine-scalar leaf, at
 * least one of them a machine Real. NULL when the call is not machine
 * precision or the kernel declined (the caller's exact / MPFR route answers). */
static Expr* hg_machine_pfq(const Expr* a, const Expr* b, const Expr* z, int reg) {
    HgParams hp;
    if (!hg_params(a, b, &hp)) return NULL;
    hp.reg = reg;
    double zr, zi; bool zc = false;
    if (!hg_leaf(z, &zr, &zi, &hp.inexact, &zc)) return NULL;
    if (!hp.inexact) return NULL;                 /* exact call stays exact */
    double rr, ri; bool is_c;
    if (!hg_point(&hp, zr, zi, zc, &rr, &ri, &is_c)) return NULL;
    return is_c ? sf_machine_complex_result(rr, ri) : expr_new_real(rr);
}

/* One chunk [lo, hi) of a buffer: the real vector driver (real parameters,
 * float64 data: the 2F1 coefficient tables hoisted out of the loop, values
 * bit-identical to the scalar kernel) while it lasts, then hg_point -- the
 * scalar surface itself, certified fallback included -- from the first element
 * it declined or whose value is not a normal double. Writes (re, im) pairs. */
typedef struct {
    const HgParams* hp;
    const void* data; NDType dt; bool zc;
    double* buf;                 /* 2 * size: (re, im) per element      */
    int any_c;                   /* benign race: only ever set to 1      */
} HgNdCtx;

static bool hg_nd_chunk(void* vctx, size_t lo, size_t hi) {
    HgNdCtx* c = (HgNdCtx*)vctx;
    const HgParams* hp = c->hp;
    size_t i = lo;
    if (!hp->cplx && !hp->reg && c->dt == NDT_FLOAT64 && hi > lo) {
        size_t n = hi - lo;
        double* tmp = malloc(sizeof(double) * n);
        if (tmp) {
            size_t done = sf_machine_pfq_vec(hp->ar, hp->p, hp->br, hp->q,
                                             (const double*)c->data + lo, tmp, n);
            for (size_t k = 0; k < done; k++) {
                double v = tmp[k];
                if (!(isfinite(v) && (v == 0.0 || fabs(v) >= DBL_MIN))) break;
                c->buf[2 * (lo + k)] = v; c->buf[2 * (lo + k) + 1] = 0.0;
                i = lo + k + 1;
            }
            free(tmp);
        }
    }
    for (; i < hi; i++) {
        double xr, xi, rr, ri; bool is_c;
        ndt_get(c->data, i, c->dt, &xr, &xi);
        if (!hg_point(hp, xr, xi, c->zc, &rr, &ri, &is_c)) return false;
        c->buf[2 * i] = rr; c->buf[2 * i + 1] = ri;
        if (is_c) c->any_c = 1;
    }
    return true;
}

/* The buffer path: z an NDArray / packed List, parameters as above. Returns
 * NULL when the buffer or a parameter is not a machine case, or an element
 * has no machine value (the element-wise route then answers it). The output
 * dtype is the input's, widened to complex when the parameters are complex or
 * an element's value is (a 2F1 element on the cut). Every element is computed
 * by the scalar surface's own helper, on as many threads as the work merits:
 * these kernels cost 0.1-10 us an element, a thousand times a plain map's. */
#define HG_ND_GRAIN 512
static Expr* hg_pfq_ndarray(const Expr* a, const Expr* b, const Expr* z, int reg) {
    NDType zdt = z->data.ndarray.dtype;
    if (zdt == NDT_INT64) return NULL;            /* exact data: element-wise */
    HgParams hp;
    if (!hg_params(a, b, &hp)) return NULL;
    hp.reg = reg;
    bool zc = ndt_is_complex(zdt);
    size_t sz = ndarray_size(z);
    double* buf = malloc(sizeof(double) * 2 * (sz ? sz : 1));
    if (!buf) return NULL;
    HgNdCtx ctx = { &hp, z->data.ndarray.data, zdt, zc, buf, (zc || hp.cplx) ? 1 : 0 };
    if (!nd_parallel_for_grain(sz, HG_ND_GRAIN, hg_nd_chunk, &ctx)) { free(buf); return NULL; }
    bool any_c = ctx.any_c != 0;
    NDType odt = any_c ? (zdt == NDT_FLOAT32 || zdt == NDT_COMPLEX32 ? NDT_COMPLEX32
                                                                      : NDT_COMPLEX64)
                       : zdt;
    void* out = malloc(ndt_elem_size(odt) * (sz ? sz : 1));
    if (!out) { free(buf); return NULL; }
    if (odt == NDT_FLOAT64) {
        double* o = (double*)out;
        for (size_t i = 0; i < sz; i++) o[i] = buf[2 * i];
    } else {
        for (size_t i = 0; i < sz; i++) ndt_set(out, i, odt, buf[2 * i], buf[2 * i + 1]);
    }
    free(buf);
    return expr_new_ndarray_like(z, z->data.ndarray.rank, z->data.ndarray.dims, out, odt);
}

/* ------------------------------------------------------------------ */
/*  Entry point                                                        */
/* ------------------------------------------------------------------ */

Expr* builtin_hypergeometric_pfq(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 3) return NULL;
    Expr* a = res->data.function.args[0];
    Expr* b = res->data.function.args[1];
    Expr* z = res->data.function.args[2];
    if (!is_list(a) || !is_list(b)) return NULL;

    /* (1b) A machine buffer as the argument: map the machine kernel over it.
     *
     * This is what Hypergeometric0F1/1F1/2F1[..., arr] turn into -- they
     * rewrite to PFQ when the argument is a buffer -- so without it a visible
     * NDArray came back unevaluated and a packed List was materialised into one
     * Expr per element, each going round the evaluator (1.2-2.6 s per 10^6).
     *
     * Parameters may be exact (Integer / Rational) or machine Real, real or
     * complex: a machine-real buffer element makes every element call a
     * machine-precision call, and the scalar builtin answers such a call from
     * the SAME kernel (hg_machine_pfq, ahead of every exact rewrite), so
     * the two surfaces agree bit-for-bit. An int64 buffer is exact data and an
     * MPFR parameter makes the call arbitrary-precision: both take the
     * element-wise route, as does any element the kernel declines. */
    if (is_ndarray(z)) {
        Expr* r = hg_pfq_ndarray(a, b, z, 0);
        if (r) return r;
        /* Declined: the buffer must not reach the scalar steps below, which
         * test z for Integer/Real and would leave the call unevaluated. */
        return ndarray_delist_and_reeval(res);
    }

    /* (2) Thread over a List third argument. */
    if (is_list(z)) {
        size_t n = z->data.function.arg_count;
        Expr** out = malloc(sizeof(Expr*) * (n ? n : 1));
        for (size_t i = 0; i < n; i++)
            out[i] = rebuild_eval(expr_copy(a), expr_copy(b),
                                  expr_copy(z->data.function.args[i]));
        Expr* lst = expr_new_function(expr_new_symbol(SYM_List), out, n);
        free(out);
        return lst;
    }

    /* (2a) A lower parameter at a non-positive integer (exact or inexact)
     * that no upper parameter terminates first: ComplexInfinity. Then z = 1
     * (exact or inexact) where the p+1Fp series diverges: the signed or
     * complex Infinity, or Indeterminate for a bounded oscillation. Both ahead
     * of every closed form, which would otherwise divide by zero at the point
     * (2F1(1/2, 1; 1/2; 1) cancels to (1 - z)^-1: Power::infy). */
    { Expr* r = hg_lower_pole(a, b, z); if (r) return r; }
    { Expr* r = hg_unit_point(a, b, z); if (r) return r; }
    if (a->data.function.arg_count == 0 && b->data.function.arg_count == 1) {
        Expr* e = hg_0f1_halfint_exact(b->data.function.args[0], z, 0);
        if (e) return e;
    }

    /* (2a') z an inexact 1 with exact parameters: z = 1 is the boundary point
     * where the series diverges when Re[sum b - sum a] <= 0, and the exact
     * call there knows it (2F1(1, 1; 2; 1) = Infinity); the inexact call
     * names the same point, so it answers the same infinity rather than the
     * machine series' Indeterminate (audit HypergeometricPFQ#1). */
    if ((z->type == EXPR_REAL && z->data.real == 1.0)
#ifdef USE_MPFR
        || (z->type == EXPR_MPFR && mpfr_cmp_ui(z->data.mpfr, 1) == 0)
#endif
        ) {
        bool exact_params = true;
        for (int side = 0; side < 2 && exact_params; side++) {
            Expr* l = side ? b : a;
            for (size_t i = 0; i < l->data.function.arg_count && exact_params; i++) {
                Expr* p = l->data.function.args[i];
                exact_params = p->type == EXPR_INTEGER || is_rational(p, NULL, NULL);
            }
        }
        if (exact_params) {
            arith_warnings_mute_push();
            Expr* ex = rebuild_eval(expr_copy(a), expr_copy(b), expr_new_integer(1));
            arith_warnings_mute_pop();
            if (ex && infinity_direction(ex, NULL) != INF_DIR_NONE) return ex;
            expr_free(ex);
        }
    }

    /* (2b) Machine-precision call: the raw-double kernel, before any of the
     * exact rewrites below (which would re-evaluate a whole expression tree
     * per call, and would not match the buffer/Compile surfaces bit-for-bit). */
    {
        Expr* m = hg_machine_pfq(a, b, z, 0);
        if (m) return m;
    }

    /* (2c) Any other numeric call with an inexact leaf (MPFR arguments, a
     * mixed machine / MPFR call, a machine call whose value is not a normal
     * double): the certified numeric evaluator, and nothing else. The exact
     * rewrites below are for exact and symbolic calls only. */
    if (hg_numeric_inexact_call(a, b, z)) {
        { Expr* c = try_cancel(a, b, z); if (c) return c; }
        Expr* n = try_numeric(a, b, z, 0);
        if (n || HG_HAVE_CERTIFIED) return n;
        /* (no FLINT) the machine series bails out once a partial sum
         * overflows a double -- Hypergeometric1F1[1., 2., 900.] ~ 8*10^387:
         * promote the whole call to MPFR and retry at the extended range. */
        return numeric_promote_machine_call(res);
    }

    /* (2d) 1F1(a; b; z) as z -> +Infinity, exact real a and b: Kummer's
     * asymptotic Gamma[b]/Gamma[a] E^z z^(a-b) (a not a non-positive
     * integer), so the sign of Gamma[b]/Gamma[a] times Infinity; a = -m makes
     * it a polynomial of degree m, the sign of its leading coefficient
     * (a)_m/((b)_m m!) times Infinity. Hypergeometric1F1[1, 2, Infinity] =
     * (E^z - 1)/z -> Infinity (audit Hypergeometric1F1#4). */
    if (a->data.function.arg_count == 1 && b->data.function.arg_count == 1 &&
        infinity_direction(z, NULL) == INF_DIR_POS) {
        Expr* a0 = a->data.function.args[0];
        Expr* b0 = b->data.function.args[0];
        bool ra = a0->type == EXPR_INTEGER || is_rational(a0, NULL, NULL);
        bool rb = b0->type == EXPR_INTEGER || is_rational(b0, NULL, NULL);
        if (ra && rb) {
            Expr* lead;
            if (a0->type == EXPR_INTEGER && a0->data.integer <= 0) {
                if (a0->data.integer == 0) return expr_new_integer(1);
                Expr* m = expr_new_integer(-a0->data.integer);
                lead = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
                    expr_new_function(expr_new_symbol(SYM_Pochhammer), (Expr*[]){ expr_copy(a0), expr_copy(m) }, 2),
                    expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){
                        expr_new_function(expr_new_symbol(SYM_Pochhammer), (Expr*[]){ expr_copy(b0), m }, 2),
                        expr_new_integer(-1) }, 2) }, 2);
            } else {
                lead = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
                    expr_new_function(expr_new_symbol(SYM_Gamma), (Expr*[]){ expr_copy(b0) }, 1),
                    expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){
                        expr_new_function(expr_new_symbol(SYM_Gamma), (Expr*[]){ expr_copy(a0) }, 1),
                        expr_new_integer(-1) }, 2) }, 2);
            }
            Expr* sg = eval_and_free(expr_new_function(expr_new_symbol(SYM_Sign), (Expr*[]){ lead }, 1));
            int v = (sg && sg->type == EXPR_INTEGER) ? (int)sg->data.integer : 0;
            expr_free(sg);
            if (v == 1) return expr_new_symbol(SYM_Infinity);
            if (v == -1) return expr_new_function(expr_new_symbol(SYM_Times),
                             (Expr*[]){ expr_new_integer(-1), expr_new_symbol(SYM_Infinity) }, 2);
        }
    }

    /* (2e) An all-exact numeric terminating series: its exact value, summed
     * in GMP, before the contiguity rewrites below try (and pay for)
     * symbolic transformations of a polynomial that is about to be summed. */
    {
        long n = -1, m;
        for (size_t i = 0; i < a->data.function.arg_count; i++)
            if (is_nonpos_int(a->data.function.args[i], &m) && (n < 0 || m < n)) n = m;
        bool pole = false;
        for (size_t j = 0; j < b->data.function.arg_count && n >= 0; j++)
            pole |= is_nonpos_int(b->data.function.args[j], &m) && m < n;
        if (n >= 0 && !pole && n <= HGPFQ_TERMINATE_MAX_NUMERIC) {
            Expr* r = hg_terminate_exact(a, b, z, n);
            if (r) return r;
        }
    }

    /* (3) Generic parameter cancellation. */
    Expr* c = try_cancel(a, b, z);
    if (c) return c;

    /* (3b) An upper parameter exceeding a lower one by a positive integer. */
    Expr* sp = try_shift_pair(a, b, z);
    if (sp) return sp;

    /* (4) z == 0 -> 1. */
    if (z->type == EXPR_INTEGER && z->data.integer == 0) return expr_new_integer(1);
    /* ... and an inexact 0 -> an inexact 1, whatever the (symbolic)
     * parameters (Hypergeometric1F1[1, b, 0.] = 1., Hypergeometric1F1#3). */
    if (z->type == EXPR_REAL && z->data.real == 0.0) return expr_new_real(1.0);
#ifdef USE_MPFR
    if (z->type == EXPR_MPFR && mpfr_zero_p(z->data.mpfr))
        return expr_new_mpfr_from_d(1.0, mpfr_get_prec(z->data.mpfr));
#endif

    /* (5) Termination to a polynomial. */
    Expr* t = try_terminate(a, b, z);
    if (t) return t;

    /* (5b) Classical summation theorems at z = +-1. */
    Expr* cs = try_classical_sum(a, b, z);
    if (cs) return cs;

    /* (6) Reduction to elementary closed forms (analytic continuations). */
    Expr* red = try_reduce(a, b, z);
    if (red) return red;

    /* (7) Stay unevaluated: an exact or symbolic call no rewrite reduces
     * (numeric calls were answered at (2c)). */
    return NULL;
}

/* ------------------------------------------------------------------ */
/*  Convenience heads: rewrite to HypergeometricPFQ                    */
/* ------------------------------------------------------------------ */

/* Wrap a scalar parameter into a one-element List (copying). */
static Expr* list1(Expr* x) {
    return expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ expr_copy(x) }, 1);
}

/* The machine gate for the fixed-arity heads: all arguments machine-scalar
 * leaves (sf_machine_scalar_args), at least one a machine Real. The same
 * kernels as HypergeometricPFQ's gate (sf_machine_pfq dispatches these shapes
 * to them), so every spelling agrees bit-for-bit with the buffer and Compile
 * surfaces. */
static Expr* hg_machine_head(Expr* res, size_t p, size_t q, int reg) {
    SFMachineArgs ma;
    if (!sf_machine_scalar_args(res, &ma)) return NULL;
    HgParams hp;
    hp.p = p; hp.q = q; hp.inexact = true; hp.cplx = false; hp.reg = reg;
    size_t k = 0;
    for (size_t i = 0; i < p; i++, k++) {
        hp.ar[i] = ma.re[k]; hp.ai[i] = ma.im[k]; hp.cplx |= ma.is_complex[k];
    }
    for (size_t j = 0; j < q; j++, k++) {
        hp.br[j] = ma.re[k]; hp.bi[j] = ma.im[k]; hp.cplx |= ma.is_complex[k];
    }
    double rr, ri; bool is_c;
    if (!hg_point(&hp, ma.re[k], ma.im[k], ma.is_complex[k], &rr, &ri, &is_c))
        return NULL;
    return is_c ? sf_machine_complex_result(rr, ri) : expr_new_real(rr);
}

Expr* hyper_named_to_pfq(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL)
        return NULL;
    const char* h = e->data.function.head->data.symbol.name;
    size_t n = e->data.function.arg_count;
    Expr* const* a = e->data.function.args;
    size_t p;
    if (h == SYM_Hypergeometric0F1 && n == 2) p = 0;
    else if (h == SYM_Hypergeometric1F1 && n == 3) p = 1;
    else if (h == SYM_Hypergeometric2F1 && n == 4) p = 2;
    else return NULL;
    Expr* up[2] = { NULL, NULL };
    for (size_t i = 0; i < p; i++) up[i] = expr_copy(a[i]);
    Expr* ul = expr_new_function(expr_new_symbol(SYM_List), up, p);
    return expr_new_function(expr_new_symbol(SYM_HypergeometricPFQ),
                             (Expr*[]){ ul, list1(a[p]), expr_copy(a[p + 1]) }, 3);
}

Expr* hyper_pfq_to_named(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL ||
        e->data.function.head->data.symbol.name != SYM_HypergeometricPFQ ||
        e->data.function.arg_count != 3) return NULL;
    const Expr* al = e->data.function.args[0];
    const Expr* bl = e->data.function.args[1];
    if (!is_list(al) || !is_list(bl) || bl->data.function.arg_count != 1) return NULL;
    size_t p = al->data.function.arg_count;
    if (p > 2) return NULL;
    static const char* const* heads[3] = { &SYM_Hypergeometric0F1, &SYM_Hypergeometric1F1,
                                           &SYM_Hypergeometric2F1 };
    Expr* args[4];
    for (size_t i = 0; i < p; i++) args[i] = expr_copy(al->data.function.args[i]);
    args[p] = expr_copy(bl->data.function.args[0]);
    args[p + 1] = expr_copy(e->data.function.args[2]);
    return expr_new_function(expr_new_symbol(*heads[p]), args, p + 2);
}

/* The fixed-arity heads evaluate through HypergeometricPFQ -- every closed
 * form, special value and numeric path is PFQ's -- but a call PFQ cannot
 * reduce keeps its own head: Hypergeometric1F1[a, b, z] stays as typed, and a
 * PFQ answer of the same shape is written back in the named form (audit
 * Hypergeometric0F1#2, 1F1#1, 2F1#1). A List parameter or argument here means
 * the Listable threading failed (unequal lengths, Thread::tdlen already
 * issued): the call stays unevaluated rather than being threaded by PFQ into
 * malformed calls (Hypergeometric0F1#3 of the 2026-11 audit). Takes ownership
 * of a, b, z. */
static Expr* hg_named_delegate(Expr* res, Expr* a, Expr* b, Expr* z) {
    for (size_t i = 0; i < res->data.function.arg_count; i++) {
        if (is_list(res->data.function.args[i])) {
            expr_free(a); expr_free(b); expr_free(z);
            return NULL;
        }
    }
    Expr* r = rebuild_eval(a, b, z);
    Expr* named = hyper_pfq_to_named(r);
    if (!named) return r;
    expr_free(r);
    if (expr_eq(named, res)) { expr_free(named); return NULL; }
    return named;
}

Expr* builtin_hypergeometric_0f1(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    Expr* m = hg_machine_head(res, 0, 1, 0);
    if (m) return m;
    Expr* b = res->data.function.args[0];
    Expr* z = res->data.function.args[1];
    { Expr* e = hg_0f1_halfint_exact(b, z, 0); if (e) return e; }
    Expr* empty = expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
    return hg_named_delegate(res, empty, list1(b), expr_copy(z));
}

Expr* builtin_hypergeometric_1f1(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 3) return NULL;
    Expr* m = hg_machine_head(res, 1, 1, 0);
    if (m) return m;
    Expr* a = res->data.function.args[0];
    Expr* b = res->data.function.args[1];
    Expr* z = res->data.function.args[2];
    return hg_named_delegate(res, list1(a), list1(b), expr_copy(z));
}

Expr* builtin_hypergeometric_2f1(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 4) return NULL;
    Expr* m = hg_machine_head(res, 2, 1, 0);
    if (m) return m;
    Expr* a = res->data.function.args[0];
    Expr* b = res->data.function.args[1];
    Expr* cc = res->data.function.args[2];
    Expr* z = res->data.function.args[3];
    Expr* up = expr_new_function(expr_new_symbol(SYM_List),
                   (Expr*[]){ expr_copy(a), expr_copy(b) }, 2);
    return hg_named_delegate(res, up, list1(cc), expr_copy(z));
}

/* ------------------------------------------------------------------ */
/*  The regularized functions                                          */
/* ------------------------------------------------------------------ */

/* HypergeometricPFQRegularized[{a..}, {b..}, z] = pFq(a; b; z) / prod Gamma(b_j),
 *   sum_k prod (a_i)_k / prod Gamma(b_j + k) z^k / k!,
 * entire in every b_j: at a pole of Gamma(b_j) (b_j = -m, a non-positive
 * integer) the terms k <= m vanish and the series restarts at k = m + 1,
 *   F~(a; b; z) = prod_i (a_i)_(m+1) z^(m+1) F~(a + m + 1; .., m + 2, .., b_k + m + 1; z)
 * (DLMF 15.2.3 for 2F1; the same reindexing for every p, q).
 *
 *   numeric (a machine or MPFR leaf): the machine surface sf_hyp_pfq_point,
 *       else the certified arb value (acb_hypgeom_*'s regularized flag);
 *   exact b_j a non-positive integer: the shifted call above;
 *   otherwise: HypergeometricPFQ's own value divided by prod Gamma(b_j), when
 *       that value is not the unevaluated PFQ itself (then the call stays). */
static Expr* hg_reg_rebuild(Expr* a, Expr* b, Expr* z) {
    Expr* call = expr_new_function(expr_new_symbol(SYM_HypergeometricPFQRegularized),
                                   (Expr*[]){ a, b, z }, 3);
    Expr* r = evaluate(call);
    expr_free(call);
    return r;
}

static Expr* hg_plus_int(const Expr* x, int64_t k) {
    return hg_fn(SYM_Plus, (Expr*[]){ HG_CP(x), expr_new_integer(k) }, 2);
}

static Expr* hyper_pfqreg_to_named(const Expr* e);

Expr* builtin_hypergeometric_pfq_regularized(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 3) return NULL;
    Expr* a = res->data.function.args[0];
    Expr* b = res->data.function.args[1];
    Expr* z = res->data.function.args[2];
    if (!is_list(a) || !is_list(b)) return NULL;
    size_t p = a->data.function.arg_count, q = b->data.function.arg_count;

    if (is_ndarray(z)) {
        Expr* r = hg_pfq_ndarray(a, b, z, 1);
        if (r) return r;
        return ndarray_delist_and_reeval(res);
    }
    if (is_list(z)) {
        size_t n = z->data.function.arg_count;
        Expr** out = malloc(sizeof(Expr*) * (n ? n : 1));
        for (size_t i = 0; i < n; i++)
            out[i] = hg_reg_rebuild(expr_copy(a), expr_copy(b),
                                    expr_copy(z->data.function.args[i]));
        Expr* lst = expr_new_function(expr_new_symbol(SYM_List), out, n);
        free(out);
        return lst;
    }
    { Expr* m = hg_machine_pfq(a, b, z, 1); if (m) return m; }
    if (hg_numeric_inexact_call(a, b, z)) return try_numeric(a, b, z, 1);
    if (p == 0 && q == 1) {
        Expr* e = hg_0f1_halfint_exact(b->data.function.args[0], z, 1);
        if (e) return e;
    }

    /* An exact pole of Gamma(b_j): the reindexed series. */
    for (size_t j = 0; j < q; j++) {
        long m;
        if (!is_nonpos_int(b->data.function.args[j], &m) || m > HGPFQ_TERMINATE_MAX_SYMBOLIC)
            continue;
        Expr** fac = malloc(sizeof(Expr*) * (p + 2));
        Expr** na = malloc(sizeof(Expr*) * (p ? p : 1));
        Expr** nb = malloc(sizeof(Expr*) * q);
        for (size_t i = 0; i < p; i++) {
            const Expr* ai = a->data.function.args[i];
            fac[i] = hg_fn(SYM_Pochhammer, (Expr*[]){ HG_CP(ai), expr_new_integer(m + 1) }, 2);
            na[i] = hg_plus_int(ai, m + 1);
        }
        fac[p] = hg_fn(SYM_Power, (Expr*[]){ HG_CP(z), expr_new_integer(m + 1) }, 2);
        for (size_t k = 0; k < q; k++)
            nb[k] = (k == j) ? expr_new_integer(m + 2)
                             : hg_plus_int(b->data.function.args[k], m + 1);
        fac[p + 1] = expr_new_function(expr_new_symbol(SYM_HypergeometricPFQRegularized),
            (Expr*[]){ hg_fn(SYM_List, na, p), hg_fn(SYM_List, nb, q), HG_CP(z) }, 3);
        /* the 0F1 / 1F1 / 2F1 shapes in their named form, as a user writes them */
        if (q == 1 && p <= 2) {
            Expr* named = hyper_pfqreg_to_named(fac[p + 1]);
            expr_free(fac[p + 1]);
            fac[p + 1] = named;
        }
        Expr* r = hg_eval(hg_fn(SYM_Times, fac, p + 2));
        free(fac); free(na); free(nb);
        return r;
    }

    /* Otherwise the function's own value, when it has one, over prod Gamma(b). */
    Expr* f = rebuild_eval(expr_copy(a), expr_copy(b), expr_copy(z));
    if (!f) return NULL;
    if (f->type == EXPR_FUNCTION && f->data.function.head->type == EXPR_SYMBOL &&
        f->data.function.head->data.symbol.name == SYM_HypergeometricPFQ) {
        expr_free(f);
        return NULL;
    }
    Expr** fac = malloc(sizeof(Expr*) * (q + 1));
    fac[0] = f;
    for (size_t j = 0; j < q; j++)
        fac[1 + j] = hg_fn(SYM_Power, (Expr*[]){
            hg_fn(SYM_Gamma, (Expr*[]){ HG_CP(b->data.function.args[j]) }, 1),
            expr_new_integer(-1) }, 2);
    Expr* r = hg_eval(hg_fn(SYM_Times, fac, q + 1));
    free(fac);
    return r;
}

/* HypergeometricPFQRegularized[{a..}, {b}, z] with at most two a's back in its
 * named form (Hypergeometric0F1Regularized / 1F1Regularized / 2F1Regularized);
 * NULL for any other expression. */
static Expr* hyper_pfqreg_to_named(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL ||
        e->data.function.head->data.symbol.name != SYM_HypergeometricPFQRegularized ||
        e->data.function.arg_count != 3) return NULL;
    const Expr* al = e->data.function.args[0];
    const Expr* bl = e->data.function.args[1];
    if (!is_list(al) || !is_list(bl) || bl->data.function.arg_count != 1) return NULL;
    size_t p = al->data.function.arg_count;
    if (p > 2) return NULL;
    const char* heads[3] = { SYM_Hypergeometric0F1Regularized, SYM_Hypergeometric1F1Regularized,
                             SYM_Hypergeometric2F1Regularized };
    Expr* args[4];
    for (size_t i = 0; i < p; i++) args[i] = expr_copy(al->data.function.args[i]);
    args[p] = expr_copy(bl->data.function.args[0]);
    args[p + 1] = expr_copy(e->data.function.args[2]);
    return expr_new_function(expr_new_symbol(heads[p]), args, p + 2);
}

/* The named regularized heads evaluate through HypergeometricPFQRegularized
 * (after their own machine gate, the same kernel), keeping their head when
 * that does not reduce -- as the unregularized heads do. */
static Expr* hg_named_reg(Expr* res, size_t p) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != p + 2) return NULL;
    Expr* m = hg_machine_head(res, p, 1, 1);
    if (m) return m;
    for (size_t i = 0; i < res->data.function.arg_count; i++)
        if (is_list(res->data.function.args[i])) return NULL;   /* Thread::tdlen */
    if (p == 0) {
        Expr* e = hg_0f1_halfint_exact(res->data.function.args[0], res->data.function.args[1], 1);
        if (e) return e;
    }
    Expr* up[2] = { NULL, NULL };
    for (size_t i = 0; i < p; i++) up[i] = expr_copy(res->data.function.args[i]);
    Expr* r = hg_reg_rebuild(expr_new_function(expr_new_symbol(SYM_List), up, p),
                             list1(res->data.function.args[p]),
                             expr_copy(res->data.function.args[p + 1]));
    Expr* named = hyper_pfqreg_to_named(r);
    if (!named) return r;
    expr_free(r);
    if (expr_eq(named, res)) { expr_free(named); return NULL; }
    return named;
}

Expr* builtin_hypergeometric_0f1_regularized(Expr* res) { return hg_named_reg(res, 0); }
Expr* builtin_hypergeometric_1f1_regularized(Expr* res) { return hg_named_reg(res, 1); }
Expr* builtin_hypergeometric_2f1_regularized(Expr* res) { return hg_named_reg(res, 2); }

/* ------------------------------------------------------------------ */
/*  Registration                                                       */
/* ------------------------------------------------------------------ */

/* Attributes and docstring of a named regularized head (registered by the
 * caller with a literal symtab_add_builtin, which the audit tools scan for). */
static void hg_named_reg_attrs(const char* name, const char* doc) {
    symtab_get_def(name)->attributes |= ATTR_LISTABLE | ATTR_NUMERICFUNCTION | ATTR_PROTECTED;
    symtab_set_docstring(name, doc);
}

void hypergeopfq_init(void) {
    symtab_add_builtin("HypergeometricPFQ", builtin_hypergeometric_pfq);
    symtab_get_def("HypergeometricPFQ")->attributes |=
        ATTR_NUMERICFUNCTION | ATTR_PROTECTED;

    /* The fixed-arity heads are Listable, as in Mathematica (HypergeometricPFQ
     * is not: its first two arguments ARE lists). */
    symtab_add_builtin("Hypergeometric0F1", builtin_hypergeometric_0f1);
    symtab_get_def("Hypergeometric0F1")->attributes |=
        ATTR_LISTABLE | ATTR_NUMERICFUNCTION | ATTR_PROTECTED;

    symtab_add_builtin("Hypergeometric1F1", builtin_hypergeometric_1f1);
    symtab_get_def("Hypergeometric1F1")->attributes |=
        ATTR_LISTABLE | ATTR_NUMERICFUNCTION | ATTR_PROTECTED;

    symtab_add_builtin("Hypergeometric2F1", builtin_hypergeometric_2f1);
    symtab_get_def("Hypergeometric2F1")->attributes |=
        ATTR_LISTABLE | ATTR_NUMERICFUNCTION | ATTR_PROTECTED;

    /* The regularized functions: pFq / prod Gamma(b), entire in the b's. */
    symtab_add_builtin("HypergeometricPFQRegularized", builtin_hypergeometric_pfq_regularized);
    symtab_get_def("HypergeometricPFQRegularized")->attributes |=
        ATTR_NUMERICFUNCTION | ATTR_PROTECTED;
    symtab_set_docstring("HypergeometricPFQRegularized",
        "HypergeometricPFQRegularized[{a1, ...}, {b1, ...}, z]\n"
        "\tis the regularized generalized hypergeometric function\n"
        "pFq(a; b; z)/(Gamma[b1] ... Gamma[bq]), entire in the b's: at b_j a\n"
        "non-positive integer it is the limit, the series restarted past the pole.");
    symtab_add_builtin("Hypergeometric0F1Regularized", builtin_hypergeometric_0f1_regularized);
    hg_named_reg_attrs("Hypergeometric0F1Regularized",
        "Hypergeometric0F1Regularized[b, z]\n"
        "\tis the regularized confluent hypergeometric function 0F1(; b; z)/Gamma[b],\n"
        "entire in b and z.");
    symtab_add_builtin("Hypergeometric1F1Regularized", builtin_hypergeometric_1f1_regularized);
    hg_named_reg_attrs("Hypergeometric1F1Regularized",
        "Hypergeometric1F1Regularized[a, b, z]\n"
        "\tis the regularized Kummer function 1F1(a; b; z)/Gamma[b], entire in a, b\n"
        "and z.");
    symtab_add_builtin("Hypergeometric2F1Regularized", builtin_hypergeometric_2f1_regularized);
    hg_named_reg_attrs("Hypergeometric2F1Regularized",
        "Hypergeometric2F1Regularized[a, b, c, z]\n"
        "\tis the regularized Gauss hypergeometric function 2F1(a, b; c; z)/Gamma[c],\n"
        "entire in a, b and c; continued to the whole plane with the cut z > 1\n"
        "taken from below.");
}
