/*
 * flint_bridge.c
 * --------------
 * Expr <-> FLINT boundary for the algebraic-extension arithmetic engine.
 * See flint_bridge.h and ALGEBRAIC_EXTENSION_ARITHMETIC_PLAN.md.
 *
 * M1: rational multivariate case R = Q[x_1..x_n] only. When USE_FLINT is
 * undefined the whole module degrades to stubs (available() -> 0, ops -> NULL).
 */
#include "flint_bridge.h"

#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <stdio.h>

#include "symtab.h"
#include "attr.h"
#include "eval.h"
#include "poly.h"
#include "expand.h"
#include "sym_names.h"
#include "flint_qqbar.h"   /* flint_qqbar_gen_minpoly_coeffs, for field Expand */
#include "numeric.h"       /* expr_is_numeric_quantity: constant kernels stay out */
#include "expsplit.h"      /* symbolic-exponent powers as generators (ga atoms) */
#include "core.h"          /* tc_deadline_passed: the series-inverse recurrence polls it */
#include "funcprog.h"      /* abort_protect_push/pop: evaluator-free rref */

#ifdef USE_FLINT

#include <math.h>
#include <time.h>          /* clock(), for the MATHILDA_FIELD_GCD_STATS profile */
#include <gmp.h>
#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/fmpq.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_poly_factor.h>
#include <flint/fmpq_mat.h>
#include <flint/mpoly.h>
#include <flint/fmpz_mpoly.h>
#include <flint/fmpq_mpoly.h>
#include <flint/fmpq_mpoly_factor.h>
#include <flint/fmpz_mpoly_q.h>
#include <flint/gr_vec.h>
#include <flint/nf.h>
#include <flint/nf_elem.h>
#include <flint/gr.h>
#include <flint/gr_poly.h>
#include <flint/gr_mat.h>
#include <flint/nmod.h>          /* nmod_mul */
#include <flint/nmod_poly.h>     /* modular univariate polynomials over F_p */
#include <flint/nmod_poly_factor.h> /* splitting M mod p into residue fields */
#include <flint/fq_nmod.h>          /* F_p[t]/(m) -- one residue field        */
#include <flint/fq_nmod_mpoly.h>    /* the multivariate GCD workhorse         */
#include <flint/ulong_extras.h>  /* n_is_prime, n_invmod */
#include <flint/fmpz_mod_mpoly_factor.h> /* Factor[..., Modulus -> p], any p */

#include "flint_bridge_internal.h"  /* VarSet, FgRender, the fb_ surface */
#include "flint_trager.h"           /* flint_factor_over_field (Apart over K) */
#include "ratfun.h"                 /* ratfun_factored_form */

/* Process-lifetime fmpq_mpoly context cache, keyed by variable count, for the
 * ORD_LEX order (the one the Together/Cancel/Expand/CoefficientRules bridges use).
 * An fmpq_mpoly context is a read-only descriptor (number of variables + monomial
 * ordering), safe to share across every operation and cheap to keep; re-initialising
 * one per call was the #1 profile leaf of the ParallelMixedTower Q(i) ansatz
 * assembly (thousands of small multivariate-polynomial ops).  The table is bounded
 * (one context per variable count up to the cap) and never cleared -- a fixed,
 * tiny process-lifetime footprint.  A variable count above the cap (never seen in
 * practice) falls back to a per-call context via bridge_ctx_lex returning NULL. */
#define BRIDGE_CTX_LEX_CAP 128
static fmpq_mpoly_ctx_struct* g_bridge_ctx_lex[BRIDGE_CTX_LEX_CAP + 1];

/* Cached ORD_LEX context for `nvars` variables.  The caller must NOT clear it.
 * A variable count above the cap (never seen in practice) returns a fresh one-off
 * context (a bounded, one-time allocation, not cleared).  malloc cannot fail here:
 * the FLINT allocator guard aborts on exhaustion, so this never returns NULL. */
static const fmpq_mpoly_ctx_struct* bridge_ctx_lex(slong nvars) {
    if (nvars < 0 || nvars > BRIDGE_CTX_LEX_CAP) {
        fmpq_mpoly_ctx_struct* c = malloc(sizeof *c);
        fmpq_mpoly_ctx_init(c, nvars, ORD_LEX);
        return c;
    }
    if (!g_bridge_ctx_lex[nvars]) {
        fmpq_mpoly_ctx_struct* c = malloc(sizeof *c);
        fmpq_mpoly_ctx_init(c, nvars, ORD_LEX);
        g_bridge_ctx_lex[nvars] = c;
    }
    return g_bridge_ctx_lex[nvars];
}

/* `gr_poly_xgcd` — the wrapper that dispatches between the Euclidean and
 * half-GCD implementations by degree — only arrived in FLINT 3.2.
 * `gr_poly_xgcd_euclidean` has the identical signature and has been there
 * since 3.0, which is the floor the makefile advertises and what Ubuntu 24.04
 * (libflint-dev 3.0.1) ships: there, the plain name is an implicit declaration
 * and the build fails. Prefer the dispatching wrapper where it exists so newer
 * FLINT still gets the half-GCD path on high-degree inputs. */
#if defined(__FLINT_RELEASE) && __FLINT_RELEASE >= 30200
#define MATHILDA_GR_POLY_XGCD gr_poly_xgcd
#else
#define MATHILDA_GR_POLY_XGCD gr_poly_xgcd_euclidean
#endif

/* ------------------------------------------------------------------ */
/*  Variable set: the free symbols that become fmpq_mpoly generators.  */
/* ------------------------------------------------------------------ */

/* VarSet is declared in flint_bridge_internal.h. */

static int varset_add(VarSet* vs, const char* name) {
    for (size_t i = 0; i < vs->count; i++)
        if (strcmp(vs->names[i], name) == 0) return 1;
    if (vs->count == vs->cap) {
        size_t nc = vs->cap ? vs->cap * 2 : 8;
        char** np = realloc(vs->names, nc * sizeof(char*));
        if (!np) return 0;
        vs->names = np;
        vs->cap = nc;
    }
    vs->names[vs->count] = mathilda_strdup(name);
    if (!vs->names[vs->count]) return 0;
    vs->count++;
    return 1;
}

static void varset_free(VarSet* vs) {
    for (size_t i = 0; i < vs->count; i++) free(vs->names[i]);
    free(vs->names);
}

static int cmp_str(const void* a, const void* b) {
    return strcmp(*(char* const*)a, *(char* const*)b);
}

/* Symbol names in the evaluator's canonical order (Sort[{X, x, a, x1}] is
 * {a, x, X, x1}), for qsort over char* arrays. */
static int cmp_sym_canonical(const void* a, const void* b) {
    Expr* ea = expr_new_symbol(*(char* const*)a);
    Expr* eb = expr_new_symbol(*(char* const*)b);
    int r = expr_compare(ea, eb);
    expr_free(ea);
    expr_free(eb);
    return r;
}

static int var_index(const VarSet* vs, const char* name) {
    for (size_t i = 0; i < vs->count; i++)
        if (strcmp(vs->names[i], name) == 0) return (int)i;
    return -1;
}

/* Head symbol name of a function Expr, or NULL. */
static const char* fn_head_name(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return NULL;
    const Expr* h = e->data.function.head;
    if (h && h->type == EXPR_SYMBOL) return h->data.symbol.name;
    return NULL;
}

/*
 * Recognise `e` as a member of Q[x_1..x_n] and collect its variables.
 * Returns 0 (caller bails to the classical path) for anything outside that
 * ring: inexact reals, negative/symbolic powers, unrecognised heads
 * (Sqrt[..], f[..] — those are extension generators, M2/M3 not M1).
 */
static int collect_vars(const Expr* e, VarSet* vs) {
    switch (e->type) {
        case EXPR_INTEGER:
        case EXPR_BIGINT:
            return 1;
        case EXPR_SYMBOL:
            return varset_add(vs, e->data.symbol.name);
        case EXPR_FUNCTION: {
            const char* h = fn_head_name(e);
            if (!h) return 0;
            if (h == SYM_Rational) return 1; /* numeric coefficient */
            if (h == SYM_Power) {
                if (e->data.function.arg_count != 2) return 0;
                const Expr* base = e->data.function.args[0];
                const Expr* exp  = e->data.function.args[1];
                if (exp->type != EXPR_INTEGER || exp->data.integer < 0) return 0;
                return collect_vars(base, vs);
            }
            if (h == SYM_Plus || h == SYM_Times) {
                for (size_t i = 0; i < e->data.function.arg_count; i++)
                    if (!collect_vars(e->data.function.args[i], vs)) return 0;
                return 1;
            }
            return 0;
        }
        default:
            return 0; /* EXPR_REAL / EXPR_MPFR / EXPR_STRING: not exact over Q */
    }
}

/* ------------------------------------------------------------------ */
/*  Expr -> fmpq_mpoly                                                 */
/* ------------------------------------------------------------------ */

/* Fill an fmpq from an integer-like Expr (EXPR_INTEGER or EXPR_BIGINT). */
static int fmpz_from_int_expr(fmpz_t out, const Expr* e) {
    if (e->type == EXPR_INTEGER) { fmpz_set_si(out, e->data.integer); return 1; }
    if (e->type == EXPR_BIGINT)  { fmpz_set_mpz(out, e->data.bigint); return 1; }
    return 0;
}

/* Read `e` as a monomial c x1^k1 ... xn^kn over Q -- a number, a variable,
 * a nonnegative integer power of a variable, or a Times of those -- into
 * (c, exps), exps indexed like `vs`.  0 when `e` is anything else. */
static int monomial_parse_into(const Expr* e, const VarSet* vs, fmpq_t c, ulong* exps) {
    switch (e->type) {
        case EXPR_INTEGER: {
            fmpq_t t; fmpq_init(t);
            fmpq_set_si(t, e->data.integer, 1);
            fmpq_mul(c, c, t);
            fmpq_clear(t);
            return 1;
        }
        case EXPR_BIGINT: {
            fmpz_t z; fmpz_init(z);
            fmpz_set_mpz(z, e->data.bigint);
            fmpq_mul_fmpz(c, c, z);
            fmpz_clear(z);
            return 1;
        }
        case EXPR_SYMBOL: {
            int idx = var_index(vs, e->data.symbol.name);
            if (idx < 0) return 0;
            exps[idx] += 1;
            return 1;
        }
        case EXPR_FUNCTION: {
            const char* h = fn_head_name(e);
            if (!h) return 0;
            size_t n = e->data.function.arg_count;
            if (h == SYM_Rational && n == 2) {
                fmpq_t t; fmpq_init(t);
                int ok = fmpz_from_int_expr(fmpq_numref(t), e->data.function.args[0]) &&
                         fmpz_from_int_expr(fmpq_denref(t), e->data.function.args[1]) &&
                         !fmpz_is_zero(fmpq_denref(t));
                if (ok) {
                    fmpq_canonicalise(t);
                    fmpq_mul(c, c, t);
                }
                fmpq_clear(t);
                return ok;
            }
            if (h == SYM_Power && n == 2) {
                const Expr* b = e->data.function.args[0];
                const Expr* k = e->data.function.args[1];
                if (b->type != EXPR_SYMBOL || k->type != EXPR_INTEGER || k->data.integer < 0)
                    return 0;
                int idx = var_index(vs, b->data.symbol.name);
                if (idx < 0) return 0;
                exps[idx] += (ulong)k->data.integer;
                return 1;
            }
            if (h == SYM_Times) {
                for (size_t i = 0; i < n; i++)
                    if (!monomial_parse_into(e->data.function.args[i], vs, c, exps)) return 0;
                return 1;
            }
            return 0;
        }
        default:
            return 0;
    }
}

static int monomial_parse(const Expr* e, const VarSet* vs, fmpq_t c, ulong* exps) {
    fmpq_one(c);
    memset(exps, 0, sizeof(ulong) * (vs->count > 0 ? vs->count : 1));
    return monomial_parse_into(e, vs, c, exps);
}

/* Sum p[0..k) into out by a balanced (pairwise) tree, then clear and free p.
 * A running sum re-merges the growing total once per summand, O(N k) term
 * moves for k summands of N terms in all; pairing equal-sized operands is
 * O(N log k).  Shared by the Plus cases of to_mpoly and to_mpoly_kernels
 * (a Gaussian Together spent 2 s merging 50k-leaf sums one term at a time). */
static void mpoly_sum_tree(fmpq_mpoly_t out, fmpq_mpoly_struct* p, slong k,
                           const fmpq_mpoly_ctx_t ctx) {
    if (k == 0) fmpq_mpoly_zero(out, ctx);
    else {
        for (slong w = 1; w < k; w *= 2)
            for (slong i = 0; i + w < k; i += 2 * w) fmpq_mpoly_add(p + i, p + i, p + i + w, ctx);
        fmpq_mpoly_swap(out, p + 0, ctx);
    }
    for (slong i = 0; i < k; i++) fmpq_mpoly_clear(p + i, ctx);
    free(p);
}

/* ---- Size guard for a power b^e handed to FLINT ---------------------------
 * fmpz/fmpq_mpoly_pow_ui computes through GMP, and GMP ABORTS the process
 * (__gmp_overflow_in_mpz, SIGFPE) when a coefficient would pass its limb
 * limit -- nothing above it (TimeConstrained, MemoryConstrained, Quiet) can
 * catch that.  Before the call the size of b^e is projected from b alone:
 *   - a coefficient of b^e has at most e (bits + log2 len) bits;
 *   - b^e has at least e + 1 terms when b has two or more (the Newton
 *     polytope of b^e is e times that of b), one when b is a monomial;
 *   - its total degree is e deg(b), which must fit a signed word.
 * A projection past BRIDGE_POW_MAX_COEFF_BITS for one coefficient or
 * BRIDGE_POW_MAX_TOTAL_BITS for the whole power declines the conversion
 * (the caller falls back or leaves the call unevaluated): such a power is
 * gigabytes in any representation, so no answer is lost.  The estimate is in
 * doubles, so no step of it can overflow.  A monomial with coefficient +-1
 * (x^(10^9)) stays exact and small whatever e is, and is let through. */
#define BRIDGE_POW_MAX_COEFF_BITS 4294967296.0     /* 2^32 bits = 512 MB */
#define BRIDGE_POW_MAX_TOTAL_BITS 17179869184.0    /* 2^34 bits = 2 GB   */
static int bridge_pow_size_ok(ulong e, slong len, double coeff_bits, double tdeg) {
    if (e <= 1 || len <= 0) return 1;
    double de = (double)e;
    if (tdeg * de > 4.0e18) return 0;                       /* degree overflows a word */
    if (len == 1 && coeff_bits <= 1.0) return 1;            /* +-x^k: coefficient +-1 */
    double cb = de * (coeff_bits + (len > 1 ? log2((double)len) + 1.0 : 0.0));
    if (cb > BRIDGE_POW_MAX_COEFF_BITS) return 0;
    double terms = len > 1 ? de + 1.0 : 1.0;
    return terms * cb <= BRIDGE_POW_MAX_TOTAL_BITS;
}

/* Projected-size check of fmpz_mpoly b^e (bridge_pow_size_ok). */
static int bridge_zpow_ok(const fmpz_mpoly_t b, ulong e, const fmpz_mpoly_ctx_t ctx) {
    if (e <= 1 || fmpz_mpoly_is_zero(b, ctx)) return 1;
    if (!fmpz_mpoly_degrees_fit_si(b, ctx)) return 0;
    slong bits = fmpz_mpoly_max_bits(b);
    double tdeg = (double)fmpz_mpoly_total_degree_si(b, ctx);
    return bridge_pow_size_ok(e, fmpz_mpoly_length(b, ctx),
                              (double)(bits < 0 ? -bits : bits), tdeg);
}

/* Projected-size check of fmpq_mpoly b^e: the content's numerator and
 * denominator bits are added to those of the integer polynomial. */
static int bridge_qpow_ok(const fmpq_mpoly_t b, ulong e, const fmpq_mpoly_ctx_t ctx) {
    if (e <= 1 || fmpq_mpoly_is_zero(b, ctx)) return 1;
    if (!fmpq_mpoly_degrees_fit_si(b, ctx)) return 0;
    slong zb = fmpz_mpoly_max_bits(b->zpoly);
    double bits = (double)(zb < 0 ? -zb : zb);
    /* the content p/q: its height enters every coefficient of the power */
    double cbits = (double)fmpz_bits(fmpq_numref(b->content)) +
                   (double)fmpz_bits(fmpq_denref(b->content));
    if (fmpz_is_pm1(fmpq_numref(b->content)) && fmpz_is_one(fmpq_denref(b->content)))
        cbits = 0.0;
    double tdeg = (double)fmpq_mpoly_total_degree_si(b, ctx);
    return bridge_pow_size_ok(e, fmpq_mpoly_length(b, ctx), bits + cbits, tdeg);
}

/* fmpq_mpoly_pow_ui behind bridge_qpow_ok: 0 (decline) on a power whose
 * projected size would abort GMP or exhaust memory. */
static int bridge_qpow(fmpq_mpoly_t out, const fmpq_mpoly_t b, ulong e,
                       const fmpq_mpoly_ctx_t ctx) {
    if (!bridge_qpow_ok(b, e, ctx)) return 0;
    return fmpq_mpoly_pow_ui(out, b, e, ctx);
}

/* fmpz_mpoly_pow_ui behind bridge_zpow_ok (as bridge_qpow). */
static int bridge_zpow(fmpz_mpoly_t out, const fmpz_mpoly_t b, ulong e,
                       const fmpz_mpoly_ctx_t ctx) {
    if (!bridge_zpow_ok(b, e, ctx)) return 0;
    return fmpz_mpoly_pow_ui(out, b, e, ctx);
}

static int to_mpoly(const Expr* e, fmpq_mpoly_t out,
                    const fmpq_mpoly_ctx_t ctx, const VarSet* vs) {
    switch (e->type) {
        case EXPR_INTEGER:
            fmpq_mpoly_set_si(out, e->data.integer, ctx);
            return 1;
        case EXPR_BIGINT: {
            fmpq_t c; fmpq_init(c);
            fmpz_set_mpz(fmpq_numref(c), e->data.bigint);
            fmpz_one(fmpq_denref(c));
            fmpq_mpoly_set_fmpq(out, c, ctx);
            fmpq_clear(c);
            return 1;
        }
        case EXPR_SYMBOL: {
            int idx = var_index(vs, e->data.symbol.name);
            if (idx < 0) return 0;
            fmpq_mpoly_gen(out, idx, ctx);
            return 1;
        }
        case EXPR_FUNCTION: {
            const char* h = fn_head_name(e);
            if (!h) return 0;
            size_t n = e->data.function.arg_count;

            if (h == SYM_Rational) {
                if (n != 2) return 0;
                fmpq_t c; fmpq_init(c);
                if (!fmpz_from_int_expr(fmpq_numref(c), e->data.function.args[0]) ||
                    !fmpz_from_int_expr(fmpq_denref(c), e->data.function.args[1])) {
                    fmpq_clear(c);
                    return 0;
                }
                fmpq_canonicalise(c);
                fmpq_mpoly_set_fmpq(out, c, ctx);
                fmpq_clear(c);
                return 1;
            }
            if (h == SYM_Plus) {
                /* Monomial summands are pushed unsorted and sorted once at
                 * the end; adding them one at a time re-merged the growing
                 * sum on every term, quadratic in its length (1.1 s for an
                 * expanded 20k-term polynomial, against 2 ms this way).  The
                 * few non-monomial summands are added in the ordinary way. */
                fmpq_mpoly_zero(out, ctx);
                fmpq_mpoly_t rest; fmpq_mpoly_init(rest, ctx);
                slong nv = (slong)vs->count;
                ulong* exps = calloc((size_t)(nv > 0 ? nv : 1), sizeof(ulong));
                /* the non-monomial summands, summed by a balanced tree */
                fmpq_mpoly_struct* parts = malloc((n > 0 ? n : 1) * sizeof(fmpq_mpoly_struct));
                slong np = 0;
                fmpq_t c; fmpq_init(c);
                int ok = exps != NULL && parts != NULL, pushed = 0;
                for (size_t i = 0; i < n && ok; i++) {
                    const Expr* a = e->data.function.args[i];
                    if (monomial_parse(a, vs, c, exps)) {
                        if (!fmpq_is_zero(c)) {
                            fmpq_mpoly_push_term_fmpq_ui(out, c, exps, ctx);
                            pushed = 1;
                        }
                        continue;
                    }
                    fmpq_mpoly_init(parts + np, ctx);
                    ok = to_mpoly(a, parts + np, ctx, vs);
                    np++;
                }
                if (ok && pushed) {
                    fmpq_mpoly_sort_terms(out, ctx);
                    fmpq_mpoly_combine_like_terms(out, ctx);
                }
                if (parts) mpoly_sum_tree(rest, parts, np, ctx);
                if (ok) fmpq_mpoly_add(out, out, rest, ctx);
                fmpq_clear(c);
                free(exps);
                fmpq_mpoly_clear(rest, ctx);
                return ok;
            }
            if (h == SYM_Times) {
                /* A balanced product tree, not a running product: multiplying
                 * the accumulated product by one factor at a time re-reads the
                 * whole (growing) product per factor, so Product[1 + x^k,
                 * {k, 100}] cost ~n^2/2 coefficient operations on long
                 * integers; pairing equal-sized operands lets the univariate
                 * case reach FLINT's subquadratic dense multiplication and is
                 * never worse in the multivariate one. */
                if (n <= 2) {
                    fmpq_mpoly_one(out, ctx);
                    fmpq_mpoly_t t; fmpq_mpoly_init(t, ctx);
                    int ok = 1;
                    for (size_t i = 0; i < n && ok; i++) {
                        ok = to_mpoly(e->data.function.args[i], t, ctx, vs);
                        if (ok) fmpq_mpoly_mul(out, out, t, ctx);
                    }
                    fmpq_mpoly_clear(t, ctx);
                    return ok;
                }
                fmpq_mpoly_struct* f = malloc(sizeof(fmpq_mpoly_struct) * n);
                if (!f) return 0;
                size_t m = 0;
                int ok = 1;
                for (size_t i = 0; i < n && ok; i++) {
                    fmpq_mpoly_init(f + m, ctx);
                    ok = to_mpoly(e->data.function.args[i], f + m, ctx, vs);
                    m++;
                }
                while (ok && m > 1) {
                    size_t k = 0;
                    for (size_t i = 0; i + 1 < m; i += 2) {
                        fmpq_mpoly_mul(f + k, f + i, f + i + 1, ctx);
                        k++;
                    }
                    if (m & 1) { fmpq_mpoly_swap(f + k, f + m - 1, ctx); k++; }
                    for (size_t i = k; i < m; i++) fmpq_mpoly_clear(f + i, ctx);
                    m = k;
                }
                if (ok) fmpq_mpoly_swap(out, f, ctx);
                for (size_t i = 0; i < m; i++) fmpq_mpoly_clear(f + i, ctx);
                free(f);
                return ok;
            }
            if (h == SYM_Power) {
                if (n != 2) return 0;
                const Expr* exp = e->data.function.args[1];
                if (exp->type != EXPR_INTEGER || exp->data.integer < 0) return 0;
                fmpq_mpoly_t b; fmpq_mpoly_init(b, ctx);
                int ok = to_mpoly(e->data.function.args[0], b, ctx, vs);
                if (ok) ok = bridge_qpow(out, b, (ulong)exp->data.integer, ctx);
                fmpq_mpoly_clear(b, ctx);
                return ok;
            }
            return 0;
        }
        default:
            return 0;
    }
}

/* ------------------------------------------------------------------ */
/*  fmpq_mpoly -> Expr                                                 */
/* ------------------------------------------------------------------ */

static Expr* expr_from_mpz_local(const mpz_t z) {
    return expr_bigint_normalize(expr_new_bigint_from_mpz(z));
}

static Expr* expr_from_fmpq_local(const fmpq_t q) {
    mpz_t nz, dz;
    mpz_init(nz);
    mpz_init(dz);
    fmpz_get_mpz(nz, fmpq_numref(q));
    fmpz_get_mpz(dz, fmpq_denref(q));
    Expr* r;
    if (mpz_cmp_si(dz, 1) == 0) {
        r = expr_from_mpz_local(nz);
    } else {
        Expr* args[2] = { expr_from_mpz_local(nz), expr_from_mpz_local(dz) };
        r = expr_new_function(expr_new_symbol(SYM_Rational), args, 2);
    }
    mpz_clear(nz);
    mpz_clear(dz);
    return r;
}

/*
 * Render an fmpq_mpoly as an (unsimplified but correct) Expr tree:
 * Plus[ Times[coeff, var^e, ...], ... ]. The evaluator canonicalises it after
 * the builtin returns, so we need not produce sorted/normal form here.
 */
/* True when no rule can rewrite a Plus/Times/Power built here and `var` has
 * no value: the canonical univariate form below is then the evaluator's own
 * fixed point, so it may be stamped as one. */
static bool univariate_canonical_ok(const char* var) {
    if (symtab_up_value_count != 0) return false;
    const char* hs[3] = { SYM_Plus, SYM_Times, SYM_Power };
    for (int i = 0; i < 3; i++) {
        SymbolDef* d = symtab_get_def(hs[i]);
        if (!d || d->down_values || d->sub_values || d->own_values) return false;
    }
    SymbolDef* v = symtab_get_def(var);
    return v && !v->own_values;
}

/* A univariate polynomial straight into its evaluated form: terms in
 * ascending degree (the canonical order of c x^k terms is by degree alone),
 * each c x^k as Times[c, Power[x, k]] (or x^k when c = 1), the variable node
 * shared, and every compound node stamped as a fixed point.  Handing the raw
 * tree to the evaluator instead re-evaluated every term and re-sorted the sum:
 * for the 5051-term Expand[Product[1 + x^k, {k, 100}]] that was ~3/4 of the
 * Expand.  NULL when the shortcut does not apply (caller builds the raw tree). */
static Expr* mpoly_to_expr_univariate(const fmpq_mpoly_t P, const fmpq_mpoly_ctx_t ctx,
                                      const char* var) {
    if (!univariate_canonical_ok(var)) return NULL;
    slong len = fmpq_mpoly_length(P, ctx);
    Expr** terms = malloc(sizeof(Expr*) * (size_t)len);
    if (!terms) return NULL;
    Expr* x = expr_new_symbol(var);
    fmpq_t c;
    fmpq_init(c);
    ulong ex[1];
    /* FLINT stores the terms by descending degree. */
    for (slong i = len - 1, t = 0; i >= 0; i--, t++) {
        fmpq_mpoly_get_term_coeff_fmpq(c, P, i, ctx);
        fmpq_mpoly_get_term_exp_ui(ex, P, i, ctx);
        Expr* coef = expr_from_fmpq_local(c);
        eval_mark_fixed_point(coef);                  /* Rational[n, d]: canonical */
        if (ex[0] == 0) { terms[t] = coef; continue; }
        Expr* pw;
        if (ex[0] == 1) pw = expr_copy(x);
        else {
            Expr* pa[2] = { expr_copy(x), expr_new_integer((int64_t)ex[0]) };
            pw = expr_new_function(expr_new_symbol(SYM_Power), pa, 2);
            eval_mark_fixed_point(pw);
        }
        if (fmpq_is_one(c)) { expr_free(coef); terms[t] = pw; continue; }
        Expr* ta[2] = { coef, pw };
        terms[t] = expr_new_function(expr_new_symbol(SYM_Times), ta, 2);
        eval_mark_fixed_point(terms[t]);
    }
    fmpq_clear(c);
    expr_free(x);
    Expr* out;
    if (len == 1) out = terms[0];
    else {
        out = expr_new_function(expr_new_symbol(SYM_Plus), terms, (size_t)len);
        eval_mark_fixed_point(out);
    }
    free(terms);
    return out;
}

static Expr* mpoly_to_expr(const fmpq_mpoly_t P, const fmpq_mpoly_ctx_t ctx,
                           const VarSet* vs) {
    slong len = fmpq_mpoly_length(P, ctx);
    if (len == 0) return expr_new_integer(0);
    if (vs->count == 1) {
        Expr* u = mpoly_to_expr_univariate(P, ctx, vs->names[0]);
        if (u) return u;
    }

    slong nv = (slong)vs->count;
    ulong* exps = malloc(sizeof(ulong) * (size_t)(nv > 0 ? nv : 1));
    Expr** terms = malloc(sizeof(Expr*) * (size_t)len);
    if (!exps || !terms) { free(exps); free(terms); return NULL; }

    fmpq_t c;
    fmpq_init(c);
    for (slong i = 0; i < len; i++) {
        fmpq_mpoly_get_term_coeff_fmpq(c, P, i, ctx);
        fmpq_mpoly_get_term_exp_ui(exps, P, i, ctx);

        Expr** factors = malloc(sizeof(Expr*) * (size_t)(nv + 1));
        if (!factors) {
            for (slong j = 0; j < i; j++) expr_free(terms[j]);
            fmpq_clear(c);
            free(exps);
            free(terms);
            return NULL;
        }
        size_t nf = 0;
        factors[nf++] = expr_from_fmpq_local(c);
        for (slong v = 0; v < nv; v++) {
            if (exps[v] == 0) continue;
            Expr* var = expr_new_symbol(vs->names[v]);
            if (exps[v] == 1) {
                factors[nf++] = var;
            } else {
                Expr* pa[2] = { var, expr_new_integer((int64_t)exps[v]) };
                factors[nf++] = expr_new_function(expr_new_symbol(SYM_Power), pa, 2);
            }
        }
        terms[i] = (nf == 1) ? factors[0]
                             : expr_new_function(expr_new_symbol(SYM_Times), factors, nf);
        free(factors);
    }
    fmpq_clear(c);
    free(exps);

    Expr* result = (len == 1)
                       ? terms[0]
                       : expr_new_function(expr_new_symbol(SYM_Plus), terms, (size_t)len);
    free(terms);
    return result;
}

/* ------------------------------------------------------------------ */
/*  Public API                                                        */
/* ------------------------------------------------------------------ */

int flint_bridge_available(void) { return 1; }

int flint_is_polynomial_over_q(const Expr* e) {
    if (!e) return 0;
    VarSet vs;
    memset(&vs, 0, sizeof vs);
    int ok = collect_vars(e, &vs);   /* accepts numeric constants (count 0) too */
    varset_free(&vs);
    return ok;
}

Expr* flint_expand_polynomial(const Expr* e) {
    if (!e) return NULL;

    VarSet vs;
    memset(&vs, 0, sizeof vs);
    if (!collect_vars(e, &vs)) { varset_free(&vs); return NULL; }
    if (vs.count == 0) { varset_free(&vs); return NULL; } /* numeric: nothing to expand */
    qsort(vs.names, vs.count, sizeof(char*), cmp_str);

    const fmpq_mpoly_ctx_struct* ctx;
    ctx = bridge_ctx_lex((slong)vs.count);

    fmpq_mpoly_t P;
    fmpq_mpoly_init(P, ctx);

    Expr* out = NULL;
    if (to_mpoly(e, P, ctx, &vs))
        out = mpoly_to_expr(P, ctx, &vs);

    fmpq_mpoly_clear(P, ctx);
    /* ctx is a cached shared context: not cleared */
    varset_free(&vs);
    return out;
}

/* ------------------------------------------------------------------ */
/*  Expand with opaque kernels as generators                          */
/* ------------------------------------------------------------------ */

/* collect_vars accepts only symbols, so a polynomial in kernels -- f[1],
 * g[x[i], x[j]], Sin[x], Log[y] -- went to the generic term-by-term
 * distributor: (f[1] + ... + f[6])^8 cost 12x the same polynomial in symbols.
 * Here each maximal kernel node is a generator, found through a hash table
 * (expr_hash + expr_eq), and the polynomial is expanded in packed arithmetic.
 *
 * Expand never looks inside a kernel, so the kernels need not be algebraically
 * independent (unlike the GCD abstraction): expanding is distribution, and the
 * caller evaluates the result, which applies every Times rule a product of
 * kernels obeys (Sin[x] Csc[x] -> 1) exactly as on the classical path.  What
 * must be excluded is a kernel whose MULTIPLICATION has its own semantics,
 * which collecting k*k into k^2 before evaluation would bypass:
 *   - heads with their own arithmetic or threading (List, Interval, SeriesData,
 *     ConditionalExpression, DirectedInfinity, AlgebraicNumber, Root, ...):
 *     only non-System heads and NumericFunction System heads are kernels;
 *   - a head carrying UpValues (g /: g[a_] g[b_] := ... fires on g[1] g[1]
 *     but not on g[1]^2);
 *   - user rules for Plus, Times or Power (checked by the caller).
 * Anything else outside Plus / Times / Power(n >= 0) / integers / rationals /
 * symbols declines, as does a generator count above the context cache. */

typedef struct {
    Expr** gen;          /* generator nodes (symbols and kernels), borrowed */
    uint64_t* gh;        /* their hashes */
    size_t n, cap;
    int64_t* slot;       /* open addressing: index into gen, -1 empty */
    size_t scap;         /* power of two */
} KxGens;

static void kx_free(KxGens* g) { free(g->gen); free(g->gh); free(g->slot); }

static int kx_rehash(KxGens* g, size_t scap) {
    int64_t* s = malloc(sizeof(int64_t) * scap);
    if (!s) return 0;
    for (size_t i = 0; i < scap; i++) s[i] = -1;
    for (size_t i = 0; i < g->n; i++) {
        size_t k = (size_t)g->gh[i] & (scap - 1);
        while (s[k] != -1) k = (k + 1) & (scap - 1);
        s[k] = (int64_t)i;
    }
    free(g->slot);
    g->slot = s; g->scap = scap;
    return 1;
}

/* Index of `e` among the generators, adding it when `add`; -1 when absent
 * (or on allocation failure). */
static int64_t kx_index(KxGens* g, Expr* e, int add) {
    uint64_t h = expr_hash(e);
    if (g->scap) {
        size_t k = (size_t)h & (g->scap - 1);
        while (g->slot[k] != -1) {
            int64_t i = g->slot[k];
            if (g->gh[i] == h && expr_eq(g->gen[i], e)) return i;
            k = (k + 1) & (g->scap - 1);
        }
    }
    if (!add) return -1;
    if (g->n == g->cap) {
        size_t c = g->cap ? 2 * g->cap : 16;
        Expr** a = realloc(g->gen, sizeof(Expr*) * c);
        if (!a) return -1;
        g->gen = a;
        uint64_t* b = realloc(g->gh, sizeof(uint64_t) * c);
        if (!b) return -1;
        g->gh = b;
        g->cap = c;
    }
    int64_t idx = (int64_t)g->n;
    g->gen[g->n] = e; g->gh[g->n] = h; g->n++;
    if (2 * g->n > g->scap)                         /* rehash inserts every entry */
        return kx_rehash(g, g->scap ? 2 * g->scap : 64) ? idx : -1;
    size_t k = (size_t)h & (g->scap - 1);
    while (g->slot[k] != -1) k = (k + 1) & (g->scap - 1);
    g->slot[k] = idx;
    return idx;
}

static int kx_is_kernel(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return 0;
    const Expr* h = e->data.function.head;
    if (!h || h->type != EXPR_SYMBOL) return 0;           /* compound heads: classical */
    const char* n = h->data.symbol.name;
    if (n == SYM_Plus || n == SYM_Times || n == SYM_Power || n == SYM_Rational ||
        n == SYM_Complex || n == SYM_List || n == SYM_Interval ||
        n == SYM_SeriesData || n == SYM_ConditionalExpression ||
        n == SYM_DirectedInfinity || n == SYM_AlgebraicNumber || n == SYM_Root ||
        n == SYM_Overflow || n == SYM_Association || n == SYM_SparseArray)
        return 0;
    SymbolDef* d = h->data.symbol.def;
    if (!d) d = symtab_get_def(n);
    if (!d) return 0;
#if UP_VALUES
    if (d->up_values) return 0;
#endif
    if (d->is_system && !(d->attributes & ATTR_NUMERICFUNCTION)) return 0;
    return 1;
}

/* Gather the generators; 0 when `e` is outside the representable shape.
 * *nkern counts the kernel generators (the path is only worth taking with
 * at least one -- a symbols-only input is flint_expand_polynomial's). */
static int kx_collect(Expr* e, KxGens* g, size_t* nkern) {
    switch (e->type) {
        case EXPR_INTEGER: case EXPR_BIGINT:
            return 1;
        case EXPR_SYMBOL:
            return kx_index(g, e, 1) >= 0;
        case EXPR_FUNCTION: {
            const Expr* h = e->data.function.head;
            const char* n = (h && h->type == EXPR_SYMBOL) ? h->data.symbol.name : NULL;
            size_t na = e->data.function.arg_count;
            /* A canonical Rational may carry GMP parts (the Stirling and
             * exponential-series coefficients of a padded Series do). */
            if (n == SYM_Rational)
                return na == 2 &&
                       (e->data.function.args[0]->type == EXPR_INTEGER ||
                        e->data.function.args[0]->type == EXPR_BIGINT) &&
                       (e->data.function.args[1]->type == EXPR_INTEGER ||
                        e->data.function.args[1]->type == EXPR_BIGINT);
            if (n == SYM_Plus || n == SYM_Times) {
                for (size_t i = 0; i < na; i++)
                    if (!kx_collect(e->data.function.args[i], g, nkern)) return 0;
                return 1;
            }
            if (n == SYM_Power) {
                if (na != 2) return 0;
                const Expr* x = e->data.function.args[1];
                if (x->type != EXPR_INTEGER || x->data.integer < 0) return 0;
                return kx_collect(e->data.function.args[0], g, nkern);
            }
            if (!kx_is_kernel(e)) return 0;
            size_t before = g->n;
            if (kx_index(g, e, 1) < 0) return 0;
            if (g->n > before) (*nkern)++;
            return 1;
        }
        default:
            return 0;
    }
}

/* A summand that is a monomial -- a rational coefficient times powers of
 * generators -- straight into (c, exps).  0 when it is not one. */
static int kx_monomial(Expr* e, KxGens* g, fmpq_t c, ulong* exps) {
    int64_t i;
    switch (e->type) {
        case EXPR_INTEGER:
            fmpq_mul_si(c, c, e->data.integer);
            return 1;
        case EXPR_BIGINT: {
            fmpz_t z; fmpz_init(z); fmpz_set_mpz(z, e->data.bigint);
            fmpq_mul_fmpz(c, c, z); fmpz_clear(z);
            return 1;
        }
        case EXPR_SYMBOL:
            if ((i = kx_index(g, e, 0)) < 0) return 0;
            exps[i]++;
            return 1;
        case EXPR_FUNCTION: {
            const Expr* h = e->data.function.head;
            const char* n = (h && h->type == EXPR_SYMBOL) ? h->data.symbol.name : NULL;
            if (n == SYM_Rational) {
                fmpq_t q; fmpq_init(q);
                const Expr* rn = e->data.function.args[0];
                const Expr* rd = e->data.function.args[1];
                if (rn->type == EXPR_BIGINT) fmpz_set_mpz(fmpq_numref(q), rn->data.bigint);
                else fmpz_set_si(fmpq_numref(q), rn->data.integer);
                if (rd->type == EXPR_BIGINT) fmpz_set_mpz(fmpq_denref(q), rd->data.bigint);
                else fmpz_set_si(fmpq_denref(q), rd->data.integer);
                fmpq_canonicalise(q);
                fmpq_mul(c, c, q); fmpq_clear(q);
                return 1;
            }
            if (n == SYM_Times) {
                for (size_t k = 0; k < e->data.function.arg_count; k++)
                    if (!kx_monomial(e->data.function.args[k], g, c, exps)) return 0;
                return 1;
            }
            if (n == SYM_Power) {
                Expr* b = e->data.function.args[0];
                if ((i = kx_index(g, b, 0)) < 0) return 0;   /* (a + b)^k: not a monomial */
                exps[i] += (ulong)e->data.function.args[1]->data.integer;
                return 1;
            }
            if (n == SYM_Plus) return 0;
            if ((i = kx_index(g, e, 0)) < 0) return 0;
            exps[i]++;
            return 1;
        }
        default:
            return 0;
    }
}

static int kx_to_mpoly(Expr* e, fmpq_mpoly_t out, const fmpq_mpoly_ctx_struct* ctx, KxGens* g) {
    slong nv = (slong)g->n;
    const Expr* h = (e->type == EXPR_FUNCTION) ? e->data.function.head : NULL;
    const char* n = (h && h->type == EXPR_SYMBOL) ? h->data.symbol.name : NULL;
    if (n == SYM_Plus) {
        /* Monomial summands are pushed and combined once -- adding them one by
         * one into a growing sum is quadratic in the term count. */
        ulong* exps = calloc((size_t)(nv > 0 ? nv : 1), sizeof(ulong));
        if (!exps) return 0;
        fmpq_t c; fmpq_init(c);
        fmpq_mpoly_t rest, t;
        fmpq_mpoly_init(rest, ctx); fmpq_mpoly_init(t, ctx);
        fmpq_mpoly_zero(out, ctx);
        int ok = 1;
        for (size_t k = 0; k < e->data.function.arg_count && ok; k++) {
            Expr* a = e->data.function.args[k];
            fmpq_one(c);
            memset(exps, 0, sizeof(ulong) * (size_t)(nv > 0 ? nv : 1));
            if (kx_monomial(a, g, c, exps)) {
                if (!fmpq_is_zero(c)) fmpq_mpoly_push_term_fmpq_ui(out, c, exps, ctx);
            } else {
                ok = kx_to_mpoly(a, t, ctx, g);
                if (ok) fmpq_mpoly_add(rest, rest, t, ctx);
            }
        }
        if (ok) {
            fmpq_mpoly_sort_terms(out, ctx);
            fmpq_mpoly_combine_like_terms(out, ctx);
            fmpq_mpoly_add(out, out, rest, ctx);
        }
        fmpq_mpoly_clear(rest, ctx); fmpq_mpoly_clear(t, ctx);
        fmpq_clear(c); free(exps);
        return ok;
    }
    if (n == SYM_Times) {
        fmpq_mpoly_one(out, ctx);
        fmpq_mpoly_t t; fmpq_mpoly_init(t, ctx);
        int ok = 1;
        for (size_t k = 0; k < e->data.function.arg_count && ok; k++) {
            ok = kx_to_mpoly(e->data.function.args[k], t, ctx, g);
            if (ok) fmpq_mpoly_mul(out, out, t, ctx);
        }
        fmpq_mpoly_clear(t, ctx);
        return ok;
    }
    if (n == SYM_Power) {
        fmpq_mpoly_t b; fmpq_mpoly_init(b, ctx);
        int ok = kx_to_mpoly(e->data.function.args[0], b, ctx, g);
        if (ok) ok = bridge_qpow(out, b, (ulong)e->data.function.args[1]->data.integer, ctx);
        fmpq_mpoly_clear(b, ctx);
        return ok;
    }
    /* number, symbol, Rational or kernel: a monomial */
    ulong* exps = calloc((size_t)(nv > 0 ? nv : 1), sizeof(ulong));
    if (!exps) return 0;
    fmpq_t c; fmpq_init(c); fmpq_one(c);
    int ok = kx_monomial(e, g, c, exps);
    fmpq_mpoly_zero(out, ctx);
    if (ok && !fmpq_is_zero(c)) fmpq_mpoly_push_term_fmpq_ui(out, c, exps, ctx);
    fmpq_clear(c); free(exps);
    return ok;
}

/* P rendered with generator i as a copy of gens[i] (unevaluated tree, like
 * mpoly_to_expr). */
static Expr* kx_mpoly_to_expr(const fmpq_mpoly_t P, const fmpq_mpoly_ctx_struct* ctx, KxGens* g) {
    slong len = fmpq_mpoly_length(P, ctx);
    if (len == 0) return expr_new_integer(0);
    slong nv = (slong)g->n;
    ulong* exps = malloc(sizeof(ulong) * (size_t)(nv > 0 ? nv : 1));
    Expr** terms = malloc(sizeof(Expr*) * (size_t)len);
    Expr** factors = malloc(sizeof(Expr*) * (size_t)(nv + 1));
    if (!exps || !terms || !factors) { free(exps); free(terms); free(factors); return NULL; }
    fmpq_t c; fmpq_init(c);
    for (slong i = 0; i < len; i++) {
        fmpq_mpoly_get_term_coeff_fmpq(c, P, i, ctx);
        fmpq_mpoly_get_term_exp_ui(exps, P, i, ctx);
        size_t nf = 0;
        if (!fmpq_is_one(c) || nv == 0) factors[nf++] = expr_from_fmpq_local(c);
        for (slong v = 0; v < nv; v++) {
            if (exps[v] == 0) continue;
            Expr* var = expr_copy(g->gen[v]);
            if (exps[v] == 1) factors[nf++] = var;
            else {
                Expr* pa[2] = { var, expr_new_integer((int64_t)exps[v]) };
                factors[nf++] = expr_new_function(expr_new_symbol(SYM_Power), pa, 2);
            }
        }
        terms[i] = (nf == 1) ? factors[0]
                 : (nf == 0) ? expr_new_integer(1)
                 : expr_new_function(expr_new_symbol(SYM_Times), factors, nf);
    }
    fmpq_clear(c);
    free(exps); free(factors);
    Expr* r = (len == 1) ? terms[0] : expr_new_function(expr_new_symbol(SYM_Plus), terms, (size_t)len);
    free(terms);
    return r;
}

/* DAG-aware conversion for the series numerators.  Series coefficients are
 * expression DAGs (expr_copy shares a subtree by reference), and one built by
 * a recurrence can have a TREE size exponential in its node count; walking it
 * as a tree (kx_collect / kx_to_mpoly) then never finishes -- the one-sided
 * limit of ArcTanh at a branch point (R6-D04b) spent minutes in that walk.
 * These visit each distinct node once: a pointer-keyed table remembers the
 * nodes already collected and the polynomial already computed for each. */
typedef struct {
    const Expr** key;
    fmpq_mpoly_struct* val;     /* NULL for the collect pass's visited set */
    size_t cap, n;
} DagMemo;

static size_t dag_hash(const Expr* e, size_t mask) {
    uintptr_t u = (uintptr_t)e;
    u ^= u >> 17; u *= (uintptr_t)0x9E3779B97F4A7C15ULL; u ^= u >> 29;
    return (size_t)u & mask;
}

/* Index of e (inserting it when absent: *fresh = 1), or (size_t)-1 on OOM. */
static size_t dag_slot(DagMemo* m, const Expr* e, const fmpq_mpoly_ctx_struct* ctx, int* fresh) {
    *fresh = 0;
    if (2 * (m->n + 1) > m->cap) {
        size_t nc = m->cap ? 2 * m->cap : 256;
        const Expr** nk = calloc(nc, sizeof(Expr*));
        fmpq_mpoly_struct* nv = ctx ? flint_malloc(sizeof(fmpq_mpoly_struct) * nc) : NULL;
        if (!nk || (ctx && !nv)) { free(nk); if (nv) flint_free(nv); return (size_t)-1; }
        for (size_t i = 0; i < m->cap; i++) {
            if (!m->key[i]) continue;
            size_t k = dag_hash(m->key[i], nc - 1);
            while (nk[k]) k = (k + 1) & (nc - 1);
            nk[k] = m->key[i];
            if (ctx) nv[k] = m->val[i];          /* struct move */
        }
        free(m->key);
        if (m->val) flint_free(m->val);
        m->key = nk; m->val = nv; m->cap = nc;
    }
    size_t k = dag_hash(e, m->cap - 1);
    while (m->key[k] && m->key[k] != e) k = (k + 1) & (m->cap - 1);
    if (!m->key[k]) {
        m->key[k] = e;
        m->n++;
        *fresh = 1;
        if (ctx) fmpq_mpoly_init(m->val + k, ctx);
    }
    return k;
}

static void dag_free(DagMemo* m, const fmpq_mpoly_ctx_struct* ctx) {
    if (m->val)
        for (size_t i = 0; i < m->cap; i++)
            if (m->key[i]) fmpq_mpoly_clear(m->val + i, ctx);
    free(m->key);
    if (m->val) flint_free(m->val);
    memset(m, 0, sizeof *m);
}

/* kx_collect, each distinct node once. */
static int dag_collect(Expr* e, KxGens* g, DagMemo* seen) {
    if (e->type == EXPR_FUNCTION) {
        int fresh;
        if (dag_slot(seen, e, NULL, &fresh) == (size_t)-1) return 0;
        if (!fresh) return 1;
        const Expr* h = e->data.function.head;
        const char* n = (h && h->type == EXPR_SYMBOL) ? h->data.symbol.name : NULL;
        size_t na = e->data.function.arg_count;
        if (n == SYM_Plus || n == SYM_Times) {
            for (size_t i = 0; i < na; i++)
                if (!dag_collect(e->data.function.args[i], g, seen)) return 0;
            return 1;
        }
        if (n == SYM_Power) {
            if (na != 2) return 0;
            const Expr* x = e->data.function.args[1];
            if (x->type != EXPR_INTEGER || x->data.integer < 0) return 0;
            return dag_collect(e->data.function.args[0], g, seen);
        }
    }
    size_t nk = 0;
    return kx_collect(e, g, &nk);
}

/* kx_to_mpoly, each distinct node once (its polynomial is remembered). */
static int dag_to_mpoly(Expr* e, fmpq_mpoly_t out, const fmpq_mpoly_ctx_struct* ctx, KxGens* g,
                        DagMemo* memo) {
    const Expr* h = (e->type == EXPR_FUNCTION) ? e->data.function.head : NULL;
    const char* n = (h && h->type == EXPR_SYMBOL) ? h->data.symbol.name : NULL;
    if (n != SYM_Plus && n != SYM_Times && n != SYM_Power) return kx_to_mpoly(e, out, ctx, g);
    int fresh;
    size_t k = dag_slot(memo, e, ctx, &fresh);
    if (k == (size_t)-1) return 0;
    if (!fresh) { fmpq_mpoly_set(out, memo->val + k, ctx); return 1; }
    fmpq_mpoly_t acc, t;
    fmpq_mpoly_init(acc, ctx); fmpq_mpoly_init(t, ctx);
    int ok = 1;
    if (n == SYM_Power) {
        ok = dag_to_mpoly(e->data.function.args[0], t, ctx, g, memo) &&
             bridge_qpow(acc, t, (ulong)e->data.function.args[1]->data.integer, ctx);
    } else {
        if (n == SYM_Plus) fmpq_mpoly_zero(acc, ctx); else fmpq_mpoly_one(acc, ctx);
        for (size_t i = 0; i < e->data.function.arg_count && ok; i++) {
            ok = dag_to_mpoly(e->data.function.args[i], t, ctx, g, memo);
            if (!ok) break;
            if (n == SYM_Plus) fmpq_mpoly_add(acc, acc, t, ctx);
            else fmpq_mpoly_mul(acc, acc, t, ctx);
        }
    }
    if (ok) {
        /* the table may have grown during the recursion: find the slot again */
        k = dag_slot(memo, e, ctx, &fresh);
        if (k == (size_t)-1) ok = 0;
        else { fmpq_mpoly_set(memo->val + k, acc, ctx); fmpq_mpoly_set(out, acc, ctx); }
    }
    fmpq_mpoly_clear(acc, ctx); fmpq_mpoly_clear(t, ctx);
    return ok;
}

/* The numerators of a truncated series inverse (see flint_bridge.h). */

int flint_series_inv_numerators(Expr* const* a, size_t na, size_t N, Expr** c_out) {
    if (na == 0 || N == 0) return 0;
    KxGens g; memset(&g, 0, sizeof g);
    DagMemo seen; memset(&seen, 0, sizeof seen);
    for (size_t i = 0; i < na; i++)
        if (!dag_collect(a[i], &g, &seen)) { dag_free(&seen, NULL); kx_free(&g); return 0; }
    dag_free(&seen, NULL);
    if (g.n > BRIDGE_CTX_LEX_CAP) { kx_free(&g); return 0; }
    const fmpq_mpoly_ctx_struct* ctx = bridge_ctx_lex((slong)g.n);
    size_t m = na < N ? na : N;                 /* a_0 .. a_(m-1) matter */
    fmpq_mpoly_struct* P = flint_malloc(sizeof(fmpq_mpoly_struct) * m);
    fmpq_mpoly_struct* C = flint_malloc(sizeof(fmpq_mpoly_struct) * N);
    for (size_t i = 0; i < m; i++) fmpq_mpoly_init(P + i, ctx);
    for (size_t k = 0; k < N; k++) fmpq_mpoly_init(C + k, ctx);
    int ok = 1;
    {
        DagMemo memo; memset(&memo, 0, sizeof memo);
        for (size_t i = 0; i < m && ok; i++) ok = dag_to_mpoly(a[i], P + i, ctx, &g, &memo);
        dag_free(&memo, ctx);
    }
    if (ok && fmpq_mpoly_is_zero(P + 0, ctx)) ok = 0;
    if (ok) {
        /* P_i <- a_i a0^(i-1) for i >= 1 (a0 kept in P_0 for the powers). */
        fmpq_mpoly_t pw, t;
        fmpq_mpoly_init(pw, ctx); fmpq_mpoly_init(t, ctx);
        fmpq_mpoly_one(pw, ctx);
        for (size_t i = 1; i < m; i++) {
            if (i >= 2) fmpq_mpoly_mul(pw, pw, P + 0, ctx);
            if (!fmpq_mpoly_is_zero(P + i, ctx)) fmpq_mpoly_mul(P + i, P + i, pw, ctx);
        }
        /* c_0 = 1, c_k = -sum_{i=1..k} P_i c_(k-i). */
        fmpq_mpoly_one(C + 0, ctx);
        for (size_t k = 1; k < N && ok; k++) {
            if (tc_deadline_passed()) { ok = 0; break; }
            for (size_t i = 1; i <= k && i < m; i++) {
                if (fmpq_mpoly_is_zero(P + i, ctx) || fmpq_mpoly_is_zero(C + (k - i), ctx)) continue;
                if (fmpq_mpoly_is_fmpq(P + i, ctx)) {
                    fmpq_t q; fmpq_init(q);
                    fmpq_mpoly_get_fmpq(q, P + i, ctx);
                    fmpq_mpoly_scalar_mul_fmpq(t, C + (k - i), q, ctx);
                    fmpq_clear(q);
                } else {
                    fmpq_mpoly_mul(t, P + i, C + (k - i), ctx);
                }
                fmpq_mpoly_sub(C + k, C + k, t, ctx);
            }
        }
        fmpq_mpoly_clear(pw, ctx); fmpq_mpoly_clear(t, ctx);
    }
    if (ok) {
        for (size_t k = 0; k < N; k++) {
            c_out[k] = kx_mpoly_to_expr(C + k, ctx, &g);
            if (!c_out[k]) {
                for (size_t j = 0; j < k; j++) expr_free(c_out[j]);
                ok = 0;
                break;
            }
        }
    }
    for (size_t i = 0; i < m; i++) fmpq_mpoly_clear(P + i, ctx);
    for (size_t k = 0; k < N; k++) fmpq_mpoly_clear(C + k, ctx);
    flint_free(P); flint_free(C);
    kx_free(&g);
    return ok;
}

Expr* flint_expand_polynomial_kernels(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return NULL;
    KxGens g; memset(&g, 0, sizeof g);
    size_t nkern = 0;
    if (!kx_collect((Expr*)e, &g, &nkern) || nkern == 0 || g.n > BRIDGE_CTX_LEX_CAP) {
        kx_free(&g);
        return NULL;
    }
    const fmpq_mpoly_ctx_struct* ctx = bridge_ctx_lex((slong)g.n);
    fmpq_mpoly_t P; fmpq_mpoly_init(P, ctx);
    Expr* out = NULL;
    if (kx_to_mpoly((Expr*)e, P, ctx, &g)) out = kx_mpoly_to_expr(P, ctx, &g);
    fmpq_mpoly_clear(P, ctx);
    kx_free(&g);
    return out;
}

/* ------------------------------------------------------------------ */
/*  Field-coefficient Expand: polynomials over a number field Q(theta)  */
/*                                                                      */
/*  The ParallelMixedTower assembly expands polynomials in the tower    */
/*  generators whose coefficients are AlgebraicNumber[theta, {..}] (or, */
/*  for the Gaussian field Q(i), Complex[a,b]).  to_mpoly is rational-  */
/*  only, so those expansions fell to the generic Expr multiplier,      */
/*  re-evaluating every partial product through the full evaluator      */
/*  (~50% of a DSolve Q(i) profile: malloc/clock/symbol churn).  This   */
/*  does the whole expansion natively — substitute theta -> a fresh     */
/*  variable tau, expand over Q[gens, tau] in packed fmpq_mpoly, reduce */
/*  modulo the minimal polynomial M(tau), and read the reduced          */
/*  polynomial back as AlgebraicNumber-coefficient terms in ONE pass.   */
/*  This is the counterpart of SymPy's QQ<alpha> polynomial domain, and */
/*  the output is byte-identical (after canonical re-ordering) to the   */
/*  generic Expand it replaces.                                          */
/* ------------------------------------------------------------------ */

/* FIELD_TAU_NAME is defined in flint_bridge_internal.h. */

/* True iff `e` is the imaginary unit I == Complex[0, 1]. */
static int expr_is_imag_unit(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return 0;
    const char* h = fn_head_name(e);
    if (!h || h != SYM_Complex || e->data.function.arg_count != 2) return 0;
    const Expr* re = e->data.function.args[0];
    const Expr* im = e->data.function.args[1];
    return re->type == EXPR_INTEGER && re->data.integer == 0 &&
           im->type == EXPR_INTEGER && im->data.integer == 1;
}

typedef struct {
    const Expr* theta;   /* generator of the first AlgebraicNumber seen */
    int have_alg;
    int have_complex;
    int conflict;        /* two distinct algebraic generators present */
    int strict;          /* in: decline at the first non-polynomial node */
} FieldScan;

/* Locate the algebraic generator(s) of `e` without recursing into a generator
 * or (rational) coordinate list.  Sets conflict when two AlgebraicNumbers carry
 * structurally-distinct generators. */
static void field_scan(const Expr* e, FieldScan* fs) {
    if (fs->conflict || !e) return;
    if (e->type != EXPR_FUNCTION) return;
    const char* h = fn_head_name(e);
    /* `strict` (the field EXPANDERS): decline at the first node the expander
     * cannot represent -- any head other than the polynomial and field-element
     * ones, or a Power whose exponent is not a non-negative integer.  Their
     * collect_vars step rejects exactly these, so walking the rest of the tree
     * only to fail there is waste (a 10395-term sum of g[...] kernel products
     * was scanned whole at every Expand level, issue #112).  Not for the
     * Together/Cancel/GCD callers, which accept denominators and radicals.
     * `conflict` doubles as the decline flag. */
    if (fs->strict && h != SYM_AlgebraicNumber && h != SYM_Complex && h != SYM_Plus &&
        h != SYM_Times && h != SYM_Rational &&
        !(h == SYM_Power && e->data.function.arg_count == 2 &&
          e->data.function.args[1]->type == EXPR_INTEGER &&
          e->data.function.args[1]->data.integer >= 0)) {
        fs->conflict = 1;
        return;
    }
    if (h && h == SYM_AlgebraicNumber && e->data.function.arg_count == 2) {
        const Expr* g = e->data.function.args[0];
        if (!fs->have_alg) { fs->theta = g; fs->have_alg = 1; }
        else if (!expr_eq(g, fs->theta)) fs->conflict = 1;
        return;
    }
    if (h && h == SYM_Complex) { fs->have_complex = 1; return; }
    field_scan(e->data.function.head, fs);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        field_scan(e->data.function.args[i], fs);
}

/* c0 + c1*tau + ... + ck*tau^k from a coords List (rational entries). */
static Expr* field_tau_from_coords(const Expr* coords) {
    if (!coords || coords->type != EXPR_FUNCTION) return NULL;
    size_t k = coords->data.function.arg_count;
    if (k == 0) return expr_new_integer(0);
    Expr** terms = malloc(sizeof(Expr*) * k);
    if (!terms) return NULL;
    size_t nt = 0;
    for (size_t i = 0; i < k; i++) {
        const Expr* ci = coords->data.function.args[i];
        if (i == 0) {
            terms[nt++] = expr_copy((Expr*)ci);
        } else {
            Expr* tsym = expr_new_symbol(FIELD_TAU_NAME);
            Expr* tp;
            if (i == 1) {
                tp = tsym;
            } else {
                Expr* pw[2] = { tsym, expr_new_integer((int64_t)i) };
                tp = expr_new_function(expr_new_symbol(SYM_Power), pw, 2);
            }
            Expr* mt[2] = { expr_copy((Expr*)ci), tp };
            terms[nt++] = expr_new_function(expr_new_symbol(SYM_Times), mt, 2);
        }
    }
    Expr* r = (nt == 1) ? terms[0]
                        : expr_new_function(expr_new_symbol(SYM_Plus), terms, nt);
    free(terms);
    return r;
}

/* Rewrite e replacing every field element by a polynomial in tau:
 *   AlgebraicNumber[theta, {c0..ck}] -> c0 + c1 tau + ... + ck tau^k
 *   Complex[a, b]                    -> a + b tau   (only when gaussian).
 * Every other node is copied structurally.  NULL on failure. */
static Expr* field_subst_tau(const Expr* e, int gaussian) {
    if (!e) return NULL;
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    const char* h = fn_head_name(e);
    if (h && h == SYM_AlgebraicNumber && e->data.function.arg_count == 2)
        return field_tau_from_coords(e->data.function.args[1]);
    if (h && h == SYM_Complex && e->data.function.arg_count == 2) {
        if (!gaussian) return NULL;
        Expr* bt[2] = { expr_copy(e->data.function.args[1]), expr_new_symbol(FIELD_TAU_NAME) };
        Expr* pa[2] = { expr_copy(e->data.function.args[0]),
                        expr_new_function(expr_new_symbol(SYM_Times), bt, 2) };
        return expr_new_function(expr_new_symbol(SYM_Plus), pa, 2);
    }
    size_t n = e->data.function.arg_count;
    Expr** args = malloc(sizeof(Expr*) * (n ? n : 1));
    if (!args) return NULL;
    for (size_t i = 0; i < n; i++) {
        args[i] = field_subst_tau(e->data.function.args[i], gaussian);
        if (!args[i]) { for (size_t j = 0; j < i; j++) expr_free(args[j]); free(args); return NULL; }
    }
    Expr* r = expr_new_function(expr_copy(e->data.function.head), args, n);
    free(args);
    return r;
}

/* M(tau) = sum_i m_i tau^i in `ctx` (tau at tau_idx) from integer List mp. */
static int field_build_minpoly(fmpq_mpoly_t M, const Expr* mp,
                               const fmpq_mpoly_ctx_struct* ctx,
                               slong nvars, slong tau_idx) {
    size_t nc = mp->data.function.arg_count;
    ulong* exps = calloc((size_t)(nvars > 0 ? nvars : 1), sizeof(ulong));
    if (!exps) return 0;
    fmpq_mpoly_zero(M, ctx);
    fmpq_t c; fmpq_init(c);
    fmpz_t z; fmpz_init(z);
    int ok = 1;
    for (size_t i = 0; i < nc; i++) {
        if (!fmpz_from_int_expr(z, mp->data.function.args[i])) { ok = 0; break; }
        if (fmpz_is_zero(z)) continue;
        fmpq_set_fmpz(c, z);                       /* denominator 1 */
        memset(exps, 0, (size_t)nvars * sizeof(ulong));
        exps[tau_idx] = (ulong)i;
        fmpq_mpoly_set_coeff_fmpq_ui(M, c, exps, ctx);
    }
    fmpz_clear(z); fmpq_clear(c); free(exps);
    return ok;
}

/* The coefficient (rational or AlgebraicNumber[theta, {c0..c_{n-1}}]) built from
 * the tau-coefficients accumulated in `coords` (degree < n).  Matches
 * poly_to_algnum_gen's canonical form exactly: a purely-rational coefficient
 * (all tau-powers >= 1 vanish) collapses to the rational, otherwise
 * AlgebraicNumber[theta, {c0..c_{n-1}}].  Shared by field_flush_group (Expand)
 * and flint_field_monomials (CoefficientRules) so both emit identical scalars. */
static Expr* field_group_coeff(const fmpq_poly_t coords, slong n, const Expr* theta) {
    int all_higher_zero = 1;
    for (slong i = 1; i < n && all_higher_zero; i++) {
        fmpq_t ci; fmpq_init(ci);
        fmpq_poly_get_coeff_fmpq(ci, coords, i);
        if (!fmpq_is_zero(ci)) all_higher_zero = 0;
        fmpq_clear(ci);
    }
    if (all_higher_zero) {
        fmpq_t c0; fmpq_init(c0);
        fmpq_poly_get_coeff_fmpq(c0, coords, 0);
        Expr* coeff = expr_from_fmpq_local(c0);
        fmpq_clear(c0);
        return coeff;
    }
    Expr** dl = malloc(sizeof(Expr*) * (size_t)n);
    fmpq_t ci; fmpq_init(ci);
    for (slong i = 0; i < n; i++) {
        fmpq_poly_get_coeff_fmpq(ci, coords, i);
        dl[i] = expr_from_fmpq_local(ci);
    }
    fmpq_clear(ci);
    Expr* clist = expr_new_function(expr_new_symbol(SYM_List), dl, (size_t)n);
    free(dl);
    Expr* an[2] = { expr_copy((Expr*)theta), clist };
    return expr_new_function(expr_new_symbol(SYM_AlgebraicNumber), an, 2);
}

/* Coefficient (rational or AlgebraicNumber[theta, {..}]) times gens-monomial,
 * built from the tau-coefficients accumulated in `coords` (degree < n) and the
 * exponent vector `gens_exp` (its tau_idx entry ignored). */
static Expr* field_flush_group(const fmpq_poly_t coords, const ulong* gens_exp,
                               slong nvars, slong tau_idx, slong n,
                               const Expr* theta, const VarSet* vs) {
    Expr* coeff = field_group_coeff(coords, n, theta);
    Expr** factors = malloc(sizeof(Expr*) * (size_t)(nvars + 1));
    size_t nf = 0;
    factors[nf++] = coeff;
    for (slong v = 0; v < nvars; v++) {
        if (v == tau_idx || gens_exp[v] == 0) continue;
        Expr* var = expr_new_symbol(vs->names[v]);
        if (gens_exp[v] == 1) {
            factors[nf++] = var;
        } else {
            Expr* pw[2] = { var, expr_new_integer((int64_t)gens_exp[v]) };
            factors[nf++] = expr_new_function(expr_new_symbol(SYM_Power), pw, 2);
        }
    }
    Expr* term = (nf == 1) ? factors[0]
                           : expr_new_function(expr_new_symbol(SYM_Times), factors, nf);
    free(factors);
    return term;
}

/* Reduced polynomial R (tau-degree < n) -> Expr with AlgebraicNumber
 * coefficients.  Terms of R sharing a gens-monomial are adjacent because tau is
 * the least-significant variable in ORD_LEX, so one linear pass groups them. */
static Expr* field_mpoly_to_expr(const fmpq_mpoly_t R, const fmpq_mpoly_ctx_struct* ctx,
                                 const VarSet* vs, slong tau_idx, slong n,
                                 const Expr* theta) {
    slong len = fmpq_mpoly_length(R, ctx);
    if (len == 0) return expr_new_integer(0);
    slong nvars = (slong)vs->count;
    ulong* exps = malloc(sizeof(ulong) * (size_t)nvars);
    ulong* cur  = malloc(sizeof(ulong) * (size_t)nvars);
    Expr** terms = malloc(sizeof(Expr*) * (size_t)len);
    fmpq_poly_t coords; fmpq_poly_init(coords);
    fmpq_t c; fmpq_init(c);
    size_t nt = 0;
    int have = 0;
    for (slong i = 0; i < len; i++) {
        fmpq_mpoly_get_term_coeff_fmpq(c, R, i, ctx);
        fmpq_mpoly_get_term_exp_ui(exps, R, i, ctx);
        int same = have;
        if (have) {
            for (slong v = 0; v < nvars; v++) {
                if (v == tau_idx) continue;
                if (exps[v] != cur[v]) { same = 0; break; }
            }
        }
        if (!same) {
            if (have) {
                terms[nt++] = field_flush_group(coords, cur, nvars, tau_idx, n, theta, vs);
                fmpq_poly_zero(coords);
            }
            memcpy(cur, exps, (size_t)nvars * sizeof(ulong));
            have = 1;
        }
        fmpq_poly_set_coeff_fmpq(coords, (slong)exps[tau_idx], c);
    }
    if (have) terms[nt++] = field_flush_group(coords, cur, nvars, tau_idx, n, theta, vs);
    fmpq_clear(c); fmpq_poly_clear(coords);
    free(exps); free(cur);
    Expr* res = (nt == 1) ? terms[0]
                          : expr_new_function(expr_new_symbol(SYM_Plus), terms, nt);
    free(terms);
    return res;
}

Expr* flint_expand_polynomial_field(const Expr* e) {
    if (!e) return NULL;

    /* 1. the single algebraic generator theta.  Only accelerate polynomials
     * ALREADY in the AlgebraicNumber field representation — the assembly's hot
     * path after the `/. rules` substitution, where the coefficients are
     * AlgebraicNumber[theta, {..}].  A bare-Complex expression (e.g. a residue
     * `x + I` in general integration) is left to the generic path: native
     * Gaussian arithmetic already handles it, and rewriting its `I` into
     * AlgebraicNumber[I,{0,1}] would change a structural form that downstream
     * pattern matching (the log-pair -> ArcTan recombination) depends on.  Bare
     * Complex is still substituted WITHIN a Gaussian field polynomial (theta == I
     * with AlgebraicNumber[I,..] also present), so the two forms mix cleanly. */
    FieldScan fs; memset(&fs, 0, sizeof fs);
    fs.strict = 1;
    field_scan(e, &fs);
    if (fs.conflict || !fs.have_alg) return NULL;

    const Expr* theta = fs.theta;
    int gaussian = expr_is_imag_unit(theta);
    if (fs.have_complex && !gaussian) return NULL;   /* unsupported compositum */

    /* 2. minimal polynomial {m0..mn} */
    Expr* mp = flint_qqbar_gen_minpoly_coeffs(theta);
    if (!mp || mp->type != EXPR_FUNCTION || mp->data.function.arg_count < 2) {
        if (mp) expr_free(mp);
        return NULL;
    }
    slong n = (slong)mp->data.function.arg_count - 1;    /* degree of theta */

    /* 3. substitute theta -> tau */
    Expr* ep = field_subst_tau(e, gaussian);
    if (!ep) { expr_free(mp); return NULL; }

    /* 4. variables (gens sorted, tau last) */
    VarSet vs; memset(&vs, 0, sizeof vs);
    if (!collect_vars(ep, &vs)) {
        varset_free(&vs); expr_free(ep); expr_free(mp);
        return NULL;
    }
    char* tau_ptr = NULL;
    for (size_t i = 0; i < vs.count; i++)
        if (strcmp(vs.names[i], FIELD_TAU_NAME) == 0) { tau_ptr = vs.names[i]; break; }
    if (!tau_ptr) {
        /* every field element was rational: ep is a pure-Q polynomial */
        Expr* out = flint_expand_polynomial(ep);
        varset_free(&vs); expr_free(ep); expr_free(mp);
        return out;
    }
    {
        char** tmp = malloc(sizeof(char*) * vs.count);
        size_t k = 0;
        for (size_t i = 0; i < vs.count; i++)
            if (vs.names[i] != tau_ptr) tmp[k++] = vs.names[i];
        qsort(tmp, k, sizeof(char*), cmp_str);
        for (size_t i = 0; i < k; i++) vs.names[i] = tmp[i];
        vs.names[k] = tau_ptr;
        free(tmp);
    }
    slong nvars = (slong)vs.count;
    slong tau_idx = nvars - 1;

    /* 5. expand over Q[gens, tau], 6. build M(tau), 7. reduce, 8. read back */
    const fmpq_mpoly_ctx_struct* ctx = bridge_ctx_lex(nvars);
    fmpq_mpoly_t P, M, Qd, R;
    fmpq_mpoly_init(P, ctx); fmpq_mpoly_init(M, ctx);
    fmpq_mpoly_init(Qd, ctx); fmpq_mpoly_init(R, ctx);
    Expr* out = NULL;
    if (to_mpoly(ep, P, ctx, &vs) &&
        field_build_minpoly(M, mp, ctx, nvars, tau_idx) &&
        !fmpq_mpoly_is_zero(M, ctx)) {
        fmpq_mpoly_divrem(Qd, R, P, M, ctx);
        out = field_mpoly_to_expr(R, ctx, &vs, tau_idx, n, theta);
    }
    fmpq_mpoly_clear(P, ctx); fmpq_mpoly_clear(M, ctx);
    fmpq_mpoly_clear(Qd, ctx); fmpq_mpoly_clear(R, ctx);
    varset_free(&vs); expr_free(ep); expr_free(mp);
    return out;
}

/* Native field-coefficient CoefficientRules read-off.  For `poly` a polynomial
 * in the user variables vars[0..nvars) whose coefficients live in one number
 * field Q(theta) (rationals, AlgebraicNumber[theta,{..}] sharing one theta, or —
 * for the Gaussian field Q(i) — bare Complex), returns for each distinct
 * gens-monomial its exponent vector (in USER-variable order) and coefficient,
 * the coefficient in the SAME canonical form flint_expand_polynomial_field
 * produces (rational, else AlgebraicNumber[theta,{c0..c_{n-1}}]).
 *
 * The mechanism is the proven tau-lift: theta -> a fresh variable tau, expand
 * over Q[gens, tau], reduce modulo theta's minimal polynomial M(tau), then group
 * the remainder by gens-monomial (tau least-significant) and read each group's
 * tau-polynomial back as the field coefficient — the read-off analogue of
 * field_mpoly_to_expr, emitting (expvec, coeff) instead of coeff*monomial.
 *
 * On success returns the monomial count (>= 0) and hands the caller two malloc'd
 * arrays it owns: *exps_out is count*nvars ints (row-major, user order; free()),
 * *coeffs_out is count owned Expr* (expr_free each, then free the array).
 * Returns -1 to DECLINE — no theta / two distinct generators / a non-Gaussian
 * bare Complex / a non-symbol variable / a free symbol outside vars / an all-
 * scalar (tau-free) field, or without FLINT — the caller then uses the generic
 * path, which is byte-identical.  Never mutates `poly`. */
/* Test/diagnostic escape hatch: MATHILDA_NO_FIELD_KERNELS=1 disables the native
 * field-coefficient fast paths (CoefficientRules / Together / Cancel), forcing
 * the generic evaluator path.  Read once and cached.  Used by the differential
 * A/B tests to prove the field path is byte-identical to the generic one. */
static int field_kernels_disabled(void) {
    static int cached = -1;
    if (cached < 0) {
        const char* v = getenv("MATHILDA_NO_FIELD_KERNELS");
        cached = (v && v[0] && v[0] != '0') ? 1 : 0;
    }
    return cached;
}

int flint_field_monomials(const Expr* poly, Expr* const* vars, int nvars,
                          int64_t** exps_out, Expr*** coeffs_out, size_t* count_out) {
    if (field_kernels_disabled()) return -1;
    if (!poly || nvars < 0) return -1;
    for (int i = 0; i < nvars; i++)
        if (!vars[i] || vars[i]->type != EXPR_SYMBOL) return -1;

    /* 1. the single algebraic generator theta (same gate as field Expand). */
    FieldScan fs; memset(&fs, 0, sizeof fs);
    field_scan(poly, &fs);
    if (fs.conflict || !fs.have_alg) return -1;
    const Expr* theta = fs.theta;
    int gaussian = expr_is_imag_unit(theta);
    if (fs.have_complex && !gaussian) return -1;   /* unsupported compositum */

    /* 2. minimal polynomial {m0..mn}, degree n. */
    Expr* mp = flint_qqbar_gen_minpoly_coeffs(theta);
    if (!mp || mp->type != EXPR_FUNCTION || mp->data.function.arg_count < 2) {
        if (mp) expr_free(mp);
        return -1;
    }
    slong n = (slong)mp->data.function.arg_count - 1;

    /* 3. substitute theta -> tau. */
    Expr* ep = field_subst_tau(poly, gaussian);
    if (!ep) { expr_free(mp); return -1; }

    /* 4. variables of ep; must be (a subset of the user vars) plus tau. */
    VarSet vs; memset(&vs, 0, sizeof vs);
    if (!collect_vars(ep, &vs)) { varset_free(&vs); expr_free(ep); expr_free(mp); return -1; }

    /* Find tau; decline the (degenerate, non-hot) tau-free all-scalar case to
     * the generic path rather than special-case it. */
    char* tau_ptr = NULL;
    for (size_t i = 0; i < vs.count; i++)
        if (strcmp(vs.names[i], FIELD_TAU_NAME) == 0) { tau_ptr = vs.names[i]; break; }
    if (!tau_ptr) { varset_free(&vs); expr_free(ep); expr_free(mp); return -1; }

    /* Every collected non-tau symbol must be one of the user variables; build the
     * collected-index -> user-index map.  A stray symbol (a parameter that the
     * generic path keeps inside the coefficient) means decline. */
    slong nvc = (slong)vs.count;
    int* col_to_user = malloc(sizeof(int) * (size_t)nvc);
    int stray = 0;
    for (size_t i = 0; i < vs.count; i++) {
        if (vs.names[i] == tau_ptr) { col_to_user[i] = -1; continue; }
        int ui = -1;
        for (int u = 0; u < nvars; u++)
            if (strcmp(vs.names[i], vars[u]->data.symbol.name) == 0) { ui = u; break; }
        if (ui < 0) { stray = 1; break; }
        col_to_user[i] = ui;
    }
    if (stray) { free(col_to_user); varset_free(&vs); expr_free(ep); expr_free(mp); return -1; }

    /* Move tau to the last index (least-significant in ORD_LEX) so the terms of
     * one gens-monomial are adjacent after expansion; keep col_to_user aligned. */
    {
        size_t last = vs.count - 1;
        for (size_t i = 0; i < vs.count; i++) {
            if (vs.names[i] == tau_ptr && i != last) {
                char* tn = vs.names[i]; vs.names[i] = vs.names[last]; vs.names[last] = tn;
                int tc = col_to_user[i]; col_to_user[i] = col_to_user[last]; col_to_user[last] = tc;
                break;
            }
        }
    }
    slong tau_idx = nvc - 1;

    /* 5. expand over Q[gens, tau], 6. build M(tau), 7. reduce, 8. read groups. */
    const fmpq_mpoly_ctx_struct* ctx = bridge_ctx_lex(nvc);
    fmpq_mpoly_t P, M, Qd, R;
    fmpq_mpoly_init(P, ctx); fmpq_mpoly_init(M, ctx);
    fmpq_mpoly_init(Qd, ctx); fmpq_mpoly_init(R, ctx);
    int ok = to_mpoly(ep, P, ctx, &vs) &&
             field_build_minpoly(M, mp, ctx, nvc, tau_idx) &&
             !fmpq_mpoly_is_zero(M, ctx);
    int rc = -1;
    if (ok) {
        fmpq_mpoly_divrem(Qd, R, P, M, ctx);
        slong len = fmpq_mpoly_length(R, ctx);
        int64_t* exps = malloc(sizeof(int64_t) * (size_t)((len ? (size_t)len : 1) * (size_t)(nvars ? nvars : 1)));
        Expr** coeffs = malloc(sizeof(Expr*) * (size_t)(len ? (size_t)len : 1));
        ulong* eexp = malloc(sizeof(ulong) * (size_t)nvc);
        ulong* cur  = malloc(sizeof(ulong) * (size_t)nvc);
        fmpq_poly_t coords; fmpq_poly_init(coords);
        fmpq_t c; fmpq_init(c);
        size_t nt = 0;
        int have = 0, overflow = 0;
        for (slong i = 0; i < len && !overflow; i++) {
            fmpq_mpoly_get_term_coeff_fmpq(c, R, i, ctx);
            fmpq_mpoly_get_term_exp_ui(eexp, R, i, ctx);
            int same = have;
            if (have)
                for (slong v = 0; v < nvc; v++) {
                    if (v == tau_idx) continue;
                    if (eexp[v] != cur[v]) { same = 0; break; }
                }
            if (!same) {
                if (have) {
                    coeffs[nt] = field_group_coeff(coords, n, theta);
                    for (int j = 0; j < nvars; j++) exps[nt * (size_t)nvars + (size_t)j] = 0;
                    for (slong v = 0; v < nvc; v++) {
                        if (v == tau_idx) continue;
                        if (cur[v] > (ulong)INT64_MAX) { overflow = 1; break; }
                        exps[nt * (size_t)nvars + (size_t)col_to_user[v]] = (int64_t)cur[v];
                    }
                    nt++;
                    fmpq_poly_zero(coords);
                }
                memcpy(cur, eexp, (size_t)nvc * sizeof(ulong));
                have = 1;
            }
            fmpq_poly_set_coeff_fmpq(coords, (slong)eexp[tau_idx], c);
        }
        if (have && !overflow) {
            coeffs[nt] = field_group_coeff(coords, n, theta);
            for (int j = 0; j < nvars; j++) exps[nt * (size_t)nvars + (size_t)j] = 0;
            for (slong v = 0; v < nvc; v++) {
                if (v == tau_idx) continue;
                if (cur[v] > (ulong)INT64_MAX) { overflow = 1; }
                else exps[nt * (size_t)nvars + (size_t)col_to_user[v]] = (int64_t)cur[v];
            }
            if (!overflow) nt++;
        }
        fmpq_clear(c); fmpq_poly_clear(coords);
        free(eexp); free(cur);
        if (overflow) {
            for (size_t i = 0; i < nt; i++) expr_free(coeffs[i]);
            free(exps); free(coeffs);
        } else {
            *exps_out = exps; *coeffs_out = coeffs; *count_out = nt;
            rc = (int)nt;
        }
    }
    if (rc >= 0 && getenv("MATHILDA_FIELD_DIAG"))
        fprintf(stderr, "[field] CoefficientRules read-off: %d monomials\n", rc);
    fmpq_mpoly_clear(P, ctx); fmpq_mpoly_clear(M, ctx);
    fmpq_mpoly_clear(Qd, ctx); fmpq_mpoly_clear(R, ctx);
    free(col_to_user); varset_free(&vs); expr_free(ep); expr_free(mp);
    return rc;
}

static void collect_all_symbols(const Expr* e, VarSet* vs);  /* defined below */

/* Plain-Q analogue of flint_field_monomials: when `poly` is a polynomial in
 * EXACTLY `vars` with rational coefficients (no other symbol, no denominator in
 * the vars, no negative power), convert it to fmpq_mpoly (to_mpoly multiplies an
 * unexpanded product natively) and read the (exponent vector, rational
 * coefficient) terms straight out -- skipping the generic Expr Expand + per-term
 * walk AND the Orderless re-sort of the expanded Plus that dominates the
 * ParallelMixedTower ansatz read-off on the rational cases (Charlwood A1).
 * Fills *exps_out (count*nvars ints, row-major exps[t*nvars+j]), *coeffs_out
 * (count owned Exprs), *count_out; returns the term count (>= 0) on success, or
 * -1 to decline (a symbol outside `vars`, a denominator/negative power, or no
 * FLINT) -- the caller then uses the generic path.  Disable for A/B with
 * MATHILDA_NO_POLYQ_MONOMIALS. */
int flint_polynomial_monomials(const Expr* poly, Expr* const* vars, int nvars,
                               int64_t** exps_out, Expr*** coeffs_out, size_t* count_out) {
    if (!poly || nvars < 0) return -1;
    if (getenv("MATHILDA_NO_POLYQ_MONOMIALS")) return -1;
    for (int i = 0; i < nvars; i++)
        if (!vars[i] || vars[i]->type != EXPR_SYMBOL) return -1;
    VarSet vs; memset(&vs, 0, sizeof vs);
    for (int i = 0; i < nvars; i++)
        if (!varset_add(&vs, vars[i]->data.symbol.name)) { varset_free(&vs); return -1; }
    /* every symbol of poly must be one of the vars, else it is a symbolic
     * coefficient the generic CoefficientRules keeps inside the coefficient. */
    VarSet all; memset(&all, 0, sizeof all);
    collect_all_symbols(poly, &all);
    int scoped = 1;
    for (size_t i = 0; i < all.count && scoped; i++)
        if (var_index(&vs, all.names[i]) < 0) scoped = 0;
    varset_free(&all);
    if (!scoped) { varset_free(&vs); return -1; }
    const fmpq_mpoly_ctx_struct* ctx = bridge_ctx_lex(nvars);
    fmpq_mpoly_t P; fmpq_mpoly_init(P, ctx);
    if (!to_mpoly(poly, P, ctx, &vs)) { fmpq_mpoly_clear(P, ctx); varset_free(&vs); return -1; }
    slong len = fmpq_mpoly_length(P, ctx);
    int64_t* exps = malloc(sizeof(int64_t) * (size_t)((len ? (size_t)len : 1) * (size_t)(nvars ? nvars : 1)));
    Expr** coeffs = malloc(sizeof(Expr*) * (size_t)(len ? (size_t)len : 1));
    ulong* eexp = malloc(sizeof(ulong) * (size_t)(nvars ? nvars : 1));
    fmpq_t c; fmpq_init(c);
    /* An exponent is read at full width: (int) truncation merged x^(2^40) + 1
     * into the constant 2. One that does not fit an int64 declines. */
    slong t = 0;
    int too_big = 0;
    for (; t < len && !too_big; t++) {
        fmpq_mpoly_get_term_exp_ui(eexp, P, t, ctx);
        for (int j = 0; j < nvars; j++) {
            if (eexp[j] > (ulong)INT64_MAX) { too_big = 1; break; }
            exps[(size_t)t * (size_t)nvars + (size_t)j] = (int64_t)eexp[j];
        }
        if (too_big) break;
        fmpq_mpoly_get_term_coeff_fmpq(c, P, t, ctx);
        coeffs[t] = expr_from_fmpq_local(c);
    }
    fmpq_clear(c); free(eexp);
    fmpq_mpoly_clear(P, ctx); varset_free(&vs);
    if (too_big) {
        for (slong i = 0; i < t; i++) expr_free(coeffs[i]);
        free(exps); free(coeffs);
        return -1;
    }
    *exps_out = exps; *coeffs_out = coeffs; *count_out = (size_t)len;
    return (int)len;
}

/* ------------------------------------------------------------------ */
/*  Multivariate division with cofactors (PolynomialReduce fast path)  */
/* ------------------------------------------------------------------ */

int flint_polynomial_reduce(const Expr* poly, const Expr* const* divisors,
                            int ndiv, const Expr* const* vars, int nvars,
                            int order_kind, Expr*** quot_out, Expr** rem_out) {
    if (!poly || !divisors || !vars || !quot_out || !rem_out
        || nvars <= 0 || ndiv <= 0) return 0;

    ordering_t ord = (order_kind == 1) ? ORD_DEGLEX
                   : (order_kind == 2) ? ORD_DEGREVLEX : ORD_LEX;

    /* Variables in the USER's order (index 0 is the highest-priority variable);
     * the monomial order depends on it, so we do NOT sort. */
    VarSet vs; memset(&vs, 0, sizeof vs);
    for (int i = 0; i < nvars; i++) {
        if (!vars[i] || vars[i]->type != EXPR_SYMBOL) { varset_free(&vs); return 0; }
        varset_add(&vs, vars[i]->data.symbol.name);
    }
    if ((int)vs.count != nvars) { varset_free(&vs); return 0; }  /* repeated var */

    fmpq_mpoly_ctx_t ctx;
    fmpq_mpoly_ctx_init(ctx, (slong)nvars, ord);

    fmpq_mpoly_t A; fmpq_mpoly_init(A, ctx);
    int ok = to_mpoly(poly, A, ctx, &vs);

    /* Convert divisors.  Zero divisors get quotient 0 and are not handed to
     * FLINT; the non-zero ones keep their relative order (the decomposition is
     * order-dependent, exactly as PolynomialReduce specifies). */
    fmpq_mpoly_struct*        Bpool = (fmpq_mpoly_struct*)malloc(sizeof(fmpq_mpoly_struct) * (size_t)ndiv);
    fmpq_mpoly_struct*        Qpool = (fmpq_mpoly_struct*)malloc(sizeof(fmpq_mpoly_struct) * (size_t)ndiv);
    const fmpq_mpoly_struct** Bset  = (const fmpq_mpoly_struct**)malloc(sizeof(fmpq_mpoly_struct*) * (size_t)ndiv);
    fmpq_mpoly_struct**       Qset  = (fmpq_mpoly_struct**)malloc(sizeof(fmpq_mpoly_struct*) * (size_t)ndiv);
    int*                      orig  = (int*)malloc(sizeof(int) * (size_t)ndiv);
    int nz = 0;
    for (int i = 0; i < ndiv && ok; i++) {
        fmpq_mpoly_init(&Bpool[nz], ctx);
        if (!to_mpoly(divisors[i], &Bpool[nz], ctx, &vs)) {
            fmpq_mpoly_clear(&Bpool[nz], ctx); ok = 0; break;
        }
        if (fmpq_mpoly_is_zero(&Bpool[nz], ctx)) {
            fmpq_mpoly_clear(&Bpool[nz], ctx); continue;   /* skip zero divisor */
        }
        fmpq_mpoly_init(&Qpool[nz], ctx);
        Bset[nz] = &Bpool[nz];
        Qset[nz] = &Qpool[nz];
        orig[nz] = i;
        nz++;
    }
    /* All divisors zero: let the classical path handle the degenerate case. */
    if (ok && nz == 0) ok = 0;

    Expr** quots = NULL; Expr* rem = NULL;
    if (ok) {
        fmpq_mpoly_t R; fmpq_mpoly_init(R, ctx);
        fmpq_mpoly_divrem_ideal(Qset, R, A, (fmpq_mpoly_struct* const*)Bset,
                                (slong)nz, ctx);
        quots = (Expr**)malloc(sizeof(Expr*) * (size_t)ndiv);
        for (int i = 0; i < ndiv; i++) quots[i] = NULL;
        int good = 1;
        for (int j = 0; j < nz && good; j++) {
            Expr* qe = mpoly_to_expr(&Qpool[j], ctx, &vs);
            if (!qe) good = 0; else quots[orig[j]] = qe;
        }
        for (int i = 0; i < ndiv && good; i++)
            if (!quots[i]) quots[i] = expr_new_integer(0);   /* zero-divisor slot */
        if (good) { rem = mpoly_to_expr(R, ctx, &vs); if (!rem) good = 0; }
        if (!good) {
            if (quots) { for (int i = 0; i < ndiv; i++) if (quots[i]) expr_free(quots[i]);
                         free(quots); quots = NULL; }
            ok = 0;
        }
        fmpq_mpoly_clear(R, ctx);
    }

    for (int j = 0; j < nz; j++) { fmpq_mpoly_clear(&Bpool[j], ctx);
                                   fmpq_mpoly_clear(&Qpool[j], ctx); }
    free(Bpool); free(Qpool); free(Bset); free(Qset); free(orig);
    fmpq_mpoly_clear(A, ctx);
    fmpq_mpoly_ctx_clear(ctx);
    varset_free(&vs);

    if (!ok) return 0;
    *quot_out = quots;
    *rem_out = rem;
    return 1;
}

/* ------------------------------------------------------------------ */
/*  Kernel-aware zero test (accelerator for poly.c is_zero_poly)      */
/* ------------------------------------------------------------------ */

/*
 * Convert `e` to an fmpq_mpoly whose variables are the opaque generators in
 * `gens` (as produced by poly.c's collect_variables): symbols AND maximal
 * non-polynomial kernels (Log[x], Sin[x], x^x, …). Each whole node that is
 * structurally equal to some gens[i] becomes fmpq_mpoly variable i and is NOT
 * descended into — exactly the atomic treatment collect_variables/CoefficientList
 * give a kernel, so the polynomial built here is the faithful expansion of `e`
 * in those generators. Everything else must be a rational coefficient built from
 * Plus / Times / Power(non-negative integer) / Integer / Bigint / Rational;
 * anything FLINT cannot model (Complex, inexact real, a constant symbol such as
 * Pi used as a coefficient, a non-integer/symbolic exponent) makes it return 0
 * so the caller declines and the classical path decides.
 *
 * Returns 1 on success (out is set), 0 on decline (out left in a valid state).
 * Note the generator check precedes the structural dispatch, so a bare symbol
 * that is a generator is matched as a variable, and a constant symbol (never a
 * generator) falls through to the EXPR_SYMBOL decline.
 */
static int to_mpoly_kernels(const Expr* e, fmpq_mpoly_t out,
                            const fmpq_mpoly_ctx_t ctx,
                            Expr* const* gens, int ngen) {
    /* Whole-node generator match first: kernels are atomic. */
    for (int i = 0; i < ngen; i++) {
        if (expr_eq((Expr*)e, gens[i])) {
            fmpq_mpoly_gen(out, i, ctx);
            return 1;
        }
    }
    switch (e->type) {
        case EXPR_INTEGER:
            fmpq_mpoly_set_si(out, e->data.integer, ctx);
            return 1;
        case EXPR_BIGINT: {
            fmpq_t c; fmpq_init(c);
            fmpz_set_mpz(fmpq_numref(c), e->data.bigint);
            fmpz_one(fmpq_denref(c));
            fmpq_mpoly_set_fmpq(out, c, ctx);
            fmpq_clear(c);
            return 1;
        }
        case EXPR_SYMBOL:
            /* A free symbol is always a generator (matched above); reaching here
             * means a constant symbol (Pi, E, …) — not representable over Q. */
            return 0;
        case EXPR_FUNCTION: {
            const char* h = fn_head_name(e);
            if (!h) return 0;
            size_t n = e->data.function.arg_count;

            if (h == SYM_Rational) {
                if (n != 2) return 0;
                fmpq_t c; fmpq_init(c);
                if (!fmpz_from_int_expr(fmpq_numref(c), e->data.function.args[0]) ||
                    !fmpz_from_int_expr(fmpq_denref(c), e->data.function.args[1])) {
                    fmpq_clear(c);
                    return 0;
                }
                fmpq_canonicalise(c);
                fmpq_mpoly_set_fmpq(out, c, ctx);
                fmpq_clear(c);
                return 1;
            }
            if (h == SYM_Plus) {
                /* a balanced tree, not a running sum (see mpoly_sum_tree) */
                fmpq_mpoly_struct* parts = malloc((n > 0 ? n : 1) * sizeof(fmpq_mpoly_struct));
                if (!parts) return 0;
                slong np = 0;
                int ok = 1;
                for (size_t i = 0; i < n && ok; i++) {
                    fmpq_mpoly_init(parts + np, ctx);
                    ok = to_mpoly_kernels(e->data.function.args[i], parts + np, ctx, gens, ngen);
                    np++;
                }
                mpoly_sum_tree(out, parts, np, ctx);
                return ok;
            }
            if (h == SYM_Times) {
                fmpq_mpoly_one(out, ctx);
                fmpq_mpoly_t t; fmpq_mpoly_init(t, ctx);
                int ok = 1;
                for (size_t i = 0; i < n && ok; i++) {
                    ok = to_mpoly_kernels(e->data.function.args[i], t, ctx, gens, ngen);
                    if (ok) fmpq_mpoly_mul(out, out, t, ctx);
                }
                fmpq_mpoly_clear(t, ctx);
                return ok;
            }
            if (h == SYM_Power) {
                if (n != 2) return 0;
                const Expr* exp = e->data.function.args[1];
                if (exp->type != EXPR_INTEGER || exp->data.integer < 0) return 0;
                fmpq_mpoly_t b; fmpq_mpoly_init(b, ctx);
                int ok = to_mpoly_kernels(e->data.function.args[0], b, ctx, gens, ngen);
                if (ok) ok = bridge_qpow(out, b, (ulong)exp->data.integer, ctx);
                fmpq_mpoly_clear(b, ctx);
                return ok;
            }
            /* Any other head is either a generator (matched above) or out of
             * scope for the ring — decline. */
            return 0;
        }
        default:
            /* EXPR_REAL / EXPR_MPFR / EXPR_STRING: not exact over Q. */
            return 0;
    }
}

/* Zero test of an EXPANDED polynomial with Gaussian-rational coefficients
 * (a + b I), which the Q-only conversion declines.  Each Complex[a, b] becomes
 * a + b tau for a fresh generator tau, so ex = A + tau B with A, B over Q, and
 * ex == 0 over Q(I) iff A == B == 0 iff the tau-polynomial is zero -- provided
 * tau occurs only to the first power, which the expansion guarantees (every
 * power of I has been reduced numerically); a higher tau power, possible only
 * inside an opaque structure, declines rather than ignore tau^2 = -1.  Without
 * this, every gcd and exact division over Q(I) fell to the classical
 * is_zero_poly_depth recursion, which re-expands at each of up to 32 variable
 * levels (issue #114).  1 zero, 0 nonzero, -1 decline. */
static int flint_mpoly_is_zero_gaussian(const Expr* ex) {
    Expr* et = field_subst_tau(ex, 1);
    if (!et) return -1;
    size_t gc = 0, gcap = 16;
    Expr** gens = malloc(sizeof(Expr*) * gcap);
    if (!gens) { expr_free(et); return -1; }
    collect_variables(et, &gens, &gc, &gcap);

    slong tau_idx = -1;
    for (size_t i = 0; i < gc; i++)
        if (gens[i]->type == EXPR_SYMBOL &&
            strcmp(gens[i]->data.symbol.name, FIELD_TAU_NAME) == 0) { tau_idx = (slong)i; break; }

    int result = -1;
    if (tau_idx >= 0) {
        const fmpq_mpoly_ctx_struct* ctx = bridge_ctx_lex((slong)gc);
        fmpq_mpoly_t P;
        fmpq_mpoly_init(P, ctx);
        if (to_mpoly_kernels(et, P, ctx, gens, (int)gc) &&
            fmpq_mpoly_degree_si(P, tau_idx, ctx) <= 1)
            result = fmpq_mpoly_is_zero(P, ctx) ? 1 : 0;
        fmpq_mpoly_clear(P, ctx);
    }
    for (size_t i = 0; i < gc; i++) expr_free(gens[i]);
    free(gens);
    expr_free(et);
    return result;
}

int flint_mpoly_is_zero(const Expr* e) {
    if (!e) return 1;   /* classical is_zero_poly_depth(NULL) == true */

    /* Cheap literal shortcut (mirror is_zero_poly_depth's fast path). */
    if (e->type == EXPR_INTEGER) return e->data.integer == 0 ? 1 : 0;

    /* Decide zero-ness of expr_expand(e) — EXACTLY what the classical
     * is_zero_poly_depth does. This matters for faithfulness: expansion performs
     * kernel reductions the raw tree does not expose (e.g. Tan[k] Cos[k] ->
     * Sin[k]), so a formal polynomial that is non-zero in the raw generators can
     * expand to the true zero. Operating on the same expanded form guarantees the
     * generator set and the verdict match the classical path bit-for-bit. The
     * performance win is intact: this is ONE expansion feeding one packed FLINT
     * zero test, versus the classical CoefficientList recursion that re-expands
     * at every level (the multiplicative fan-out this project removes). */
    Expr* ex = expr_expand((Expr*)e);
    if (!ex) return -1;
    if (ex->type == EXPR_INTEGER) {
        int r = ex->data.integer == 0 ? 1 : 0;
        expr_free(ex);
        return r;
    }
    if (ex->type == EXPR_REAL) {
        int r = ex->data.real == 0.0 ? 1 : 0;
        expr_free(ex);
        return r;
    }

    /* From here to the frees the work is pure FLINT (no evaluator): run it
     * abort-protected, so a TimeConstrained backstop jump cannot leave from a
     * FLINT allocation inside the conversion and skip the frees of `gens`,
     * `ex` and `P` (the residue of review S-L1, behind LinearSolve's zero
     * tests of a symbolic RREF).  The overrun is bounded by one conversion;
     * the timeout is recorded after the pop. */
    abort_protect_push();

    /* Generator set — IDENTICAL to the classical predicate's, by construction. */
    size_t gc = 0, gcap = 16;
    Expr** gens = malloc(sizeof(Expr*) * gcap);
    if (!gens) { abort_protect_pop(); expr_free(ex); return -1; }
    collect_variables(ex, &gens, &gc, &gcap);

    /* One fmpq_mpoly variable per generator (ORD_LEX, arbitrary but consistent
     * order — zero-ness is order-independent). A purely numeric input (gc == 0)
     * still works: fmpq_mpoly over 0 generators is the constant ring Q. */
    const fmpq_mpoly_ctx_struct* ctx;
    ctx = bridge_ctx_lex((slong)gc);
    fmpq_mpoly_t P;
    fmpq_mpoly_init(P, ctx);

    int result = -1;   /* decline unless conversion succeeds */
    if (to_mpoly_kernels(ex, P, ctx, gens, (int)gc))
        result = fmpq_mpoly_is_zero(P, ctx) ? 1 : 0;

    fmpq_mpoly_clear(P, ctx);
    /* ctx is a cached shared context: not cleared */
    for (size_t i = 0; i < gc; i++) expr_free(gens[i]);
    free(gens);
    abort_protect_pop();
    if (tc_deadline_passed()) tc_note_deadline();
    if (result < 0) result = flint_mpoly_is_zero_gaussian(ex);
    expr_free(ex);
    return result;
}

/* ------------------------------------------------------------------ */
/*  Opaque kernels as variables (GCD / exact division)                 */
/* ------------------------------------------------------------------ */

/* A call with an ordinary head -- x[3], Pair[Momentum[p], Momentum[q]],
 * Log[x] -- is a polynomial variable to PolynomialGCD and Cancel, exactly as a
 * symbol is: the reference treats every such maximal subexpression as an
 * opaque generator. collect_vars accepts only symbols, so these inputs used to
 * fall to the classical GCD, which on some sizes answered 1:
 * PolynomialGCD[(x[3]+x[6]+x[8]+x[9]) (...), x[3]+x[6]+x[8]+x[9]].
 * kernel_abstract replaces each such node by a private symbol (one per
 * distinct node), so the FLINT path sees an ordinary polynomial, and
 * kernel_restore puts the nodes back into the result. */
typedef struct { Expr** nodes; Expr** syms; size_t n, cap; } KernelTab;

static void ktab_free(KernelTab* t) {
    for (size_t i = 0; i < t->n; i++) { expr_free(t->nodes[i]); expr_free(t->syms[i]); }
    free(t->nodes); free(t->syms);
}

static bool is_kernel_node(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return false;
    const char* h = fn_head_name(e);
    if (!h) return true;                       /* a compound head, f[a][b] */
    return h != SYM_Plus && h != SYM_Times && h != SYM_Power &&
           h != SYM_Rational && h != SYM_Complex;
}

/* A copy of e with every kernel node replaced by its private symbol
 * <prefix><i>; NULL on allocation failure. Kernels are found top-down, so a
 * kernel is atomic. Distinct callers use distinct prefixes, so an abstraction
 * run while another is open never reads the outer table's symbols as its own. */
static Expr* kernel_abstract_p(const Expr* e, KernelTab* t, const char* prefix) {
    if (is_kernel_node(e)) {
        for (size_t i = 0; i < t->n; i++)
            if (expr_eq((Expr*)e, t->nodes[i])) return expr_copy(t->syms[i]);
        if (t->n == t->cap) {
            size_t cap = t->cap ? 2 * t->cap : 8;
            Expr** a = realloc(t->nodes, cap * sizeof(Expr*));
            if (!a) return NULL;
            t->nodes = a;
            Expr** b = realloc(t->syms, cap * sizeof(Expr*));
            if (!b) return NULL;
            t->syms = b;
            t->cap = cap;
        }
        char name[48];
        snprintf(name, sizeof name, "%s%zu", prefix, t->n);
        t->nodes[t->n] = expr_copy((Expr*)e);
        t->syms[t->n] = expr_new_symbol(name);
        t->n++;
        return expr_copy(t->syms[t->n - 1]);
    }
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    size_t n = e->data.function.arg_count;
    Expr** args = malloc((n ? n : 1) * sizeof(Expr*));
    if (!args) return NULL;
    for (size_t i = 0; i < n; i++) {
        args[i] = kernel_abstract_p(e->data.function.args[i], t, prefix);
        if (!args[i]) { for (size_t j = 0; j < i; j++) expr_free(args[j]); free(args); return NULL; }
    }
    Expr* out = expr_new_function(expr_copy(e->data.function.head), args, n);
    free(args);
    return out;
}

static Expr* kernel_abstract(const Expr* e, KernelTab* t) {
    return kernel_abstract_p(e, t, "FlintBridge`kernel");
}

/* e with the private symbols of t replaced by their nodes; consumes e. */
static Expr* kernel_restore(Expr* e, const KernelTab* t) {
    if (!e || t->n == 0) return e;
    if (e->type == EXPR_SYMBOL) {
        for (size_t i = 0; i < t->n; i++)
            if (e->data.symbol.name == t->syms[i]->data.symbol.name) {
                expr_free(e);
                return expr_copy(t->nodes[i]);
            }
        return e;
    }
    if (e->type == EXPR_FUNCTION)
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            e->data.function.args[i] = kernel_restore(e->data.function.args[i], t);
    return e;
}

static bool has_kernel_node(const Expr* e) {
    if (is_kernel_node(e)) return true;
    if (e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_kernel_node(e->data.function.args[i])) return true;
    return false;
}

/* The symbols of e outside kernel nodes -- its ordinary polynomial variables
 * (and constants such as Pi). Appended to *syms (interned names). */
static void free_symbols_outside_kernels(const Expr* e, const char*** syms, size_t* n, size_t* cap) {
    if (is_kernel_node(e)) return;
    if (e->type == EXPR_SYMBOL) {
        for (size_t i = 0; i < *n; i++) if ((*syms)[i] == e->data.symbol.name) return;
        if (*n == *cap) {
            size_t c = *cap ? 2 * *cap : 16;
            const char** t = realloc((void*)*syms, c * sizeof(char*));
            if (!t) return;
            *syms = t; *cap = c;
        }
        (*syms)[(*n)++] = e->data.symbol.name;
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        free_symbols_outside_kernels(e->data.function.args[i], syms, n, cap);
}

static bool args_mention_any(const Expr* e, const char* const* syms, size_t n) {
    if (e->type == EXPR_SYMBOL) {
        for (size_t i = 0; i < n; i++) if (syms[i] == e->data.symbol.name) return true;
        return false;
    }
    if (e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (args_mention_any(e->data.function.args[i], syms, n)) return true;
    return false;
}

/* Every kernel node of e can stand as an independent variable: it is not a
 * numeric constant (AlgebraicNumber[..], Root[..], Sin[1] obey algebraic
 * relations an opaque variable would lose -- AlgebraicNumber[Sqrt[2], {0, 1}]^2
 * is 2), and, when it is an algebraic function of its arguments (Root, Surd,
 * CubeRoot, AlgebraicNumber: Surd[x, 3]^3 is x), its arguments share no symbol
 * with the ordinary variables.  A transcendental kernel beside its own variable
 * (Sin[x^2] beside x, Log[x] beside x) is algebraically independent of it, so
 * it is a variable like any other -- as for the classical path, whose generators
 * are the same; refusing it sent Together of a 6-term trig residual of
 * benchmark 267 to the classical gcd for 10 s.  (Soundness never depends on
 * independence: a gcd over independent generators still divides after
 * specialisation; only the amount that cancels does.)  Otherwise the
 * abstraction is not made and the input takes the classical path. */
static bool algebraic_kernel_head(const Expr* e) {
    const char* h = fn_head_name(e);
    return h == SYM_Root || h == SYM_Surd || h == SYM_CubeRoot || h == SYM_AlgebraicNumber;
}

static bool kernels_independent(const Expr* e, const char* const* syms, size_t n) {
    if (is_kernel_node(e)) {
        if (expr_is_numeric_quantity(e)) return false;
        if (!algebraic_kernel_head(e)) return true;
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (args_mention_any(e->data.function.args[i], syms, n)) return false;
        return true;
    }
    if (e->type != EXPR_FUNCTION) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!kernels_independent(e->data.function.args[i], syms, n)) return false;
    return true;
}

/* Should a, b be run with their kernels abstracted (see kernel_abstract)? */
static bool abstract_kernels_ok(const Expr* a, const Expr* b) {
    if (!has_kernel_node(a) && !has_kernel_node(b)) return false;
    const char** syms = NULL;
    size_t n = 0, cap = 0;
    free_symbols_outside_kernels(a, &syms, &n, &cap);
    free_symbols_outside_kernels(b, &syms, &n, &cap);
    bool ok = kernels_independent(a, syms, n) && kernels_independent(b, syms, n);
    free((void*)syms);
    return ok;
}

static Expr* flint_multivariate_gcd_plain(const Expr* a, const Expr* b, int normalize);

/* Shared core: compute the multivariate GCD of a, b over Q[vars] -- opaque
 * kernels among the variables (see kernel_abstract). */
static Expr* flint_multivariate_gcd_core(const Expr* a, const Expr* b,
                                         int normalize) {
    if (!a || !b) return NULL;
    if (!abstract_kernels_ok(a, b))
        return flint_multivariate_gcd_plain(a, b, normalize);
    KernelTab t = {0};
    Expr* a2 = kernel_abstract(a, &t);
    Expr* b2 = a2 ? kernel_abstract(b, &t) : NULL;
    Expr* g = (a2 && b2) ? flint_multivariate_gcd_plain(a2, b2, normalize) : NULL;
    expr_free(a2);
    expr_free(b2);
    g = kernel_restore(g, &t);
    ktab_free(&t);
    return g;
}

/* The GCD over Q[vars] for inputs whose variables are all symbols. When
 * `normalize` is false the raw FLINT (monic) GCD is returned; when true the
 * result is rescaled to the primitive-integer, positive-leading associate
 * that Mathilda's classical PolynomialGCD path produces — i.e. Gauss's
 * lemma: content(gcd) = gcd(content a, content b), pp(gcd) = pp(monic gcd).
 * Returns NULL for numeric or non-polynomial input (caller falls back). */
static Expr* flint_multivariate_gcd_plain(const Expr* a, const Expr* b,
                                          int normalize) {
    if (!a || !b) return NULL;

    VarSet vs;
    memset(&vs, 0, sizeof vs);
    if (!collect_vars(a, &vs) || !collect_vars(b, &vs)) { varset_free(&vs); return NULL; }
    if (vs.count == 0) { varset_free(&vs); return NULL; } /* numeric: classical path */
    qsort(vs.names, vs.count, sizeof(char*), cmp_str);

    const fmpq_mpoly_ctx_struct* ctx;
    ctx = bridge_ctx_lex((slong)vs.count);

    fmpq_mpoly_t A, B, G;
    fmpq_mpoly_init(A, ctx);
    fmpq_mpoly_init(B, ctx);
    fmpq_mpoly_init(G, ctx);

    Expr* out = NULL;
    if (to_mpoly(a, A, ctx, &vs) && to_mpoly(b, B, ctx, &vs)) {
        if (fmpq_mpoly_gcd(G, A, B, ctx)) {
            if (normalize && !fmpq_mpoly_is_zero(G, ctx)) {
                /* pp(G): divide out G's own (rational) content, leaving a
                 * primitive-integer polynomial with positive leading
                 * coefficient (FLINT's GCD is monic, so content is positive
                 * and the leading term stays positive after division). */
                fmpq_t cg; fmpq_init(cg);
                fmpq_mpoly_content(cg, G, ctx);
                if (!fmpq_is_zero(cg))
                    fmpq_mpoly_scalar_div_fmpq(G, G, cg, ctx);
                fmpq_clear(cg);

                /* content(gcd) = gcd(content A, content B) — reinstates the
                 * integer content the classical path carries. */
                fmpq_t cA, cB, cc; fmpq_init(cA); fmpq_init(cB); fmpq_init(cc);
                fmpq_mpoly_content(cA, A, ctx);
                fmpq_mpoly_content(cB, B, ctx);
                fmpq_gcd(cc, cA, cB);
                if (!fmpq_is_zero(cc))
                    fmpq_mpoly_scalar_mul_fmpq(G, G, cc, ctx);
                fmpq_clear(cA); fmpq_clear(cB); fmpq_clear(cc);
            }
            out = mpoly_to_expr(G, ctx, &vs);
        }
    }

    fmpq_mpoly_clear(A, ctx);
    fmpq_mpoly_clear(B, ctx);
    fmpq_mpoly_clear(G, ctx);
    /* ctx is a cached shared context: not cleared */
    varset_free(&vs);
    return out;
}

Expr* flint_multivariate_gcd(const Expr* a, const Expr* b) {
    return flint_multivariate_gcd_core(a, b, 0);
}

Expr* flint_multivariate_gcd_normalized(const Expr* a, const Expr* b) {
    return flint_multivariate_gcd_core(a, b, 1);
}

/* Multivariate exact division a / b over Q[x_1..x_n]. Returns the quotient
 * when b divides a exactly, NULL otherwise (or out of scope). Mirrors
 * flint_multivariate_gcd's recognition/conversion; uses fmpq_mpoly_divides. */
static Expr* flint_multivariate_divexact_plain(const Expr* a, const Expr* b);

Expr* flint_multivariate_divexact(const Expr* a, const Expr* b) {
    if (!a || !b) return NULL;
    if (!abstract_kernels_ok(a, b))
        return flint_multivariate_divexact_plain(a, b);
    KernelTab t = {0};
    Expr* a2 = kernel_abstract(a, &t);
    Expr* b2 = a2 ? kernel_abstract(b, &t) : NULL;
    Expr* q = (a2 && b2) ? flint_multivariate_divexact_plain(a2, b2) : NULL;
    expr_free(a2);
    expr_free(b2);
    q = kernel_restore(q, &t);
    ktab_free(&t);
    return q;
}

/* PolynomialQuotient / PolynomialRemainder / PolynomialQuotientRemainder of
 * polynomials over Q in several variables, in the variable x, when the
 * divisor's leading coefficient in x is a non-zero rational.  Then the
 * division in Q[others][x] never leaves the polynomial ring, and it is
 * FLINT's multivariate division in lex order with x the most significant
 * variable: the divisor's leading term is c x^k, so the remainder has no term
 * divisible by x^k (degree < k in x), and by uniqueness of the univariate
 * quotient and remainder both agree with the classical division.  The
 * classical path (poly_div_rem) did it with expression arithmetic, a
 * Together/Cancel per coefficient step: ~0.25 ms for
 * PolynomialQuotient[x^3 d^2 + d^3 y + d^5 g^7 h, d, d], called thousands of
 * times per Simplify of a radical expression (simp_algebraic.c extracting
 * powers of a radicand).  mode: 0 {Q, R}, 1 Q, 2 R.  NULL: not this case. */
Expr* flint_multivariate_divrem_monic_lead(const Expr* a, const Expr* b, const Expr* x, int mode) {
    if (!a || !b || !x || x->type != EXPR_SYMBOL) return NULL;
    VarSet vs;
    memset(&vs, 0, sizeof vs);
    if (!collect_vars(a, &vs) || !collect_vars(b, &vs)) { varset_free(&vs); return NULL; }
    size_t xi = vs.count;
    for (size_t i = 0; i < vs.count; i++) if (strcmp(vs.names[i], x->data.symbol.name) == 0) xi = i;
    if (xi == vs.count) { varset_free(&vs); return NULL; }        /* b free of x */
    qsort(vs.names, vs.count, sizeof(char*), cmp_str);
    for (size_t i = 0; i < vs.count; i++)                          /* x first: most significant */
        if (strcmp(vs.names[i], x->data.symbol.name) == 0) {
            char* t = vs.names[i];
            memmove(&vs.names[1], &vs.names[0], i * sizeof(char*));
            vs.names[0] = t;
            break;
        }
    const fmpq_mpoly_ctx_struct* ctx = bridge_ctx_lex((slong)vs.count);
    fmpq_mpoly_t A, B, Q, R;
    fmpq_mpoly_init(A, ctx);
    fmpq_mpoly_init(B, ctx);
    fmpq_mpoly_init(Q, ctx);
    fmpq_mpoly_init(R, ctx);
    Expr* out = NULL;
    if (to_mpoly(a, A, ctx, &vs) && to_mpoly(b, B, ctx, &vs) && !fmpq_mpoly_is_zero(B, ctx)) {
        slong k = fmpq_mpoly_get_term_var_exp_si(B, 0, 0, ctx);
        bool lc_const = k >= 1 &&
            (fmpq_mpoly_length(B, ctx) == 1 || fmpq_mpoly_get_term_var_exp_si(B, 1, 0, ctx) < k);
        /* the leading term itself must be c x^k, free of the other variables */
        for (slong v = 1; lc_const && v < (slong)vs.count; v++)
            if (fmpq_mpoly_get_term_var_exp_si(B, 0, v, ctx) != 0) lc_const = false;
        if (lc_const) {
            fmpq_mpoly_divrem(Q, R, A, B, ctx);
            if (mode == 1) out = mpoly_to_expr(Q, ctx, &vs);
            else if (mode == 2) out = mpoly_to_expr(R, ctx, &vs);
            else {
                Expr* qe = mpoly_to_expr(Q, ctx, &vs);
                Expr* re = qe ? mpoly_to_expr(R, ctx, &vs) : NULL;
                if (qe && re) out = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ qe, re }, 2);
                else { if (qe) expr_free(qe); if (re) expr_free(re); }
            }
        }
    }
    fmpq_mpoly_clear(A, ctx);
    fmpq_mpoly_clear(B, ctx);
    fmpq_mpoly_clear(Q, ctx);
    fmpq_mpoly_clear(R, ctx);
    varset_free(&vs);
    return out;
}

static Expr* flint_multivariate_divexact_plain(const Expr* a, const Expr* b) {
    if (!a || !b) return NULL;

    VarSet vs;
    memset(&vs, 0, sizeof vs);
    if (!collect_vars(a, &vs) || !collect_vars(b, &vs)) { varset_free(&vs); return NULL; }
    if (vs.count == 0) { varset_free(&vs); return NULL; }
    qsort(vs.names, vs.count, sizeof(char*), cmp_str);

    const fmpq_mpoly_ctx_struct* ctx;
    ctx = bridge_ctx_lex((slong)vs.count);

    fmpq_mpoly_t A, B, Q;
    fmpq_mpoly_init(A, ctx);
    fmpq_mpoly_init(B, ctx);
    fmpq_mpoly_init(Q, ctx);

    Expr* out = NULL;
    if (to_mpoly(a, A, ctx, &vs) && to_mpoly(b, B, ctx, &vs) &&
        !fmpq_mpoly_is_zero(B, ctx)) {
        if (fmpq_mpoly_divides(Q, A, B, ctx))   /* 1 iff B | A exactly */
            out = mpoly_to_expr(Q, ctx, &vs);
    }

    fmpq_mpoly_clear(A, ctx);
    fmpq_mpoly_clear(B, ctx);
    fmpq_mpoly_clear(Q, ctx);
    /* ctx is a cached shared context: not cleared */
    varset_free(&vs);
    return out;
}

/* ================================================================== */
/*  Native univariate-over-Q Risch differential-equation solver        */
/* ================================================================== */
/*
 * Bronstein's base-field RDE core (SPDE ladder + PolyRischDENoCancel) executed
 * entirely in FLINT `fmpq_poly` arithmetic. The Expr-tree implementation in
 * integrate_risch_transcendental.c is faithful but routes every one of the
 * ~O(n) recursion levels' polynomial operations back through the generic
 * evaluator (Expand/Plus/Times/PolynomialGCD/CoefficientList/D as builtins) —
 * on a degree-100 integrand that constant-factor overhead dominates (In17:
 * ~17.5 s, ~95% in evaluate_step/builtin_plus/expr_eq/…, not the poly math).
 * Working in packed fmpq_poly collapses the whole ladder to native FLINT
 * kernels; the Expr path remains the fallback for multivariate / tower base
 * fields (where the coefficients carry other symbols and conversion declines).
 */

/* Expr -> fmpq_poly (univariate in `xname`, rational coefficients). Returns 1
 * and fills `out` on success; 0 if `e` is not such a polynomial (out is left
 * zeroed). Mirrors to_mpoly's coefficient handling. */
static int expr_accum_fmpq_poly(const Expr* e, const char* xname, fmpq_poly_t out) {
    switch (e->type) {
        case EXPR_INTEGER:
            fmpq_poly_set_si(out, e->data.integer);
            return 1;
        case EXPR_BIGINT: {
            fmpz_t z; fmpz_init(z);
            fmpz_set_mpz(z, e->data.bigint);
            fmpq_poly_set_fmpz(out, z);
            fmpz_clear(z);
            return 1;
        }
        case EXPR_SYMBOL:
            if (strcmp(e->data.symbol.name, xname) != 0) return 0;   /* other symbol */
            fmpq_poly_zero(out);
            fmpq_poly_set_coeff_si(out, 1, 1);                  /* out = x */
            return 1;
        case EXPR_FUNCTION: {
            const char* h = fn_head_name(e);
            if (!h) return 0;
            size_t n = e->data.function.arg_count;
            if (h == SYM_Rational) {
                if (n != 2) return 0;
                fmpq_t c; fmpq_init(c);
                if (!fmpz_from_int_expr(fmpq_numref(c), e->data.function.args[0]) ||
                    !fmpz_from_int_expr(fmpq_denref(c), e->data.function.args[1])) {
                    fmpq_clear(c); return 0;
                }
                fmpq_canonicalise(c);
                fmpq_poly_set_fmpq(out, c);
                fmpq_clear(c);
                return 1;
            }
            if (h == SYM_Plus) {
                fmpq_poly_zero(out);
                fmpq_poly_t t; fmpq_poly_init(t);
                int ok = 1;
                for (size_t i = 0; i < n && ok; i++) {
                    ok = expr_accum_fmpq_poly(e->data.function.args[i], xname, t);
                    if (ok) fmpq_poly_add(out, out, t);
                }
                fmpq_poly_clear(t);
                return ok;
            }
            if (h == SYM_Times) {
                fmpq_poly_one(out);
                fmpq_poly_t t; fmpq_poly_init(t);
                int ok = 1;
                for (size_t i = 0; i < n && ok; i++) {
                    ok = expr_accum_fmpq_poly(e->data.function.args[i], xname, t);
                    if (ok) fmpq_poly_mul(out, out, t);
                }
                fmpq_poly_clear(t);
                return ok;
            }
            if (h == SYM_Power) {
                if (n != 2) return 0;
                const Expr* ex = e->data.function.args[1];
                if (ex->type != EXPR_INTEGER || ex->data.integer < 0) return 0;
                fmpq_poly_t b; fmpq_poly_init(b);
                int ok = expr_accum_fmpq_poly(e->data.function.args[0], xname, b);
                if (ok) fmpq_poly_pow(out, b, (ulong)ex->data.integer);
                fmpq_poly_clear(b);
                return ok;
            }
            return 0;
        }
        default:
            return 0;   /* EXPR_REAL / EXPR_MPFR / … : not a rational polynomial */
    }
}

/* num <- num/gcd(num,den), den <- den/gcd(num,den) (both monic-normalised by
 * fmpq_poly). Leaves a coprime pair in lowest terms. */
static void fq_ratfunc_reduce(fmpq_poly_t num, fmpq_poly_t den) {
    if (fmpq_poly_is_zero(num)) { fmpq_poly_set_si(den, 1); return; }
    fmpq_poly_t g; fmpq_poly_init(g);
    fmpq_poly_gcd(g, num, den);
    if (!fmpq_poly_is_one(g)) {
        fmpq_poly_div(num, num, g);
        fmpq_poly_div(den, den, g);
    }
    fmpq_poly_clear(g);
}

/* Expr rational function -> (num/den) as fmpq_poly, univariate in `xname` over
 * Q. Combines Plus of fractions and Power[·,-k] denominators directly in
 * fmpq_poly — no evaluator Together. Returns 1 on success, 0 if `e` contains a
 * construct outside Q(xname) (another symbol, a fractional/ symbolic power, an
 * inexact number). num, den must be pre-initialised; the result is NOT reduced
 * (caller runs fq_ratfunc_reduce if it wants lowest terms). */
static int expr_to_fmpq_ratfunc(const Expr* e, const char* xname,
                                fmpq_poly_t num, fmpq_poly_t den) {
    if (e->type == EXPR_FUNCTION) {
        const char* h = fn_head_name(e);
        if (h && h == SYM_Power && e->data.function.arg_count == 2) {
            const Expr* ex = e->data.function.args[1];
            if (ex->type == EXPR_INTEGER && ex->data.integer < 0) {
                fmpq_poly_t b; fmpq_poly_init(b);
                int ok = expr_accum_fmpq_poly(e->data.function.args[0], xname, b);
                if (ok) { fmpq_poly_pow(den, b, (ulong)(-ex->data.integer));
                          fmpq_poly_set_si(num, 1); }
                fmpq_poly_clear(b);
                return ok;
            }
        }
        if (h && h == SYM_Times) {
            fmpq_poly_set_si(num, 1); fmpq_poly_set_si(den, 1);
            fmpq_poly_t tn, td; fmpq_poly_init(tn); fmpq_poly_init(td);
            int ok = 1;
            for (size_t i = 0; i < e->data.function.arg_count && ok; i++) {
                ok = expr_to_fmpq_ratfunc(e->data.function.args[i], xname, tn, td);
                if (ok) { fmpq_poly_mul(num, num, tn); fmpq_poly_mul(den, den, td); }
            }
            fmpq_poly_clear(tn); fmpq_poly_clear(td);
            return ok;
        }
        if (h && h == SYM_Plus) {
            fmpq_poly_zero(num); fmpq_poly_set_si(den, 1);
            fmpq_poly_t tn, td, p1, p2; fmpq_poly_init(tn); fmpq_poly_init(td);
            fmpq_poly_init(p1); fmpq_poly_init(p2);
            int ok = 1;
            for (size_t i = 0; i < e->data.function.arg_count && ok; i++) {
                ok = expr_to_fmpq_ratfunc(e->data.function.args[i], xname, tn, td);
                if (ok) {   /* num/den + tn/td = (num*td + tn*den)/(den*td) */
                    fmpq_poly_mul(p1, num, td);
                    fmpq_poly_mul(p2, tn, den);
                    fmpq_poly_add(num, p1, p2);
                    fmpq_poly_mul(den, den, td);
                }
            }
            fmpq_poly_clear(tn); fmpq_poly_clear(td); fmpq_poly_clear(p1); fmpq_poly_clear(p2);
            return ok;
        }
    }
    /* Polynomial / constant leaf (integer, bigint, rational, symbol, x^k, sums
     * and products thereof): denominator 1. */
    if (!expr_accum_fmpq_poly(e, xname, num)) return 0;
    fmpq_poly_set_si(den, 1);
    return 1;
}

/* fmpq_poly -> Expr, as an unsimplified Plus[Times[coeff, x^k], …] tree; the
 * evaluator canonicalises it after the calling builtin returns. */
static Expr* fmpq_poly_to_expr_x(const fmpq_poly_t p, const char* xname) {
    if (fmpq_poly_is_zero(p)) return expr_new_integer(0);
    slong d = fmpq_poly_degree(p);
    Expr** terms = malloc(sizeof(Expr*) * (size_t)(d + 1));
    size_t nt = 0;
    fmpq_t c; fmpq_init(c);
    for (slong k = 0; k <= d; k++) {
        fmpq_poly_get_coeff_fmpq(c, p, k);
        if (fmpq_is_zero(c)) continue;
        Expr* coeff = expr_from_fmpq_local(c);
        Expr* term;
        if (k == 0) {
            term = coeff;
        } else {
            Expr* xk = (k == 1)
                ? expr_new_symbol(xname)
                : expr_new_function(expr_new_symbol(SYM_Power),
                    (Expr*[]){ expr_new_symbol(xname), expr_new_integer((int64_t)k) }, 2);
            term = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ coeff, xk }, 2);
        }
        terms[nt++] = term;
    }
    fmpq_clear(c);
    Expr* r = (nt == 1)
        ? terms[0]
        : expr_new_function(expr_new_symbol(SYM_Plus), terms, nt);
    free(terms);
    return r;
}

/* SPDE(a, b, c, D=d/dx, n): Bronstein Thm 6.4.1, over fmpq_poly. Fills
 * (b_out, c_out, *m_out, alpha_out, beta_out) and returns 1 on success, or 0
 * for "no solution". All outputs must be pre-initialised by the caller. */
static int fq_spde(const fmpq_poly_t a, const fmpq_poly_t b, const fmpq_poly_t c,
                   long n, fmpq_poly_t b_out, fmpq_poly_t c_out, long* m_out,
                   fmpq_poly_t alpha_out, fmpq_poly_t beta_out) {
    if (n < 0) {
        if (fmpq_poly_is_zero(c)) {
            fmpq_poly_zero(b_out); fmpq_poly_zero(c_out); *m_out = 0;
            fmpq_poly_zero(alpha_out); fmpq_poly_zero(beta_out);
            return 1;
        }
        return 0;                                       /* c != 0, n < 0 */
    }
    fmpq_poly_t g, rem, a1, b1, c1;
    fmpq_poly_init(g); fmpq_poly_init(rem);
    fmpq_poly_init(a1); fmpq_poly_init(b1); fmpq_poly_init(c1);
    fmpq_poly_gcd(g, a, b);
    fmpq_poly_rem(rem, c, g);
    if (!fmpq_poly_is_zero(rem)) {                       /* g does not divide c */
        fmpq_poly_clear(g); fmpq_poly_clear(rem);
        fmpq_poly_clear(a1); fmpq_poly_clear(b1); fmpq_poly_clear(c1);
        return 0;
    }
    fmpq_poly_div(a1, a, g);
    fmpq_poly_div(b1, b, g);
    fmpq_poly_div(c1, c, g);
    fmpq_poly_clear(g); fmpq_poly_clear(rem);
    long da = (long)fmpq_poly_degree(a1);
    if (da == 0) {                                      /* a1 in k*: base case */
        fmpq_poly_div(b_out, b1, a1);                   /* b1 / a1 (scalar) */
        fmpq_poly_div(c_out, c1, a1);                   /* c1 / a1 (scalar) */
        *m_out = n;                                     /* SPDE returns (…, n, 1, 0) */
        fmpq_poly_set_si(alpha_out, 1);
        fmpq_poly_zero(beta_out);
        fmpq_poly_clear(a1); fmpq_poly_clear(b1); fmpq_poly_clear(c1);
        return 1;
    }
    /* xgcd: S*b1 + T*a1 = 1 (gcd(a1,b1)=1); s = S. r = (s c1) mod a1. */
    fmpq_poly_t G2, S, T, sc, r;
    fmpq_poly_init(G2); fmpq_poly_init(S); fmpq_poly_init(T);
    fmpq_poly_init(sc); fmpq_poly_init(r);
    fmpq_poly_xgcd(G2, S, T, b1, a1);
    fmpq_poly_mul(sc, S, c1);
    fmpq_poly_rem(r, sc, a1);
    fmpq_poly_clear(G2); fmpq_poly_clear(S); fmpq_poly_clear(T); fmpq_poly_clear(sc);
    /* z = (c1 - b1 r) / a1 (exact). */
    fmpq_poly_t b1r, z, da1, b2, dr, c2;
    fmpq_poly_init(b1r); fmpq_poly_init(z);
    fmpq_poly_mul(b1r, b1, r);
    fmpq_poly_sub(z, c1, b1r);
    fmpq_poly_div(z, z, a1);
    fmpq_poly_clear(b1r);
    /* recurse SPDE(a1, b1 + Da1, z - Dr, n - da). */
    fmpq_poly_init(da1); fmpq_poly_init(b2); fmpq_poly_init(dr); fmpq_poly_init(c2);
    fmpq_poly_derivative(da1, a1);
    fmpq_poly_add(b2, b1, da1);
    fmpq_poly_derivative(dr, r);
    fmpq_poly_sub(c2, z, dr);
    fmpq_poly_clear(b1); fmpq_poly_clear(c1); fmpq_poly_clear(da1);
    fmpq_poly_clear(z); fmpq_poly_clear(dr);

    fmpq_poly_t sub_b, sub_c, sub_alpha, sub_beta;
    fmpq_poly_init(sub_b); fmpq_poly_init(sub_c);
    fmpq_poly_init(sub_alpha); fmpq_poly_init(sub_beta);
    long sub_m = 0;
    int rc = fq_spde(a1, b2, c2, n - da, sub_b, sub_c, &sub_m, sub_alpha, sub_beta);
    fmpq_poly_clear(b2); fmpq_poly_clear(c2);
    if (!rc) {
        fmpq_poly_clear(a1); fmpq_poly_clear(r);
        fmpq_poly_clear(sub_b); fmpq_poly_clear(sub_c);
        fmpq_poly_clear(sub_alpha); fmpq_poly_clear(sub_beta);
        return 0;
    }
    /* adopt inner eqn; alpha = a1*sub.alpha, beta = a1*sub.beta + r. */
    fmpq_poly_set(b_out, sub_b);
    fmpq_poly_set(c_out, sub_c);
    *m_out = sub_m;
    fmpq_poly_mul(alpha_out, a1, sub_alpha);
    fmpq_poly_mul(beta_out, a1, sub_beta);
    fmpq_poly_add(beta_out, beta_out, r);
    fmpq_poly_clear(a1); fmpq_poly_clear(r);
    fmpq_poly_clear(sub_b); fmpq_poly_clear(sub_c);
    fmpq_poly_clear(sub_alpha); fmpq_poly_clear(sub_beta);
    return 1;
}

/* PolyRischDENoCancel1(b, c, D=d/dx, n), b != 0 (Bronstein p.208): leading
 * terms of Dq and bq never cancel, so q is built top-down one monomial per
 * pass. Fills q_out and returns 1, or returns 0 for "no solution". */
static int fq_polyrischde_nocancel1(const fmpq_poly_t b, const fmpq_poly_t c,
                                    long n, fmpq_poly_t q_out) {
    long db = (long)fmpq_poly_degree(b);
    fmpq_t lcb; fmpq_init(lcb);
    fmpq_poly_get_coeff_fmpq(lcb, b, db);
    fmpq_poly_zero(q_out);
    fmpq_poly_t cc, p, dp, bp;
    fmpq_poly_init(cc); fmpq_poly_init(p); fmpq_poly_init(dp); fmpq_poly_init(bp);
    fmpq_poly_set(cc, c);
    int ok = 1;
    fmpq_t lcc, coeff; fmpq_init(lcc); fmpq_init(coeff);
    while (!fmpq_poly_is_zero(cc)) {
        long dc = (long)fmpq_poly_degree(cc);
        long m = dc - db;
        if (n < 0 || m < 0 || m > n) { ok = 0; break; }
        fmpq_poly_get_coeff_fmpq(lcc, cc, dc);
        fmpq_div(coeff, lcc, lcb);                      /* lc(c)/lc(b) */
        fmpq_poly_zero(p);
        fmpq_poly_set_coeff_fmpq(p, m, coeff);          /* p = coeff x^m */
        fmpq_poly_add(q_out, q_out, p);
        fmpq_poly_derivative(dp, p);
        fmpq_poly_mul(bp, b, p);
        fmpq_poly_sub(cc, cc, dp);                      /* c <- c - Dp - b p */
        fmpq_poly_sub(cc, cc, bp);
        n = m - 1;
    }
    fmpq_clear(lcc); fmpq_clear(coeff); fmpq_clear(lcb);
    fmpq_poly_clear(cc); fmpq_poly_clear(p); fmpq_poly_clear(dp); fmpq_poly_clear(bp);
    return ok;
}

/* PolyRischDENoCancel2(b=0, c, D=d/dx, n): the equation is Dq = c, i.e. a
 * bounded-degree polynomial antiderivative of c. Fills q_out, returns 1, or 0
 * when no such q exists (lambda = 1, delta = 0 for the base derivation). */
static int fq_polyrischde_integrate(const fmpq_poly_t c, long n, fmpq_poly_t q_out) {
    fmpq_poly_zero(q_out);
    fmpq_poly_t cc, p, dp;
    fmpq_poly_init(cc); fmpq_poly_init(p); fmpq_poly_init(dp);
    fmpq_poly_set(cc, c);
    int ok = 1;
    fmpq_t lcc, coeff, mq; fmpq_init(lcc); fmpq_init(coeff); fmpq_init(mq);
    while (!fmpq_poly_is_zero(cc)) {
        long dc = (long)fmpq_poly_degree(cc);
        long m = dc + 1;                                /* deg(c) - delta + 1 */
        if (n < 0 || m < 0 || m > n) { ok = 0; break; }
        fmpq_poly_get_coeff_fmpq(lcc, cc, dc);
        fmpq_set_si(mq, m, 1);
        fmpq_div(coeff, lcc, mq);                       /* lc(c)/m */
        fmpq_poly_zero(p);
        fmpq_poly_set_coeff_fmpq(p, m, coeff);
        fmpq_poly_add(q_out, q_out, p);
        fmpq_poly_derivative(dp, p);
        fmpq_poly_sub(cc, cc, dp);
        n = m - 1;
    }
    fmpq_clear(lcc); fmpq_clear(coeff); fmpq_clear(mq);
    fmpq_poly_clear(cc); fmpq_poly_clear(p); fmpq_poly_clear(dp);
    return ok;
}

/* Solve a Dq + b q = c for q in Q[x], deg(q) <= n, via SPDE + PolyRischDE.
 * Fills q_out (fmpq_poly) and returns 1, or returns 0 for "no solution". */
static int fq_rde_solve_ladder(const fmpq_poly_t a, const fmpq_poly_t b,
                               const fmpq_poly_t c, long n, fmpq_poly_t q_out) {
    fmpq_poly_t sb, sc, salpha, sbeta;
    fmpq_poly_init(sb); fmpq_poly_init(sc);
    fmpq_poly_init(salpha); fmpq_poly_init(sbeta);
    long m = 0;
    int result = 0;
    if (fq_spde(a, b, c, n, sb, sc, &m, salpha, sbeta)) {
        fmpq_poly_t H;
        fmpq_poly_init(H);
        int hok = fmpq_poly_is_zero(sb)
            ? fq_polyrischde_integrate(sc, m, H)
            : fq_polyrischde_nocancel1(sb, sc, m, H);
        if (hok) {
            fmpq_poly_mul(q_out, salpha, H);            /* q = alpha H + beta */
            fmpq_poly_add(q_out, q_out, sbeta);
            result = 1;
        }
        fmpq_poly_clear(H);
    }
    fmpq_poly_clear(sb); fmpq_poly_clear(sc);
    fmpq_poly_clear(salpha); fmpq_poly_clear(sbeta);
    return result;
}

/* Native base-field RDE for the exponential tower, univariate over Q.  Solves
 *   Dq + f q = g   for y = q  (D = d/d(xvar), the base derivation), where f is
 * a POLYNOMIAL (f = i·u' for an exp monomial e^u, u a polynomial in xvar, so
 * den(f) = 1 and WeakNormalizer is a no-op, w = 1) and g is a rational function
 * over Q(xvar).  Runs RdeNormalDenominator + RdeBoundDegreeBase + the SPDE
 * ladder + PolyRischDE entirely in fmpq_poly, converting f and g straight from
 * Expr to fmpq_poly (no evaluator Together/Cancel), which is where the seconds
 * of Expr rational arithmetic on a degree-2n denominator are eliminated.
 * Returns:
 *    1  solved — *y_out = the (reduced) rational solution y as an Expr,
 *    0  no solution of bounded degree exists (authoritative decline),
 *   -1  out of scope — g is not univariate over Q, or f is not a polynomial
 *       (a genuinely rational coefficient, i.e. the primitive/log tower where
 *       weak normalization is non-trivial) — caller falls back to Expr. */
int flint_rde_base_solve_fg(const Expr* f, const Expr* g,
                            const char* xvar, Expr** y_out) {
    if (y_out) *y_out = NULL;
    fmpq_poly_t FN, FD, NG, EN;
    fmpq_poly_init(FN); fmpq_poly_init(FD); fmpq_poly_init(NG); fmpq_poly_init(EN);
    if (!expr_to_fmpq_ratfunc(f, xvar, FN, FD) ||
        !expr_to_fmpq_ratfunc(g, xvar, NG, EN)) {
        fmpq_poly_clear(FN); fmpq_poly_clear(FD); fmpq_poly_clear(NG); fmpq_poly_clear(EN);
        return -1;                                      /* not univariate over Q */
    }
    fq_ratfunc_reduce(FN, FD);
    if (!fmpq_poly_is_one(FD)) {                         /* f rational: weak-norm */
        fmpq_poly_clear(FN); fmpq_poly_clear(FD); fmpq_poly_clear(NG); fmpq_poly_clear(EN);
        return -1;                                      /* case not handled here */
    }
    fq_ratfunc_reduce(NG, EN);
    /* NF = f (polynomial), dn = 1, num_g = NG, en = EN.  RdeNormalDenominator
     * with dn = 1:  p = gcd(1, en) = 1,  h = gcd(en, en'). */
    fmpq_poly_t H, enp;
    fmpq_poly_init(H); fmpq_poly_init(enp);
    fmpq_poly_derivative(enp, EN);
    fmpq_poly_gcd(H, EN, enp);                           /* h = gcd(en, en') */
    fmpq_poly_clear(enp);
    /* Guard: en | h^2 (dn = 1). */
    fmpq_poly_t H2, grem;
    fmpq_poly_init(H2); fmpq_poly_init(grem);
    fmpq_poly_mul(H2, H, H);
    fmpq_poly_rem(grem, H2, EN);
    int result;
    if (!fmpq_poly_is_zero(grem)) {
        result = 0;                                     /* en ∤ h^2 */
    } else {
        /* a = h,  b = h·f - Dh,  c = (h^2 / en) num_g. */
        fmpq_poly_t aa, bb, cc, dh, hnf, h2_en;
        fmpq_poly_init(aa); fmpq_poly_init(bb); fmpq_poly_init(cc);
        fmpq_poly_init(dh); fmpq_poly_init(hnf); fmpq_poly_init(h2_en);
        fmpq_poly_set(aa, H);
        fmpq_poly_derivative(dh, H);
        fmpq_poly_mul(hnf, H, FN);
        fmpq_poly_sub(bb, hnf, dh);
        fmpq_poly_div(h2_en, H2, EN);                   /* exact by the guard */
        fmpq_poly_mul(cc, h2_en, NG);
        fmpq_poly_clear(dh); fmpq_poly_clear(hnf); fmpq_poly_clear(h2_en);
        /* RdeBoundDegreeBase (Bronstein p.199), including the b/a resonance. */
        long da = (long)fmpq_poly_degree(aa);
        long db = (long)fmpq_poly_degree(bb);
        long dc = (long)fmpq_poly_degree(cc);
        long mx = (db > da - 1) ? db : (da - 1);
        long n = dc - mx; if (n < 0) n = 0;
        if (db == da - 1 && da >= 1) {
            fmpq_t lcb, lca, mm; fmpq_init(lcb); fmpq_init(lca); fmpq_init(mm);
            fmpq_poly_get_coeff_fmpq(lcb, bb, db);
            fmpq_poly_get_coeff_fmpq(lca, aa, da);
            fmpq_div(mm, lcb, lca);
            fmpq_neg(mm, mm);                           /* -lc(b)/lc(a) */
            if (fmpz_is_one(fmpq_denref(mm)) && fmpz_fits_si(fmpq_numref(mm))) {
                long mv = fmpz_get_si(fmpq_numref(mm));
                long cand = dc - db; if (cand < 0) cand = 0;
                if (mv > n) n = mv;
                if (cand > n) n = cand;
            }
            fmpq_clear(lcb); fmpq_clear(lca); fmpq_clear(mm);
        }
        fmpq_poly_t q;
        fmpq_poly_init(q);
        if (fq_rde_solve_ladder(aa, bb, cc, n, q)) {
            /* y = q / h (w = 1), reduced to lowest terms in fmpq_poly. */
            fq_ratfunc_reduce(q, H);
            if (y_out) {
                Expr* yn = fmpq_poly_to_expr_x(q, xvar);
                if (fmpq_poly_is_one(H)) {
                    *y_out = yn;
                } else {
                    Expr* yd = fmpq_poly_to_expr_x(H, xvar);
                    *y_out = expr_new_function(expr_new_symbol(SYM_Times),
                        (Expr*[]){ yn, expr_new_function(expr_new_symbol(SYM_Power),
                            (Expr*[]){ yd, expr_new_integer(-1) }, 2) }, 2);
                }
            }
            result = 1;
        } else {
            result = 0;
        }
        fmpq_poly_clear(q);
        fmpq_poly_clear(aa); fmpq_poly_clear(bb); fmpq_poly_clear(cc);
    }
    fmpq_poly_clear(H2); fmpq_poly_clear(grem); fmpq_poly_clear(H);
    fmpq_poly_clear(FN); fmpq_poly_clear(FD); fmpq_poly_clear(NG); fmpq_poly_clear(EN);
    return result;
}

/* ================================================================== */
/*  M2: univariate GCD over a real quadratic number field Q(sqrt d)    */
/* ================================================================== */

/* Detection state gathered over both GCD operands. */
typedef struct {
    const char* xname;   /* the single polynomial variable (NULL until seen) */
    long        d;       /* radicand of Sqrt[d]; 0 = none seen yet           */
    int         multi_x; /* >1 distinct variable seen (disqualifies)         */
    int         multi_d; /* >1 distinct radical seen (disqualifies)          */
    int         other;   /* an out-of-scope construct was seen               */
} NFDetect;

static int is_perfect_square_l(long n) {
    if (n < 0) return 0;
    long r = (long)(0.5 + sqrt((double)n));
    while (r * r > n) r--;
    while ((r + 1) * (r + 1) <= n) r++;
    return r * r == n;
}

/* True if `e` is Sqrt[k] = Power[k, Rational[1,2]] with k a positive integer;
 * writes k to *out. */
static int is_sqrt_int(const Expr* e, long* out) {
    if (e->type != EXPR_FUNCTION) return 0;
    const char* h = fn_head_name(e);
    if (!h || h != SYM_Power || e->data.function.arg_count != 2) return 0;
    const Expr* base = e->data.function.args[0];
    const Expr* exp  = e->data.function.args[1];
    if (base->type != EXPR_INTEGER || base->data.integer <= 0) return 0;
    if (exp->type != EXPR_FUNCTION) return 0;
    const char* eh = fn_head_name(exp);
    if (!eh || eh != SYM_Rational || exp->data.function.arg_count != 2) return 0;
    const Expr* en = exp->data.function.args[0];
    const Expr* ed = exp->data.function.args[1];
    if (en->type == EXPR_INTEGER && en->data.integer == 1 &&
        ed->type == EXPR_INTEGER && ed->data.integer == 2) {
        *out = base->data.integer;
        return 1;
    }
    return 0;
}

static void nf_detect(const Expr* e, NFDetect* st) {
    if (st->other) return;
    switch (e->type) {
        case EXPR_INTEGER:
        case EXPR_BIGINT:
            return;
        case EXPR_SYMBOL:
            if (!st->xname) st->xname = e->data.symbol.name;
            else if (strcmp(st->xname, e->data.symbol.name) != 0) st->multi_x = 1;
            return;
        case EXPR_FUNCTION: {
            const char* h = fn_head_name(e);
            if (!h) { st->other = 1; return; }
            if (h == SYM_Rational) return;
            long k;
            if (is_sqrt_int(e, &k)) {
                if (is_perfect_square_l(k)) { st->other = 1; return; }
                if (st->d == 0) st->d = k;
                else if (st->d != k) st->multi_d = 1;
                return;
            }
            if (h == SYM_Power) {
                if (e->data.function.arg_count != 2) { st->other = 1; return; }
                const Expr* exp = e->data.function.args[1];
                if (exp->type != EXPR_INTEGER || exp->data.integer < 0) { st->other = 1; return; }
                nf_detect(e->data.function.args[0], st);
                return;
            }
            if (h == SYM_Plus || h == SYM_Times) {
                for (size_t i = 0; i < e->data.function.arg_count; i++)
                    nf_detect(e->data.function.args[i], st);
                return;
            }
            st->other = 1;
            return;
        }
        default:
            st->other = 1;
            return;
    }
}

/*
 * Generalised to ANY single algebraic generator s with minimal polynomial m(s)
 * (degree m >= 2): a "generator spec" recognises an Expr atom as a power s^k of
 * the generator (Sqrt[d] -> s^1; a root of unity (-1)^(p/q) -> s^k), and the
 * core reduces coefficients modulo m(s). This serves both Q(sqrt d) (M2) and
 * Q(zeta_n) (cyclotomic), and is the foundation for the tower collapse.
 */
typedef struct {
    const char* xname;                              /* the polynomial variable    */
    /* If `e` is a generator atom, fill `img` with its value as a polynomial in
     * the single abstract generator s and return 1; otherwise return 0. For a
     * simple generator this is a monomial s^k; for a collapsed tower it is the
     * generator's image in the primitive element. */
    int (*atom_image)(const Expr* e, const void* data, fmpq_poly_t img);
    const void* data;
} GenSpec;

/* Expr -> fmpq_mpoly over { x = gen 0, s = gen 1 }, substituting each generator
 * atom by its image polynomial in s. */
static int to_mpoly_gen(const Expr* e, fmpq_mpoly_t out,
                        const fmpq_mpoly_ctx_t ctx, const GenSpec* gs) {
    if (e->type == EXPR_FUNCTION) {
        fmpq_poly_t img;
        fmpq_poly_init(img);
        if (gs->atom_image(e, gs->data, img)) {
            fmpq_mpoly_zero(out, ctx);
            ulong exp[2];
            exp[0] = 0;
            fmpq_t c;
            fmpq_init(c);
            for (slong j = 0; j <= fmpq_poly_degree(img); j++) {
                fmpq_poly_get_coeff_fmpq(c, img, j);
                if (fmpq_is_zero(c)) continue;
                exp[1] = (ulong)j;
                fmpq_mpoly_set_coeff_fmpq_ui(out, c, exp, ctx);  /* s^j coeff */
            }
            fmpq_clear(c);
            fmpq_poly_clear(img);
            return 1;
        }
        fmpq_poly_clear(img);
    }
    switch (e->type) {
        case EXPR_INTEGER:
            fmpq_mpoly_set_si(out, e->data.integer, ctx);
            return 1;
        case EXPR_BIGINT: {
            fmpq_t c; fmpq_init(c);
            fmpz_set_mpz(fmpq_numref(c), e->data.bigint);
            fmpz_one(fmpq_denref(c));
            fmpq_mpoly_set_fmpq(out, c, ctx);
            fmpq_clear(c);
            return 1;
        }
        case EXPR_SYMBOL:
            if (strcmp(e->data.symbol.name, gs->xname) == 0) { fmpq_mpoly_gen(out, 0, ctx); return 1; }
            return 0;
        case EXPR_FUNCTION: {
            const char* h = fn_head_name(e);
            if (!h) return 0;
            size_t n = e->data.function.arg_count;
            if (h == SYM_Rational) {
                if (n != 2) return 0;
                fmpq_t c; fmpq_init(c);
                if (!fmpz_from_int_expr(fmpq_numref(c), e->data.function.args[0]) ||
                    !fmpz_from_int_expr(fmpq_denref(c), e->data.function.args[1])) {
                    fmpq_clear(c); return 0;
                }
                fmpq_canonicalise(c);
                fmpq_mpoly_set_fmpq(out, c, ctx);
                fmpq_clear(c);
                return 1;
            }
            if (h == SYM_Plus) {
                fmpq_mpoly_zero(out, ctx);
                fmpq_mpoly_t t; fmpq_mpoly_init(t, ctx);
                int ok = 1;
                for (size_t i = 0; i < n && ok; i++) {
                    ok = to_mpoly_gen(e->data.function.args[i], t, ctx, gs);
                    if (ok) fmpq_mpoly_add(out, out, t, ctx);
                }
                fmpq_mpoly_clear(t, ctx);
                return ok;
            }
            if (h == SYM_Times) {
                fmpq_mpoly_one(out, ctx);
                fmpq_mpoly_t t; fmpq_mpoly_init(t, ctx);
                int ok = 1;
                for (size_t i = 0; i < n && ok; i++) {
                    ok = to_mpoly_gen(e->data.function.args[i], t, ctx, gs);
                    if (ok) fmpq_mpoly_mul(out, out, t, ctx);
                }
                fmpq_mpoly_clear(t, ctx);
                return ok;
            }
            if (h == SYM_Power) {
                if (n != 2) return 0;
                const Expr* exp = e->data.function.args[1];
                if (exp->type != EXPR_INTEGER || exp->data.integer < 0) return 0;
                fmpq_mpoly_t b; fmpq_mpoly_init(b, ctx);
                int ok = to_mpoly_gen(e->data.function.args[0], b, ctx, gs);
                if (ok) ok = bridge_qpow(out, b, (ulong)exp->data.integer, ctx);
                fmpq_mpoly_clear(b, ctx);
                return ok;
            }
            return 0;
        }
        default:
            return 0;
    }
}

/* Distribute an fmpq_mpoly in (x=gen0, s=gen1) into a gr_poly in x over Q(s),
 * reducing each x-coefficient (a polynomial in s) modulo the minimal polynomial. */
static int mpoly_gen_to_grpoly(const fmpq_mpoly_t P, const fmpq_mpoly_ctx_t ctx2,
                               const fmpq_poly_t minpoly, gr_ctx_t nf, gr_poly_t out) {
    slong len = fmpq_mpoly_length(P, ctx2);
    ulong exps[2];
    slong dx = 0;
    for (slong i = 0; i < len; i++) {
        fmpq_mpoly_get_term_exp_ui(exps, P, i, ctx2);
        if ((slong)exps[0] > dx) dx = (slong)exps[0];
    }

    gr_ptr alpha, tmp, coef;
    GR_TMP_INIT(alpha, nf);
    GR_TMP_INIT(tmp, nf);
    GR_TMP_INIT(coef, nf);
    fmpq_t c, cc;
    fmpq_init(c);
    fmpq_init(cc);
    fmpq_poly_t spoly, rem;
    fmpq_poly_init(spoly);
    fmpq_poly_init(rem);

    int status = GR_SUCCESS;
    status |= gr_gen(alpha, nf);
    for (slong i = 0; i <= dx; i++) {
        /* gather this x-power's coefficient as a polynomial in s ... */
        fmpq_poly_zero(spoly);
        for (slong t = 0; t < len; t++) {
            fmpq_mpoly_get_term_exp_ui(exps, P, t, ctx2);
            if ((slong)exps[0] != i) continue;
            fmpq_mpoly_get_term_coeff_fmpq(c, P, t, ctx2);
            fmpq_poly_set_coeff_fmpq(spoly, (slong)exps[1], c);
        }
        /* ... reduce mod m(s), then evaluate the remainder at the generator. */
        fmpq_poly_rem(rem, spoly, minpoly);
        status |= gr_zero(coef, nf);
        for (slong j = fmpq_poly_degree(rem); j >= 0; j--) {     /* Horner in s */
            status |= gr_mul(coef, coef, alpha, nf);
            fmpq_poly_get_coeff_fmpq(cc, rem, j);
            status |= gr_set_fmpq(tmp, cc, nf);
            status |= gr_add(coef, coef, tmp, nf);
        }
        status |= gr_poly_set_coeff_scalar(out, i, coef, nf);
    }

    fmpq_poly_clear(spoly);
    fmpq_poly_clear(rem);
    fmpq_clear(c);
    fmpq_clear(cc);
    GR_TMP_CLEAR(alpha, nf);
    GR_TMP_CLEAR(tmp, nf);
    GR_TMP_CLEAR(coef, nf);
    return status == GR_SUCCESS;
}

/* Build sum_j fp[j] * gen^j as an Expr (gen^0 = constant, gen^1 = gen). */
static Expr* gen_coef_expr(const fmpq_poly_t fp, fmpq_t scratch, const Expr* gen) {
    slong dr = fmpq_poly_degree(fp);
    if (dr < 0) return expr_new_integer(0);

    Expr** parts = malloc(sizeof(Expr*) * (size_t)(dr + 1));
    size_t np = 0;
    for (slong j = 0; j <= dr; j++) {
        fmpq_poly_get_coeff_fmpq(scratch, fp, j);
        if (fmpq_is_zero(scratch)) continue;
        Expr* part;
        if (j == 0) {
            part = expr_from_fmpq_local(scratch);
        } else {
            Expr* gp;
            if (j == 1) {
                gp = expr_copy((Expr*)gen);
            } else {
                Expr* pa[2] = { expr_copy((Expr*)gen), expr_new_integer((int64_t)j) };
                gp = expr_new_function(expr_new_symbol(SYM_Power), pa, 2);
            }
            if (fmpq_is_one(scratch)) {
                part = gp;
            } else {
                Expr* ta[2] = { expr_from_fmpq_local(scratch), gp };
                part = expr_new_function(expr_new_symbol(SYM_Times), ta, 2);
            }
        }
        parts[np++] = part;
    }
    Expr* r;
    if (np == 0)       r = expr_new_integer(0);
    else if (np == 1)  r = parts[0];
    else               r = expr_new_function(expr_new_symbol(SYM_Plus), parts, np);
    free(parts);
    return r;
}

/* A coefficient builder turns one field element (in the power basis, as the
 * fmpq_poly from nf_elem_get_fmpq_poly) into an Expr. The simple-generator and
 * collapsed-tower readbacks differ only in this callback. */
typedef Expr* (*CoefBuilder)(const fmpq_poly_t fp, const void* cdata);

/* Simple generator: coefficient = sum_j fp[j] * gen^j. */
static Expr* single_gen_coef(const fmpq_poly_t fp, const void* cdata) {
    const Expr* gen = *(const Expr* const*)cdata;
    fmpq_t scratch;
    fmpq_init(scratch);
    Expr* r = gen_coef_expr(fp, scratch, gen);
    fmpq_clear(scratch);
    return r;
}

/* gr_poly over Q(s) -> Expr (unsimplified Plus[ coef * x^i ]). */
static Expr* grpoly_to_expr(const gr_poly_t G, gr_ctx_t nf, nf_t my_nf,
                            const char* xname, CoefBuilder cb, const void* cdata) {
    slong len = gr_poly_length(G, nf);
    if (len == 0) return expr_new_integer(0);

    Expr** terms = malloc(sizeof(Expr*) * (size_t)len);
    if (!terms) return NULL;

    gr_ptr coef;
    GR_TMP_INIT(coef, nf);
    fmpq_poly_t fp;
    fmpq_poly_init(fp);

    for (slong i = 0; i < len; i++) {
        GR_IGNORE(gr_poly_get_coeff_scalar(coef, G, i, nf));
        nf_elem_get_fmpq_poly(fp, (nf_elem_struct*)coef, my_nf);
        Expr* coefe = cb(fp, cdata);
        if (i == 0) {
            terms[i] = coefe;
        } else {
            Expr* xp;
            if (i == 1) {
                xp = expr_new_symbol(xname);
            } else {
                Expr* xa[2] = { expr_new_symbol(xname), expr_new_integer((int64_t)i) };
                xp = expr_new_function(expr_new_symbol(SYM_Power), xa, 2);
            }
            Expr* ta[2] = { coefe, xp };
            terms[i] = expr_new_function(expr_new_symbol(SYM_Times), ta, 2);
        }
    }

    fmpq_poly_clear(fp);
    GR_TMP_CLEAR(coef, nf);

    Expr* result = (len == 1) ? terms[0]
                              : expr_new_function(expr_new_symbol(SYM_Plus), terms, (size_t)len);
    free(terms);
    return result;
}

typedef enum { ABSOP_GCD, ABSOP_DIVEXACT } AbsOp;

/* Shared engine: a binary operation (GCD, or exact division a/b) over the simple
 * algebraic extension Q(s) defined by `minpoly`, with `gs` mapping input atoms
 * to images in s and `cb` building Expr coefficients from the result. For
 * ABSOP_DIVEXACT, returns NULL when b does not divide a exactly. */
static int fg_modular_gcd(fmpq_mpoly_t G, const fmpq_mpoly_t A, const fmpq_mpoly_t B,
                          const fmpq_mpoly_t M, const fmpq_mpoly_ctx_struct* ctx,
                          const Expr* mp, slong ngens, slong tau_idx, slong n);

/* gcd in K[x] (K = Q(s), s an algebraic INTEGER: monic integral minimal
 * polynomial) by the certified modular engine, A and B in Q[x, s] (ctx2:
 * gen0 = x, gen1 = s).  The Euclidean gr_poly gcd over the number field is
 * fraction-based and its coefficients explode with the degree (a degree-62
 * gcd over Q(Sqrt[2]) took 4 s); this one does not.  0 on decline. */
static int absfield_modular_gcd(gr_poly_t GG, const fmpq_mpoly_t A, const fmpq_mpoly_t B,
                                const fmpq_mpoly_ctx_t ctx2, const fmpq_poly_t minpoly,
                                gr_ctx_t nf) {
    slong n = fmpq_poly_degree(minpoly);
    if (n < 1 || !fmpz_is_one(fmpq_poly_denref(minpoly)) ||
        !fmpz_is_one(fmpq_poly_numref(minpoly) + n)) return 0;
    Expr** cs = malloc((size_t)(n + 1) * sizeof(Expr*));
    if (!cs) return 0;
    mpz_t z; mpz_init(z);
    for (slong i = 0; i <= n; i++) {
        fmpz_get_mpz(z, fmpq_poly_numref(minpoly) + i);
        cs[i] = expr_from_mpz_local(z);
    }
    mpz_clear(z);
    Expr* mp = expr_new_function(expr_new_symbol(SYM_List), cs, (size_t)(n + 1));
    free(cs);
    fmpq_mpoly_t M, Ar, Br, G, q;
    fmpq_mpoly_init(M, ctx2); fmpq_mpoly_init(Ar, ctx2); fmpq_mpoly_init(Br, ctx2);
    fmpq_mpoly_init(G, ctx2); fmpq_mpoly_init(q, ctx2);
    int ok = field_build_minpoly(M, mp, ctx2, 2, 1);
    if (ok) {
        fmpq_mpoly_divrem(q, Ar, A, M, ctx2);           /* reduce mod M(s) */
        fmpq_mpoly_divrem(q, Br, B, M, ctx2);
        ok = !fmpq_mpoly_is_zero(Ar, ctx2) && !fmpq_mpoly_is_zero(Br, ctx2) &&
             fg_modular_gcd(G, Ar, Br, M, ctx2, mp, 1, 1, n) &&
             mpoly_gen_to_grpoly(G, ctx2, minpoly, nf, GG);
    }
    fmpq_mpoly_clear(M, ctx2); fmpq_mpoly_clear(Ar, ctx2); fmpq_mpoly_clear(Br, ctx2);
    fmpq_mpoly_clear(G, ctx2); fmpq_mpoly_clear(q, ctx2);
    expr_free(mp);
    return ok;
}

static Expr* absfield_op_core(const Expr* a, const Expr* b, const char* xname,
                              const fmpq_poly_t minpoly, const GenSpec* gs,
                              CoefBuilder cb, const void* cdata, AbsOp op) {
    gr_ctx_t nf;
    gr_ctx_init_nf(nf, minpoly);
    nf_t my_nf;
    nf_init(my_nf, minpoly);

    fmpq_mpoly_ctx_t ctx2;
    fmpq_mpoly_ctx_init(ctx2, 2, ORD_LEX);       /* gen0 = x, gen1 = s */
    fmpq_mpoly_t A, B;
    fmpq_mpoly_init(A, ctx2);
    fmpq_mpoly_init(B, ctx2);
    gr_poly_t GA, GB, GG;
    gr_poly_init(GA, nf);
    gr_poly_init(GB, nf);
    gr_poly_init(GG, nf);

    Expr* out = NULL;
    if (to_mpoly_gen(a, A, ctx2, gs) && to_mpoly_gen(b, B, ctx2, gs) &&
        mpoly_gen_to_grpoly(A, ctx2, minpoly, nf, GA) &&
        mpoly_gen_to_grpoly(B, ctx2, minpoly, nf, GB)) {
        if (op == ABSOP_GCD) {
            int big = gr_poly_length(GA, nf) > 12 && gr_poly_length(GB, nf) > 12;
            if ((big && absfield_modular_gcd(GG, A, B, ctx2, minpoly, nf)) ||
                gr_poly_gcd(GG, GA, GB, nf) == GR_SUCCESS)
                out = grpoly_to_expr(GG, nf, my_nf, xname, cb, cdata);
        } else {  /* ABSOP_DIVEXACT: a / b, only if the remainder vanishes */
            gr_poly_t R;
            gr_poly_init(R, nf);
            if (gr_poly_divrem(GG, R, GA, GB, nf) == GR_SUCCESS &&
                gr_poly_length(R, nf) == 0)
                out = grpoly_to_expr(GG, nf, my_nf, xname, cb, cdata);
            gr_poly_clear(R, nf);
        }
    }

    gr_poly_clear(GA, nf);
    gr_poly_clear(GB, nf);
    gr_poly_clear(GG, nf);
    fmpq_mpoly_clear(A, ctx2);
    fmpq_mpoly_clear(B, ctx2);
    fmpq_mpoly_ctx_clear(ctx2);
    nf_clear(my_nf);
    gr_ctx_clear(nf);
    return out;
}

/* --- Q(sqrt d): single radical generator -------------------------------- */

static int sqrt_atom_image(const Expr* e, const void* data, fmpq_poly_t img) {
    long k;
    if (is_sqrt_int(e, &k) && k == *(const long*)data) {
        fmpq_poly_set_coeff_si(img, 1, 1);   /* img = s */
        return 1;
    }
    return 0;
}

static Expr* numberfield_op(const Expr* a, const Expr* b, AbsOp op) {
    if (!a || !b) return NULL;

    NFDetect st;
    memset(&st, 0, sizeof st);
    nf_detect(a, &st);
    nf_detect(b, &st);
    if (st.other || st.multi_x || st.multi_d) return NULL;
    if (st.d == 0) return NULL;                 /* no radical: rational path's job */
    const char* xname = st.xname ? st.xname : "x";

    fmpq_poly_t minpoly;                         /* y^2 - d */
    fmpq_poly_init(minpoly);
    fmpq_poly_set_coeff_si(minpoly, 2, 1);
    fmpq_poly_set_coeff_si(minpoly, 0, -st.d);

    long d = st.d;
    GenSpec gs = { xname, sqrt_atom_image, &d };
    Expr* sd_args[1] = { expr_new_integer(d) };
    Expr* gen = expr_new_function(expr_new_symbol(SYM_Sqrt), sd_args, 1);

    Expr* out = absfield_op_core(a, b, xname, minpoly, &gs, single_gen_coef, &gen, op);
    expr_free(gen);
    fmpq_poly_clear(minpoly);
    return out;
}

Expr* flint_numberfield_gcd(const Expr* a, const Expr* b) {
    return numberfield_op(a, b, ABSOP_GCD);
}

/* --- Q(zeta_n): single cyclotomic generator ----------------------------- */

static long lcm_l(long a, long b) {
    if (a == 0 || b == 0) return 0;
    long g, x = a, y = b;
    while (y) { g = x % y; x = y; y = g; }
    return (a / x) * b;
}

/* A root of unity Power[-1, Rational[p, q]] -> (p, q); returns 1 on match. */
static int as_root_of_unity(const Expr* e, long* p, long* q) {
    if (e->type != EXPR_FUNCTION) return 0;
    const char* h = fn_head_name(e);
    if (!h || h != SYM_Power || e->data.function.arg_count != 2) return 0;
    const Expr* base = e->data.function.args[0];
    const Expr* exp  = e->data.function.args[1];
    if (!(base->type == EXPR_INTEGER && base->data.integer == -1)) return 0;
    if (exp->type != EXPR_FUNCTION) return 0;
    const char* eh = fn_head_name(exp);
    if (!eh || eh != SYM_Rational || exp->data.function.arg_count != 2) return 0;
    const Expr* en = exp->data.function.args[0];
    const Expr* ed = exp->data.function.args[1];
    if (en->type != EXPR_INTEGER || ed->type != EXPR_INTEGER || ed->data.integer < 2) return 0;
    *p = en->data.integer;
    *q = ed->data.integer;
    return 1;
}

typedef struct { long Q; long N; } CycData;

/* (-1)^(p/q) = zeta_N^{p * (N/(2q))}, with N = 2Q and q | Q. */
static int cyc_atom_image(const Expr* e, const void* data, fmpq_poly_t img) {
    const CycData* cd = (const CycData*)data;
    long p, q;
    if (!as_root_of_unity(e, &p, &q)) return 0;
    long k = (p * (cd->Q / q)) % cd->N;
    if (k < 0) k += cd->N;
    fmpq_poly_set_coeff_si(img, k, 1);   /* img = s^k */
    return 1;
}

typedef struct {
    const char* xname;
    long Q;            /* lcm of root-of-unity denominators; 0 = none           */
    int  multi_x;
    int  other;        /* radical / Complex / unsupported head seen             */
} CycDetect;

static void cyc_detect(const Expr* e, CycDetect* st) {
    if (st->other) return;
    switch (e->type) {
        case EXPR_INTEGER:
        case EXPR_BIGINT:
            return;
        case EXPR_SYMBOL:
            if (!st->xname) st->xname = e->data.symbol.name;
            else if (strcmp(st->xname, e->data.symbol.name) != 0) st->multi_x = 1;
            return;
        case EXPR_FUNCTION: {
            const char* h = fn_head_name(e);
            if (!h) { st->other = 1; return; }
            long k, p, q;
            if (is_sqrt_int(e, &k)) { st->other = 1; return; }  /* radical: tower, not here */
            if (as_root_of_unity(e, &p, &q)) {
                st->Q = st->Q ? lcm_l(st->Q, q) : q;
                return;
            }
            if (h == SYM_Rational) return;
            if (h == SYM_Power) {
                if (e->data.function.arg_count != 2) { st->other = 1; return; }
                const Expr* exp = e->data.function.args[1];
                if (exp->type != EXPR_INTEGER || exp->data.integer < 0) { st->other = 1; return; }
                cyc_detect(e->data.function.args[0], st);
                return;
            }
            if (h == SYM_Plus || h == SYM_Times) {
                for (size_t i = 0; i < e->data.function.arg_count; i++)
                    cyc_detect(e->data.function.args[i], st);
                return;
            }
            st->other = 1;
            return;
        }
        default:
            st->other = 1;
            return;
    }
}

static Expr* cyclotomic_op(const Expr* a, const Expr* b, AbsOp op) {
    if (!a || !b) return NULL;

    CycDetect st;
    memset(&st, 0, sizeof st);
    cyc_detect(a, &st);
    cyc_detect(b, &st);
    if (st.other || st.multi_x) return NULL;
    if (st.Q == 0) return NULL;                  /* no root of unity */
    const char* xname = st.xname ? st.xname : "x";

    long N = 2 * st.Q;                           /* generator zeta_N = (-1)^(1/Q) */
    fmpz_poly_t cy;
    fmpz_poly_init(cy);
    fmpz_poly_cyclotomic(cy, (ulong)N);          /* minimal polynomial Phi_N */
    fmpq_poly_t minpoly;
    fmpq_poly_init(minpoly);
    fmpq_poly_set_fmpz_poly(minpoly, cy);
    fmpz_poly_clear(cy);

    CycData cd = { st.Q, N };
    GenSpec gs = { xname, cyc_atom_image, &cd };
    /* gen = (-1)^(1/Q) = Power[-1, Rational[1, Q]] */
    Expr* rargs[2] = { expr_new_integer(1), expr_new_integer(st.Q) };
    Expr* rat = expr_new_function(expr_new_symbol(SYM_Rational), rargs, 2);
    Expr* pargs[2] = { expr_new_integer(-1), rat };
    Expr* gen = expr_new_function(expr_new_symbol(SYM_Power), pargs, 2);

    Expr* out = absfield_op_core(a, b, xname, minpoly, &gs, single_gen_coef, &gen, op);
    expr_free(gen);
    fmpq_poly_clear(minpoly);
    return out;
}

Expr* flint_cyclotomic_gcd(const Expr* a, const Expr* b) {
    return cyclotomic_op(a, b, ABSOP_GCD);
}

/* --- Q(sqrt d_1, ..., sqrt d_r): radical tower via primitive-element collapse - */

#define TOWER_MAXGEN 4    /* up to a 2^4 = 16-dimensional product basis */

typedef struct {
    const char* xname;
    int  r;                      /* number of distinct square-root generators */
    long d[TOWER_MAXGEN];        /* their (squarefree) radicands              */
    int  multi_x;
    int  other;
} TowerDetect;

static void tower_detect(const Expr* e, TowerDetect* st) {
    if (st->other) return;
    switch (e->type) {
        case EXPR_INTEGER:
        case EXPR_BIGINT:
            return;
        case EXPR_SYMBOL:
            if (!st->xname) st->xname = e->data.symbol.name;
            else if (strcmp(st->xname, e->data.symbol.name) != 0) st->multi_x = 1;
            return;
        case EXPR_FUNCTION: {
            const char* h = fn_head_name(e);
            if (!h) { st->other = 1; return; }
            long k, p, q;
            if (is_sqrt_int(e, &k)) {
                if (is_perfect_square_l(k)) { st->other = 1; return; }
                for (int i = 0; i < st->r; i++) if (st->d[i] == k) return;
                if (st->r >= TOWER_MAXGEN) { st->other = 1; return; }
                st->d[st->r++] = k;
                return;
            }
            if (as_root_of_unity(e, &p, &q)) { st->other = 1; return; }  /* not pure radical */
            if (h == SYM_Rational) return;
            if (h == SYM_Power) {
                if (e->data.function.arg_count != 2) { st->other = 1; return; }
                const Expr* exp = e->data.function.args[1];
                if (exp->type != EXPR_INTEGER || exp->data.integer < 0) { st->other = 1; return; }
                tower_detect(e->data.function.args[0], st);
                return;
            }
            if (h == SYM_Plus || h == SYM_Times) {
                for (size_t i = 0; i < e->data.function.arg_count; i++)
                    tower_detect(e->data.function.args[i], st);
                return;
            }
            st->other = 1;
            return;
        }
        default:
            st->other = 1;
            return;
    }
}

/*
 * Collapse Q(sqrt d_1, ..., sqrt d_r) to a single primitive element theta via
 * fully-rational linear algebra: each generator multiplies by a known matrix in
 * the product (bitmask) basis {prod sqrt(d_i)^{e_i}}, so T = sum c_j (mult-by-
 * sqrt d_j) is multiplication by theta = sum c_j sqrt(d_j). The columns
 * {1, theta, ..., theta^{D-1}} (in product coords) form P; if P is invertible,
 * theta is primitive (degree D = 2^r) and:
 *   - minpoly(theta) is read from theta^D = P (Pinv theta^D);
 *   - sqrt(d_i)'s image in the power basis is Pinv applied to its product-basis
 *     unit vector.
 * Fills `minpoly`, `P` (power->product transform, for readback) and `img[i]`
 * (sqrt d_i as a polynomial in theta). Returns 0 if the radicals are not
 * independent (no primitive theta of full degree found).
 */
static int tower_build(const TowerDetect* det, fmpq_poly_t minpoly,
                       fmpq_mat_t P, fmpq_poly_struct* img) {
    int r = det->r;
    slong D = (slong)1 << r;
    static const long cvecs[5][TOWER_MAXGEN] = {
        {1,2,3,4},{1,3,5,7},{2,5,7,11},{1,4,9,16},{3,7,13,17}
    };

    fmpq_mat_t T, Pinv, vcur, vnext, mcol, unit;
    fmpq_mat_init(T, D, D);
    fmpq_mat_init(Pinv, D, D);
    fmpq_mat_init(vcur, D, 1);
    fmpq_mat_init(vnext, D, 1);
    fmpq_mat_init(mcol, D, 1);
    fmpq_mat_init(unit, D, 1);

    int ok = 0;
    for (int attempt = 0; attempt < 5 && !ok; attempt++) {
        const long* c = cvecs[attempt];
        /* T = multiply-by-theta in the product basis */
        for (slong i = 0; i < D; i++)
            for (slong jj = 0; jj < D; jj++)
                fmpq_zero(fmpq_mat_entry(T, i, jj));
        for (slong e = 0; e < D; e++) {
            for (int j = 0; j < r; j++) {
                slong bit = (slong)1 << j, res;
                long mult;
                if (e & bit) { res = e & ~bit; mult = c[j] * det->d[j]; }  /* sqrt d_j squared */
                else         { res = e |  bit; mult = c[j]; }
                fmpq_t add; fmpq_init(add); fmpq_set_si(add, mult, 1);
                fmpq_add(fmpq_mat_entry(T, res, e), fmpq_mat_entry(T, res, e), add);
                fmpq_clear(add);
            }
        }
        /* P columns: v_0 = "1" (mask 0), v_k = T v_{k-1} */
        for (slong i = 0; i < D; i++) fmpq_zero(fmpq_mat_entry(vcur, i, 0));
        fmpq_set_si(fmpq_mat_entry(vcur, 0, 0), 1, 1);
        for (slong i = 0; i < D; i++) fmpq_set(fmpq_mat_entry(P, i, 0), fmpq_mat_entry(vcur, i, 0));
        for (slong k = 1; k < D; k++) {
            fmpq_mat_mul(vnext, T, vcur);
            for (slong i = 0; i < D; i++) fmpq_set(fmpq_mat_entry(P, i, k), fmpq_mat_entry(vnext, i, 0));
            fmpq_mat_set(vcur, vnext);
        }
        if (!fmpq_mat_inv(Pinv, P)) continue;    /* singular: theta not primitive, retry */
        ok = 1;

        /* minpoly: theta^D = sum m_k theta^k, m = Pinv (T v_{D-1}) */
        fmpq_mat_mul(vnext, T, vcur);
        fmpq_mat_mul(mcol, Pinv, vnext);
        fmpq_poly_zero(minpoly);
        fmpq_poly_set_coeff_si(minpoly, D, 1);
        for (slong k = 0; k < D; k++) {
            fmpq_t neg; fmpq_init(neg);
            fmpq_neg(neg, fmpq_mat_entry(mcol, k, 0));
            fmpq_poly_set_coeff_fmpq(minpoly, k, neg);
            fmpq_clear(neg);
        }
        /* images: sqrt(d_i) = Pinv * (its product-basis unit vector) */
        for (int i = 0; i < r; i++) {
            for (slong t = 0; t < D; t++) fmpq_zero(fmpq_mat_entry(unit, t, 0));
            fmpq_set_si(fmpq_mat_entry(unit, (slong)1 << i, 0), 1, 1);
            fmpq_mat_mul(mcol, Pinv, unit);
            fmpq_poly_zero(&img[i]);
            for (slong k = 0; k < D; k++) {
                fmpq* v = fmpq_mat_entry(mcol, k, 0);
                if (!fmpq_is_zero(v)) fmpq_poly_set_coeff_fmpq(&img[i], k, v);
            }
        }
    }

    fmpq_mat_clear(T);
    fmpq_mat_clear(Pinv);
    fmpq_mat_clear(vcur);
    fmpq_mat_clear(vnext);
    fmpq_mat_clear(mcol);
    fmpq_mat_clear(unit);
    return ok;
}

typedef struct { const TowerDetect* det; const fmpq_poly_struct* img; } TowerGen;

static int tower_atom_image(const Expr* e, const void* data, fmpq_poly_t img) {
    const TowerGen* tg = (const TowerGen*)data;
    long k;
    if (!is_sqrt_int(e, &k)) return 0;
    for (int i = 0; i < tg->det->r; i++)
        if (tg->det->d[i] == k) { fmpq_poly_set(img, &tg->img[i]); return 1; }
    return 0;
}

/* The product-basis element for `mask`: product of Sqrt[d_i] over set bits. */
static Expr* tower_basis_expr(slong mask, const TowerDetect* det) {
    Expr* factors[TOWER_MAXGEN];
    size_t nf = 0;
    for (int i = 0; i < det->r; i++) {
        if (!(mask & ((slong)1 << i))) continue;
        Expr* sd[1] = { expr_new_integer(det->d[i]) };
        factors[nf++] = expr_new_function(expr_new_symbol(SYM_Sqrt), sd, 1);
    }
    if (nf == 1) return factors[0];
    return expr_new_function(expr_new_symbol(SYM_Times), factors, nf);
}

typedef struct { const TowerDetect* det; const fmpq_mat_struct* P; } TowerRD;

/* Tower readback: power-basis coords fp -> product coords (P fp) -> Expr. */
static Expr* tower_coef(const fmpq_poly_t fp, const void* cdata) {
    const TowerRD* rd = (const TowerRD*)cdata;
    slong D = (slong)1 << rd->det->r;

    fmpq_mat_t w, pc;
    fmpq_mat_init(w, D, 1);
    fmpq_mat_init(pc, D, 1);
    fmpq_t cj;
    fmpq_init(cj);
    for (slong k = 0; k < D; k++) {
        fmpq_poly_get_coeff_fmpq(cj, fp, k);
        fmpq_set(fmpq_mat_entry(w, k, 0), cj);
    }
    fmpq_mat_mul(pc, rd->P, w);

    Expr** parts = malloc(sizeof(Expr*) * (size_t)D);
    size_t np = 0;
    for (slong mask = 0; mask < D; mask++) {
        fmpq* v = fmpq_mat_entry(pc, mask, 0);
        if (fmpq_is_zero(v)) continue;
        if (mask == 0) {
            parts[np++] = expr_from_fmpq_local(v);
        } else {
            Expr* basis = tower_basis_expr(mask, rd->det);
            if (fmpq_is_one(v)) {
                parts[np++] = basis;
            } else {
                Expr* ta[2] = { expr_from_fmpq_local(v), basis };
                parts[np++] = expr_new_function(expr_new_symbol(SYM_Times), ta, 2);
            }
        }
    }

    fmpq_clear(cj);
    fmpq_mat_clear(w);
    fmpq_mat_clear(pc);

    Expr* r;
    if (np == 0)      r = expr_new_integer(0);
    else if (np == 1) r = parts[0];
    else              r = expr_new_function(expr_new_symbol(SYM_Plus), parts, np);
    free(parts);
    return r;
}

/* minpoly (a rational polynomial) irreducible over Q? */
static int tower_minpoly_irreducible(const fmpq_poly_t minpoly) {
    if (fmpq_poly_degree(minpoly) < 1) return 0;
    fmpz_poly_t z; fmpz_poly_init(z);
    fmpq_poly_get_numerator(z, minpoly);
    fmpz_poly_factor_t f; fmpz_poly_factor_init(f);
    fmpz_poly_factor(f, z);
    int irr = (f->num == 1 && f->exp[0] == 1 && fmpz_poly_degree(f->p + 0) == fmpz_poly_degree(z));
    fmpz_poly_factor_clear(f);
    fmpz_poly_clear(z);
    return irr;
}

static Expr* tower_op(const Expr* a, const Expr* b, AbsOp op) {
    if (!a || !b) return NULL;

    TowerDetect det;
    memset(&det, 0, sizeof det);
    tower_detect(a, &det);
    tower_detect(b, &det);
    if (det.other || det.multi_x) return NULL;
    if (det.r < 2) return NULL;                  /* 0/1 radical: other paths */
    const char* xname = det.xname ? det.xname : "x";

    slong D = (slong)1 << det.r;
    fmpq_poly_t minpoly;
    fmpq_poly_init(minpoly);
    fmpq_mat_t P;
    fmpq_mat_init(P, D, D);
    fmpq_poly_struct img[TOWER_MAXGEN];
    for (int i = 0; i < det.r; i++) fmpq_poly_init(&img[i]);

    Expr* out = NULL;
    /* The tower is a FIELD of degree 2^r only when the r radicals are
     * independent.  Dependent ones -- Sqrt[2], Sqrt[3], Sqrt[6], which Expand
     * of (Sqrt[2] + Sqrt[3])^2 produces -- give a reducible "minimal
     * polynomial", a ring with zero divisors, and a wrong gcd (1 where the
     * inputs share a quadratic factor).  So the minimal polynomial must be
     * irreducible; otherwise the tower declines and the certified field engine
     * (flint_field_gcd, which relates dependent atoms) takes the input. */
    if (tower_build(&det, minpoly, P, img) && tower_minpoly_irreducible(minpoly)) {
        TowerGen tg = { &det, img };
        GenSpec gs = { xname, tower_atom_image, &tg };
        TowerRD rd = { &det, P };
        out = absfield_op_core(a, b, xname, minpoly, &gs, tower_coef, &rd, op);
    }

    for (int i = 0; i < det.r; i++) fmpq_poly_clear(&img[i]);
    fmpq_mat_clear(P);
    fmpq_poly_clear(minpoly);
    return out;
}

Expr* flint_tower_gcd(const Expr* a, const Expr* b) {
    return tower_op(a, b, ABSOP_GCD);
}

/* ================================================================== */
/*  M3: parametric single radical  Q(t_1..t_p)(sqrt k), k a SYMBOL      */
/* ================================================================== */
/*
 * The Goursat blocker ring is Q(a, b, k)(sqrt k)[x]: parameters a, b, k and a
 * single radical generator sqrt(k) whose radicand k is itself a parameter.
 * Because sqrt(k) is transcendental over Q(a, b) with k = (sqrt k)^2, this
 * field is *isomorphic to the rational function field* Q(a, b, sqrt k) — there
 * is no genuine algebraic relation to reduce modulo. So GCD/division over it
 * collapses to ORDINARY multivariate GCD over Q after the substitution
 *
 *     sqrt(k) -> S,   k -> S^2
 *
 * (S a fresh transcendental), handled directly by fmpq_mpoly_gcd. The readback
 * S -> sqrt(k) then lets S^2 fold back to k under evaluation. This is the whole
 * `p >= 1, r = 1, deg = 2` regime — no fq_nmod residue fields, no CRT, no outer
 * loop are needed here (those are for constant-coefficient minimal polynomials
 * that define a genuine GF(p^d), a later milestone). It is fully rigorous:
 * fmpq_mpoly_gcd is exact and the substitution is a field isomorphism.
 */

/* Parse `e` as an integer or Rational[p,q]; returns 1 and writes p,q (q>0). */
static int ps_as_ratio(const Expr* e, long* p, long* q) {
    if (e->type == EXPR_INTEGER) { *p = (long)e->data.integer; *q = 1; return 1; }
    if (e->type == EXPR_FUNCTION) {
        const char* h = fn_head_name(e);
        if (h && h == SYM_Rational && e->data.function.arg_count == 2) {
            const Expr* n = e->data.function.args[0];
            const Expr* d = e->data.function.args[1];
            if (n->type == EXPR_INTEGER && d->type == EXPR_INTEGER && d->data.integer > 0) {
                *p = (long)n->data.integer; *q = (long)d->data.integer; return 1;
            }
        }
    }
    return 0;
}

typedef struct {
    const char* kname;   /* the single symbolic radicand (NULL until seen) */
    int has_sqrt;        /* at least one Sqrt[k] occurred                  */
    int bad;             /* out-of-scope construct                         */
    int allow_neg_pow;   /* accept Power[..,-n] (rational-function coeffs) */
} PSDetect;

/* Recognise Q[params, x, Sqrt[k]] with a single symbolic radicand k, all of
 * whose powers are integer or half-integer. Any other radical (Sqrt[int],
 * Sqrt[other symbol], cube root, root of unity), negative power, or unknown
 * head disqualifies (bad = 1). */
static void ps_detect(const Expr* e, PSDetect* st) {
    if (st->bad) return;
    switch (e->type) {
        case EXPR_INTEGER:
        case EXPR_BIGINT:
        case EXPR_SYMBOL:
            return;
        case EXPR_FUNCTION: {
            const char* h = fn_head_name(e);
            if (!h) { st->bad = 1; return; }
            if (h == SYM_Rational) return;
            if (h == SYM_Power) {
                if (e->data.function.arg_count != 2) { st->bad = 1; return; }
                const Expr* base = e->data.function.args[0];
                const Expr* exp  = e->data.function.args[1];
                long p, q;
                if (!ps_as_ratio(exp, &p, &q)) { st->bad = 1; return; }
                if (q == 1) {
                    if (p < 0 && !st->allow_neg_pow) { st->bad = 1; return; }  /* denominator: not a polynomial */
                    ps_detect(base, st);
                    return;
                }
                /* Fractional power: only sqrt of the single symbolic radicand. */
                if (q != 2) { st->bad = 1; return; }
                if (base->type != EXPR_SYMBOL) { st->bad = 1; return; }
                if (!st->kname) st->kname = base->data.symbol.name;
                else if (strcmp(st->kname, base->data.symbol.name) != 0) { st->bad = 1; return; }
                st->has_sqrt = 1;
                return;
            }
            if (h == SYM_Plus || h == SYM_Times) {
                for (size_t i = 0; i < e->data.function.arg_count; i++)
                    ps_detect(e->data.function.args[i], st);
                return;
            }
            st->bad = 1;
            return;
        }
        default:
            st->bad = 1;
            return;
    }
}

/* Substitute the radical away: bare k -> S^2, Power[k, p/2] -> S^p,
 * Power[k, m] (integer m>=0) -> S^(2m).  S is the symbol k itself: no bare k
 * survives the substitution, so the name is free, and S then takes k's place
 * in the canonical variable order (which decides factor signs: Factor[u^2 -
 * 2 Sqrt[k] u + k] is (Sqrt[k] - u)^2).  Returns a fresh tree. */
static Expr* ps_subst_in(const Expr* e, const char* kname) {
    switch (e->type) {
        case EXPR_INTEGER:
        case EXPR_BIGINT:
            return expr_copy((Expr*)e);
        case EXPR_SYMBOL:
            if (strcmp(e->data.symbol.name, kname) == 0) {
                Expr* pa[2] = { expr_new_symbol(kname), expr_new_integer(2) };
                return expr_new_function(expr_new_symbol(SYM_Power), pa, 2);
            }
            return expr_copy((Expr*)e);
        case EXPR_FUNCTION: {
            const char* h = fn_head_name(e);
            if (h && h == SYM_Power && e->data.function.arg_count == 2 &&
                e->data.function.args[0]->type == EXPR_SYMBOL &&
                strcmp(e->data.function.args[0]->data.symbol.name, kname) == 0) {
                long p, q;
                if (ps_as_ratio(e->data.function.args[1], &p, &q)) {
                    long s_exp = (q == 1) ? 2 * p : p;   /* k^m -> S^(2m); k^(p/2) -> S^p */
                    if (s_exp == 1) return expr_new_symbol(kname);
                    Expr* pa[2] = { expr_new_symbol(kname), expr_new_integer(s_exp) };
                    return expr_new_function(expr_new_symbol(SYM_Power), pa, 2);
                }
            }
            size_t n = e->data.function.arg_count;
            Expr** args = malloc(sizeof(Expr*) * (n ? n : 1));
            for (size_t i = 0; i < n; i++)
                args[i] = ps_subst_in(e->data.function.args[i], kname);
            Expr* head = ps_subst_in(e->data.function.head, kname);
            Expr* r = expr_new_function(head, args, n);
            free(args);
            return r;
        }
        default:
            return expr_copy((Expr*)e);
    }
}

/* Readback: replace S (named k) by Sqrt[k] = Power[k, 1/2]. The caller
 * evaluates the result, folding S^2 -> k, S^3 -> k Sqrt[k], etc. */
static Expr* ps_subst_out(const Expr* e, const char* kname) {
    switch (e->type) {
        case EXPR_INTEGER:
        case EXPR_BIGINT:
            return expr_copy((Expr*)e);
        case EXPR_SYMBOL:
            if (strcmp(e->data.symbol.name, kname) == 0) {
                Expr* ra[2] = { expr_new_integer(1), expr_new_integer(2) };
                Expr* half = expr_new_function(expr_new_symbol(SYM_Rational), ra, 2);
                Expr* pa[2] = { expr_new_symbol(kname), half };
                return expr_new_function(expr_new_symbol(SYM_Power), pa, 2);
            }
            return expr_copy((Expr*)e);
        case EXPR_FUNCTION: {
            size_t n = e->data.function.arg_count;
            Expr** args = malloc(sizeof(Expr*) * (n ? n : 1));
            for (size_t i = 0; i < n; i++)
                args[i] = ps_subst_out(e->data.function.args[i], kname);
            Expr* head = ps_subst_out(e->data.function.head, kname);
            Expr* r = expr_new_function(head, args, n);
            free(args);
            return r;
        }
        default:
            return expr_copy((Expr*)e);
    }
}

/* GCD (or exact division) over Q(t_1..t_p)(sqrt k) via the k = S^2 collapse. */
static Expr* parametric_sqrt_op(const Expr* a, const Expr* b, AbsOp op) {
    if (!a || !b) return NULL;
    PSDetect st;
    memset(&st, 0, sizeof st);
    ps_detect(a, &st);
    ps_detect(b, &st);
    if (st.bad || !st.has_sqrt || !st.kname) return NULL;

    Expr* a2 = ps_subst_in(a, st.kname);
    Expr* b2 = ps_subst_in(b, st.kname);

    Expr* g = NULL;
    if (a2 && b2) {
        if (op == ABSOP_GCD)
            g = flint_multivariate_gcd(a2, b2);
        else  /* ABSOP_DIVEXACT: exact quotient a/b over Q[params, S, x] */
            g = flint_multivariate_divexact(a2, b2);
    }
    expr_free(a2);
    expr_free(b2);
    if (!g) return NULL;

    Expr* out = ps_subst_out(g, st.kname);
    expr_free(g);
    return eval_and_free(out);   /* fold S^2 -> k and canonicalise */
}

Expr* flint_parametric_sqrt_gcd(const Expr* a, const Expr* b) {
    return parametric_sqrt_op(a, b, ABSOP_GCD);
}

/* Multivariate resultant Res_var(a, b) over Q[x_1..x_n] (all other variables
 * treated as coefficients). NULL when out of scope or `var` is absent. */
static Expr* flint_multivariate_resultant(const Expr* a, const Expr* b,
                                          const char* varname) {
    if (!a || !b || !varname) return NULL;

    VarSet vs;
    memset(&vs, 0, sizeof vs);
    if (!collect_vars(a, &vs) || !collect_vars(b, &vs)) { varset_free(&vs); return NULL; }
    if (vs.count == 0 || var_index(&vs, varname) < 0) { varset_free(&vs); return NULL; }
    qsort(vs.names, vs.count, sizeof(char*), cmp_str);
    slong vi = (slong)var_index(&vs, varname);

    const fmpq_mpoly_ctx_struct* ctx;
    ctx = bridge_ctx_lex((slong)vs.count);
    fmpq_mpoly_t A, B, R;
    fmpq_mpoly_init(A, ctx);
    fmpq_mpoly_init(B, ctx);
    fmpq_mpoly_init(R, ctx);

    Expr* out = NULL;
    if (to_mpoly(a, A, ctx, &vs) && to_mpoly(b, B, ctx, &vs)) {
        if (fmpq_mpoly_resultant(R, A, B, vi, ctx))
            out = mpoly_to_expr(R, ctx, &vs);
    }

    fmpq_mpoly_clear(A, ctx);
    fmpq_mpoly_clear(B, ctx);
    fmpq_mpoly_clear(R, ctx);
    /* ctx is a cached shared context: not cleared */
    varset_free(&vs);
    return out;
}

/*
 * Res_var(a, b) over the parametric radical field Q(t..)(sqrt k). Same collapse
 * as the GCD: sqrt(k) -> S, k -> S^2 makes a, b ordinary polynomials over Q, so
 * FLINT's fmpq_mpoly_resultant computes the (multivariate) resultant fast; then
 * read S back to sqrt(k). This is what makes Rothstein-Trager's
 * Res_x(A - t D', D) over Q(a,b,k)(sqrt k) tractable — the classical symbolic
 * subresultant PRS blows up on the parametric radical coefficients.
 */
Expr* flint_parametric_sqrt_resultant(const Expr* a, const Expr* b,
                                      const Expr* var) {
    if (!a || !b || !var || var->type != EXPR_SYMBOL) return NULL;
    PSDetect st;
    memset(&st, 0, sizeof st);
    ps_detect(a, &st);
    ps_detect(b, &st);
    if (st.bad || !st.has_sqrt || !st.kname) return NULL;
    if (strcmp(var->data.symbol.name, st.kname) == 0) return NULL;  /* var == radicand */

    Expr* a2 = ps_subst_in(a, st.kname);
    Expr* b2 = ps_subst_in(b, st.kname);
    Expr* r = NULL;
    if (a2 && b2) r = flint_multivariate_resultant(a2, b2, var->data.symbol.name);
    expr_free(a2);
    expr_free(b2);
    if (!r) return NULL;

    Expr* out = ps_subst_out(r, st.kname);
    expr_free(r);
    return eval_and_free(out);
}

/* Multivariate factorisation over Q[x_1..x_n]. Renders the result as an
 * (unevaluated) Times[ constant, base_1^exp_1, ... ] Expr the caller owns.
 * Returns NULL out of scope. `squarefree` selects squarefree factorisation
 * (group by multiplicity, no irreducible split) instead of full factoring. */
static Expr* flint_multivariate_factor_impl(const Expr* p, int squarefree) {
    if (!p) return NULL;

    VarSet vs;
    memset(&vs, 0, sizeof vs);
    if (!collect_vars(p, &vs)) { varset_free(&vs); return NULL; }
    if (vs.count == 0) { varset_free(&vs); return NULL; }
    qsort(vs.names, vs.count, sizeof(char*), cmp_sym_canonical);

    /* Variables in canonical order (a < A < aa < b < x < X < x1), the first
     * one most significant, under ORD_LEX: term 0 of each factor is then its
     * lexicographic leading term, whose coefficient is made positive below.
     * Factor[X^2 - a^2] is -((a - X) (a + X)) by this rule. */
    fmpq_mpoly_ctx_t ctx;
    fmpq_mpoly_ctx_init(ctx, (slong)vs.count, ORD_LEX);
    fmpq_mpoly_t P;
    fmpq_mpoly_init(P, ctx);
    fmpq_mpoly_factor_t fac;
    fmpq_mpoly_factor_init(fac, ctx);

    Expr* out = NULL;
    int ok = to_mpoly(p, P, ctx, &vs) &&
             (squarefree ? fmpq_mpoly_factor_squarefree(fac, P, ctx)
                         : fmpq_mpoly_factor(fac, P, ctx));
    if (ok) {
        slong nf = fmpq_mpoly_factor_length(fac, ctx);
        fmpq_t c; fmpq_init(c);
        fmpq_mpoly_factor_get_constant_fmpq(c, fac, ctx);

        /* Slot 0 is reserved for the (possibly sign-adjusted) content, which
         * is filled in after the factor loop so that sign flips can be folded
         * into it.  Polynomial factors occupy slots 1.. */
        size_t nterms = (size_t)nf + 1;
        Expr** factors = malloc(sizeof(Expr*) * nterms);
        factors[0] = NULL;
        size_t nt = 1;

        int sign_flip = 0;      /* parity of factor-sign flips, folded into c */
        fmpq_t lc; fmpq_init(lc);
        fmpq_mpoly_t base; fmpq_mpoly_init(base, ctx);
        for (slong i = 0; i < nf; i++) {
            fmpq_mpoly_factor_get_base(base, fac, i, ctx);
            slong e = fmpq_mpoly_factor_get_exp_si(fac, i, ctx);
            /* Normalise the factor to a positive leading coefficient (the
             * lexicographic leading term), folding the discarded -1 into the
             * content (via (-1)^e) so the product is unchanged. */
            if (fmpq_mpoly_length(base, ctx) > 0) {
                fmpq_mpoly_get_term_coeff_fmpq(lc, base, 0, ctx);
                if (fmpq_sgn(lc) < 0) {
                    fmpq_mpoly_neg(base, base, ctx);
                    if (e & 1) sign_flip ^= 1;
                }
            }
            Expr* be = mpoly_to_expr(base, ctx, &vs);
            if (!be) continue;
            if (e == 1) {
                factors[nt++] = be;
            } else {
                Expr* pa[2] = { be, expr_new_integer((int64_t)e) };
                factors[nt++] = expr_new_function(expr_new_symbol(SYM_Power), pa, 2);
            }
        }
        fmpq_mpoly_clear(base, ctx);
        fmpq_clear(lc);

        if (sign_flip) fmpq_neg(c, c);
        if (!fmpq_is_one(c)) factors[0] = expr_from_fmpq_local(c);
        fmpq_clear(c);

        size_t start = factors[0] ? 0 : 1;   /* skip empty content slot */
        size_t count = nt - start;
        if (count == 0)      out = expr_new_integer(1);
        else if (count == 1) out = factors[start];
        else                 out = expr_new_function(expr_new_symbol(SYM_Times),
                                                      factors + start, count);
        free(factors);
    }

    fmpq_mpoly_factor_clear(fac, ctx);
    fmpq_mpoly_clear(P, ctx);
    fmpq_mpoly_ctx_clear(ctx);
    varset_free(&vs);
    return out;
}

/*
 * Factor (or squarefree-factor) a polynomial over the parametric radical field
 * Q(t..)(sqrt k), k a free symbol, via the sqrt(k) -> S, k -> S^2 collapse: the
 * field is the rational function field Q(t.., sqrt k), so factoring reduces to
 * ORDINARY multivariate factoring over Q (fmpq_mpoly_factor) — which FLINT does,
 * unlike the constant-radicand number-field case (gr_poly_factor is GR_UNABLE).
 * Returns NULL when there is no symbolic radical or for out-of-scope input.
 */
static Expr* parametric_sqrt_factor(const Expr* p, int squarefree) {
    if (!p) return NULL;
    PSDetect st;
    memset(&st, 0, sizeof st);
    ps_detect(p, &st);
    if (st.bad || !st.has_sqrt || !st.kname) return NULL;

    Expr* p2 = ps_subst_in(p, st.kname);
    if (!p2) return NULL;
    Expr* f = flint_multivariate_factor_impl(p2, squarefree);
    expr_free(p2);
    if (!f) return NULL;

    Expr* out = ps_subst_out(f, st.kname);
    expr_free(f);
    return eval_and_free(out);
}

Expr* flint_parametric_sqrt_factor(const Expr* p) {
    return parametric_sqrt_factor(p, 0);
}

Expr* flint_parametric_sqrt_factor_squarefree(const Expr* p) {
    return parametric_sqrt_factor(p, 1);
}

/* ================================================================== */
/*  Univariate polynomials over the rational function field Q(vars),   */
/*  via gr_poly over fmpz_mpoly_q. Used for xgcd/gcd/divrem over        */
/*  Q(params)(sqrt k)[x] (the parametric radical field, sqrt k -> S).   */
/* ================================================================== */

/* Collect EVERY symbol occurring in `e` (unlike collect_vars this does not
 * validate polynomial-ness — coefficients may be rational functions). */
static void collect_all_symbols(const Expr* e, VarSet* vs) {
    if (!e) return;
    if (e->type == EXPR_SYMBOL) { varset_add(vs, e->data.symbol.name); return; }
    if (e->type == EXPR_FUNCTION)
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            collect_all_symbols(e->data.function.args[i], vs);
}

/* Expr (a rational function in the field variables `fvars`, i.e. the input
 * already had sqrt(k) -> S applied) -> fmpz_mpoly_q. Handles +,-(via Times),
 * *, /, integer powers (positive and negative). Returns 1 on success. */
static int expr_to_mpolyq(const Expr* e, fmpz_mpoly_q_t out,
                          const fmpz_mpoly_ctx_t mctx, const VarSet* fvars) {
    switch (e->type) {
        case EXPR_INTEGER:
            fmpz_mpoly_q_set_si(out, e->data.integer, mctx);
            return 1;
        case EXPR_BIGINT: {
            fmpz_t z; fmpz_init(z);
            fmpz_set_mpz(z, e->data.bigint);
            fmpz_mpoly_q_set_fmpz(out, z, mctx);
            fmpz_clear(z);
            return 1;
        }
        case EXPR_SYMBOL: {
            int idx = var_index(fvars, e->data.symbol.name);
            if (idx < 0) return 0;
            fmpz_mpoly_q_gen(out, (slong)idx, mctx);
            return 1;
        }
        case EXPR_FUNCTION: {
            const char* h = fn_head_name(e);
            if (!h) return 0;
            size_t n = e->data.function.arg_count;
            if (h == SYM_Rational) {
                if (n != 2) return 0;
                fmpq_t c; fmpq_init(c);
                if (!fmpz_from_int_expr(fmpq_numref(c), e->data.function.args[0]) ||
                    !fmpz_from_int_expr(fmpq_denref(c), e->data.function.args[1])) {
                    fmpq_clear(c); return 0;
                }
                fmpq_canonicalise(c);
                fmpz_mpoly_q_set_fmpq(out, c, mctx);
                fmpq_clear(c);
                return 1;
            }
            if (h == SYM_Plus) {
                fmpz_mpoly_q_zero(out, mctx);
                fmpz_mpoly_q_t t; fmpz_mpoly_q_init(t, mctx);
                int ok = 1;
                for (size_t i = 0; i < n && ok; i++) {
                    ok = expr_to_mpolyq(e->data.function.args[i], t, mctx, fvars);
                    if (ok) fmpz_mpoly_q_add(out, out, t, mctx);
                }
                fmpz_mpoly_q_clear(t, mctx);
                return ok;
            }
            if (h == SYM_Times) {
                fmpz_mpoly_q_one(out, mctx);
                fmpz_mpoly_q_t t; fmpz_mpoly_q_init(t, mctx);
                int ok = 1;
                for (size_t i = 0; i < n && ok; i++) {
                    ok = expr_to_mpolyq(e->data.function.args[i], t, mctx, fvars);
                    if (ok) fmpz_mpoly_q_mul(out, out, t, mctx);
                }
                fmpz_mpoly_q_clear(t, mctx);
                return ok;
            }
            if (h == SYM_Power) {
                if (n != 2) return 0;
                const Expr* base = e->data.function.args[0];
                const Expr* exp  = e->data.function.args[1];
                if (exp->type != EXPR_INTEGER) return 0;
                int64_t m = exp->data.integer;
                fmpz_mpoly_q_t bq; fmpz_mpoly_q_init(bq, mctx);
                int ok = expr_to_mpolyq(base, bq, mctx, fvars);
                if (ok) {
                    /* num^|m| / den^|m| by FLINT's repeated squaring (a
                     * reduced fraction stays reduced).  The former loop of |m|
                     * multiplications hung on a radical relation g^q - x of a
                     * large q: Together[x^(1 + 2^-40)], and every inexact
                     * exponent at WorkingPrecision (1.515`60 = p/2^52). */
                    ulong am = m < 0 ? (ulong)0 - (ulong)m : (ulong)m;
                    if (!bridge_zpow(fmpz_mpoly_q_numref(out),
                                     fmpz_mpoly_q_numref(bq), am, mctx)
                        || !bridge_zpow(fmpz_mpoly_q_denref(out),
                                        fmpz_mpoly_q_denref(bq), am, mctx)) {
                        fmpz_mpoly_q_clear(bq, mctx);
                        return 0;
                    }
                    /* base^(negative) with base == 0 is a division by zero:
                     * fmpz_mpoly_q_inv hard-ABORTS FLINT on a zero operand
                     * (SIGABRT), so decline here and let the caller fall back
                     * rather than take down the process (Kamke nonlinear
                     * 3rd-order case (1+y'^2)y''' == (a+3y')y''^2). */
                    if (m < 0) {
                        if (fmpz_mpoly_is_zero(fmpz_mpoly_q_numref(out), mctx)) {
                            fmpz_mpoly_q_clear(bq, mctx);
                            return 0;
                        }
                        fmpz_mpoly_q_inv(out, out, mctx);
                    }
                }
                fmpz_mpoly_q_clear(bq, mctx);
                return ok;
            }
            return 0;
        }
        default:
            return 0;
    }
}

/* fmpz_mpoly -> Expr (integer coefficients; variable names from `vs`). */
static Expr* fmpz_mpoly_to_expr(const fmpz_mpoly_t P, const fmpz_mpoly_ctx_t ctx,
                                const VarSet* vs) {
    slong len = fmpz_mpoly_length(P, ctx);
    if (len == 0) return expr_new_integer(0);
    slong nv = (slong)vs->count;
    ulong* exps = malloc(sizeof(ulong) * (size_t)(nv > 0 ? nv : 1));
    Expr** terms = malloc(sizeof(Expr*) * (size_t)len);
    fmpz_t c; fmpz_init(c);
    mpz_t z; mpz_init(z);
    for (slong i = 0; i < len; i++) {
        fmpz_mpoly_get_term_coeff_fmpz(c, P, i, ctx);
        fmpz_mpoly_get_term_exp_ui(exps, P, i, ctx);
        fmpz_get_mpz(z, c);
        Expr** factors = malloc(sizeof(Expr*) * (size_t)(nv + 1));
        size_t nf = 0;
        factors[nf++] = expr_from_mpz_local(z);
        for (slong v = 0; v < nv; v++) {
            if (exps[v] == 0) continue;
            Expr* var = expr_new_symbol(vs->names[v]);
            if (exps[v] == 1) factors[nf++] = var;
            else {
                Expr* pa[2] = { var, expr_new_integer((int64_t)exps[v]) };
                factors[nf++] = expr_new_function(expr_new_symbol(SYM_Power), pa, 2);
            }
        }
        terms[i] = (nf == 1) ? factors[0]
                             : expr_new_function(expr_new_symbol(SYM_Times), factors, nf);
        free(factors);
    }
    mpz_clear(z);
    fmpz_clear(c);
    free(exps);
    Expr* r = (len == 1) ? terms[0]
                         : expr_new_function(expr_new_symbol(SYM_Plus), terms, (size_t)len);
    free(terms);
    return r;
}

/* ================================================================== */
/*  TowerCRE: persistent multivariate-Q rational-function handles.      */
/*                                                                      */
/*  A session holds an fmpz_mpoly_ctx over a fixed list of generators   */
/*  (the tower variables x, transcendentals, ...) and an arena of        */
/*  fmpz_mpoly_q values addressed by integer handles.  Arithmetic        */
/*  (add/sub/mul/div/deriv) stays in native num/den form across a whole  */
/*  chain of operations -- Expr is crossed only once in (from_expr) and  */
/*  once out (to_expr) -- so the ParallelMixedTower tower/residue        */
/*  substrate no longer round-trips every coefficient op through the     */
/*  generic evaluator (the A28 Orderless-sort and A1/A2/A3 evaluator-    */
/*  churn cost, Charlwood native-CRE build M1: K = Q).  Every value is   */
/*  kept canonical (lowest terms, positive denominator) by              */
/*  fmpz_mpoly_q's own canonicalisation.  The whole arena is freed at    */
/*  once (tcre_free); individual handles are never released, matching    */
/*  the per-integration lifetime of the tower.                          */
/* ================================================================== */

struct TowerCRE {
    fmpz_mpoly_ctx_t ctx;         /* over `gens`, ORD_LEX; var i == gens.names[i] */
    VarSet gens;
    fmpz_mpoly_q_struct* vals;    /* the handle arena (handle == index) */
    int count;
    int cap;
    int ok;                       /* 0 if a decline was recorded (informational) */
};

/* Grow the arena by one initialised (zero) value; return its handle or -1. */
static int tcre_slot(TowerCRE* t) {
    if (t->count == t->cap) {
        int nc = t->cap ? t->cap * 2 : 16;
        fmpz_mpoly_q_struct* nv = realloc(t->vals, (size_t)nc * sizeof *nv);
        if (!nv) return -1;       /* the FLINT alloc guard aborts before this in practice */
        t->vals = nv; t->cap = nc;
    }
    fmpz_mpoly_q_init(&t->vals[t->count], t->ctx);   /* moving the struct on a later
        realloc is safe: fmpz_mpoly_q_struct is trivially relocatable (its internal
        coeff/exp arrays live in separate heap blocks the move does not disturb). */
    return t->count++;
}

TowerCRE* tcre_new(const char* const* gens, int ngens) {
    if (ngens < 0) return NULL;
    TowerCRE* t = calloc(1, sizeof *t);
    if (!t) return NULL;
    for (int i = 0; i < ngens; i++)
        if (!varset_add(&t->gens, gens[i])) { varset_free(&t->gens); free(t); return NULL; }
    fmpz_mpoly_ctx_init(t->ctx, (slong)t->gens.count, ORD_LEX);
    t->ok = 1;
    return t;
}

void tcre_free(TowerCRE* t) {
    if (!t) return;
    for (int i = 0; i < t->count; i++) fmpz_mpoly_q_clear(&t->vals[i], t->ctx);
    free(t->vals);
    fmpz_mpoly_ctx_clear(t->ctx);
    varset_free(&t->gens);
    free(t);
}

/* Expr (a rational function in the generators over Q) -> handle, or -1 on a
 * decline (a head/atom outside the {rational, gens, +, *, /, integer power}
 * grammar of expr_to_mpolyq).  On decline the (zero) slot is left allocated and
 * reclaimed by tcre_free. */
int tcre_from_expr(TowerCRE* t, const Expr* e) {
    if (!t || !e) return -1;
    int h = tcre_slot(t);
    if (h < 0) return -1;
    if (!expr_to_mpolyq(e, &t->vals[h], t->ctx, &t->gens)) { t->ok = 0; return -1; }
    return h;
}

/* handle -> Expr (num, or num * den^-1 for a non-trivial denominator).  The
 * result is a raw (unevaluated) tree, as the other bridge readbacks are. */
Expr* tcre_to_expr(TowerCRE* t, int h) {
    if (!t || h < 0 || h >= t->count) return NULL;
    fmpz_mpoly_q_struct* q = &t->vals[h];
    Expr* num = fmpz_mpoly_to_expr(fmpz_mpoly_q_numref(q), t->ctx, &t->gens);
    if (fmpz_mpoly_is_one(fmpz_mpoly_q_denref(q), t->ctx)) return num;
    Expr* den = fmpz_mpoly_to_expr(fmpz_mpoly_q_denref(q), t->ctx, &t->gens);
    Expr* deninv = expr_new_function(expr_new_symbol(SYM_Power),
        (Expr*[]){ den, expr_new_integer(-1) }, 2);
    return expr_new_function(expr_new_symbol(SYM_Times),
        (Expr*[]){ num, deninv }, 2);
}

/* Binary ring ops.  Each allocates a fresh result slot (distinct from a, b) and
 * indexes the arena AFTER the slot grab (a realloc may have moved it). */
int tcre_add(TowerCRE* t, int a, int b) {
    if (!t || a < 0 || a >= t->count || b < 0 || b >= t->count) return -1;
    int h = tcre_slot(t); if (h < 0) return -1;
    fmpz_mpoly_q_add(&t->vals[h], &t->vals[a], &t->vals[b], t->ctx);
    return h;
}
int tcre_sub(TowerCRE* t, int a, int b) {
    if (!t || a < 0 || a >= t->count || b < 0 || b >= t->count) return -1;
    int h = tcre_slot(t); if (h < 0) return -1;
    fmpz_mpoly_q_sub(&t->vals[h], &t->vals[a], &t->vals[b], t->ctx);
    return h;
}
int tcre_mul(TowerCRE* t, int a, int b) {
    if (!t || a < 0 || a >= t->count || b < 0 || b >= t->count) return -1;
    int h = tcre_slot(t); if (h < 0) return -1;
    fmpz_mpoly_q_mul(&t->vals[h], &t->vals[a], &t->vals[b], t->ctx);
    return h;
}
/* a / b, or -1 on a zero divisor (fmpz_mpoly_q_div hard-aborts on den 0). */
int tcre_div(TowerCRE* t, int a, int b) {
    if (!t || a < 0 || a >= t->count || b < 0 || b >= t->count) return -1;
    if (fmpz_mpoly_q_is_zero(&t->vals[b], t->ctx)) return -1;
    int h = tcre_slot(t); if (h < 0) return -1;
    fmpz_mpoly_q_div(&t->vals[h], &t->vals[a], &t->vals[b], t->ctx);
    return h;
}

/* d/d(varname) of handle a.  A variable not among the generators yields 0 (the
 * function does not depend on it).  Quotient rule on num/den: for a = n/d,
 * a' = (n' d - n d') / d^2, then canonicalise. */
int tcre_deriv(TowerCRE* t, int a, const char* varname) {
    if (!t || a < 0 || a >= t->count || !varname) return -1;
    int vi = var_index(&t->gens, varname);
    int h = tcre_slot(t); if (h < 0) return -1;
    fmpz_mpoly_q_struct* r = &t->vals[h];
    if (vi < 0) { fmpz_mpoly_q_zero(r, t->ctx); return h; }   /* independent of varname */
    const fmpz_mpoly_struct* n = fmpz_mpoly_q_numref(&t->vals[a]);
    const fmpz_mpoly_struct* d = fmpz_mpoly_q_denref(&t->vals[a]);
    fmpz_mpoly_t np, dp, t1, t2, num, den;
    fmpz_mpoly_init(np, t->ctx); fmpz_mpoly_init(dp, t->ctx);
    fmpz_mpoly_init(t1, t->ctx); fmpz_mpoly_init(t2, t->ctx);
    fmpz_mpoly_init(num, t->ctx); fmpz_mpoly_init(den, t->ctx);
    fmpz_mpoly_derivative(np, n, (slong)vi, t->ctx);   /* n' */
    fmpz_mpoly_derivative(dp, d, (slong)vi, t->ctx);   /* d' */
    fmpz_mpoly_mul(t1, np, d, t->ctx);                 /* n' d */
    fmpz_mpoly_mul(t2, n, dp, t->ctx);                 /* n d' */
    fmpz_mpoly_sub(num, t1, t2, t->ctx);               /* n' d - n d' */
    fmpz_mpoly_mul(den, d, d, t->ctx);                 /* d^2 */
    /* write num/den directly, then let canonicalise restore the invariant */
    fmpz_mpoly_set(fmpz_mpoly_q_numref(r), num, t->ctx);
    fmpz_mpoly_set(fmpz_mpoly_q_denref(r), den, t->ctx);
    fmpz_mpoly_q_canonicalise(r, t->ctx);
    fmpz_mpoly_clear(np, t->ctx); fmpz_mpoly_clear(dp, t->ctx);
    fmpz_mpoly_clear(t1, t->ctx); fmpz_mpoly_clear(t2, t->ctx);
    fmpz_mpoly_clear(num, t->ctx); fmpz_mpoly_clear(den, t->ctx);
    return h;
}

int tcre_is_zero(TowerCRE* t, int h) {
    if (!t || h < 0 || h >= t->count) return -1;
    return fmpz_mpoly_q_is_zero(&t->vals[h], t->ctx) ? 1 : 0;
}
int tcre_equal(TowerCRE* t, int a, int b) {
    if (!t || a < 0 || a >= t->count || b < 0 || b >= t->count) return -1;
    return fmpz_mpoly_q_equal(&t->vals[a], &t->vals[b], t->ctx) ? 1 : 0;
}

/* gr_poly (over fmpz_mpoly_q) -> Expr polynomial in `xname`, coefficients
 * rendered as rational functions num/den in the field variables. */
static Expr* grpolyq_to_expr(const gr_poly_t P, gr_ctx_t gctx,
                             const fmpz_mpoly_ctx_t mctx, const VarSet* fvars,
                             const char* xname) {
    slong len = gr_poly_length(P, gctx);
    if (len == 0) return expr_new_integer(0);
    Expr** terms = malloc(sizeof(Expr*) * (size_t)len);
    gr_ptr coeff;
    GR_TMP_INIT(coeff, gctx);
    for (slong i = 0; i < len; i++) {
        GR_IGNORE(gr_poly_get_coeff_scalar(coeff, P, i, gctx));
        fmpz_mpoly_q_struct* q = (fmpz_mpoly_q_struct*)coeff;
        Expr* num = fmpz_mpoly_to_expr(fmpz_mpoly_q_numref(q), mctx, fvars);
        Expr* coeffe;
        if (fmpz_mpoly_is_one(fmpz_mpoly_q_denref(q), mctx)) {
            coeffe = num;
        } else {
            Expr* den = fmpz_mpoly_to_expr(fmpz_mpoly_q_denref(q), mctx, fvars);
            Expr* deninv = expr_new_function(expr_new_symbol(SYM_Power),
                (Expr*[]){ den, expr_new_integer(-1) }, 2);
            coeffe = expr_new_function(expr_new_symbol(SYM_Times),
                (Expr*[]){ num, deninv }, 2);
        }
        if (i == 0) {
            terms[i] = coeffe;
        } else {
            Expr* xp;
            if (i == 1) xp = expr_new_symbol(xname);
            else xp = expr_new_function(expr_new_symbol(SYM_Power),
                (Expr*[]){ expr_new_symbol(xname), expr_new_integer((int64_t)i) }, 2);
            terms[i] = expr_new_function(expr_new_symbol(SYM_Times),
                (Expr*[]){ coeffe, xp }, 2);
        }
    }
    GR_TMP_CLEAR(coeff, gctx);
    Expr* r = (len == 1) ? terms[0]
                         : expr_new_function(expr_new_symbol(SYM_Plus), terms, (size_t)len);
    free(terms);
    return r;
}

/* Fill gr_poly A (over gctx) from the Expr polynomial `p` in variable xvar,
 * degree `deg`, coefficients converted through mctx/fvars. Returns 1 on ok. */
static int build_grpolyq(const Expr* p, Expr* xvar, int deg, gr_poly_t A,
                         gr_ctx_t gctx, const fmpz_mpoly_ctx_t mctx,
                         const VarSet* fvars) {
    for (int d = 0; d <= deg; d++) {
        Expr* c = get_coeff((Expr*)p, xvar, d);
        fmpz_mpoly_q_t cq; fmpz_mpoly_q_init(cq, mctx);
        int ok = c ? expr_to_mpolyq(c, cq, mctx, fvars) : 0;
        if (ok) GR_IGNORE(gr_poly_set_coeff_scalar(A, (slong)d, (gr_srcptr)cq, gctx));
        fmpz_mpoly_q_clear(cq, mctx);
        if (c) expr_free(c);
        if (!ok) return 0;
    }
    return 1;
}

/* Readback + sqrt(k) restore + evaluate for one xgcd output polynomial. */
static Expr* fieldpoly_out(const gr_poly_t P, gr_ctx_t gctx,
                           const fmpz_mpoly_ctx_t mctx, const VarSet* fvars,
                           const char* xname, const char* kname) {
    Expr* e = grpolyq_to_expr(P, gctx, mctx, fvars, xname);
    Expr* back = ps_subst_out(e, kname);   /* S -> Sqrt[k] */
    expr_free(e);
    return eval_and_free(back);
}

typedef enum { FIELD_XGCD, FIELD_DIVREM, FIELD_GCD } FieldOp;

/* Shared core: set up Q(params, S)[x] as gr_poly over fmpz_mpoly_q, build a, b,
 * run the requested operation, and render the Mathematica-shaped result:
 *   FIELD_XGCD   -> List[g, List[u, v]]  (u a + v b = g)
 *   FIELD_DIVREM -> List[q, r]           (a = q b + r)
 *   FIELD_GCD    -> g
 * Returns NULL when there is no symbolic radical / var is the radicand /
 * conversion fails. */
static Expr* parametric_field_op(const Expr* a, const Expr* b, const Expr* var,
                                 FieldOp op) {
    if (!a || !b || !var || var->type != EXPR_SYMBOL) return NULL;
    PSDetect st;
    memset(&st, 0, sizeof st);
    st.allow_neg_pow = 1;   /* the field bridge handles rational-function coeffs */
    ps_detect(a, &st);
    ps_detect(b, &st);
    if (st.bad || !st.has_sqrt || !st.kname) return NULL;
    const char* xname = var->data.symbol.name;
    if (strcmp(xname, st.kname) == 0) return NULL;

    Expr* a2 = ps_subst_in(a, st.kname);
    Expr* b2 = ps_subst_in(b, st.kname);

    /* Field variables = every symbol in a2, b2 except x (the poly variable). */
    VarSet allv; memset(&allv, 0, sizeof allv);
    collect_all_symbols(a2, &allv);
    collect_all_symbols(b2, &allv);
    VarSet fvars; memset(&fvars, 0, sizeof fvars);
    for (size_t i = 0; i < allv.count; i++)
        if (strcmp(allv.names[i], xname) != 0) varset_add(&fvars, allv.names[i]);
    varset_free(&allv);
    if (fvars.count == 0) { varset_free(&fvars); expr_free(a2); expr_free(b2); return NULL; }
    qsort(fvars.names, fvars.count, sizeof(char*), cmp_str);

    Expr* xvar = expr_new_symbol(xname);
    int da = get_degree_poly(a2, xvar);
    int db = get_degree_poly(b2, xvar);

    gr_ctx_t gctx;
    gr_ctx_init_fmpz_mpoly_q(gctx, (slong)fvars.count, ORD_LEX);
    fmpz_mpoly_ctx_t mctx;
    fmpz_mpoly_ctx_init(mctx, (slong)fvars.count, ORD_LEX);
    gr_poly_t A, B, G, S, T;
    gr_poly_init(A, gctx); gr_poly_init(B, gctx); gr_poly_init(G, gctx);
    gr_poly_init(S, gctx); gr_poly_init(T, gctx);

    Expr* result = NULL;
    if (da >= 0 && db >= 0 &&
        build_grpolyq(a2, xvar, da, A, gctx, mctx, &fvars) &&
        build_grpolyq(b2, xvar, db, B, gctx, mctx, &fvars)) {
        if (op == FIELD_XGCD) {
            if (MATHILDA_GR_POLY_XGCD(G, S, T, A, B, gctx) == GR_SUCCESS) {
                Expr* g = fieldpoly_out(G, gctx, mctx, &fvars, xname, st.kname);
                Expr* u = fieldpoly_out(S, gctx, mctx, &fvars, xname, st.kname);
                Expr* v = fieldpoly_out(T, gctx, mctx, &fvars, xname, st.kname);
                Expr* cof = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){u, v}, 2);
                result = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){g, cof}, 2);
            }
        } else if (op == FIELD_DIVREM) {
            /* G := quotient, S := remainder (reuse the buffers). */
            if (gr_poly_divrem(G, S, A, B, gctx) == GR_SUCCESS) {
                Expr* q = fieldpoly_out(G, gctx, mctx, &fvars, xname, st.kname);
                Expr* r = fieldpoly_out(S, gctx, mctx, &fvars, xname, st.kname);
                result = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){q, r}, 2);
            }
        } else { /* FIELD_GCD */
            if (gr_poly_gcd(G, A, B, gctx) == GR_SUCCESS)
                result = fieldpoly_out(G, gctx, mctx, &fvars, xname, st.kname);
        }
    }

    gr_poly_clear(A, gctx); gr_poly_clear(B, gctx); gr_poly_clear(G, gctx);
    gr_poly_clear(S, gctx); gr_poly_clear(T, gctx);
    fmpz_mpoly_ctx_clear(mctx);
    gr_ctx_clear(gctx);
    expr_free(xvar);
    varset_free(&fvars);
    expr_free(a2);
    expr_free(b2);
    return result;
}

Expr* flint_parametric_field_xgcd(const Expr* a, const Expr* b, const Expr* var) {
    return parametric_field_op(a, b, var, FIELD_XGCD);
}

/* Quotient/remainder over Q(params)(sqrt k): returns List[quotient, remainder]
 * with a = quotient*b + remainder, or NULL when out of scope. */
Expr* flint_parametric_field_divrem(const Expr* a, const Expr* b, const Expr* var) {
    return parametric_field_op(a, b, var, FIELD_DIVREM);
}

/*
 * Cancel/Together a whole rational function e over a parametric radical field
 * Q(t..)(sqrt k) by converting it to an fmpz_mpoly_q element (which stores it in
 * lowest terms num/den automatically) and reading it back. Unlike
 * flint_cancel_fraction this handles a Plus of fractions, nested fractions, and
 * any scalar field expression in one shot — the case the extract-num/den path
 * cannot (it sees den = 1 on a sum and bails, dropping to the slow QA path).
 * Returns the reduced num/den Expr, or NULL when out of scope.
 */
Expr* flint_parametric_field_normalize(const Expr* e) {
    if (!e) return NULL;
    PSDetect st;
    memset(&st, 0, sizeof st);
    st.allow_neg_pow = 1;
    ps_detect(e, &st);
    if (st.bad || !st.has_sqrt || !st.kname) return NULL;

    Expr* e2 = ps_subst_in(e, st.kname);
    VarSet fvars;
    memset(&fvars, 0, sizeof fvars);
    collect_all_symbols(e2, &fvars);
    if (fvars.count == 0) { varset_free(&fvars); expr_free(e2); return NULL; }
    qsort(fvars.names, fvars.count, sizeof(char*), cmp_str);

    fmpz_mpoly_ctx_t mctx;
    fmpz_mpoly_ctx_init(mctx, (slong)fvars.count, ORD_LEX);
    fmpz_mpoly_q_t q;
    fmpz_mpoly_q_init(q, mctx);

    Expr* out = NULL;
    if (expr_to_mpolyq(e2, q, mctx, &fvars)) {
        fmpz_mpoly_q_canonicalise(q, mctx);
        Expr* num = fmpz_mpoly_to_expr(fmpz_mpoly_q_numref(q), mctx, &fvars);
        Expr* r;
        if (fmpz_mpoly_is_one(fmpz_mpoly_q_denref(q), mctx)) {
            r = num;
        } else {
            Expr* den = fmpz_mpoly_to_expr(fmpz_mpoly_q_denref(q), mctx, &fvars);
            Expr* deninv = expr_new_function(expr_new_symbol(SYM_Power),
                (Expr*[]){ den, expr_new_integer(-1) }, 2);
            r = expr_new_function(expr_new_symbol(SYM_Times),
                (Expr*[]){ num, deninv }, 2);
        }
        out = eval_and_free(ps_subst_out(r, st.kname));
        expr_free(r);
    }

    fmpz_mpoly_q_clear(q, mctx);
    fmpz_mpoly_ctx_clear(mctx);
    varset_free(&fvars);
    expr_free(e2);
    return out;
}

/* True if `e` carries an actual denominator to combine — a Power[base, k] with
 * k a negative integer (or negative-numerator Rational) and base a symbol or
 * compound (not a numeric literal, whose negative power is just a rational
 * constant). Only such inputs are combined by Together; a denominator-free
 * product/polynomial is left factored, so flint_rational_together declines it. */
static int expr_has_denominator(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return 0;
    if (fn_head_name(e) && fn_head_name(e) == SYM_Power &&
        e->data.function.arg_count == 2) {
        const Expr* base = e->data.function.args[0];
        const Expr* ex   = e->data.function.args[1];
        int neg = (ex->type == EXPR_INTEGER && ex->data.integer < 0);
        if (!neg && ex->type == EXPR_FUNCTION && fn_head_name(ex) &&
            fn_head_name(ex) == SYM_Rational && ex->data.function.arg_count == 2 &&
            ex->data.function.args[0]->type == EXPR_INTEGER &&
            ex->data.function.args[0]->data.integer < 0)
            neg = 1;
        if (neg && (base->type == EXPR_SYMBOL || base->type == EXPR_FUNCTION))
            return 1;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (expr_has_denominator(e->data.function.args[i])) return 1;
    return 0;
}

/*
 * Together for a plain rational function over Q: combine into a single fraction
 * in lowest terms via fmpz_mpoly_q (which stores num/den reduced automatically)
 * and read it back. This is the fast path for the common case the algebraic /
 * parametric normalizers above decline — an ordinary rational in symbols, whose
 * classical together_recursive expands and GCDs a degree-2n denominator at
 * O(seconds). Returns the reduced num/den Expr, or NULL when:
 *   - the input has no denominator to combine (Together leaves a product /
 *     polynomial factored — we must NOT expand it), or
 *   - the input is not a plain rational over Q (a symbolic/fractional power such
 *     as a^x or Sqrt[2], or a transcendental kernel — expr_to_mpolyq declines),
 * in which case the caller keeps its classical path. Output form matches the
 * classical Together (expanded, reduced num/den).
 */
/* ------------------------------------------------------------------ *
 *  Transcendental-kernel generators for Together / Cancel.            *
 *                                                                      *
 *  flint_rational_normalize_core reduces a plain rational over Q       *
 *  (symbol generators) via fmpz_mpoly_q.  These helpers EXTEND it to   *
 *  rationals whose atoms include transcendental kernels — Log[u],      *
 *  E^u, ArcTan[u], … — by substituting each kernel to a fresh symbol   *
 *  BEFORE the reduction and restoring it after, so the whole reduction *
 *  runs in the fast fmpz_mpoly_q path instead of the classical         *
 *  symbolic GCD (Together over a Log[x] atom is ~50× slower).  Two     *
 *  kernel classes need distinct treatment:                            *
 *                                                                      *
 *   - Independent kernels (Log[u], inverse-trig, …): each DISTINCT     *
 *     kernel subexpression is one independent generator — a fresh      *
 *     symbol.  Log[x] and Log[1+Log[x]] are two independent            *
 *     generators; their arguments are opaque.                          *
 *                                                                      *
 *   - Exponentials E^e: NOT independent — E^(2u) is (E^u)^2.  All Exp  *
 *     kernels whose exponents are integer multiples of a common        *
 *     fundamental u map to integer powers g^k of a single fresh symbol *
 *     g = E^u, so a cross-power cancellation like                      *
 *     (E^(2x)-1)/(E^x-1) → 1+E^x reduces correctly, matching the       *
 *     classical Together/Cancel (which treats E^(ku) as (E^u)^k).      *
 *                                                                      *
 *  DECLINES (km_build → 0, caller keeps its classical path) when a     *
 *  trig/hyperbolic kernel is present (the evaluator's 1/Sin→Csc        *
 *  canonicalisation would make readback+eval diverge from the          *
 *  classical form), on a non-E algebraic power (Sqrt[x], a^x — left    *
 *  to the algebraic normaliser), on any other non-allowlisted head,    *
 *  on inexact reals, or when the Exp exponents share no common integer *
 *  fundamental.  The result is byte-identical to the classical         *
 *  Together/Cancel on every case the fast path accepts.               */

/* Growable list of borrowed Expr* pointers into the input tree. */
typedef struct { const Expr** v; size_t n, cap; } EPtrList;

static int epl_push_unique(EPtrList* L, const Expr* e) {
    for (size_t i = 0; i < L->n; i++) if (expr_eq(L->v[i], e)) return 1; /* dup */
    if (L->n == L->cap) {
        size_t nc = L->cap ? L->cap * 2 : 8;
        const Expr** nv = realloc(L->v, nc * sizeof(*nv));
        if (!nv) return 0;
        L->v = nv; L->cap = nc;
    }
    L->v[L->n++] = e;
    return 1;
}
static void epl_free(EPtrList* L) { free(L->v); L->v = NULL; L->n = L->cap = 0; }

/* Independent-kernel head allowlist. Forward trig / hyperbolic are absent
 * deliberately (their 1/Sin→Csc form diverges); Exp is handled via Power[E,·]. */
static int km_is_generic_kernel_head(const char* h) {
    static const char* const ok[] = {
        "Log", "ArcSin", "ArcCos", "ArcTan", "ArcCot", "ArcSec", "ArcCsc",
        "ArcSinh", "ArcCosh", "ArcTanh", "ArcCoth", "ArcSech", "ArcCsch", NULL };
    for (int i = 0; ok[i]; i++) if (strcmp(h, ok[i]) == 0) return 1;
    return 0;
}

/* Pass-1 walk: gather independent kernels into gk, Exp kernels into xk, and
 * algebraic-number CONSTANT atoms (Sqrt[int], int^(p/q), Complex) into ck (all
 * deduped structurally). Recurses only through the ring ops (Plus/Times and
 * integer Power). Returns 0 to DECLINE on any unsupported atom.
 *
 * Constant atoms are captured so a rational function over an algebraic field
 * Q(√d, i, …) whose OTHER atoms are exp kernels — e.g. the I-laden E^(±i x)
 * antiderivative of a rational-trig integrand, which carries an irrational
 * discriminant √3 — still reaches the fast fmpz_mpoly_q reduction. Each such
 * constant becomes a fresh independent symbol during the Q reduction (which
 * clears the E^(-i x) → g^(-1) Laurent structure the classical multivariate
 * GCD chokes on); km_backward restores the atom and the caller's final
 * evaluate() collapses the algebraic relations (√3² → 3, I² → -1). Whether the
 * capture is actually USED is decided in km_build (gated on an Exp kernel being
 * present) so pure-radical Together/Cancel keep their classical output form. */
/* An inert indexed / user-head atom -- x[3], Momentum[p], Pair[Momentum[p],
 * Momentum[q]] -- that the classical Together/Cancel already treats as one
 * opaque polynomial variable (collect_variables), exactly like a symbol.  The
 * head is a symbol with no C builtin (so no evaluator canonicalisation such as
 * 1/Sin -> Csc can make the readback diverge), the node is not a numeric
 * constant (an algebraic relation would be lost), and no fresh-symbol
 * ($flk/~flk) occurs anywhere inside.  Its arguments may be anything --
 * f[q + 1], FAD[{q, m}, p + q] -- since Together, like the reference, leaves
 * function arguments alone (v0.6021): substituting the whole node is
 * output-identical.  Without this, a rational function in indexed variables
 * x[1..n] fell to the classical multivariate Euclid: Together over x[1..7] and
 * two symbols at total degree ~10 took ~29 s, against ~0.1 s here; with
 * compound arguments (FeynCalc's FAD[..., p1 + q]) a 4x4 cofactor sum took
 * 0.3 s against 0.01 s. */
static int km_has_fresh_symbol(const Expr* e) {
    if (e->type == EXPR_SYMBOL)
        return strncmp(e->data.symbol.name, "$flk", 4) == 0 ||
               strncmp(e->data.symbol.name, "~flk", 4) == 0;
    if (e->type != EXPR_FUNCTION) return 0;
    if (km_has_fresh_symbol(e->data.function.head)) return 1;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (km_has_fresh_symbol(e->data.function.args[i])) return 1;
    return 0;
}

static int km_is_inert_head_atom(const Expr* e) {
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL)
        return 0;
    SymbolDef* def = symtab_lookup(e->data.function.head->data.symbol.name);
    if (def && def->builtin_func) return 0;
    if (km_has_fresh_symbol(e)) return 0;
    return !expr_is_numeric_quantity(e);
}

static int km_walk(const Expr* e, EPtrList* gk, EPtrList* xk, EPtrList* ck,
                   EPtrList* ok) {
    switch (e->type) {
        case EXPR_INTEGER: case EXPR_BIGINT:
            return 1;
        case EXPR_SYMBOL:
            /* reserve the fresh-symbol namespace so backward-subst is unambiguous */
            return (strncmp(e->data.symbol.name, "$flk", 4) == 0 ||
                    strncmp(e->data.symbol.name, "~flk", 4) == 0) ? 0 : 1;
        case EXPR_FUNCTION: {
            const char* h = fn_head_name(e);
            if (!h) return 0;
            size_t n = e->data.function.arg_count;
            if (h == SYM_Rational) return 1;            /* rational constant */
            if (h == SYM_Complex)                       /* i, a+b i (const) */
                return epl_push_unique(ck, e);
            if (h == SYM_Plus || h == SYM_Times) {
                for (size_t i = 0; i < n; i++)
                    if (!km_walk(e->data.function.args[i], gk, xk, ck, ok)) return 0;
                return 1;
            }
            if (h == SYM_Power) {
                if (n != 2) return 0;
                const Expr* base = e->data.function.args[0];
                const Expr* ex   = e->data.function.args[1];
                if (ex->type == EXPR_INTEGER)                    /* ring power */
                    return km_walk(base, gk, xk, ck, ok);
                /* non-integer exponent: E^e is an exponential kernel; an integer
                 * base to a rational power (Sqrt[d], d^(p/q), (-1)^(p/q)) is an
                 * algebraic-number constant. */
                if (base->type == EXPR_SYMBOL && base->data.symbol.name == SYM_E)
                    return epl_push_unique(xk, e);
                if ((base->type == EXPR_INTEGER || base->type == EXPR_BIGINT) &&
                    ex->type == EXPR_FUNCTION && fn_head_name(ex) &&
                    fn_head_name(ex) == SYM_Rational)
                    return epl_push_unique(ck, e);
                return 0;                                        /* Sqrt[x], a^x, … */
            }
            if (km_is_generic_kernel_head(h))
                return epl_push_unique(gk, e);                   /* opaque kernel */
            if (km_is_inert_head_atom(e))
                return epl_push_unique(ok, e);                   /* x[3], Pair[..] */
            return 0;   /* trig/hyperbolic, and every other head */
        }
        default:
            return 0;   /* REAL, STRING, NDARRAY, MPFR */
    }
}

/* Kernel substitution: forward maps each kernel subexpression to its
 * replacement (a fresh symbol, or Power[fresh,k] for an Exp kernel); backward
 * maps a fresh symbol back to the kernel atom it stands for. */
typedef struct {
    Expr** from; Expr** to;   size_t n,  cap;    /* forward: kernel  → replacement */
    Expr** bsym; Expr** batom; size_t bn, bcap;  /* backward: fresh symbol → atom */
    int ctr;
} KernMap;

static void km_init(KernMap* km) { memset(km, 0, sizeof *km); }
static void km_free(KernMap* km) {
    for (size_t i = 0; i < km->n;  i++) { expr_free(km->from[i]); expr_free(km->to[i]); }
    for (size_t i = 0; i < km->bn; i++) { expr_free(km->bsym[i]); expr_free(km->batom[i]); }
    free(km->from); free(km->to); free(km->bsym); free(km->batom);
    memset(km, 0, sizeof *km);
}
static int km_add_fwd(KernMap* km, Expr* from, Expr* to) {
    if (km->n == km->cap) {
        size_t nc = km->cap ? km->cap * 2 : 8;
        Expr** a = realloc(km->from, nc * sizeof(*a));
        Expr** b = realloc(km->to,   nc * sizeof(*b));
        if (a) km->from = a;
        if (b) km->to   = b;
        if (!a || !b) return 0;
        km->cap = nc;
    }
    km->from[km->n] = from; km->to[km->n] = to; km->n++;
    return 1;
}
static int km_add_bwd(KernMap* km, Expr* sym, Expr* atom) {
    if (km->bn == km->bcap) {
        size_t nc = km->bcap ? km->bcap * 2 : 8;
        Expr** a = realloc(km->bsym,  nc * sizeof(*a));
        Expr** b = realloc(km->batom, nc * sizeof(*b));
        if (a) km->bsym  = a;
        if (b) km->batom = b;
        if (!a || !b) return 0;
        km->bcap = nc;
    }
    km->bsym[km->bn] = sym; km->batom[km->bn] = atom; km->bn++;
    return 1;
}

/* evaluate(a/b); return it (owned) iff it is a nonzero machine integer, else
 * NULL. Used to test whether an Exp exponent is an integer multiple of the
 * candidate fundamental. */
static Expr* km_int_ratio(const Expr* a, const Expr* b) {
    Expr* binv = expr_new_function(expr_new_symbol(SYM_Power),
        (Expr*[]){ expr_copy((Expr*)b), expr_new_integer(-1) }, 2);
    Expr* prod = expr_new_function(expr_new_symbol(SYM_Times),
        (Expr*[]){ expr_copy((Expr*)a), binv }, 2);
    Expr* r = eval_and_free(prod);
    if (r && r->type == EXPR_INTEGER && r->data.integer != 0) return r;
    if (r) expr_free(r);
    return NULL;
}

static int km_cmp_expr_ptr(const void* a, const void* b) {
    return expr_compare(*(const Expr* const*)a, *(const Expr* const*)b);
}

/* Build the kernel map for `e`. Returns 0 to decline (see block comment). */
static int km_build(const Expr* e, KernMap* km) {
    EPtrList gk = {0}, xk = {0}, ck = {0}, ok = {0};
    if (!km_walk(e, &gk, &xk, &ck, &ok)) {
        epl_free(&gk); epl_free(&xk); epl_free(&ck); epl_free(&ok); return 0;
    }

    /* Substitute algebraic-number constants (Sqrt[d], i, …) so the reduction runs
     * over Q(√d, i)[generators] via fmpz_mpoly_q instead of the classical
     * multivariate GCD, which blows up super-exponentially on such fields (the
     * rational-trig antiderivative / Rothstein-Trager residue hang). Only do so
     * when the classical path would actually struggle: an Exp/Log/inverse kernel
     * is present (xk/gk), OR there are TWO+ distinct algebraic constants (a
     * genuine multi-generator field like Q(i, √2)). A lone radical with no kernel
     * (e.g. 1/(2x - Sqrt[5])) reduces fine classically and keeps its canonical
     * sign form there — leave it. (ck.n == 0 means no constants captured: a plain
     * rational, handled by the normal path below.) Note km already declines on
     * trig kernels, so pure-trig Together/Cancel (kept in Cos/Cot/Csc form by
     * contract) never reaches here. */
    if (ck.n == 1 && xk.n == 0 && gk.n == 0) {
        epl_free(&gk); epl_free(&xk); epl_free(&ck); epl_free(&ok); return 0;
    }

    char buf[32];
    /* Inert head atoms (x[3], ...): ordinary variables, one fresh symbol each.
     * They do not count as a "kernel" in the gate above, so a lone radical over
     * indexed variables keeps the classical path exactly as over symbols.
     * The fresh names are chosen to sort (by the strcmp that orders the
     * fmpz_mpoly variables) where the atoms sort canonically -- after every
     * ordinary symbol ('~' follows the letters), and among themselves in
     * expr_compare order -- so the sign normalisation fmpz_mpoly_q_canonicalise
     * applies (positive leading denominator coefficient) is the one the same
     * fraction gets with the atoms renamed to symbols in that position. */
    if (ok.n > 1) qsort(ok.v, ok.n, sizeof(*ok.v), km_cmp_expr_ptr);
    for (size_t i = 0; i < ok.n; i++) {
        snprintf(buf, sizeof buf, "~flk%06zu", i);
        Expr* sym = expr_new_symbol(buf);
        if (!km_add_bwd(km, expr_copy(sym), expr_copy((Expr*)ok.v[i])) ||
            !km_add_fwd(km, expr_copy((Expr*)ok.v[i]), sym)) goto fail;
    }
    /* Independent kernels (incl. algebraic constants): one fresh symbol each. */
    for (size_t i = 0; i < gk.n; i++) {
        snprintf(buf, sizeof buf, "$flk%d", km->ctr++);
        Expr* sym = expr_new_symbol(buf);
        if (!km_add_bwd(km, expr_copy(sym), expr_copy((Expr*)gk.v[i])) ||
            !km_add_fwd(km, expr_copy((Expr*)gk.v[i]), sym)) goto fail;
    }
    for (size_t i = 0; i < ck.n; i++) {
        snprintf(buf, sizeof buf, "$flk%d", km->ctr++);
        Expr* sym = expr_new_symbol(buf);
        if (!km_add_bwd(km, expr_copy(sym), expr_copy((Expr*)ck.v[i])) ||
            !km_add_fwd(km, expr_copy((Expr*)ck.v[i]), sym)) goto fail;
    }

    /* Exp kernels: map E^(k·u) → g^k for a common fundamental exponent u. */
    if (xk.n > 0) {
        const Expr* u = NULL;
        for (size_t c = 0; c < xk.n && !u; c++) {
            const Expr* cand = xk.v[c]->data.function.args[1];
            int good = 1;
            for (size_t j = 0; j < xk.n && good; j++) {
                Expr* k = km_int_ratio(xk.v[j]->data.function.args[1], cand);
                if (!k) good = 0; else expr_free(k);
            }
            if (good) u = cand;
        }
        if (!u) goto fail;                       /* no common integer fundamental */
        snprintf(buf, sizeof buf, "$flk%d", km->ctr++);
        Expr* g  = expr_new_symbol(buf);
        Expr* eu = expr_new_function(expr_new_symbol(SYM_Power),
            (Expr*[]){ expr_new_symbol(SYM_E), expr_copy((Expr*)u) }, 2);
        if (!km_add_bwd(km, g, eu)) { goto fail; }
        for (size_t j = 0; j < xk.n; j++) {
            Expr* kr = km_int_ratio(xk.v[j]->data.function.args[1], u);
            long k = (long)kr->data.integer;
            expr_free(kr);
            Expr* repl = (k == 1)
                ? expr_new_symbol(buf)
                : expr_new_function(expr_new_symbol(SYM_Power),
                    (Expr*[]){ expr_new_symbol(buf), expr_new_integer(k) }, 2);
            if (!km_add_fwd(km, expr_copy((Expr*)xk.v[j]), repl)) goto fail;
        }
    }

    epl_free(&gk); epl_free(&xk); epl_free(&ck); epl_free(&ok);
    return 1;
fail:
    epl_free(&gk); epl_free(&xk); epl_free(&ck); epl_free(&ok);
    return 0;
}

static int km_find_fwd(const KernMap* km, const Expr* e) {
    for (size_t i = 0; i < km->n; i++) if (expr_eq(km->from[i], e)) return (int)i;
    return -1;
}
/* Replace each maximal kernel subexpression of `e` by its forward image. */
static Expr* km_forward(const Expr* e, const KernMap* km) {
    int idx = km_find_fwd(km, e);
    if (idx >= 0) return expr_copy(km->to[idx]);
    if (e->type == EXPR_FUNCTION) {
        size_t n = e->data.function.arg_count;
        Expr** args = malloc(sizeof(Expr*) * (n ? n : 1));
        for (size_t i = 0; i < n; i++)
            args[i] = km_forward(e->data.function.args[i], km);
        Expr* r = expr_new_function(expr_copy(e->data.function.head), args, n);
        free(args);
        return r;
    }
    return expr_copy((Expr*)e);
}
/* Restore fresh generator symbols in `e` back to their kernel atoms. */
static Expr* km_backward(const Expr* e, const KernMap* km) {
    if (e->type == EXPR_SYMBOL) {
        for (size_t i = 0; i < km->bn; i++)
            if (expr_eq(e, km->bsym[i])) return expr_copy(km->batom[i]);
        return expr_copy((Expr*)e);
    }
    if (e->type == EXPR_FUNCTION) {
        size_t n = e->data.function.arg_count;
        Expr** args = malloc(sizeof(Expr*) * (n ? n : 1));
        for (size_t i = 0; i < n; i++)
            args[i] = km_backward(e->data.function.args[i], km);
        Expr* r = expr_new_function(expr_copy(e->data.function.head), args, n);
        free(args);
        return r;
    }
    return expr_copy((Expr*)e);
}

/* Shared core: reduce the whole expression to a single fmpz_mpoly_q fraction
 * (lowest terms) and read back num/den. Returns NULL if `e` is not a rational
 * over Q in symbols and supported transcendental kernels. Callers apply their
 * own structural gate first. */
static Expr* flint_rational_normalize_core(const Expr* e) {
    /* Substitute transcendental kernels to fresh symbols so the reduction runs
     * in the plain-rational fmpz_mpoly_q path; restore them after. Declines
     * (NULL) on any unsupported atom (see the km block comment above). */
    KernMap km; km_init(&km);
    if (!km_build(e, &km)) { km_free(&km); return NULL; }
    Expr* work = km.n ? km_forward(e, &km) : NULL;
    const Expr* target = work ? work : e;

    VarSet fvars;
    memset(&fvars, 0, sizeof fvars);
    collect_all_symbols(target, &fvars);
    if (fvars.count == 0) {
        varset_free(&fvars); if (work) expr_free(work); km_free(&km); return NULL;
    }
    qsort(fvars.names, fvars.count, sizeof(char*), cmp_str);

    fmpz_mpoly_ctx_t mctx;
    fmpz_mpoly_ctx_init(mctx, (slong)fvars.count, ORD_LEX);
    fmpz_mpoly_q_t q;
    fmpz_mpoly_q_init(q, mctx);

    Expr* out = NULL;
    if (expr_to_mpolyq(target, q, mctx, &fvars)) {
        fmpz_mpoly_q_canonicalise(q, mctx);
        Expr* num = fmpz_mpoly_to_expr(fmpz_mpoly_q_numref(q), mctx, &fvars);
        Expr* r;
        if (fmpz_mpoly_is_one(fmpz_mpoly_q_denref(q), mctx)) {
            r = num;
        } else {
            Expr* den = fmpz_mpoly_to_expr(fmpz_mpoly_q_denref(q), mctx, &fvars);
            Expr* deninv = expr_new_function(expr_new_symbol(SYM_Power),
                (Expr*[]){ den, expr_new_integer(-1) }, 2);
            r = expr_new_function(expr_new_symbol(SYM_Times),
                (Expr*[]){ num, deninv }, 2);
        }
        if (km.n) { Expr* rb = km_backward(r, &km); expr_free(r); r = rb; }
        out = eval_and_free(r);
    }

    fmpz_mpoly_q_clear(q, mctx);
    fmpz_mpoly_ctx_clear(mctx);
    varset_free(&fvars);
    if (work) expr_free(work);
    km_free(&km);
    return out;
}

Expr* flint_rational_together(const Expr* e) {
    if (!e || !expr_has_denominator(e)) return NULL;
    return flint_rational_normalize_core(e);
}

/* True if any Plus node in `e` has a denominator (Power[sym|compound, neg]) in
 * its subtree. Cancel — unlike Together — does NOT put a sum of fractions over
 * a common denominator (Cancel[1/(x+1)+1/(x+2)] stays uncombined), so when a
 * denominator sits inside a Plus the single-fraction fast path does not apply. */
static int denom_inside_plus(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return 0;
    const char* h = fn_head_name(e);
    if (h && h == SYM_Plus && expr_has_denominator(e)) return 1;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (denom_inside_plus(e->data.function.args[i])) return 1;
    return 0;
}

/*
 * Cancel for a plain rational function over Q — reduce num/den to lowest terms
 * via fmpz_mpoly_q. Same fast core as flint_rational_together, but with the
 * stricter Cancel gate: it fires only on a *single* fraction (a denominator
 * present AND no denominator inside a Plus), because Cancel leaves a sum of
 * fractions uncombined. A denominator-free product stays factored (no
 * denominator), and a symbolic/fractional power declines in expr_to_mpolyq.
 * Output matches classical Cancel (expanded, reduced num/den). NULL otherwise.
 */
Expr* flint_rational_cancel(const Expr* e) {
    if (!e || !expr_has_denominator(e) || denom_inside_plus(e)) return NULL;
    return flint_rational_normalize_core(e);
}

/* ------------------------------------------------------------------ */
/*  Native field-coefficient Together / Cancel over K = Q(theta)       */
/* ------------------------------------------------------------------ */

/* Is `e` a candidate for the native field Together/Cancel path — a rational
 * expression whose coefficients live in one number field Q(theta) (rationals,
 * AlgebraicNumber[theta,{..}] sharing one theta, or, for Q(i), bare Complex)?
 * On success sets theta and gaussian and collects the free polynomial generators
 * (the tower variables) into `gens` (caller varset_free's).  Returns 0 (and
 * leaves `gens` empty) otherwise. */
/* The theta of a bare Gaussian input (built once, never freed). */
static const Expr* imag_unit_theta(void) {
    static Expr* imag = NULL;
    if (!imag) imag = expr_new_function(expr_new_symbol(SYM_Complex),
                          (Expr*[]){ expr_new_integer(0), expr_new_integer(1) }, 2);
    return imag;
}

static int field_frac_candidate(const Expr* e, const Expr** theta, int* gaussian,
                                VarSet* gens) {
    memset(gens, 0, sizeof *gens);
    if (field_kernels_disabled()) return 0;
    FieldScan fs; memset(&fs, 0, sizeof fs);
    field_scan(e, &fs);
    if (!fs.conflict && !fs.have_alg && fs.have_complex) {
        /* bare Gaussian coefficients: the field is Q(i), theta = I (built once,
         * never freed) -- no AlgebraicNumber round trip through ReplaceAll */
        fs.theta = imag_unit_theta();
        fs.have_alg = 1;
    }
    if (fs.conflict || !fs.have_alg) return 0;
    /* 2: bare Gaussian (rendered back as Complex), 1: AlgebraicNumber[I, ..] */
    int g = expr_is_imag_unit(fs.theta) ? (fs.theta == imag_unit_theta() ? 2 : 1) : 0;
    if (fs.have_complex && !g) return 0;             /* unsupported compositum */
    collect_all_symbols(e, gens);
    if (getenv("MATHILDA_FIELD_DIAG"))
        fprintf(stderr, "[field] Together/Cancel candidate: %d gens\n", (int)gens->count);
    if (theta) *theta = fs.theta;
    if (gaussian) *gaussian = g;
    return 1;
}

/* ---- univariate K(x) rational-function reduction over K = Q(theta) ----
 *
 * The single-generator case (the only one the ParallelMixedTower assembly and
 * the incidental-Q(i) DSolve ever produce — every field Together/Cancel candidate
 * measured is univariate).  A K(x) element is a pair of gr_poly over the antic
 * number-field ring (gr_ctx_init_nf).  Reduction (gcd + exact division) is exact
 * over the field, so a divexact that reports success certifies the result; any
 * gr failure declines to NULL (the caller's generic path).  Multivariate field
 * fractions (none observed) are declined. */

/* fmpq from a rational-like Expr (Integer / BigInt / Rational[p,q]).  1 on ok. */
static int field_expr_to_fmpq(const Expr* e, fmpq_t out) {
    if (!e) return 0;
    if (e->type == EXPR_INTEGER) { fmpq_set_si(out, e->data.integer, 1); return 1; }
    if (e->type == EXPR_BIGINT) {
        fmpz_set_mpz(fmpq_numref(out), e->data.bigint);
        fmpz_one(fmpq_denref(out));
        return 1;
    }
    if (e->type == EXPR_FUNCTION) {
        const char* h = fn_head_name(e);
        if (h && h == SYM_Rational && e->data.function.arg_count == 2) {
            fmpz_t nz, dz; fmpz_init(nz); fmpz_init(dz);
            int ok = fmpz_from_int_expr(nz, e->data.function.args[0]) &&
                     fmpz_from_int_expr(dz, e->data.function.args[1]);
            if (ok) fmpq_set_fmpz_frac(out, nz, dz);
            fmpz_clear(nz); fmpz_clear(dz);
            return ok;
        }
    }
    return 0;
}

/* theta's minimal polynomial as a monic fmpq_poly (for nf_init).  1 on ok. */
static int field_theta_minpoly(const Expr* theta, fmpq_poly_t out) {
    Expr* mp = flint_qqbar_gen_minpoly_coeffs(theta);
    if (!mp || mp->type != EXPR_FUNCTION || mp->data.function.arg_count < 2) {
        if (mp) expr_free(mp);
        return 0;
    }
    slong nc = (slong)mp->data.function.arg_count;
    fmpq_poly_zero(out);
    fmpq_t c; fmpq_init(c);
    int ok = 1;
    for (slong i = 0; i < nc && ok; i++) {
        if (field_expr_to_fmpq(mp->data.function.args[i], c))
            fmpq_poly_set_coeff_fmpq(out, i, c);
        else ok = 0;
    }
    fmpq_clear(c); expr_free(mp);
    return ok;
}

typedef struct {
    nf_t nf;
    gr_ctx_t gr;
    fmpq_poly_t mp;      /* theta's minimal polynomial */
    slong n;             /* [K:Q] */
    const Expr* theta;
    int gaussian;
    const char* xname;   /* the single generator symbol name */
    int bare;            /* Gaussian input written with Complex: render Complex */
    int ready;
} KxCtx;

static int kx_ctx_init(KxCtx* c, const Expr* theta, int gaussian, const char* xname) {
    memset(c, 0, sizeof *c);
    fmpq_poly_t mp; fmpq_poly_init(mp);
    if (!field_theta_minpoly(theta, mp)) { fmpq_poly_clear(mp); return 0; }
    c->n = fmpq_poly_degree(mp);
    if (c->n < 1) { fmpq_poly_clear(mp); return 0; }
    /* Two independent nf objects built from the same minimal polynomial: `nf` for
     * our own nf_elem conversions (nf_elem_set/get_fmpq_poly, nf_elem_inv), and
     * the gr ring's own internal nf.  They are structurally identical (an nf_elem
     * is just coordinates on theta's power basis), so elements built with one work
     * with the other; keeping them separate gives each a single owner and avoids a
     * double-free at clear time. */
    nf_init(c->nf, mp);
    gr_ctx_init_nf(c->gr, mp);
    fmpq_poly_init(c->mp);
    fmpq_poly_set(c->mp, mp);
    c->theta = theta; c->gaussian = gaussian != 0; c->bare = gaussian == 2;
    c->xname = xname; c->ready = 1;
    fmpq_poly_clear(mp);
    return 1;
}

static void kx_ctx_clear(KxCtx* c) {
    if (!c->ready) return;
    fmpq_poly_clear(c->mp);
    gr_ctx_clear(c->gr);
    nf_clear(c->nf);
    c->ready = 0;
}

/* A K-constant Expr (rational / AlgebraicNumber[theta,{..}] / Gaussian Complex)
 * -> nf_elem.  1 on success, 0 (decline) otherwise. */
static int kx_scalar(KxCtx* c, const Expr* e, nf_elem_t out) {
    fmpq_poly_t p; fmpq_poly_init(p);
    fmpq_t q; fmpq_init(q);
    int ok = 0;
    if (field_expr_to_fmpq(e, q)) {
        fmpq_poly_set_coeff_fmpq(p, 0, q);
        ok = 1;
    } else if (e->type == EXPR_FUNCTION) {
        const char* h = fn_head_name(e);
        if (h && h == SYM_AlgebraicNumber && e->data.function.arg_count == 2 &&
            expr_eq(e->data.function.args[0], (Expr*)c->theta)) {
            const Expr* coords = e->data.function.args[1];
            if (coords->type == EXPR_FUNCTION) {
                ok = 1;
                for (size_t i = 0; i < coords->data.function.arg_count && ok; i++) {
                    if (field_expr_to_fmpq(coords->data.function.args[i], q))
                        fmpq_poly_set_coeff_fmpq(p, (slong)i, q);
                    else ok = 0;
                }
            }
        } else if (h && h == SYM_Complex && c->gaussian &&
                   e->data.function.arg_count == 2) {
            /* a + b I, theta == I (minpoly x^2+1) -> coords {a, b} */
            fmpq_t b; fmpq_init(b);
            if (field_expr_to_fmpq(e->data.function.args[0], q) &&
                field_expr_to_fmpq(e->data.function.args[1], b)) {
                fmpq_poly_set_coeff_fmpq(p, 0, q);
                fmpq_poly_set_coeff_fmpq(p, 1, b);
                ok = 1;
            }
            fmpq_clear(b);
        }
    }
    if (ok) nf_elem_set_fmpq_poly(out, p, c->nf);
    fmpq_clear(q); fmpq_poly_clear(p);
    return ok;
}

/* A K(x) rational function: num/den, gr_poly over the nf ring. */
typedef struct { gr_poly_struct num[1]; gr_poly_struct den[1]; } KxRf;

static void kx_rf_init(KxCtx* c, KxRf* r) {
    gr_poly_init(r->num, c->gr);
    gr_poly_init(r->den, c->gr);
    if (gr_poly_one(r->den, c->gr) != GR_SUCCESS) { /* den defaults to 1; failure surfaces later */ }
}
static void kx_rf_clear(KxCtx* c, KxRf* r) {
    gr_poly_clear(r->num, c->gr);
    gr_poly_clear(r->den, c->gr);
}

/* p in K[x] -> Q[x, tau] (gen0 = x, gen1 = tau), theta -> tau. */
static void kx_grpoly_to_mpoly(KxCtx* c, fmpq_mpoly_t out, const gr_poly_t p,
                               const fmpq_mpoly_ctx_t ctx2) {
    fmpq_mpoly_zero(out, ctx2);
    nf_elem_t co; nf_elem_init(co, c->nf);
    fmpq_poly_t q; fmpq_poly_init(q);
    fmpq_t v; fmpq_init(v);
    ulong ex[2];
    for (slong i = 0; i < gr_poly_length(p, c->gr); i++) {
        if (gr_poly_get_coeff_scalar((gr_ptr)co, p, i, c->gr) != GR_SUCCESS) continue;
        nf_elem_get_fmpq_poly(q, co, c->nf);
        for (slong j = 0; j <= fmpq_poly_degree(q); j++) {
            fmpq_poly_get_coeff_fmpq(v, q, j);
            if (fmpq_is_zero(v)) continue;
            ex[0] = (ulong)i; ex[1] = (ulong)j;
            fmpq_mpoly_set_coeff_fmpq_ui(out, v, ex, ctx2);
        }
    }
    fmpq_clear(v); fmpq_poly_clear(q); nf_elem_clear(co, c->nf);
}

/* gcd in K[x]: the certified modular engine for large operands (the
 * fraction-based Euclidean gcd over the number field explodes with the
 * degree), the Euclidean one otherwise or on its decline. */
static int kx_gcd(KxCtx* c, gr_poly_t g, const gr_poly_t a, const gr_poly_t b) {
    if (gr_poly_length(a, c->gr) > 12 && gr_poly_length(b, c->gr) > 12) {
        fmpq_mpoly_ctx_t ctx2;
        fmpq_mpoly_ctx_init(ctx2, 2, ORD_LEX);
        fmpq_mpoly_t A, B;
        fmpq_mpoly_init(A, ctx2); fmpq_mpoly_init(B, ctx2);
        kx_grpoly_to_mpoly(c, A, a, ctx2);
        kx_grpoly_to_mpoly(c, B, b, ctx2);
        int ok = absfield_modular_gcd(g, A, B, ctx2, c->mp, c->gr);
        fmpq_mpoly_clear(A, ctx2); fmpq_mpoly_clear(B, ctx2);
        fmpq_mpoly_ctx_clear(ctx2);
        if (ok) return 1;
    }
    return gr_poly_gcd(g, a, b, c->gr) == GR_SUCCESS;
}

/* Reduce num/den to lowest terms with a monic denominator.  1 on success. */
static int kx_rf_reduce(KxCtx* c, KxRf* r) {
    if (gr_poly_is_zero(r->den, c->gr) == T_TRUE) return 0;    /* division by zero */
    gr_poly_t g; gr_poly_init(g, c->gr);
    int ok = kx_gcd(c, g, r->num, r->den);
    if (ok && gr_poly_length(g, c->gr) > 1) {                  /* non-constant gcd */
        gr_poly_t q; gr_poly_init(q, c->gr);
        ok = (gr_poly_divexact(q, r->num, g, c->gr) == GR_SUCCESS);
        if (ok) gr_poly_swap(r->num, q, c->gr);
        if (ok) ok = (gr_poly_divexact(q, r->den, g, c->gr) == GR_SUCCESS);
        if (ok) gr_poly_swap(r->den, q, c->gr);
        gr_poly_clear(q, c->gr);
    }
    gr_poly_clear(g, c->gr);
    if (!ok) return 0;
    /* normalise: divide num and den by the denominator's leading coefficient. */
    slong dl = gr_poly_length(r->den, c->gr);
    if (dl >= 1) {
        nf_elem_t lc, inv; nf_elem_init(lc, c->nf); nf_elem_init(inv, c->nf);
        int mok = (gr_poly_get_coeff_scalar((gr_ptr)lc, r->den, dl - 1, c->gr) == GR_SUCCESS) &&
                  !nf_elem_is_zero(lc, c->nf);
        if (mok) {
            nf_elem_inv(inv, lc, c->nf);
            mok = (gr_poly_mul_scalar(r->num, r->num, (gr_srcptr)inv, c->gr) == GR_SUCCESS) &&
                  (gr_poly_mul_scalar(r->den, r->den, (gr_srcptr)inv, c->gr) == GR_SUCCESS);
        }
        nf_elem_clear(lc, c->nf); nf_elem_clear(inv, c->nf);
        if (!mok) return 0;
    }
    return 1;
}

/* The arithmetic below is LAZY: num/den are not reduced after each operation
 * (a gcd and two exact divisions per add/multiply made a sum of n fractions
 * cost n gcds of growing degree); the caller reduces once at the end with
 * kx_rf_reduce.  Equal and unit denominators are added without cross
 * multiplication, so a polynomial sum stays a polynomial. */

static int kx_poly_is_one(KxCtx* c, const gr_poly_t p) {
    return gr_poly_is_one(p, c->gr) == T_TRUE;
}

/* dst = a + b   (dst must be distinct from a and b). */
static int kx_rf_add(KxCtx* c, KxRf* dst, const KxRf* a, const KxRf* b) {
    int ok;
    if (gr_poly_equal(a->den, b->den, c->gr) == T_TRUE) {
        ok = (gr_poly_add(dst->num, a->num, b->num, c->gr) == GR_SUCCESS) &&
             (gr_poly_set(dst->den, a->den, c->gr) == GR_SUCCESS);
    } else if (kx_poly_is_one(c, b->den)) {
        gr_poly_t t; gr_poly_init(t, c->gr);
        ok = (gr_poly_mul(t, b->num, a->den, c->gr) == GR_SUCCESS) &&
             (gr_poly_add(dst->num, a->num, t, c->gr) == GR_SUCCESS) &&
             (gr_poly_set(dst->den, a->den, c->gr) == GR_SUCCESS);
        gr_poly_clear(t, c->gr);
    } else if (kx_poly_is_one(c, a->den)) {
        gr_poly_t t; gr_poly_init(t, c->gr);
        ok = (gr_poly_mul(t, a->num, b->den, c->gr) == GR_SUCCESS) &&
             (gr_poly_add(dst->num, t, b->num, c->gr) == GR_SUCCESS) &&
             (gr_poly_set(dst->den, b->den, c->gr) == GR_SUCCESS);
        gr_poly_clear(t, c->gr);
    } else {
        gr_poly_t t1, t2; gr_poly_init(t1, c->gr); gr_poly_init(t2, c->gr);
        ok = (gr_poly_mul(t1, a->num, b->den, c->gr) == GR_SUCCESS) &&
             (gr_poly_mul(t2, b->num, a->den, c->gr) == GR_SUCCESS) &&
             (gr_poly_add(dst->num, t1, t2, c->gr) == GR_SUCCESS) &&
             (gr_poly_mul(dst->den, a->den, b->den, c->gr) == GR_SUCCESS);
        gr_poly_clear(t1, c->gr); gr_poly_clear(t2, c->gr);
    }
    return ok;
}

/* dst = a * b   (dst must be distinct from a and b). */
static int kx_rf_mul(KxCtx* c, KxRf* dst, const KxRf* a, const KxRf* b) {
    return (gr_poly_mul(dst->num, a->num, b->num, c->gr) == GR_SUCCESS) &&
           (gr_poly_mul(dst->den, a->den, b->den, c->gr) == GR_SUCCESS);
}

/* A dense univariate power p^e over a number field (gr_poly): its length
 * e (len - 1) + 1 bounded by BRIDGE_GRPOW_MAX_LEN, so that an exponent read
 * from an expression cannot ask GMP for an aborting allocation (see
 * bridge_pow_size_ok; the coefficient growth of a dense power of that length
 * is already past any useful size).  A constant or monomial-free length-1
 * operand stays bounded in degree and is let through. */
#define BRIDGE_GRPOW_MAX_LEN 1.0e7
static int bridge_grpow_ok(const gr_poly_struct* p, ulong e) {
    if (e <= 1 || p->length <= 1) return 1;
    return (double)e * (double)(p->length - 1) + 1.0 <= BRIDGE_GRPOW_MAX_LEN;
}

/* dst = base^e for any integer e (binary powering).  1 on success. */
static int kx_rf_pow(KxCtx* c, KxRf* dst, const KxRf* base, long e) {
    const gr_poly_struct* n = base->num;
    const gr_poly_struct* d = base->den;
    if (e < 0) {
        if (gr_poly_is_zero(base->num, c->gr) == T_TRUE) return 0;
        n = base->den; d = base->num;
        e = -e;
    }
    if (!bridge_grpow_ok(n, (ulong)e) || !bridge_grpow_ok(d, (ulong)e)) return 0;
    return (gr_poly_pow_ui(dst->num, n, (ulong)e, c->gr) == GR_SUCCESS) &&
           (gr_poly_pow_ui(dst->den, d, (ulong)e, c->gr) == GR_SUCCESS);
}

/* Evaluate `e` as an element of K(x).  1 on success, 0 (decline) on any head or
 * atom outside {K-scalar, x, Plus, Times, Power[·, integer]}. */
static int kx_eval(KxCtx* c, const Expr* e, KxRf* dst) {
    nf_elem_t s; nf_elem_init(s, c->nf);
    if (kx_scalar(c, e, s)) {
        int ok = (gr_poly_zero(dst->num, c->gr) == GR_SUCCESS) &&
                 (gr_poly_set_coeff_scalar(dst->num, 0, (gr_srcptr)s, c->gr) == GR_SUCCESS) &&
                 (gr_poly_one(dst->den, c->gr) == GR_SUCCESS);
        nf_elem_clear(s, c->nf);
        return ok;
    }
    nf_elem_clear(s, c->nf);

    if (e->type == EXPR_SYMBOL) {
        if (strcmp(e->data.symbol.name, c->xname) != 0) return 0;
        return (gr_poly_zero(dst->num, c->gr) == GR_SUCCESS) &&
               (gr_poly_set_coeff_si(dst->num, 1, 1, c->gr) == GR_SUCCESS) &&
               (gr_poly_one(dst->den, c->gr) == GR_SUCCESS);        /* dst = x */
    }
    if (e->type != EXPR_FUNCTION) return 0;
    const char* h = fn_head_name(e);
    if (!h) return 0;

    if (h == SYM_Plus || h == SYM_Times) {
        int is_plus = (h[0] == 'P');
        /* dst = 0 (Plus identity) or 1 (Times identity) */
        int ok = (gr_poly_zero(dst->num, c->gr) == GR_SUCCESS) &&
                 (gr_poly_one(dst->den, c->gr) == GR_SUCCESS) &&
                 (is_plus ? 1 : (gr_poly_one(dst->num, c->gr) == GR_SUCCESS));
        KxRf term, acc; kx_rf_init(c, &term); kx_rf_init(c, &acc);
        for (size_t i = 0; i < e->data.function.arg_count && ok; i++) {
            ok = kx_eval(c, e->data.function.args[i], &term);
            if (ok) ok = is_plus ? kx_rf_add(c, &acc, dst, &term)
                                 : kx_rf_mul(c, &acc, dst, &term);
            if (ok) { gr_poly_swap(dst->num, acc.num, c->gr); gr_poly_swap(dst->den, acc.den, c->gr); }
        }
        kx_rf_clear(c, &term); kx_rf_clear(c, &acc);
        return ok;
    }
    if (h == SYM_Power && e->data.function.arg_count == 2) {
        const Expr* ex = e->data.function.args[1];
        if (ex->type != EXPR_INTEGER) return 0;
        KxRf base; kx_rf_init(c, &base);
        int ok = kx_eval(c, e->data.function.args[0], &base) &&
                 kx_rf_pow(c, dst, &base, (long)ex->data.integer);
        kx_rf_clear(c, &base);
        return ok;
    }
    return 0;
}

/* K[x] gr_poly -> Expr (Plus of coeff * x^i with field coefficients). */
static Expr* kx_poly_to_expr(KxCtx* c, const gr_poly_t p) {
    slong len = gr_poly_length(p, c->gr);
    if (len == 0) return expr_new_integer(0);
    Expr** terms = malloc(sizeof(Expr*) * (size_t)len);
    size_t nt = 0;
    nf_elem_t co; nf_elem_init(co, c->nf);
    fmpq_poly_t coords; fmpq_poly_init(coords);
    for (slong i = 0; i < len; i++) {
        if (gr_poly_get_coeff_scalar((gr_ptr)co, p, i, c->gr) != GR_SUCCESS) continue;
        if (nf_elem_is_zero(co, c->nf)) continue;
        nf_elem_get_fmpq_poly(coords, co, c->nf);
        Expr* coeff;
        if (c->bare) {
            /* a + b I as an ordinary Gaussian number */
            fmpq_t a, b; fmpq_init(a); fmpq_init(b);
            fmpq_poly_get_coeff_fmpq(a, coords, 0);
            fmpq_poly_get_coeff_fmpq(b, coords, 1);
            coeff = fmpq_is_zero(b) ? expr_from_fmpq_local(a)
                : expr_new_function(expr_new_symbol(SYM_Plus),
                      (Expr*[]){ expr_from_fmpq_local(a),
                                 expr_new_function(expr_new_symbol(SYM_Times),
                                     (Expr*[]){ expr_from_fmpq_local(b),
                                                expr_new_function(expr_new_symbol(SYM_Complex),
                                                    (Expr*[]){ expr_new_integer(0), expr_new_integer(1) }, 2) }, 2) }, 2);
            fmpq_clear(a); fmpq_clear(b);
        } else coeff = field_group_coeff(coords, c->n, c->theta);
        Expr* term;
        if (i == 0) {
            term = coeff;
        } else {
            Expr* xv = expr_new_symbol(c->xname);
            Expr* xp = (i == 1) ? xv
                     : expr_new_function(expr_new_symbol(SYM_Power),
                           (Expr*[]){ xv, expr_new_integer((int64_t)i) }, 2);
            if (coeff->type == EXPR_INTEGER && coeff->data.integer == 1) {
                expr_free(coeff); term = xp;
            } else {
                term = expr_new_function(expr_new_symbol(SYM_Times),
                           (Expr*[]){ coeff, xp }, 2);
            }
        }
        terms[nt++] = term;
    }
    nf_elem_clear(co, c->nf); fmpq_poly_clear(coords);
    Expr* r = (nt == 0) ? expr_new_integer(0)
            : (nt == 1) ? terms[0]
            : expr_new_function(expr_new_symbol(SYM_Plus), terms, nt);
    free(terms);
    return r;
}

/* Scale num/den (den monic) by one rational so every coordinate of both is an
 * integer and they share no integer content -- the classical num/den form:
 * (-20 + 29 x + ...)/(17 + ... + 49 x^5), not (-20/49 + ...)/(17/49 + ... + x^5). */
static int kx_rf_integral(KxCtx* c, KxRf* r) {
    fmpz_t L, g; fmpz_init(L); fmpz_init(g);
    fmpz_one(L);
    nf_elem_t co; nf_elem_init(co, c->nf);
    fmpq_poly_t q; fmpq_poly_init(q);
    const gr_poly_struct* side[2] = { r->num, r->den };
    for (int pass = 0; pass < 2; pass++)
        for (int k = 0; k < 2; k++)
            for (slong i = 0; i < gr_poly_length(side[k], c->gr); i++) {
                if (gr_poly_get_coeff_scalar((gr_ptr)co, side[k], i, c->gr) != GR_SUCCESS) continue;
                nf_elem_get_fmpq_poly(q, co, c->nf);
                if (pass == 0) fmpz_lcm(L, L, fmpq_poly_denref(q));
                else {
                    /* the coordinates times L are integers: their content */
                    fmpz_t t; fmpz_init(t);
                    for (slong j = 0; j <= fmpq_poly_degree(q); j++) {
                        fmpz_divexact(t, L, fmpq_poly_denref(q));
                        fmpz_mul(t, t, fmpq_poly_numref(q) + j);
                        fmpz_gcd(g, g, t);
                    }
                    fmpz_clear(t);
                }
            }
    int ok = 1;
    if (!fmpz_is_zero(g) && !(fmpz_is_one(L) && fmpz_is_one(g))) {
        fmpq_t s; fmpq_init(s);
        fmpq_set_fmpz_frac(s, L, g);
        gr_ptr sc; GR_TMP_INIT(sc, c->gr);
        ok = gr_set_fmpq(sc, s, c->gr) == GR_SUCCESS &&
             gr_poly_mul_scalar(r->num, r->num, sc, c->gr) == GR_SUCCESS &&
             gr_poly_mul_scalar(r->den, r->den, sc, c->gr) == GR_SUCCESS;
        GR_TMP_CLEAR(sc, c->gr);
        fmpq_clear(s);
    }
    fmpq_poly_clear(q); nf_elem_clear(co, c->nf);
    fmpz_clear(L); fmpz_clear(g);
    return ok;
}

/* s with s*p integral (every coordinate an integer) and primitive. */
static void kx_poly_integral_scale(KxCtx* c, const gr_poly_t p, fmpq_t s) {
    fmpz_t L, g, t; fmpz_init(L); fmpz_init(g); fmpz_init(t);
    fmpz_one(L);
    nf_elem_t co; nf_elem_init(co, c->nf);
    fmpq_poly_t q; fmpq_poly_init(q);
    for (int pass = 0; pass < 2; pass++)
        for (slong i = 0; i < gr_poly_length(p, c->gr); i++) {
            if (gr_poly_get_coeff_scalar((gr_ptr)co, p, i, c->gr) != GR_SUCCESS) continue;
            nf_elem_get_fmpq_poly(q, co, c->nf);
            if (pass == 0) { fmpz_lcm(L, L, fmpq_poly_denref(q)); continue; }
            for (slong j = 0; j <= fmpq_poly_degree(q); j++) {
                fmpz_divexact(t, L, fmpq_poly_denref(q));
                fmpz_mul(t, t, fmpq_poly_numref(q) + j);
                fmpz_gcd(g, g, t);
            }
        }
    if (fmpz_is_zero(g)) fmpz_one(g);
    fmpq_set_fmpz_frac(s, L, g);
    fmpq_poly_clear(q); nf_elem_clear(co, c->nf);
    fmpz_clear(L); fmpz_clear(g); fmpz_clear(t);
}

static int kx_make_monic(KxCtx* c, gr_poly_t p) {
    slong n = gr_poly_length(p, c->gr);
    if (n < 1) return 0;
    nf_elem_t lc; nf_elem_init(lc, c->nf);
    int ok = gr_poly_get_coeff_scalar((gr_ptr)lc, p, n - 1, c->gr) == GR_SUCCESS &&
             !nf_elem_is_zero(lc, c->nf);
    if (ok) {
        nf_elem_inv(lc, lc, c->nf);
        ok = gr_poly_mul_scalar(p, p, (gr_srcptr)lc, c->gr) == GR_SUCCESS;
    }
    nf_elem_clear(lc, c->nf);
    return ok;
}

/* The denominator factors written in `e` (bases of negative integer powers
 * that are polynomials in x over K), monic, distinct; appended to *L. */
static int kx_collect_dens(KxCtx* c, const Expr* e, gr_poly_struct** L, slong* n, slong* cap) {
    if (e->type != EXPR_FUNCTION) return 1;
    const char* h = fn_head_name(e);
    if (h && h == SYM_Power && e->data.function.arg_count == 2 &&
        e->data.function.args[1]->type == EXPR_INTEGER && e->data.function.args[1]->data.integer < 0) {
        KxRf t; kx_rf_init(c, &t);
        int ok = kx_eval(c, e->data.function.args[0], &t);
        if (ok && kx_poly_is_one(c, t.den) && gr_poly_length(t.num, c->gr) > 1 && kx_make_monic(c, t.num)) {
            int dup = 0;
            for (slong i = 0; i < *n && !dup; i++) dup = gr_poly_equal(*L + i, t.num, c->gr) == T_TRUE;
            if (!dup) {
                if (*n == *cap) {
                    *cap = *cap ? 2 * *cap : 8;
                    *L = realloc(*L, (size_t)*cap * sizeof(gr_poly_struct));
                }
                gr_poly_init(*L + *n, c->gr);
                gr_poly_swap(*L + *n, t.num, c->gr);
                (*n)++;
            }
        }
        kx_rf_clear(c, &t);
        if (!ok) return 0;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!kx_collect_dens(c, e->data.function.args[i], L, n, cap)) return 0;
    return 1;
}

/* g = gcd(A, B) for two distinct monic basis candidates, with the cheap exact
 * cases first: two linear ones are coprime, and a linear x + a shares a factor
 * with B exactly when B(-a) = 0 (then it is the gcd).  The Euclidean gcd over
 * K, an inverse per step, was nearly all of a 17-summand Gaussian Together. */
static int kx_pair_gcd(KxCtx* c, gr_poly_t g, const gr_poly_t A, const gr_poly_t B) {
    slong la = gr_poly_length(A, c->gr), lb = gr_poly_length(B, c->gr);
    if (la == 2 && lb == 2) return gr_poly_one(g, c->gr) == GR_SUCCESS;
    if (la == 2 || lb == 2) {
        const gr_poly_struct* L = la == 2 ? A : B;
        const gr_poly_struct* P = la == 2 ? B : A;
        gr_ptr root, val;
        GR_TMP_INIT2(root, val, c->gr);
        int ok = gr_poly_get_coeff_scalar(root, L, 0, c->gr) == GR_SUCCESS &&
                 gr_neg(root, root, c->gr) == GR_SUCCESS &&
                 gr_poly_evaluate(val, P, root, c->gr) == GR_SUCCESS;
        if (ok) {
            if (gr_is_zero(val, c->gr) == T_TRUE) ok = gr_poly_set(g, L, c->gr) == GR_SUCCESS;
            else ok = gr_poly_one(g, c->gr) == GR_SUCCESS;
        }
        GR_TMP_CLEAR2(root, val, c->gr);
        return ok;
    }
    return kx_gcd(c, g, A, B);
}

/* The factored form over K: the reduced, monic denominator written over the
 * gcd-free basis of the input's denominator factors -- Together[1/(x - I) +
 * 1/(x + I)] is (2 x)/((-I + x) (I + x)).  Each factor and the numerator are
 * scaled to integral coordinates, the scalars collected in front.  NULL when
 * the denominator does not decompose over that basis (the expanded form is
 * used then). */
/* How many negative-power nodes e has, stopping at `stop` (kx_collect_dens
 * reads exactly these). */
static int kx_count_dens(const Expr* e, int stop) {
    if (e->type != EXPR_FUNCTION) return 0;
    const char* h = fn_head_name(e);
    int k = 0;
    if (h && h == SYM_Power && e->data.function.arg_count == 2 &&
        e->data.function.args[1]->type == EXPR_INTEGER && e->data.function.args[1]->data.integer < 0)
        k = 1;
    for (size_t i = 0; i < e->data.function.arg_count && k < stop; i++)
        k += kx_count_dens(e->data.function.args[i], stop - k);
    return k;
}

static Expr* kx_factored_expr(KxCtx* c, const Expr* e, KxRf* rf) {
    /* a single denominator piece has no basis to write: decline before
     * converting it again (a degree-65 Gaussian Cancel paid a second
     * conversion of its denominator for nothing) */
    if (kx_count_dens(e, 2) < 2) return NULL;
    gr_poly_struct* L = NULL; slong n = 0, cap = 0;
    gr_poly_t g, q, r, D; gr_poly_init(g, c->gr); gr_poly_init(q, c->gr);
    gr_poly_init(r, c->gr); gr_poly_init(D, c->gr);
    int ok = kx_collect_dens(c, e, &L, &n, &cap) && n > 1;
    /* refine to a gcd-free basis: split any pair with a common factor */
    int again = ok;
    while (again && ok) {
        again = 0;
        for (slong i = 0; i < n && !again && ok; i++)
            for (slong j = i + 1; j < n && !again && ok; j++) {
                if (!kx_pair_gcd(c, g, L + i, L + j)) { ok = 0; break; }
                if (gr_poly_length(g, c->gr) <= 1) continue;
                ok = kx_make_monic(c, g);
                gr_poly_struct parts[2];
                for (int k = 0; k < 2 && ok; k++) {
                    gr_poly_init(parts + k, c->gr);
                    ok = gr_poly_divrem(parts + k, r, L + (k ? j : i), g, c->gr) == GR_SUCCESS &&
                         gr_poly_length(r, c->gr) == 0;
                }
                if (!ok) { gr_poly_clear(parts, c->gr); gr_poly_clear(parts + 1, c->gr); break; }
                /* L[i] := g; L[j] := L[i]/g; append L[j]/g (dropping units) */
                gr_poly_swap(L + i, g, c->gr);
                gr_poly_swap(L + j, parts + 0, c->gr);
                if (n == cap) { cap = cap ? 2 * cap : 8; L = realloc(L, (size_t)cap * sizeof(gr_poly_struct)); }
                gr_poly_init(L + n, c->gr);
                gr_poly_swap(L + n, parts + 1, c->gr);
                n++;
                gr_poly_clear(parts, c->gr); gr_poly_clear(parts + 1, c->gr);
                /* drop constants and duplicates */
                for (slong k = 0; k < n; ) {
                    int drop = gr_poly_length(L + k, c->gr) <= 1;
                    for (slong m = 0; m < k && !drop; m++) drop = gr_poly_equal(L + m, L + k, c->gr) == T_TRUE;
                    if (drop) { gr_poly_clear(L + k, c->gr); L[k] = L[n - 1]; n--; }
                    else { if (gr_poly_length(L + k, c->gr) > 1) kx_make_monic(c, L + k); k++; }
                }
                again = 1;
            }
    }
    slong* ex = ok ? calloc((size_t)(n ? n : 1), sizeof(slong)) : NULL;
    if (ok) ok = ex && gr_poly_set(D, rf->den, c->gr) == GR_SUCCESS && kx_make_monic(c, D);
    gr_ptr root, val;
    GR_TMP_INIT2(root, val, c->gr);
    for (slong i = 0; i < n && ok; i++) {
        /* a linear element x + a divides D exactly when D(-a) = 0: test by
         * evaluation, so the attempt that fails is not a division over K */
        int lin = gr_poly_length(L + i, c->gr) == 2;
        if (lin) ok = gr_poly_get_coeff_scalar(root, L + i, 0, c->gr) == GR_SUCCESS &&
                      gr_neg(root, root, c->gr) == GR_SUCCESS;
        while (ok && gr_poly_length(D, c->gr) > 1) {
            if (lin) {
                if (gr_poly_evaluate(val, D, root, c->gr) != GR_SUCCESS) { ok = 0; break; }
                if (gr_is_zero(val, c->gr) != T_TRUE) break;
            }
            if (gr_poly_divrem(q, r, D, L + i, c->gr) != GR_SUCCESS) { ok = 0; break; }
            if (gr_poly_length(r, c->gr) != 0) break;
            gr_poly_swap(D, q, c->gr);
            ex[i]++;
        }
    }
    GR_TMP_CLEAR2(root, val, c->gr);
    Expr* out = NULL;
    int used = 0;
    for (slong i = 0; i < n; i++) if (ex && ex[i]) used++;
    if (ok && gr_poly_length(D, c->gr) == 1 && used > 1) {
        /* value = num/den = num/(lc(den) prod b^e): the numerator scaled by
         * 1/lc(den), every piece made integral, the scalars in front */
        nf_elem_t lc; nf_elem_init(lc, c->nf);
        slong dl = gr_poly_length(rf->den, c->gr);
        gr_poly_t N; gr_poly_init(N, c->gr);
        ok = gr_poly_get_coeff_scalar((gr_ptr)lc, rf->den, dl - 1, c->gr) == GR_SUCCESS &&
             !nf_elem_is_zero(lc, c->nf);
        if (ok) {
            nf_elem_inv(lc, lc, c->nf);
            ok = gr_poly_mul_scalar(N, rf->num, (gr_srcptr)lc, c->gr) == GR_SUCCESS;
        }
        fmpq_t s, k, ct; fmpq_init(s); fmpq_init(k); fmpq_init(ct);
        fmpq_one(ct);
        gr_ptr sc; GR_TMP_INIT(sc, c->gr);
        size_t na = 0;
        Expr** a = malloc((size_t)(n + 2) * sizeof(Expr*));
        if (ok) {
            kx_poly_integral_scale(c, N, s);
            ok = gr_set_fmpq(sc, s, c->gr) == GR_SUCCESS && gr_poly_mul_scalar(N, N, sc, c->gr) == GR_SUCCESS;
            fmpq_div(ct, ct, s);
            a[na++] = kx_poly_to_expr(c, N);
        }
        for (slong i = 0; i < n && ok; i++) {
            if (!ex[i]) continue;
            kx_poly_integral_scale(c, L + i, s);
            ok = gr_set_fmpq(sc, s, c->gr) == GR_SUCCESS &&
                 gr_poly_mul_scalar(L + i, L + i, sc, c->gr) == GR_SUCCESS;
            fmpq_pow_si(k, s, ex[i]);
            fmpq_mul(ct, ct, k);
            a[na++] = expr_new_function(expr_new_symbol(SYM_Power),
                (Expr*[]){ kx_poly_to_expr(c, L + i), expr_new_integer(-(int64_t)ex[i]) }, 2);
        }
        if (ok) {
            if (!fmpq_is_one(ct)) a[na++] = expr_from_fmpq_local(ct);
            out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), a, na));
        } else for (size_t i = 0; i < na; i++) expr_free(a[i]);
        free(a);
        GR_TMP_CLEAR(sc, c->gr);
        fmpq_clear(s); fmpq_clear(k); fmpq_clear(ct);
        gr_poly_clear(N, c->gr);
        nf_elem_clear(lc, c->nf);
    }
    free(ex);
    for (slong i = 0; i < n; i++) gr_poly_clear(L + i, c->gr);
    free(L);
    gr_poly_clear(g, c->gr); gr_poly_clear(q, c->gr); gr_poly_clear(r, c->gr); gr_poly_clear(D, c->gr);
    return out;
}

/* Shared core for the field Together/Cancel: reduce `e` to a single num/den over
 * K(x) natively and return num*den^-1 (evaluator-canonicalised).  NULL on any
 * decline (not a univariate single-field fraction, or a gr failure). */
static Expr* flint_field_reduce_core(const Expr* e) {
    if (!e || !expr_has_denominator(e)) return NULL;
    const Expr* theta = NULL; int gaussian = 0;
    VarSet gens;
    if (!field_frac_candidate(e, &theta, &gaussian, &gens)) { varset_free(&gens); return NULL; }
    if (gens.count != 1) { varset_free(&gens); return NULL; }   /* univariate only */
    char* xname = mathilda_strdup(gens.names[0]);
    varset_free(&gens);
    if (!xname) return NULL;

    KxCtx c;
    if (!kx_ctx_init(&c, theta, gaussian, xname)) { free(xname); return NULL; }

    KxRf rf; kx_rf_init(&c, &rf);
    Expr* out = NULL;
    int evald = kx_eval(&c, e, &rf) && kx_rf_reduce(&c, &rf);
    if (evald && c.bare && ratfun_factored_form()) out = kx_factored_expr(&c, e, &rf);
    if (!out && evald && kx_rf_integral(&c, &rf)) {
        Expr* num = kx_poly_to_expr(&c, rf.num);
        Expr* den = kx_poly_to_expr(&c, rf.den);
        Expr* r;
        if (den->type == EXPR_INTEGER && den->data.integer == 1) {
            expr_free(den); r = num;
        } else {
            Expr* deninv = expr_new_function(expr_new_symbol(SYM_Power),
                (Expr*[]){ den, expr_new_integer(-1) }, 2);
            r = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ num, deninv }, 2);
        }
        out = eval_and_free(r);
    }
    kx_rf_clear(&c, &rf);
    kx_ctx_clear(&c);
    free(xname);
    return out;
}

Expr* flint_field_together(const Expr* e) {
    return flint_field_reduce_core(e);
}

Expr* flint_field_cancel(const Expr* e) {
    /* Cancel, unlike Together, leaves a sum of fractions uncombined; only fire on
     * a single fraction (no denominator inside a Plus), matching flint_rational_cancel. */
    if (e && denom_inside_plus(e)) return NULL;
    return flint_field_reduce_core(e);
}

/* Partial fractions in x over K = Q(theta), one variable (Gaussian or
 * AlgebraicNumber coefficients): reduce in K(x), factor the denominator over K
 * (the Trager engine, flint_trager.c), then the CRT split and P-adic digits in
 * gr_poly over the number field.  NULL (decline) when the input is not a
 * single-variable K(x) fraction, the denominator has no algebraic coefficient
 * (it is factored over Q then: Apart[I/(x^2 + 1)] stays), or any step fails. */
Expr* flint_field_apart(const Expr* e, const Expr* var) {
    if (!e || !var || var->type != EXPR_SYMBOL || !expr_has_denominator(e)) return NULL;
    const Expr* theta = NULL; int gaussian = 0;
    VarSet gens;
    if (!field_frac_candidate(e, &theta, &gaussian, &gens)) { varset_free(&gens); return NULL; }
    int one = gens.count == 1 && strcmp(gens.names[0], var->data.symbol.name) == 0;
    varset_free(&gens);
    if (!one) return NULL;
    const char* xname = var->data.symbol.name;
    KxCtx c;
    if (!kx_ctx_init(&c, theta, gaussian, xname)) return NULL;
    gr_ctx_struct* K = c.gr;
    KxRf rf; kx_rf_init(&c, &rf);
    Expr* out = NULL;
    Expr* fl = NULL;
    size_t nf = 0;
    gr_poly_struct* P = NULL; gr_poly_struct* Pk = NULL; slong* ks = NULL;
    gr_poly_t N, Qp, R, mi, g, s, t, B, cur, quo, rem, D;
    gr_poly_init(N, K); gr_poly_init(Qp, K); gr_poly_init(R, K); gr_poly_init(mi, K);
    gr_poly_init(g, K); gr_poly_init(s, K); gr_poly_init(t, K); gr_poly_init(B, K);
    gr_poly_init(cur, K); gr_poly_init(quo, K); gr_poly_init(rem, K); gr_poly_init(D, K);
    int ok = kx_eval(&c, e, &rf) && kx_rf_reduce(&c, &rf) && gr_poly_length(rf.den, K) > 1;
    if (ok) {
        /* factor over K itself, even when the denominator alone is rational:
         * Apart[I/(x^2 + 1), x] splits over Q(i) */
        Expr* dexpr = eval_and_free(kx_poly_to_expr(&c, rf.den));
        Expr* gen = expr_copy((Expr*)theta);
        fl = flint_factor_over_field(dexpr, &gen, 1);
        expr_free(gen);
        expr_free(dexpr);
        ok = fl && fl->type == EXPR_FUNCTION && fl->data.function.arg_count >= 2;
    }
    if (ok) {
        /* den = c0 * prod f_i^e_i: N' = num / c0, D' = prod f_i^e_i */
        nf = fl->data.function.arg_count - 1;
        P = malloc(nf * sizeof(gr_poly_struct)); Pk = malloc(nf * sizeof(gr_poly_struct));
        ks = malloc(nf * sizeof(slong));
        nf_elem_t c0; nf_elem_init(c0, c.nf);
        ok = P && Pk && ks && kx_scalar(&c, fl->data.function.args[0], c0) && !nf_elem_is_zero(c0, c.nf);
        if (ok) {
            nf_elem_inv(c0, c0, c.nf);
            ok = gr_poly_mul_scalar(N, rf.num, (gr_srcptr)c0, K) == GR_SUCCESS &&
                 gr_poly_one(D, K) == GR_SUCCESS;
        }
        nf_elem_clear(c0, c.nf);
        for (size_t i = 0; i < nf; i++) { gr_poly_init(P + i, K); gr_poly_init(Pk + i, K); }
        for (size_t i = 0; i < nf && ok; i++) {
            const Expr* pr = fl->data.function.args[i + 1];
            ok = pr->type == EXPR_FUNCTION && pr->data.function.arg_count == 2 &&
                 pr->data.function.args[1]->type == EXPR_INTEGER;
            if (!ok) break;
            ks[i] = (slong)pr->data.function.args[1]->data.integer;
            KxRf f; kx_rf_init(&c, &f);
            ok = kx_eval(&c, pr->data.function.args[0], &f) && kx_poly_is_one(&c, f.den) &&
                 gr_poly_set(P + i, f.num, K) == GR_SUCCESS &&
                 bridge_grpow_ok(P + i, (ulong)ks[i]) &&
                 gr_poly_pow_ui(Pk + i, P + i, (ulong)ks[i], K) == GR_SUCCESS &&
                 gr_poly_mul(D, D, Pk + i, K) == GR_SUCCESS;
            kx_rf_clear(&c, &f);
        }
        ok = ok && gr_poly_divrem(Qp, R, N, D, K) == GR_SUCCESS;
    }
    size_t cap = 16, nt = 0;
    Expr** terms = malloc(cap * sizeof(Expr*));
    if (ok && gr_poly_length(Qp, K) > 0) terms[nt++] = kx_poly_to_expr(&c, Qp);
    for (size_t i = 0; i < nf && ok; i++) {
        int st = GR_SUCCESS;
        st |= gr_poly_div(mi, D, Pk + i, K);
        st |= MATHILDA_GR_POLY_XGCD(g, s, t, Pk + i, mi, K);    /* s Pk + t mi = 1 */
        st |= gr_poly_mul(B, R, t, K);
        st |= gr_poly_rem(B, B, Pk + i, K);
        st |= gr_poly_set(cur, B, K);
        if (st != GR_SUCCESS) { ok = 0; break; }
        for (slong d = 0; d < ks[i] && ok; d++) {
            if (gr_poly_divrem(quo, rem, cur, P + i, K) != GR_SUCCESS) { ok = 0; break; }
            gr_poly_swap(cur, quo, K);
            if (gr_poly_length(rem, K) == 0) continue;
            Expr* den = expr_new_function(expr_new_symbol(SYM_Power),
                (Expr*[]){ expr_copy(fl->data.function.args[i + 1]->data.function.args[0]),
                           expr_new_integer(-(int64_t)(ks[i] - d)) }, 2);
            if (nt == cap) { cap *= 2; terms = realloc(terms, cap * sizeof(Expr*)); }
            terms[nt++] = expr_new_function(expr_new_symbol(SYM_Times),
                (Expr*[]){ kx_poly_to_expr(&c, rem), den }, 2);
        }
    }
    if (ok) out = nt == 0 ? expr_new_integer(0)
                : eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), terms, nt));
    else for (size_t i = 0; i < nt; i++) expr_free(terms[i]);
    free(terms);
    if (P) for (size_t i = 0; i < nf; i++) { gr_poly_clear(P + i, K); gr_poly_clear(Pk + i, K); }
    free(P); free(Pk); free(ks);
    gr_poly_clear(N, K); gr_poly_clear(Qp, K); gr_poly_clear(R, K); gr_poly_clear(mi, K);
    gr_poly_clear(g, K); gr_poly_clear(s, K); gr_poly_clear(t, K); gr_poly_clear(B, K);
    gr_poly_clear(cur, K); gr_poly_clear(quo, K); gr_poly_clear(rem, K); gr_poly_clear(D, K);
    if (fl) expr_free(fl);
    kx_rf_clear(&c, &rf);
    kx_ctx_clear(&c);
    return out;
}

/*
 * FLINT-native partial fraction decomposition of a proper rational function
 * R / (C * prod_i p_i^{k_i}) over Q, where the p_i are the distinct irreducible
 * factors (as Exprs), k_i their multiplicities, and C the numeric leading
 * content.  Returns the fractional part
 *      sum_i sum_{j=1}^{k_i} A_{ij} / p_i^j ,   deg(A_{ij}) < deg(p_i),
 * as an unsimplified Expr (the caller adds the polynomial part Q and lets the
 * evaluator canonicalise), matching the classical RowReduce Apart output
 * exactly.
 *
 * Method (all in fmpq_poly, O(M(n)) — no evaluator round-trip):
 *   1. Distinct-factor split via CRT.  With q_i = p_i^{k_i}, D = prod q_i and
 *      m_i = D/q_i, solve R/C = sum_i B_i * m_i by B_i = (R/C)*(m_i^{-1} mod q_i)
 *      mod q_i, where m_i^{-1} mod q_i is the xgcd cofactor of m_i (q_i, m_i are
 *      coprime, so the monic gcd is 1).  Then R/(C·D) = sum_i B_i/q_i.
 *   2. p_i-adic expansion.  Writing B_i = c_0 + c_1 p_i + ... + c_{k-1} p_i^{k-1}
 *      by iterated division, B_i/p_i^{k} = sum_j c_{k-j}/p_i^j, so A_{ij}=c_{k-j}.
 *
 * Gate: every operand must convert into Q(var) — a coefficient carrying another
 * symbol, a radical, or a fractional power makes expr_accum_fmpq_poly fail, and
 * the function returns NULL so the classical (multivariate-capable) RowReduce
 * path runs.  Returns NULL without FLINT.
 */
Expr* flint_apart_over_q(const Expr* R, const Expr* const* bases,
                         const int64_t* ks, int m,
                         const Expr* C, const char* var) {
    if (m < 1) return NULL;

    /* R' = R / C as fmpq_poly over Q(var); C must be a nonzero constant. */
    fmpq_poly_t Rp, Cp;
    fmpq_poly_init(Rp); fmpq_poly_init(Cp);
    if (!expr_accum_fmpq_poly(R, var, Rp) ||
        !expr_accum_fmpq_poly(C, var, Cp) ||
        fmpq_poly_degree(Cp) > 0) {
        fmpq_poly_clear(Rp); fmpq_poly_clear(Cp); return NULL;
    }
    fmpq_t cval; fmpq_init(cval);
    fmpq_poly_get_coeff_fmpq(cval, Cp, 0);
    fmpq_poly_clear(Cp);
    if (fmpq_is_zero(cval)) { fmpq_clear(cval); fmpq_poly_clear(Rp); return NULL; }
    fmpq_poly_scalar_div_fmpq(Rp, Rp, cval);
    fmpq_clear(cval);

    /* Convert the irreducible bases p_i and form q_i = p_i^{k_i}. */
    fmpq_poly_struct* P  = malloc((size_t)m * sizeof(fmpq_poly_struct));
    fmpq_poly_struct* Qi = malloc((size_t)m * sizeof(fmpq_poly_struct));
    int ok = 1, ninit = 0;
    for (int i = 0; i < m; i++) {
        fmpq_poly_init(&P[i]); fmpq_poly_init(&Qi[i]); ninit = i + 1;
        if (ks[i] < 1 || !expr_accum_fmpq_poly(bases[i], var, &P[i]) ||
            fmpq_poly_degree(&P[i]) < 1) { ok = 0; break; }
        fmpq_poly_pow(&Qi[i], &P[i], (ulong)ks[i]);
    }

    Expr* result = NULL;
    if (ok) {
        fmpq_poly_t D; fmpq_poly_init(D); fmpq_poly_one(D);
        for (int i = 0; i < m; i++) fmpq_poly_mul(D, D, &Qi[i]);

        fmpq_poly_t mi, g, s, t, Bi, cur, quot, rem;
        fmpq_poly_init(mi); fmpq_poly_init(g); fmpq_poly_init(s);
        fmpq_poly_init(t);  fmpq_poly_init(Bi); fmpq_poly_init(cur);
        fmpq_poly_init(quot); fmpq_poly_init(rem);

        size_t cap = 8, nterms = 0;
        Expr** terms = malloc(cap * sizeof(Expr*));

        for (int i = 0; i < m; i++) {
            /* B_i = (R' * (m_i^{-1} mod q_i)) mod q_i. */
            fmpq_poly_div(mi, D, &Qi[i]);            /* m_i = D / q_i (exact) */
            fmpq_poly_xgcd(g, s, t, &Qi[i], mi);     /* s q_i + t m_i = 1     */
            fmpq_poly_mul(Bi, Rp, t);
            fmpq_poly_rem(Bi, Bi, &Qi[i]);
            /* p_i-adic digits c_0..c_{k-1}; A_{ij} = c_{k-j}. */
            fmpq_poly_set(cur, Bi);
            int64_t k = ks[i];
            Expr** cexpr = malloc((size_t)k * sizeof(Expr*));
            for (int64_t d = 0; d < k; d++) {
                fmpq_poly_divrem(quot, rem, cur, &P[i]);
                cexpr[d] = fmpq_poly_to_expr_x(rem, var);
                fmpq_poly_set(cur, quot);
            }
            for (int64_t j = 1; j <= k; j++) {
                Expr* Aij = cexpr[k - j];            /* ownership transferred */
                if (Aij->type == EXPR_INTEGER && Aij->data.integer == 0) {
                    expr_free(Aij); continue;
                }
                Expr* denom = (j == 1)
                    ? expr_copy((Expr*)bases[i])
                    : expr_new_function(expr_new_symbol(SYM_Power),
                          (Expr*[]){ expr_copy((Expr*)bases[i]),
                                     expr_new_integer(j) }, 2);
                Expr* inv = expr_new_function(expr_new_symbol(SYM_Power),
                        (Expr*[]){ denom, expr_new_integer(-1) }, 2);
                Expr* term = expr_new_function(expr_new_symbol(SYM_Times),
                        (Expr*[]){ Aij, inv }, 2);
                if (nterms == cap) { cap *= 2; terms = realloc(terms, cap * sizeof(Expr*)); }
                terms[nterms++] = term;
            }
            free(cexpr);
        }

        if (nterms == 0)      result = expr_new_integer(0);
        else if (nterms == 1) result = terms[0];
        else result = expr_new_function(expr_new_symbol(SYM_Plus), terms, nterms);
        free(terms);

        fmpq_poly_clear(D);  fmpq_poly_clear(mi);  fmpq_poly_clear(g);
        fmpq_poly_clear(s);  fmpq_poly_clear(t);   fmpq_poly_clear(Bi);
        fmpq_poly_clear(cur); fmpq_poly_clear(quot); fmpq_poly_clear(rem);
    }

    for (int i = 0; i < ninit; i++) { fmpq_poly_clear(&P[i]); fmpq_poly_clear(&Qi[i]); }
    free(P); free(Qi);
    fmpq_poly_clear(Rp);
    return result;
}

/* ================================================================== */
/*  Genuine-algebraic parametric tower: reduction over Q(params)[gens] */
/*                                                                     */
/*  Handles rational functions over the field                          */
/*      K = Q(t_1..t_p)(alpha_1, ..., alpha_r)                         */
/*  where each generator alpha_l is a *genuine* algebraic element that  */
/*  the sqrt-only parametric path and the constant-radicand            */
/*  number-field path both reject:                                     */
/*    - a radical Power[base, p/q] of ANY index q >= 2 (cube roots      */
/*      included) whose radicand `base` carries a free symbol (a        */
/*      polynomial / symbol radicand, e.g. (x(1-x)(1-k x))^(1/3),       */
/*      k^(1/3)); and                                                   */
/*    - a root of unity (-1)^(p/q).                                     */
/*                                                                     */
/*  K is modelled as the quotient ring  Q[params, gens] / I  with       */
/*      I = ( gen_l^{Q_l} - radicand_l,  Phi_{2Q}(omega),  ... ).       */
/*  Each minimal polynomial is monic in its own, distinct generator, so */
/*  ordering the generators as the leading LEX variables makes the set  */
/*  a Groebner basis (Buchberger's first criterion: pairwise-coprime    */
/*  leading monomials), and fmpz_mpoly_divrem_ideal returns the         */
/*  canonical normal form. An expression E, written N/D over            */
/*  Q[params,gens], is zero in K iff N reduces to 0 modulo I -- a        */
/*  sound rigorous zero test (also complete when the minimal polynomials */
/*  are irreducible, which holds for a non-perfect-power radicand and    */
/*  for Phi_N). No inversion / primes / CRT are needed for this         */
/*  reduction; it is what lets Together / Cancel / Simplify collapse a   */
/*  verified-zero algebraic identity (e.g. D[Integrate[f],x]-f) to 0    */
/*  by construction, without ever consulting a numeric zero oracle.     */
/* ================================================================== */

#define GENALG_MAXGEN 8
/* Atom-mode budget (ga_prepare). The 300-case sweep tools/simplify_atoms/gen.m
 * peaks at dim 8 with 4 parameters; integrate_gr132's contour-residue
 * integrands reach dim 16 with 9 parameters at ~0.5 s per attempt, repeated
 * through the Simplify search (3.7 s -> 28 s). */
#define GA_ATOMS_MAXDIM   8    /* atom mode: algebraic dimension cap         */
#define GA_ATOMS_MAXPARAM 6    /* atom mode: parameters (atoms + symbols) cap */

typedef struct {
    int   is_rou;      /* root of unity (base == -1): reduce mod Phi_{2Q}    */
    long  Q;           /* index: gen = base^(1/Q), gen^Q = base              */
    Expr* base_exp;    /* Expand[radicand], owned (NULL for a root of unity) */
    int   genuine;     /* radicand carries a free symbol (the new regime)    */
    /* ga_prepare only (all zero / NULL for the plain ga_walk users): */
    int   elim;        /* bare-symbol radicand s: s -> gen^Q everywhere, and
                        * gen is a transcendental PARAMETER, not algebraic  */
    Expr* rad;         /* relation right-hand side: the radicand with inner
                        * radicals / eliminated symbols substituted (and
                        * scaled, see `scale`) -- a polynomial, owned        */
    Expr* base_orig;   /* the radicand as the input first spelled it, used to
                        * read the radical back (ga_prepare only), owned   */
    Expr* scale;       /* generator-free denominator D of the substituted
                        * radicand N/D: the generator then stands for
                        * D*base^(1/Q), whose Q-th power N*D^(Q-1) is a
                        * polynomial (monic relation), owned, or NULL       */
    char  name[24];    /* fresh generator symbol, never leaks into output    */
} GAGen;

typedef struct {
    GAGen gens[GENALG_MAXGEN];
    int   ngen;
    int   bad;         /* out-of-scope construct (inexact real, > MAXGEN, …) */
    int   eliminate;   /* mark bare-symbol radicands for elimination         */
    int   prep;        /* ga_prepare: keep each radicand's input spelling    */
} GADetect;

static void ga_free(GADetect* st) {
    for (int i = 0; i < st->ngen; i++) {
        if (st->gens[i].base_exp) { expr_free(st->gens[i].base_exp); st->gens[i].base_exp = NULL; }
        if (st->gens[i].rad)      { expr_free(st->gens[i].rad);      st->gens[i].rad = NULL; }
        if (st->gens[i].scale)    { expr_free(st->gens[i].scale);    st->gens[i].scale = NULL; }
        if (st->gens[i].base_orig) { expr_free(st->gens[i].base_orig); st->gens[i].base_orig = NULL; }
    }
}

/* Expand[base] -> canonical radicand, so two printed forms of the same
 * polynomial (e.g. x(1-x)(1-k x) and x(-1+x)(-1+k x)) map to one generator. */
static Expr* ga_expand(const Expr* base) {
    Expr* c = expr_copy((Expr*)base);
    Expr* args[1] = { c };
    Expr* call = expr_new_function(expr_new_symbol(SYM_Expand), args, 1);
    return eval_and_free(call);
}

/* A built-in constant (Pi, E, GoldenRatio, ...) or any protected symbol is never
 * eliminated: E in particular also heads exponentials E^x, whose non-integer
 * exponent the substitution s -> gen^Q could not carry. */
static int ga_is_reserved_symbol(const char* name) {
    SymbolDef* d = symtab_lookup(name);
    return d && (d->attributes & (ATTR_CONSTANT | ATTR_PROTECTED));
}

static size_t ga_leaves(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return 1;
    size_t n = ga_leaves(e->data.function.head);
    for (size_t i = 0; i < e->data.function.arg_count; i++) n += ga_leaves(e->data.function.args[i]);
    return n;
}

/* Find an existing generator (root of unity: the single omega; algebraic: same
 * expanded radicand) and merge its index via lcm, or add a new one. Takes
 * ownership of base_exp (freed on merge/failure). Returns the generator index. */
static int ga_find_or_add(GADetect* st, int is_rou, long q, Expr* base_exp,
                          const Expr* base) {
    for (int i = 0; i < st->ngen; i++) {
        if (is_rou && st->gens[i].is_rou) {
            st->gens[i].Q = lcm_l(st->gens[i].Q, q);
            if (base_exp) expr_free(base_exp);
            return i;
        }
        if (!is_rou && !st->gens[i].is_rou && base_exp && st->gens[i].base_exp &&
            expr_eq(st->gens[i].base_exp, base_exp)) {
            st->gens[i].Q = lcm_l(st->gens[i].Q, q);
            expr_free(base_exp);
            return i;
        }
    }
    if (st->ngen >= GENALG_MAXGEN) { st->bad = 1; if (base_exp) expr_free(base_exp); return -1; }
    int i = st->ngen++;
    st->gens[i].is_rou   = is_rou;
    st->gens[i].Q        = q;
    st->gens[i].base_exp = base_exp;
    st->gens[i].genuine  = 0;
    st->gens[i].elim     = 0;
    st->gens[i].rad      = NULL;
    st->gens[i].scale    = NULL;
    /* Read back with the input spelling (so Times merges it with the input's
     * own occurrences) unless the expanded radicand is strictly smaller: an
     * unexpanded spelling can hide a short radicand entirely --
     * (Cos[x] + I Sin[x]) (6 - I E^(I x) + ...)/2 is 3 + Sin[x]. */
    st->gens[i].base_orig = NULL;
    if (st->prep && base)
        st->gens[i].base_orig = expr_copy((Expr*)
            ((base_exp && ga_leaves(base_exp) < ga_leaves(base)) ? base_exp : base));
    snprintf(st->gens[i].name, sizeof st->gens[i].name, "$galg%d$", i);
    if (!is_rou && base_exp) {
        VarSet tmp; memset(&tmp, 0, sizeof tmp);
        collect_all_symbols(base_exp, &tmp);
        st->gens[i].genuine = (tmp.count > 0);
        varset_free(&tmp);
        st->gens[i].elim = st->eliminate && base_exp->type == EXPR_SYMBOL &&
                           !ga_is_reserved_symbol(base_exp->data.symbol.name);
    }
    return i;
}

/* Walk `e` collecting the algebraic generators and marking out-of-scope forms. */
static void ga_walk(const Expr* e, GADetect* st) {
    if (st->bad || !e) return;
    if (e->type == EXPR_REAL) { st->bad = 1; return; }
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) { st->bad = 1; return; }
#endif
    if (e->type != EXPR_FUNCTION) return;   /* integers / symbols / strings: fine */
    const char* h = fn_head_name(e);
    if (h && h == SYM_Power && e->data.function.arg_count == 2) {
        const Expr* base = e->data.function.args[0];
        const Expr* exp  = e->data.function.args[1];
        long p, q;
        if (ps_as_ratio(exp, &p, &q) && q >= 2) {
            if (base->type == EXPR_INTEGER && base->data.integer == -1) {
                ga_find_or_add(st, 1, q, NULL, NULL);    /* root of unity */
                return;                                  /* constant base */
            }
            Expr* be = ga_expand(base);
            if (!be) { st->bad = 1; return; }
            ga_find_or_add(st, 0, q, be, base);          /* takes ownership of be */
            ga_walk(base, st);                           /* nested radicals */
            return;
        }
    }
    ga_walk(e->data.function.head, st);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        ga_walk(e->data.function.args[i], st);
}

/* Cheap pre-scan: any radical Power[_, Rational[p, q>=2]] present? */
static int ga_has_candidate(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return 0;
    const char* h = fn_head_name(e);
    if (h && h == SYM_Power && e->data.function.arg_count == 2) {
        long p, q;
        if (ps_as_ratio(e->data.function.args[1], &p, &q) && q >= 2) return 1;
    }
    if (ga_has_candidate(e->data.function.head)) return 1;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (ga_has_candidate(e->data.function.args[i])) return 1;
    return 0;
}

/* Generator index of the radical Power[base, _] (root of unity: the omega;
 * otherwise the generator with the same expanded radicand), or -1. */
static int ga_lookup(const Expr* base, const GADetect* st) {
    if (base->type == EXPR_INTEGER && base->data.integer == -1) {
        for (int i = 0; i < st->ngen; i++)
            if (st->gens[i].is_rou) return i;
        return -1;
    }
    int gi = -1;
    Expr* be = ga_expand(base);
    if (be) {
        for (int i = 0; i < st->ngen; i++)
            if (!st->gens[i].is_rou && st->gens[i].base_exp &&
                expr_eq(st->gens[i].base_exp, be)) { gi = i; break; }
        expr_free(be);
    }
    return gi;
}

/* Replace each radical / root of unity by the matching generator raised to the
 * corresponding power: Power[base, p/q] -> gen^(p * Q/q), (-1)^(p/q) -> omega^….
 * Under elimination a bare radicand symbol s also becomes gen^Q, and a scaled
 * generator (gen = D base^(1/Q)) enters as (gen / D)^k. */
static Expr* ga_subst_in(const Expr* e, const GADetect* st) {
    if (e->type == EXPR_SYMBOL) {
        for (int i = 0; i < st->ngen; i++)
            if (st->gens[i].elim &&
                strcmp(st->gens[i].base_exp->data.symbol.name, e->data.symbol.name) == 0) {
                Expr* pa[2] = { expr_new_symbol(st->gens[i].name), expr_new_integer(st->gens[i].Q) };
                return expr_new_function(expr_new_symbol(SYM_Power), pa, 2);
            }
        return expr_copy((Expr*)e);
    }
    if (e->type == EXPR_FUNCTION) {
        const char* h = fn_head_name(e);
        if (h && h == SYM_Power && e->data.function.arg_count == 2) {
            const Expr* base = e->data.function.args[0];
            const Expr* exp  = e->data.function.args[1];
            long p, q;
            if (ps_as_ratio(exp, &p, &q) && q >= 2) {
                int gi = ga_lookup(base, st);
                if (gi >= 0) {
                    long ge = p * (st->gens[gi].Q / q);
                    Expr* g = expr_new_symbol(st->gens[gi].name);
                    if (ge != 1) {
                        Expr* pa[2] = { g, expr_new_integer(ge) };
                        g = expr_new_function(expr_new_symbol(SYM_Power), pa, 2);
                    }
                    if (st->gens[gi].scale) {
                        Expr* da[2] = { expr_copy(st->gens[gi].scale), expr_new_integer(-ge) };
                        Expr* ta[2] = { g, expr_new_function(expr_new_symbol(SYM_Power), da, 2) };
                        g = expr_new_function(expr_new_symbol(SYM_Times), ta, 2);
                    }
                    return g;
                }
            }
        }
        size_t n = e->data.function.arg_count;
        Expr** args = malloc(sizeof(Expr*) * (n ? n : 1));
        for (size_t i = 0; i < n; i++) args[i] = ga_subst_in(e->data.function.args[i], st);
        /* A symbol head (Plus, f, ...) is a head, never a radicand variable. */
        Expr* head = (e->data.function.head->type == EXPR_SYMBOL)
                         ? expr_copy(e->data.function.head)
                         : ga_subst_in(e->data.function.head, st);
        Expr* r = expr_new_function(head, args, n);
        free(args);
        return r;
    }
    return expr_copy((Expr*)e);
}

/* Cyclotomic minimal polynomial Phi_N(gen) as an fmpz_mpoly (monic in gen). */
static int ga_build_cyclotomic_relation(fmpz_mpoly_t B, slong genvar, long N,
                                        const fmpz_mpoly_ctx_t mctx) {
    fmpz_poly_t cy; fmpz_poly_init(cy);
    fmpz_poly_cyclotomic(cy, (ulong)N);
    slong d = fmpz_poly_degree(cy);
    fmpz_mpoly_zero(B, mctx);
    fmpz_mpoly_t gp, term; fmpz_mpoly_init(gp, mctx); fmpz_mpoly_init(term, mctx);
    fmpz_t c; fmpz_init(c);
    for (slong i = 0; i <= d; i++) {
        fmpz_poly_get_coeff_fmpz(c, cy, i);
        if (fmpz_is_zero(c)) continue;
        fmpz_mpoly_gen(gp, genvar, mctx);
        fmpz_mpoly_pow_ui(gp, gp, (ulong)i, mctx);
        fmpz_mpoly_scalar_mul_fmpz(term, gp, c, mctx);
        fmpz_mpoly_add(B, B, term, mctx);
    }
    fmpz_clear(c); fmpz_mpoly_clear(gp, mctx); fmpz_mpoly_clear(term, mctx);
    fmpz_poly_clear(cy);
    return 1;
}

/* Degree of generator i over Q(params): radical -> Q; root of unity ->
 * deg Phi_{2Q} = eulerphi(2Q). */
static long ga_gen_dim(const GAGen* g) {
    if (!g->is_rou) return g->Q;
    fmpz_poly_t cy; fmpz_poly_init(cy);
    fmpz_poly_cyclotomic(cy, (ulong)(2 * g->Q));
    long d = (long)fmpz_poly_degree(cy);
    fmpz_poly_clear(cy);
    return d < 1 ? 1 : d;
}

/* Radical / root-of-unity Expr for generator i (used when reading the
 * canonical form back out): radical -> base^(1/Q), root of unity -> (-1)^(1/Q). */
static Expr* ga_radical_of(const GAGen* g) {
    Expr* base = g->is_rou ? expr_new_integer(-1)
               : expr_copy(g->base_orig ? g->base_orig : g->base_exp);
    Expr* ex   = expr_new_function(expr_new_symbol(SYM_Rational),
                    (Expr*[]){ expr_new_integer(1), expr_new_integer(g->Q) }, 2);
    return expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ base, ex }, 2);
}

/* Replace every generator symbol ($galgN$) in `e` by its radical form. With
 * `use_scale`, a scaled generator h reads back as D * radical (D itself read
 * back); without, as the plain radical (the caller has folded D in already). */
static Expr* ga_subst_back_ex(const Expr* e, const GADetect* st, int use_scale) {
    if (e->type == EXPR_SYMBOL) {
        for (int i = 0; i < st->ngen; i++)
            if (strcmp(e->data.symbol.name, st->gens[i].name) == 0) {
                Expr* r = ga_radical_of(&st->gens[i]);
                if (use_scale && st->gens[i].scale) {
                    Expr* d = ga_subst_back_ex(st->gens[i].scale, st, use_scale);
                    r = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ d, r }, 2);
                }
                return r;
            }
        return expr_copy((Expr*)e);
    }
    if (e->type == EXPR_FUNCTION) {
        size_t n = e->data.function.arg_count;
        Expr** args = malloc(sizeof(Expr*) * (n ? n : 1));
        for (size_t i = 0; i < n; i++) args[i] = ga_subst_back_ex(e->data.function.args[i], st, use_scale);
        Expr* head = ga_subst_back_ex(e->data.function.head, st, use_scale);
        Expr* r = expr_new_function(head, args, n);
        free(args);
        return r;
    }
    return expr_copy((Expr*)e);
}

static Expr* ga_subst_back(const Expr* e, const GADetect* st) {
    return ga_subst_back_ex(e, st, 1);
}

/* Bitmask of the generators whose radicals occur directly in `e` (a radical's
 * own radicand is that generator's business, so it is not entered). */
static void ga_refs(const Expr* e, const GADetect* st, unsigned* mask) {
    if (!e || e->type != EXPR_FUNCTION) return;
    const char* h = fn_head_name(e);
    if (h && h == SYM_Power && e->data.function.arg_count == 2) {
        long p, q;
        if (ps_as_ratio(e->data.function.args[1], &p, &q) && q >= 2) {
            int gi = ga_lookup(e->data.function.args[0], st);
            if (gi >= 0) { *mask |= 1u << gi; return; }
        }
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        ga_refs(e->data.function.args[i], st, mask);
}

/* Build gen i's relation right-hand side from its radicand, every inner
 * generator already final (scale known). The substituted radicand is put over
 * one denominator; a generator-free denominator D (parameters only) rescales the
 * generator to D*base^(1/Q), whose relation (D g)^Q = N D^(Q-1) is monic.
 * Returns 0 when the radicand is not rational in the field variables, or its
 * denominator involves an algebraic generator. */
static Expr* ga_complex_as_root(const Expr* e);
static int   ga_has_complex(const Expr* e);

static int ga_build_rhs(GADetect* st, int i) {
    GAGen* g = &st->gens[i];
    /* base_exp is Expand's (evaluated) output, where the atom layer's
     * (-1)^(1/2) has folded back to I: re-spell it as the root of unity. */
    Expr* r;
    if (ga_has_complex(g->base_exp)) {
        Expr* c = ga_complex_as_root(g->base_exp);
        r = ga_subst_in(c, st);
        expr_free(c);
    } else {
        r = ga_subst_in(g->base_exp, st);
    }
    VarSet vs; memset(&vs, 0, sizeof vs);
    collect_all_symbols(r, &vs);
    fmpz_mpoly_ctx_t c;
    fmpz_mpoly_ctx_init(c, (slong)(vs.count > 0 ? vs.count : 1), ORD_LEX);
    fmpz_mpoly_q_t q; fmpz_mpoly_q_init(q, c);
    int ok = expr_to_mpolyq(r, q, c, &vs);
    if (ok) {
        fmpz_mpoly_q_canonicalise(q, c);
        const fmpz_mpoly_struct* D = fmpz_mpoly_q_denref(q);
        if (fmpz_mpoly_is_one(D, c)) {
            g->rad = r; r = NULL;
        } else {
            /* the denominator must be free of the algebraic generators */
            for (size_t v = 0; v < vs.count && ok; v++) {
                if (fmpz_mpoly_degree_si(D, (slong)v, c) <= 0) continue;
                for (int j = 0; j < st->ngen; j++)
                    if (!st->gens[j].elim && strcmp(vs.names[v], st->gens[j].name) == 0) { ok = 0; break; }
            }
            if (ok) {
                fmpz_mpoly_t t; fmpz_mpoly_init(t, c);
                fmpz_mpoly_pow_ui(t, D, (ulong)(g->Q - 1), c);
                fmpz_mpoly_mul(t, t, fmpz_mpoly_q_numref(q), c);
                g->scale = fmpz_mpoly_to_expr(D, c, &vs);
                g->rad   = fmpz_mpoly_to_expr(t, c, &vs);
                fmpz_mpoly_clear(t, c);
            }
        }
    }
    fmpz_mpoly_q_clear(q, c);
    fmpz_mpoly_ctx_clear(c);
    varset_free(&vs);
    if (r) expr_free(r);
    return ok;
}

/*
 * The field K = Q(params)(alg gens) prepared for reduction, shared by the zero
 * test and the canonical form:
 *   - bare-symbol radicands s (s^(p/q)) are ELIMINATED: s -> t^L, L the lcm of
 *     their indices, with t a transcendental parameter. Exact on every branch,
 *     (s^(1/L))^k = s^(k/L) for integer k, and it costs no basis dimension;
 *   - every other radical is an algebraic generator g with the monic relation
 *     g^Q - rad, rad its radicand written in the inner generators (nested
 *     towers) and rescaled when rational;
 *   - generators are ordered OUTER FIRST as the leading LEX variables, so each
 *     relation's leading term is g^Q and the triangular set is a Groebner basis
 *     (pairwise-coprime leading monomials).
 */
typedef struct {
    GADetect st;
    int    nalg;                       /* algebraic generators = LEX slots */
    int    slot_gen[GENALG_MAXGEN];    /* generator index of slot s        */
    long   dims[GENALG_MAXGEN], stride[GENALG_MAXGEN], total;
    Expr*  ebar;                       /* input in generator symbols       */
    VarSet fvars;                      /* slot names, then the parameters  */
    VarSet params;                     /* sorted parameters                */
    int    nparam;
    fmpz_mpoly_ctx_t mctx;
    fmpz_mpoly_struct B[GENALG_MAXGEN];/* relation of slot s               */
    int    live;                       /* mctx and B initialised           */
    /* Transcendental-atom layer (ga_prepare with `atoms`): the opaque kernels
     * (Log[..], Sin[..], f[x]) and the symbolic-exponent powers (E^(3x) ->
     * ExpSplit generator g^3, g = E^x) that the field treats as parameters.
     * `abs` is the input rewritten over them; ga_atoms_restore reads a result
     * back. Both tables empty when the layer is off or found nothing. */
    int          atoms;
    Expr*        abs;
    KernelTab    ktab;
    ExpSplitTab  xtab;
} GAPrep;

static void ga_release(GAPrep* P) {
    if (P->live) {
        for (int s = 0; s < P->nalg; s++) fmpz_mpoly_clear(&P->B[s], P->mctx);
        fmpz_mpoly_ctx_clear(P->mctx);
    }
    varset_free(&P->fvars);
    varset_free(&P->params);
    if (P->ebar) expr_free(P->ebar);
    if (P->abs) expr_free(P->abs);
    ktab_free(&P->ktab);
    expsplit_free(&P->xtab);
    ga_free(&P->st);
    memset(P, 0, sizeof *P);
}

/* Any inexact number anywhere in e (kernels included)? The field is exact. */
static int ga_has_inexact(const Expr* e) {
    if (!e) return 0;
    if (e->type == EXPR_REAL) return 1;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return 1;
#endif
    if (e->type != EXPR_FUNCTION) return 0;
    if (ga_has_inexact(e->data.function.head)) return 1;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (ga_has_inexact(e->data.function.args[i])) return 1;
    return 0;
}

/*
 * The transcendental-atom layer: rewrite `e` over K = Q(params, T_1..T_k)(alg)
 * where each T_i is an atom the algebra cannot see into --
 *   - a kernel: any maximal call that is not Plus/Times/Power (Log[x], Sin[x],
 *     f[x], BesselJ[0, x]); radicals inside it stay inside it;
 *   - a power with a symbolic exponent, split by expsplit into integer powers
 *     of a common generator (E^(3x) -> g^3, E^(6x) -> g^6 with g = E^x), so
 *     commensurate exponentials keep their multiplicative relation.
 * Soundness: every T_i becomes a free parameter, and an identity of rational
 * functions in independent indeterminates survives substituting T_i = its value
 * (generic specialization -- the contract the field already has for its
 * symbols). Atoms that ARE related (Sin^2 + Cos^2 = 1) only lose simplifications.
 * A kernel that is a numeric constant (Root[..], Sin[Pi/7]) is not generic -- a
 * denominator nonzero in a free T can vanish at that one value -- so it declines.
 * ga_prepare applies it only when a radicand holds an atom
 * (ga_radicand_has_atom); otherwise the plain field runs unchanged.
 * Returns 1 with P->abs set, 0 to decline.
 */
/* b^(q I m), q an integer other than 1, as (b^(I m))^q: expsplit keys a
 * generator on the exponent's non-integer part, and would otherwise give
 * E^(I x) and E^(-I x) two unrelated generators (TrigToExp output carries
 * both). Built fresh; children first. */
static Expr* ga_imag_exp_prepass(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    size_t n = e->data.function.arg_count;
    Expr** a = malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = ga_imag_exp_prepass(e->data.function.args[i]);
    Expr* r = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    if (fn_head_name(r) != SYM_Power || n != 2) return r;
    const Expr* p = r->data.function.args[1];
    if (p->type != EXPR_FUNCTION || fn_head_name(p) != SYM_Times ||
        p->data.function.arg_count < 2) return r;
    const Expr* c = p->data.function.args[0];
    if (c->type != EXPR_FUNCTION || fn_head_name(c) != SYM_Complex ||
        c->data.function.arg_count != 2) return r;
    const Expr* re = c->data.function.args[0];
    const Expr* im = c->data.function.args[1];
    if (!(re->type == EXPR_INTEGER && re->data.integer == 0) || !expr_is_integer_like(im) ||
        (im->type == EXPR_INTEGER && im->data.integer == 1)) return r;
    size_t k = p->data.function.arg_count;
    Expr** ta = malloc(k * sizeof(Expr*));
    ta[0] = expr_new_function(expr_new_symbol(SYM_Complex),
                (Expr*[]){ expr_new_integer(0), expr_new_integer(1) }, 2);
    for (size_t i = 1; i < k; i++) ta[i] = expr_copy(p->data.function.args[i]);
    Expr* im_m = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), ta, k));
    free(ta);
    Expr* inner = expr_new_function(expr_new_symbol(SYM_Power),
                      (Expr*[]){ expr_copy(r->data.function.args[0]), im_m }, 2);
    Expr* out = expr_new_function(expr_new_symbol(SYM_Power),
                    (Expr*[]){ inner, expr_copy((Expr*)im) }, 2);
    expr_free(r);
    return out;
}

/* Complex[re, im] -> re + im (-1)^(1/2): the imaginary unit enters the field
 * as the root of unity omega (relation Phi_4 = omega^2 + 1), which the plain
 * polynomial conversion cannot read as a Complex atom. Structural, not
 * evaluated (evaluation would fold it straight back to I). */
static Expr* ga_complex_as_root(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    if (fn_head_name(e) == SYM_Complex && e->data.function.arg_count == 2) {
        Expr* w = expr_new_function(expr_new_symbol(SYM_Power),
                      (Expr*[]){ expr_new_integer(-1),
                                 expr_new_function(expr_new_symbol(SYM_Rational),
                                     (Expr*[]){ expr_new_integer(1), expr_new_integer(2) }, 2) }, 2);
        Expr* t = expr_new_function(expr_new_symbol(SYM_Times),
                      (Expr*[]){ expr_copy(e->data.function.args[1]), w }, 2);
        return expr_new_function(expr_new_symbol(SYM_Plus),
                   (Expr*[]){ expr_copy(e->data.function.args[0]), t }, 2);
    }
    size_t n = e->data.function.arg_count;
    Expr** a = malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = ga_complex_as_root(e->data.function.args[i]);
    Expr* r = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    return r;
}

static int ga_has_complex(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return 0;
    if (fn_head_name(e) == SYM_Complex) return 1;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (ga_has_complex(e->data.function.args[i])) return 1;
    return 0;
}

/* Does e hold a transcendental atom: a kernel call, or a power with a
 * non-numeric exponent? A Complex number alone does not count: once the layer
 * runs it reads I as omega, but plain complex radicands (the contour-residue
 * poles Sqrt[-b^2 - I c]) stay with the general search, where the field solve
 * over Q(params)(omega, radicals) would be repeated at every Simplify call
 * (integrate_gr132 3.731.x: 4 s -> no answer in 300 s). */
static int ga_contains_atom(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return 0;
    if (is_kernel_node(e)) return 1;
    if (fn_head_name(e) == SYM_Power && e->data.function.arg_count == 2 &&
        !expr_is_numeric_like(e->data.function.args[1])) return 1;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (ga_contains_atom(e->data.function.args[i])) return 1;
    return 0;
}

/* Is the atom layer NEEDED: does some radical outside the kernels have a
 * radicand holding an atom (Sqrt[a + E^(3x)], Sqrt[a + Log[x]])? Only then is
 * the field over the atoms a different field. An atom that merely sits beside
 * radicals of plain radicands (U Erf[..]/(Sqrt[1/nu] Sqrt[nu])) leaves the
 * field engine declining as before, so the general Simplify search -- which
 * the canonical form would otherwise pre-empt -- keeps those inputs. */
static int ga_radicand_has_atom(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION || is_kernel_node(e)) return 0;
    if (fn_head_name(e) == SYM_Power && e->data.function.arg_count == 2) {
        long p, q;
        if (ps_as_ratio(e->data.function.args[1], &p, &q) && q >= 2 &&
            ga_contains_atom(e->data.function.args[0])) return 1;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (ga_radicand_has_atom(e->data.function.args[i])) return 1;
    return 0;
}

/* Does e hold an exponential atom that is a numeric CONSTANT (E^(I Pi/8),
 * 2^Pi)? expsplit would make it a free generator, like a kernel; the same
 * argument as for Sin[Pi/7] applies -- one fixed value is not generic, and
 * a constant root of unity E^(I Pi/8) is algebraic over the omega = I the
 * layer adds (g^4 = omega), so reading it as independent is unsound, not
 * merely incomplete. Simplify's trig retry (TrigToExp of Sin[Pi/8]) produced
 * exactly this: Sqrt[1 + Log[x]] (..)/(..) over Cos[Pi/8], Sin[Pi/8] was
 * canonicalised to 0 (benchmark 267, an Axiom antiderivative of
 * Sqrt[1 + Log[x]]/(x + x Log[x]^2) that is off by a nonzero term). */
static int ga_has_constant_exp_atom(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return 0;
    if (fn_head_name(e) == SYM_Power && e->data.function.arg_count == 2 &&
        !expr_is_numeric_like(e->data.function.args[1]) &&
        expr_is_numeric_quantity(e)) return 1;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (ga_has_constant_exp_atom(e->data.function.args[i])) return 1;
    return 0;
}

static int ga_atoms_abstract(const Expr* e, GAPrep* P) {
    if (ga_has_inexact(e)) return 0;
    if (ga_has_constant_exp_atom(e)) return 0;
    Expr* k = kernel_abstract_p(e, &P->ktab, "FlintBridge`gaatom");
    if (!k) return 0;
    for (size_t i = 0; i < P->ktab.n; i++)
        if (expr_is_numeric_quantity(P->ktab.nodes[i])) { expr_free(k); return 0; }
    Expr* pre = ga_imag_exp_prepass(k);
    expr_free(k); k = pre;
    Expr* x = expsplit_abstract_field(k, &P->xtab);
    if (x) { expr_free(k); k = x; }
    /* Generators tied by a relation the field cannot see (E^x beside
     * E^(x/2) or E^((1 + x)/2)) are not independent indeterminates: the
     * dual 1/canonical(1/r) of Sqrt[E^(1 + x)] + E^((1 + x)/2) divided by
     * E g1 - g0^2, which is 0, and Simplify returned 0. */
    if (expsplit_dependent(&P->xtab)) { expr_free(k); return 0; }
    if (ga_has_complex(k)) {
        Expr* c = ga_complex_as_root(k);
        expr_free(k); k = c;
    }
    P->abs = k;
    return 1;
}

/* Read a result over the atoms back: generators first (their bases and terms
 * may hold kernels), then kernels; built anew and evaluated. Consumes r. */
static Expr* ga_atoms_restore_rec(const Expr* e, const KernelTab* t) {
    if (e->type == EXPR_SYMBOL) {
        for (size_t i = 0; i < t->n; i++)
            if (e->data.symbol.name == t->syms[i]->data.symbol.name)
                return expr_copy(t->nodes[i]);
        return expr_copy((Expr*)e);
    }
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    size_t n = e->data.function.arg_count;
    Expr** a = malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t j = 0; j < n; j++) a[j] = ga_atoms_restore_rec(e->data.function.args[j], t);
    Expr* r = expr_new_function(ga_atoms_restore_rec(e->data.function.head, t), a, n);
    free(a);
    return r;
}

static Expr* ga_atoms_restore(Expr* r, const GAPrep* P) {
    if (!r || !P->atoms) return r;
    if (P->xtab.n) r = expsplit_restore(r, &P->xtab);
    if (r && P->ktab.n) {
        Expr* b = ga_atoms_restore_rec(r, &P->ktab);
        expr_free(r);
        r = eval_and_free(b);
    }
    return r;
}

/* Prepare `e` (see GAPrep). `maxdim` caps the algebraic dimension prod d_s;
 * `require_genuine` requires a radical with a free symbol in its radicand;
 * `eliminate` turns bare-symbol radicands into parameters; `atoms` first
 * abstracts transcendental atoms into parameters (ga_atoms_abstract), so the
 * field is Q(params, atoms)(alg) and E^(3x) under a radical is no obstacle.
 * Returns 1 on success; on 0 the caller still calls ga_release. */
static int ga_prepare(const Expr* e, long maxdim, int require_genuine,
                      int eliminate, int atoms, GAPrep* P) {
    memset(P, 0, sizeof *P);
    if (!e || !ga_has_candidate(e)) return 0;
    /* Not needed (no radicand holds an atom): the plain field, unchanged. */
    if (atoms && ga_radicand_has_atom(e)) {
        P->atoms = 1;
        if (!ga_atoms_abstract(e, P)) return 0;
        e = P->abs;
        if (!ga_has_candidate(e)) return 0;   /* every radical sat inside an atom */
    }
    GADetect* st = &P->st;
    st->eliminate = eliminate;
    st->prep = 1;
    ga_walk(e, st);
    if (st->bad || st->ngen == 0) return 0;
    if (require_genuine) {
        int genuine = 0;
        for (int i = 0; i < st->ngen; i++) if (st->gens[i].genuine) genuine = 1;
        if (!genuine) return 0;
    }

    /* Topological order, inner radicands first (Kahn). */
    unsigned deps[GENALG_MAXGEN];
    int done[GENALG_MAXGEN], order[GENALG_MAXGEN], no = 0;
    for (int i = 0; i < st->ngen; i++) {
        deps[i] = 0; done[i] = 0;
        if (!st->gens[i].elim && !st->gens[i].is_rou)
            ga_refs(st->gens[i].base_exp, st, &deps[i]);
        deps[i] &= ~(1u << i);
        for (int j = 0; j < st->ngen; j++)      /* parameters and omega: no order */
            if (st->gens[j].elim || st->gens[j].is_rou) deps[i] &= ~(1u << j);
        /* A nested CONSTANT radical (Sqrt[5 + 2 Sqrt[6]]) may have a reducible
         * relation (5 + 2 Sqrt[6] = (Sqrt[2] + Sqrt[3])^2), where the normal
         * form is not canonical; constant algebraic numbers belong to qqbar. */
        if (deps[i] && !st->gens[i].genuine) return 0;
    }
    for (int i = 0; i < st->ngen; i++)
        if (st->gens[i].elim) done[i] = 1;
    /* The root of unity omega is the INNERMOST generator: a radicand may hold
     * it (Sqrt[a + I y] once I is omega), and the relation g^2 - a - omega y
     * keeps its leading term g^2 only when omega ranks below g in LEX. With
     * omega leading, the set is no Groebner basis and the "normal form" is a
     * wrong answer. */
    for (int i = 0; i < st->ngen; i++)
        if (st->gens[i].is_rou && !done[i]) { done[i] = 1; order[no++] = i; }
    for (int progress = 1; progress; ) {
        progress = 0;
        for (int i = 0; i < st->ngen; i++) {
            if (done[i]) continue;
            int ready = 1;
            for (int j = 0; j < st->ngen; j++)
                if ((deps[i] & (1u << j)) && !done[j]) { ready = 0; break; }
            if (!ready) continue;
            if (!st->gens[i].is_rou && !ga_build_rhs(st, i)) return 0;
            done[i] = 1; order[no++] = i; progress = 1;
        }
    }
    for (int i = 0; i < st->ngen; i++) if (!done[i]) return 0;   /* cycle */

    P->nalg = no;
    P->total = 1;
    for (int s = 0; s < no; s++) {
        P->slot_gen[s] = order[no - 1 - s];                     /* outer first */
        P->dims[s] = ga_gen_dim(&st->gens[P->slot_gen[s]]);
        if (P->dims[s] < 1) return 0;
        P->total *= P->dims[s];
        if (P->total > maxdim) return 0;
    }
    if (no > 0) {
        P->stride[no - 1] = 1;
        for (int s = no - 2; s >= 0; s--) P->stride[s] = P->stride[s + 1] * P->dims[s + 1];
    }

    P->ebar = ga_subst_in(e, st);

    for (int s = 0; s < no; s++) varset_add(&P->fvars, st->gens[P->slot_gen[s]].name);
    VarSet all; memset(&all, 0, sizeof all);
    collect_all_symbols(P->ebar, &all);
    for (int s = 0; s < no; s++)
        if (st->gens[P->slot_gen[s]].rad) collect_all_symbols(st->gens[P->slot_gen[s]].rad, &all);
    for (size_t i = 0; i < all.count; i++)
        if (var_index(&P->fvars, all.names[i]) < 0) varset_add(&P->params, all.names[i]);
    varset_free(&all);
    if (P->params.count > 1)
        qsort(P->params.names, P->params.count, sizeof(char*), cmp_str);
    P->nparam = (int)P->params.count;
    /* Atom-mode budget. The canonical form solves a total x total system over
     * Q(params); with atoms as parameters a large input (contour-residue
     * integrands full of Arg/Cos kernels: dim 64, 15 parameters) swells for
     * minutes, where the general Simplify search answers in seconds. The
     * inputs the layer exists for are small fields over few parameters
     * (see GA_ATOMS_MAXDIM). */
    if (P->atoms && (P->total > GA_ATOMS_MAXDIM || P->nparam > GA_ATOMS_MAXPARAM)) return 0;
    for (int i = 0; i < P->nparam; i++) varset_add(&P->fvars, P->params.names[i]);
    if (P->fvars.count == 0) return 0;

    fmpz_mpoly_ctx_init(P->mctx, (slong)P->fvars.count, ORD_LEX);
    for (int s = 0; s < no; s++) fmpz_mpoly_init(&P->B[s], P->mctx);
    P->live = 1;

    for (int s = 0; s < no; s++) {
        const GAGen* g = &st->gens[P->slot_gen[s]];
        if (g->is_rou) {
            ga_build_cyclotomic_relation(&P->B[s], (slong)s, 2 * g->Q, P->mctx);
            continue;
        }
        fmpz_mpoly_q_t rq; fmpz_mpoly_q_init(rq, P->mctx);
        int ok = expr_to_mpolyq(g->rad, rq, P->mctx, &P->fvars);
        if (ok) {
            fmpz_mpoly_q_canonicalise(rq, P->mctx);
            ok = fmpz_mpoly_is_one(fmpz_mpoly_q_denref(rq), P->mctx);
        }
        if (ok) {
            fmpz_mpoly_t gp; fmpz_mpoly_init(gp, P->mctx);
            fmpz_mpoly_gen(gp, (slong)s, P->mctx);
            fmpz_mpoly_pow_ui(gp, gp, (ulong)g->Q, P->mctx);
            fmpz_mpoly_sub(&P->B[s], gp, fmpz_mpoly_q_numref(rq), P->mctx);
            fmpz_mpoly_clear(gp, P->mctx);
        }
        fmpz_mpoly_q_clear(rq, P->mctx);
        if (!ok) return 0;
    }
    return 1;
}

/* R = normal form of A modulo the relation ideal. */
static void ga_reduce(fmpz_mpoly_t R, const fmpz_mpoly_t A, const GAPrep* P) {
    if (P->nalg == 0) { fmpz_mpoly_set(R, A, P->mctx); return; }
    const fmpz_mpoly_struct* Bset[GENALG_MAXGEN];
    fmpz_mpoly_struct Qb[GENALG_MAXGEN];
    fmpz_mpoly_struct* Qset[GENALG_MAXGEN];
    for (int s = 0; s < P->nalg; s++) {
        Bset[s] = &P->B[s];
        fmpz_mpoly_init(&Qb[s], P->mctx);
        Qset[s] = &Qb[s];
    }
    fmpz_mpoly_divrem_ideal(Qset, R, A, (fmpz_mpoly_struct* const*)Bset, P->nalg, P->mctx);
    for (int s = 0; s < P->nalg; s++) fmpz_mpoly_clear(&Qb[s], P->mctx);
}

/*
 * Reduce a whole rational expression `e` over a genuine-algebraic parametric
 * tower K = Q(params)(alpha_1..alpha_r). Returns the integer 0 when `e` is
 * identically zero in K (the reported Goursat "D[F,x]-integrand" class), else
 * NULL — so Cancel/Together keep their classical path for anything this
 * conservative first increment does not fully resolve, guaranteeing it can only
 * add the ability to reach 0, never worsen existing output. Never mutates `e`.
 */
Expr* flint_algebraic_field_normalize(const Expr* e) {
    GAPrep P;
    if (!ga_prepare(e, LONG_MAX, 1, 1, 0, &P)) { ga_release(&P); return NULL; }

    Expr* out = NULL;
    fmpz_mpoly_q_t q; fmpz_mpoly_q_init(q, P.mctx);
    if (expr_to_mpolyq(P.ebar, q, P.mctx, &P.fvars)) {
        fmpz_mpoly_q_canonicalise(q, P.mctx);
        fmpz_mpoly_t R, RD; fmpz_mpoly_init(R, P.mctx); fmpz_mpoly_init(RD, P.mctx);
        ga_reduce(R, fmpz_mpoly_q_numref(q), &P);
        /* Reduce the denominator too: report 0 only for a genuine 0 with a
         * non-vanishing denominator, never a 0/0 (a denominator that is a
         * non-zero free-variable polynomial but vanishes in the field). */
        if (fmpz_mpoly_is_zero(R, P.mctx)) {
            ga_reduce(RD, fmpz_mpoly_q_denref(q), &P);
            if (!fmpz_mpoly_is_zero(RD, P.mctx)) out = expr_new_integer(0);
        }
        fmpz_mpoly_clear(R, P.mctx); fmpz_mpoly_clear(RD, P.mctx);
    }
    fmpz_mpoly_q_clear(q, P.mctx);
    ga_release(&P);
    return out;
}

/* ================================================================== *
 *  flint_tower_reduce — the unified reduction for the ratcanon rewrite
 *  (RATCANON_REWRITE_PLAN.md, Phase 3).
 *
 *  Reduce `frac` (a rational function num/den already in generator symbols:
 *  transcendental generators are ordinary free variables, algebraic generators
 *  `alg_syms[i]` are free variables carrying the relation `relations[i] == 0`)
 *  to WL-faithful lowest terms.  One pass:
 *    1. combine over the free ring (fmpz_mpoly_q_canonicalise);
 *    2. reduce numerator and denominator modulo the relation ideal
 *       (fmpz_mpoly_divrem_ideal, algebraic generators ordered leading so the
 *       relations are a Groebner basis);
 *    3. re-canonicalise (free gcd-cancel of the reduced parts).
 *
 *  This fully reduces the free/transcendental case AND the sum-of-conjugates
 *  algebraic case (the combine forms the norm-like product `(x-g)(x+g)=x^2-g^2`,
 *  step 2 sends `g^2 -> radicand`, giving the generator-free denominator).  It
 *  does NOT rationalize (radicals kept in the denominator when they genuinely
 *  remain, e.g. 1/(x-Sqrt2)).  It does NOT do the pre-formed-fraction field GCD
 *  ((x^2-2)/(x-Sqrt2) -> x+Sqrt2), which needs GCD in K[x]; the caller detects
 *  that and delegates.  Returns a fresh Expr (still in generator symbols) or
 *  NULL out of scope / on failure.  Never mutates its arguments.
 * ================================================================== */
Expr* flint_tower_reduce(const Expr* frac,
                         const char* const* alg_syms,
                         const Expr* const* relations, int n_alg,
                         const char* const* elim_vars, int n_elim) {
    if (!frac) return NULL;

    /* LEX variable order: eliminable radicand-variables FIRST, then generators,
     * then the remaining params/main var.  `elim_vars` are the radicand variables
     * that are a BARE SYMBOL (y in y^(1/3), b in Sqrt[b]); ordering such a var
     * above its generator makes the relation g^q - var a Groebner basis with
     * leading term `var`, so divrem_ideal eliminates it (y -> g^q) and the
     * re-canonicalise cancels ((y-1)/(y^(1/3)-1) -> 1+y^(1/3)+y^(2/3),
     * (a^2-b)/(a-Sqrt b) -> a+Sqrt b).  A CONSTANT radicand (Sqrt2) or a POLYNOMIAL
     * radicand (Sqrt[1+x^2]) is NOT eliminable — its generator leads naturally
     * (g^q -> const / sum-of-conjugates), so x^2 is never rewritten to g^2-1 and
     * (1+x^2)^(3/2) poly(x) is left intact. */
    VarSet fvars; memset(&fvars, 0, sizeof fvars);
    for (int i = 0; i < n_elim; i++) varset_add(&fvars, elim_vars[i]);   /* leading */
    for (int i = 0; i < n_alg; i++) varset_add(&fvars, alg_syms[i]);     /* generators */
    VarSet all; memset(&all, 0, sizeof all);
    collect_all_symbols(frac, &all);
    for (int i = 0; i < n_alg; i++) collect_all_symbols(relations[i], &all);
    VarSet params; memset(&params, 0, sizeof params);
    for (size_t i = 0; i < all.count; i++)
        if (var_index(&fvars, all.names[i]) < 0) varset_add(&params, all.names[i]);
    if (params.count > 1)   /* names is NULL when empty: qsort(NULL, 0) is UB */
        qsort(params.names, params.count, sizeof(char*), cmp_str);
    for (size_t i = 0; i < params.count; i++) varset_add(&fvars, params.names[i]);
    varset_free(&params); varset_free(&all);
    if (fvars.count == 0) { varset_free(&fvars); return NULL; }

    fmpz_mpoly_ctx_t mctx;
    fmpz_mpoly_ctx_init(mctx, (slong)fvars.count, ORD_LEX);
    fmpz_mpoly_q_t q; fmpz_mpoly_q_init(q, mctx);

    Expr* out = NULL;
    if (expr_to_mpolyq(frac, q, mctx, &fvars)) {
        fmpz_mpoly_q_canonicalise(q, mctx);
        int ok = 1;
        if (n_alg > 0) {
            fmpz_mpoly_struct* B = malloc(sizeof(fmpz_mpoly_struct) * (size_t)n_alg);
            fmpz_mpoly_struct* Qb = malloc(sizeof(fmpz_mpoly_struct) * (size_t)n_alg);
            for (int i = 0; i < n_alg; i++) { fmpz_mpoly_init(&B[i], mctx); fmpz_mpoly_init(&Qb[i], mctx); }
            for (int i = 0; i < n_alg && ok; i++) {
                fmpz_mpoly_q_t rq; fmpz_mpoly_q_init(rq, mctx);
                if (expr_to_mpolyq(relations[i], rq, mctx, &fvars) &&
                    fmpz_mpoly_is_one(fmpz_mpoly_q_denref(rq), mctx))
                    fmpz_mpoly_set(&B[i], fmpz_mpoly_q_numref(rq), mctx);
                else ok = 0;
                fmpz_mpoly_q_clear(rq, mctx);
            }
            if (ok) {
                const fmpz_mpoly_struct* Bset[GENALG_MAXGEN];
                fmpz_mpoly_struct* Qset[GENALG_MAXGEN];
                if (n_alg > GENALG_MAXGEN) ok = 0;
                for (int i = 0; i < n_alg && ok; i++) { Bset[i] = &B[i]; Qset[i] = &Qb[i]; }
                if (ok) {
                    fmpz_mpoly_t Rn, Rd; fmpz_mpoly_init(Rn, mctx); fmpz_mpoly_init(Rd, mctx);
                    fmpz_mpoly_divrem_ideal(Qset, Rn, fmpz_mpoly_q_numref(q),
                                            (fmpz_mpoly_struct* const*)Bset, n_alg, mctx);
                    fmpz_mpoly_divrem_ideal(Qset, Rd, fmpz_mpoly_q_denref(q),
                                            (fmpz_mpoly_struct* const*)Bset, n_alg, mctx);
                    fmpz_mpoly_set(fmpz_mpoly_q_numref(q), Rn, mctx);
                    fmpz_mpoly_set(fmpz_mpoly_q_denref(q), Rd, mctx);
                    fmpz_mpoly_clear(Rn, mctx); fmpz_mpoly_clear(Rd, mctx);
                    fmpz_mpoly_q_canonicalise(q, mctx);   /* free gcd-cancel + sign */
                }
            }
            for (int i = 0; i < n_alg; i++) { fmpz_mpoly_clear(&B[i], mctx); fmpz_mpoly_clear(&Qb[i], mctx); }
            free(B); free(Qb);
        }
        if (ok) {
            Expr* num = fmpz_mpoly_to_expr(fmpz_mpoly_q_numref(q), mctx, &fvars);
            if (fmpz_mpoly_is_one(fmpz_mpoly_q_denref(q), mctx)) {
                out = num;
            } else {
                Expr* den = fmpz_mpoly_to_expr(fmpz_mpoly_q_denref(q), mctx, &fvars);
                out = expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ num, expr_new_function(expr_new_symbol(SYM_Power),
                        (Expr*[]){ den, expr_new_integer(-1) }, 2) }, 2);
            }
        }
    }

    fmpz_mpoly_q_clear(q, mctx);
    fmpz_mpoly_ctx_clear(mctx);
    varset_free(&fvars);
    return out;
}

/* ================================================================== */
/*  Milestone B: full field arithmetic (inversion / canonical form)   */
/*  over the genuine-algebraic tower K = Q(params)(gen_0..gen_{r-1}).  */
/*                                                                     */
/*  K is a Q(params)-vector space with the monomial basis             */
/*     { gen_0^{e_0} ... gen_{r-1}^{e_{r-1}} : 0 <= e_i < d_i },       */
/*  d_i = deg of gen_i's minimal polynomial (radical: Q_i; root of     */
/*  unity: deg Phi_{2Q_i}). Multiplication by a field element D is a   */
/*  Q(params)-linear map M_D on this space (each product reduced mod   */
/*  the ideal I to its normal form via fmpz_mpoly_divrem_ideal). Then  */
/*      (N / D)  =  M_D^{-1} . coords(N)                               */
/*  solved over the field Q(params) (fraction field of Z[params], the  */
/*  gr fmpz_mpoly_q ring) gives the *rationalised* canonical form of   */
/*  N/D: numerator a reduced polynomial in the generators, denominator */
/*  det(M_D) = Norm_{K/Q(params)}(D), free of every generator. This is */
/*  the engine behind RootReduce; it is rigorous (no numeric oracle)   */
/*  and complete when the minimal polynomials are irreducible.         */
/* ================================================================== */

/* Accumulate the reduced polynomial R (already normal form mod I) into a
 * coordinate array `coords[total]` of Z[params] polynomials, indexed by the
 * mixed-radix combination of the generator exponents (via `stride`,`dims`). */
static void ga_extract_coords(const fmpz_mpoly_t R, const fmpz_mpoly_ctx_t mctx,
                              int ngen, int nparam, const long* dims,
                              const long* stride, const fmpz_mpoly_ctx_t pctx,
                              fmpz_mpoly_struct* coords) {
    slong len = fmpz_mpoly_length(R, mctx);
    slong nv = fmpz_mpoly_ctx_nvars(mctx);
    ulong* exp = malloc(sizeof(ulong) * (size_t)(nv > 0 ? nv : 1));
    ulong* pe  = malloc(sizeof(ulong) * (size_t)(nparam > 0 ? nparam : 1));
    fmpz_t c; fmpz_init(c);
    for (slong t = 0; t < len; t++) {
        fmpz_mpoly_get_term_coeff_fmpz(c, R, t, mctx);
        fmpz_mpoly_get_term_exp_ui(exp, R, t, mctx);
        long row = 0; int bad = 0;
        for (int i = 0; i < ngen; i++) {
            if ((long)exp[i] >= dims[i]) { bad = 1; break; }
            row += (long)exp[i] * stride[i];
        }
        if (bad) continue;
        for (int p = 0; p < nparam; p++) pe[p] = exp[ngen + p];
        fmpz_mpoly_t pm; fmpz_mpoly_init(pm, pctx);
        fmpz_mpoly_set_coeff_fmpz_ui(pm, c, pe, pctx);
        fmpz_mpoly_add(&coords[row], &coords[row], pm, pctx);
        fmpz_mpoly_clear(pm, pctx);
    }
    fmpz_clear(c);
    free(exp); free(pe);
}

/*
 * 1/Dc as an Expr, with every generator-free radicand B_s that divides Dc pulled
 * out as Power[base_s, -m] -- the SAME base Expr the radical base_s^(1/Q) is read
 * back with, so the evaluator merges g^k B^(-m) into base^(k/Q - m)
 * (y^3/(1+x^4) -> (1+x^4)^(-1/4)). The remaining cofactor, still in generator
 * symbols, becomes Power[rest, -1]. NULL when Dc == 1. Consumes Dc's value.
 */
static Expr* ga_den_factor(fmpz_mpoly_t Dc, const fmpz_mpoly_ctx_t pctx,
                           const VarSet* pvars, const GAPrep* P, int* den_elim) {
    Expr* fac[GENALG_MAXGEN + 1];
    size_t nf = 0;
    fmpz_mpoly_t Bp, t; fmpz_mpoly_init(Bp, pctx); fmpz_mpoly_init(t, pctx);
    for (int s = 0; s < P->nalg; s++) {
        const GAGen* g = &P->st.gens[P->slot_gen[s]];
        if (g->is_rou || g->scale || !g->rad) continue;
        fmpz_mpoly_q_t bq; fmpz_mpoly_q_init(bq, pctx);
        int ok = expr_to_mpolyq(g->rad, bq, pctx, pvars);   /* fails on inner gens */
        if (ok) {
            fmpz_mpoly_q_canonicalise(bq, pctx);
            ok = fmpz_mpoly_is_one(fmpz_mpoly_q_denref(bq), pctx) &&
                 !fmpz_mpoly_is_fmpz(fmpz_mpoly_q_numref(bq), pctx);
            if (ok) fmpz_mpoly_set(Bp, fmpz_mpoly_q_numref(bq), pctx);
        }
        fmpz_mpoly_q_clear(bq, pctx);
        if (!ok) continue;
        long m = 0;
        while (!fmpz_mpoly_is_one(Dc, pctx) && fmpz_mpoly_divides(t, Dc, Bp, pctx)) {
            fmpz_mpoly_swap(Dc, t, pctx);
            m++;
        }
        if (m > 0)
            fac[nf++] = expr_new_function(expr_new_symbol(SYM_Power),
                (Expr*[]){ expr_copy(g->base_orig ? g->base_orig : g->base_exp),
                           expr_new_integer(-m) }, 2);
    }
    fmpz_mpoly_clear(Bp, pctx); fmpz_mpoly_clear(t, pctx);
    /* Does the cofactor still carry an eliminated radical s^(1/L)? */
    if (den_elim)
        for (size_t v = 0; v < pvars->count; v++) {
            if (fmpz_mpoly_degree_si(Dc, (slong)v, pctx) <= 0) continue;
            for (int i = 0; i < P->st.ngen; i++)
                if (P->st.gens[i].elim && strcmp(P->st.gens[i].name, pvars->names[v]) == 0)
                    *den_elim = 1;
        }
    if (!fmpz_mpoly_is_one(Dc, pctx))
        fac[nf++] = expr_new_function(expr_new_symbol(SYM_Power),
            (Expr*[]){ fmpz_mpoly_to_expr(Dc, pctx, pvars), expr_new_integer(-1) }, 2);
    if (nf == 0) return NULL;
    if (nf == 1) return fac[0];
    return expr_new_function(expr_new_symbol(SYM_Times), fac, nf);
}

/* The parameter part of a generator-free polynomial A in mctx, as a pctx poly. */
static void ga_params_part(fmpz_mpoly_t out, const fmpz_mpoly_t A, const GAPrep* P,
                           const fmpz_mpoly_ctx_t pctx) {
    fmpz_mpoly_zero(out, pctx);
    fmpz_mpoly_struct one; fmpz_mpoly_init(&one, pctx);
    long dims1[GENALG_MAXGEN], stride0[GENALG_MAXGEN];
    for (int s = 0; s < P->nalg; s++) { dims1[s] = 1; stride0[s] = 0; }
    ga_extract_coords(A, P->mctx, P->nalg, P->nparam, dims1, stride0, pctx, &one);
    fmpz_mpoly_swap(out, &one, pctx);
    fmpz_mpoly_clear(&one, pctx);
}

/*
 * Canonical (rationalised) form of a rational expression `e` over the
 * algebraic tower K (see GAPrep): returns N/D reduced so the denominator is free
 * of every radical/root-of-unity generator (denominator rationalised), else NULL
 * when `e` carries no radical, is out of scope, is a genuine 0/0, the algebraic
 * dimension exceeds `maxdim`, or the multiplication map is singular (a reducible
 * minimal polynomial — outside the completeness guarantee). Never mutates `e`.
 */
static Expr* ga_canonical(const Expr* e, long maxdim, int eliminate, int atoms,
                          int* den_elim) {
    GAPrep P;
    if (!ga_prepare(e, maxdim, 0, eliminate, atoms, &P)) { ga_release(&P); return NULL; }
    const int nalg = P.nalg, nparam = P.nparam;
    const long total = P.total;

    fmpz_mpoly_ctx_t pctx;
    fmpz_mpoly_ctx_init(pctx, (slong)(nparam > 0 ? nparam : 1), ORD_LEX);
    VarSet pvars; memset(&pvars, 0, sizeof pvars);
    for (int p = 0; p < nparam; p++) varset_add(&pvars, P.params.names[p]);

    fmpz_mpoly_q_t q; fmpz_mpoly_q_init(q, P.mctx);
    Expr* out = NULL;

    if (expr_to_mpolyq(P.ebar, q, P.mctx, &P.fvars)) {
        fmpz_mpoly_q_canonicalise(q, P.mctx);
        fmpz_mpoly_t numR, denR;
        fmpz_mpoly_init(numR, P.mctx); fmpz_mpoly_init(denR, P.mctx);
        ga_reduce(numR, fmpz_mpoly_q_numref(q), &P);
        ga_reduce(denR, fmpz_mpoly_q_denref(q), &P);

        if (fmpz_mpoly_is_zero(denR, P.mctx)) {
            /* genuine 0/0 in the field: leave alone */
        } else if (fmpz_mpoly_is_zero(numR, P.mctx)) {
            out = expr_new_integer(0);
        } else {
            int den_has_gen = 0;
            for (int s = 0; s < nalg; s++)
                if (fmpz_mpoly_degree_si(denR, (slong)s, P.mctx) > 0) { den_has_gen = 1; break; }

            /* The answer as coordinates over the monomial basis: coords[j] /
             * Dc, all in Z[params]. */
            fmpz_mpoly_t Dc; fmpz_mpoly_init(Dc, pctx);
            fmpz_mpoly_struct* coords = malloc(sizeof(fmpz_mpoly_struct) * (size_t)total);
            for (long r = 0; r < total; r++) fmpz_mpoly_init(&coords[r], pctx);
            int have = 0;

            if (!den_has_gen) {
                /* already rationalised */
                ga_extract_coords(numR, P.mctx, nalg, nparam, P.dims, P.stride, pctx, coords);
                ga_params_part(Dc, denR, &P, pctx);
                have = 1;
            } else {
                /* Invert denR in K: solve M_denR . x = coords(numR). */
                gr_ctx_t fld; gr_ctx_init_fmpz_mpoly_q(fld, (slong)(nparam > 0 ? nparam : 1), ORD_LEX);
                gr_mat_t M, X, RHS;
                gr_mat_init(M,   (slong)total, (slong)total, fld);
                gr_mat_init(X,   (slong)total, 1, fld);
                gr_mat_init(RHS, (slong)total, 1, fld);

                /* RHS column = coords(numR) */
                ga_extract_coords(numR, P.mctx, nalg, nparam, P.dims, P.stride, pctx, coords);
                for (long r = 0; r < total; r++) {
                    fmpz_mpoly_q_struct* ent = (fmpz_mpoly_q_struct*)gr_mat_entry_ptr(RHS, r, 0, fld);
                    fmpz_mpoly_set(fmpz_mpoly_q_numref(ent), &coords[r], pctx);
                    fmpz_mpoly_one(fmpz_mpoly_q_denref(ent), pctx);
                    fmpz_mpoly_zero(&coords[r], pctx);
                }
                /* Column j of M = coords(denR * basis_j) reduced mod I. */
                for (long j = 0; j < total; j++) {
                    fmpz_mpoly_t bj; fmpz_mpoly_init(bj, P.mctx);
                    fmpz_mpoly_one(bj, P.mctx);
                    for (int s = 0; s < nalg; s++) {
                        long es = (j / P.stride[s]) % P.dims[s];
                        if (es) {
                            fmpz_mpoly_t gp; fmpz_mpoly_init(gp, P.mctx);
                            fmpz_mpoly_gen(gp, (slong)s, P.mctx);
                            fmpz_mpoly_pow_ui(gp, gp, (ulong)es, P.mctx);
                            fmpz_mpoly_mul(bj, bj, gp, P.mctx);
                            fmpz_mpoly_clear(gp, P.mctx);
                        }
                    }
                    fmpz_mpoly_t prod, R; fmpz_mpoly_init(prod, P.mctx); fmpz_mpoly_init(R, P.mctx);
                    fmpz_mpoly_mul(prod, denR, bj, P.mctx);
                    ga_reduce(R, prod, &P);
                    for (long r = 0; r < total; r++) fmpz_mpoly_zero(&coords[r], pctx);
                    ga_extract_coords(R, P.mctx, nalg, nparam, P.dims, P.stride, pctx, coords);
                    for (long r = 0; r < total; r++) {
                        fmpz_mpoly_q_struct* ent = (fmpz_mpoly_q_struct*)gr_mat_entry_ptr(M, r, j, fld);
                        fmpz_mpoly_set(fmpz_mpoly_q_numref(ent), &coords[r], pctx);
                        fmpz_mpoly_one(fmpz_mpoly_q_denref(ent), pctx);
                    }
                    fmpz_mpoly_clear(bj, P.mctx); fmpz_mpoly_clear(prod, P.mctx); fmpz_mpoly_clear(R, P.mctx);
                }

                if (gr_mat_nonsingular_solve(X, M, RHS, fld) == GR_SUCCESS) {
                    /* Common denominator Dc = lcm of the solution-coordinate
                     * denominators, so the canonical form comes out as ONE
                     * rationalised fraction (a reduced polynomial in the
                     * radicals over a generator-free denominator) rather than
                     * a sum of fractions. lcm(a,b) = a * (b / gcd(a,b)). */
                    fmpz_mpoly_t gg, tt;
                    fmpz_mpoly_init(gg, pctx); fmpz_mpoly_init(tt, pctx);
                    fmpz_mpoly_one(Dc, pctx);
                    for (long j = 0; j < total; j++) {
                        fmpz_mpoly_q_struct* xj = (fmpz_mpoly_q_struct*)gr_mat_entry_ptr(X, j, 0, fld);
                        if (fmpz_mpoly_is_zero(fmpz_mpoly_q_numref(xj), pctx)) continue;
                        const fmpz_mpoly_struct* dj = fmpz_mpoly_q_denref(xj);
                        if (fmpz_mpoly_is_one(dj, pctx)) continue;
                        fmpz_mpoly_gcd(gg, Dc, dj, pctx);
                        fmpz_mpoly_divides(tt, dj, gg, pctx);   /* tt = dj / gcd */
                        fmpz_mpoly_mul(Dc, Dc, tt, pctx);       /* Dc = lcm(Dc, dj) */
                    }
                    /* scaled numerator coefficient = num_j * (Dc / den_j), exact. */
                    for (long j = 0; j < total; j++) {
                        fmpz_mpoly_q_struct* xj = (fmpz_mpoly_q_struct*)gr_mat_entry_ptr(X, j, 0, fld);
                        if (fmpz_mpoly_is_zero(fmpz_mpoly_q_numref(xj), pctx)) {
                            fmpz_mpoly_zero(&coords[j], pctx);
                            continue;
                        }
                        fmpz_mpoly_divides(tt, Dc, fmpz_mpoly_q_denref(xj), pctx);
                        fmpz_mpoly_mul(&coords[j], fmpz_mpoly_q_numref(xj), tt, pctx);
                    }
                    fmpz_mpoly_clear(gg, pctx); fmpz_mpoly_clear(tt, pctx);
                    have = 1;
                }

                gr_mat_clear(M, fld); gr_mat_clear(X, fld); gr_mat_clear(RHS, fld);
                gr_ctx_clear(fld);
            }

            if (have) {
                /* A scaled generator h = D g reads back as the plain radical g:
                 * fold D^e into each coefficient, then cancel the content the
                 * coefficients share with Dc (which the h-coordinates hide). */
                for (int s = 0; s < nalg; s++) {
                    const GAGen* g = &P.st.gens[P.slot_gen[s]];
                    if (!g->scale) continue;
                    fmpz_mpoly_q_t dq; fmpz_mpoly_q_init(dq, pctx);
                    if (expr_to_mpolyq(g->scale, dq, pctx, &pvars) &&
                        fmpz_mpoly_is_one(fmpz_mpoly_q_denref(dq), pctx)) {
                        fmpz_mpoly_t dp; fmpz_mpoly_init(dp, pctx);
                        for (long j = 0; j < total; j++) {
                            long es = (j / P.stride[s]) % P.dims[s];
                            if (!es || fmpz_mpoly_is_zero(&coords[j], pctx)) continue;
                            fmpz_mpoly_pow_ui(dp, fmpz_mpoly_q_numref(dq), (ulong)es, pctx);
                            fmpz_mpoly_mul(&coords[j], &coords[j], dp, pctx);
                        }
                        fmpz_mpoly_clear(dp, pctx);
                    } else {
                        have = 0;   /* cannot happen: ga_build_rhs made D a polynomial */
                    }
                    fmpz_mpoly_q_clear(dq, pctx);
                }
            }
            if (have) {
                fmpz_mpoly_t G; fmpz_mpoly_init(G, pctx);
                fmpz_mpoly_set(G, Dc, pctx);
                for (long j = 0; j < total && !fmpz_mpoly_is_one(G, pctx); j++)
                    if (!fmpz_mpoly_is_zero(&coords[j], pctx))
                        fmpz_mpoly_gcd(G, G, &coords[j], pctx);
                if (!fmpz_mpoly_is_one(G, pctx) && !fmpz_mpoly_is_zero(G, pctx)) {
                    fmpz_mpoly_divides(Dc, Dc, G, pctx);
                    for (long j = 0; j < total; j++)
                        if (!fmpz_mpoly_is_zero(&coords[j], pctx))
                            fmpz_mpoly_divides(&coords[j], &coords[j], G, pctx);
                }
                fmpz_mpoly_clear(G, pctx);

                Expr** terms = malloc(sizeof(Expr*) * (size_t)total);
                size_t nt = 0;
                for (long j = 0; j < total; j++) {
                    if (fmpz_mpoly_is_zero(&coords[j], pctx)) continue;
                    Expr* coeffe = fmpz_mpoly_to_expr(&coords[j], pctx, &pvars);
                    Expr* mon = NULL;
                    for (int s = 0; s < nalg; s++) {
                        long es = (j / P.stride[s]) % P.dims[s];
                        if (!es) continue;
                        const char* gname = P.st.gens[P.slot_gen[s]].name;
                        Expr* gp = (es == 1) ? expr_new_symbol(gname)
                            : expr_new_function(expr_new_symbol(SYM_Power),
                                (Expr*[]){ expr_new_symbol(gname), expr_new_integer(es) }, 2);
                        mon = mon ? expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ mon, gp }, 2) : gp;
                    }
                    terms[nt++] = mon ? expr_new_function(expr_new_symbol(SYM_Times),
                                            (Expr*[]){ coeffe, mon }, 2)
                                      : coeffe;
                }
                Expr* numer = (nt == 0) ? expr_new_integer(0)
                            : (nt == 1) ? terms[0]
                            : expr_new_function(expr_new_symbol(SYM_Plus), terms, nt);
                free(terms);

                Expr* df = ga_den_factor(Dc, pctx, &pvars, &P, den_elim);
                Expr* frac = df ? expr_new_function(expr_new_symbol(SYM_Times),
                                      (Expr*[]){ numer, df }, 2)
                                : numer;
                Expr* back = ga_subst_back_ex(frac, &P.st, 0);
                expr_free(frac);
                out = ga_atoms_restore(eval_and_free(back), &P);
            }
            for (long r = 0; r < total; r++) fmpz_mpoly_clear(&coords[r], pctx);
            free(coords);
            fmpz_mpoly_clear(Dc, pctx);
        }
        fmpz_mpoly_clear(numR, P.mctx); fmpz_mpoly_clear(denR, P.mctx);
    }

    fmpz_mpoly_q_clear(q, P.mctx);
    varset_free(&pvars);
    fmpz_mpoly_ctx_clear(pctx);
    ga_release(&P);
    return out;
}

/* Simplify's entry: eliminated radicals may stay in the denominator when that
 * is the smaller form (1/(1 + x^(1/3)) is already canonical over Q(x^(1/3))).
 * Transcendental atoms are parameters here (ga_atoms_abstract), so
 * D[Integrate[1/Sqrt[a + E^(3x)], x], x] reduces over Q(a, E^x)(Sqrt[a],
 * Sqrt[a + E^(3x)]). RootReduce and the Together/Cancel zero test keep the
 * plain field. */
Expr* flint_algebraic_field_canonical_capped(const Expr* e, long maxdim) {
    return ga_canonical(e, maxdim, 1, 1, NULL);
}

/* RootReduce's entry: the denominator must come out radical-free. Elimination
 * keeps the solve small; when an eliminated radical s^(1/L) is left in the
 * denominator cofactor, redo the reduction with s^(1/L) as an algebraic
 * generator over Q(s), which rationalises it. */
Expr* flint_algebraic_field_canonical(const Expr* e) {
    int den_elim = 0;
    Expr* r = ga_canonical(e, 256, 1, 0, &den_elim);
    if (r && den_elim) {
        Expr* r2 = ga_canonical(e, 256, 0, 0, NULL);
        if (r2) { expr_free(r); r = r2; }
    }
    return r;
}

/*
 * Together/Cancel a whole expression over the tower by combining it into a single
 * fraction with the radicals treated as *free* kernels (generators) — i.e. the
 * Wolfram-faithful behaviour that keeps radicals in the denominator and does NOT
 * use the minimal-polynomial relations (no rationalisation). Each radical
 * Power[base, p/q] becomes gen^p and the whole expression is combined via
 * fmpz_mpoly_q over Q[params, gens, vars]; the fraction field already stores the
 * result in lowest terms, so common factors — including radical ones exposed by
 * the p/q -> gen^p substitution, e.g. x^2 - k^(2/3) = x^2 - gen^2 = (x-gen)(x+gen)
 * — cancel. This is what combines a Plus of radical fractions that the sqrt-only
 * flint_parametric_field_normalize cannot (cube and higher roots).
 *
 * Scope gate: fires only when every radical generator is genuine (its radicand
 * carries a free symbol, so its powers appear as gen powers and combine
 * correctly); a *constant*-radicand radical (Sqrt[2], 2^(1/3), ...) is rejected,
 * because its relation gen^q = const is lost under the free-kernel treatment and
 * the dedicated number-field path must handle it. Roots of unity are allowed
 * (they combine as kernels, matching WL). Returns NULL out of scope. The caller
 * (flint_cancel_fraction) additionally restricts this to Plus inputs so it never
 * pre-empts the relation-aware single-fraction GCD path. Never mutates `e`.
 */
Expr* flint_algebraic_field_together(const Expr* e) {
    if (!e || !ga_has_candidate(e)) return NULL;

    GADetect st; memset(&st, 0, sizeof st);
    ga_walk(e, &st);
    if (st.bad || st.ngen == 0) { ga_free(&st); return NULL; }
    int genuine = 0;
    for (int i = 0; i < st.ngen; i++) {
        if (st.gens[i].is_rou) continue;
        if (st.gens[i].genuine) genuine = 1;
        else { ga_free(&st); return NULL; }   /* constant radical: defer */
    }
    if (!genuine) { ga_free(&st); return NULL; }

    Expr* ebar = ga_subst_in(e, &st);
    VarSet fvars; memset(&fvars, 0, sizeof fvars);
    collect_all_symbols(ebar, &fvars);                       /* gens + params + vars, all free */
    for (int i = 0; i < st.ngen; i++)
        if (st.gens[i].base_exp) collect_all_symbols(st.gens[i].base_exp, &fvars);
    if (fvars.count == 0) { varset_free(&fvars); expr_free(ebar); ga_free(&st); return NULL; }
    qsort(fvars.names, fvars.count, sizeof(char*), cmp_str);

    fmpz_mpoly_ctx_t mctx;
    fmpz_mpoly_ctx_init(mctx, (slong)fvars.count, ORD_LEX);
    fmpz_mpoly_q_t q; fmpz_mpoly_q_init(q, mctx);

    Expr* out = NULL;
    if (expr_to_mpolyq(ebar, q, mctx, &fvars)) {
        fmpz_mpoly_q_canonicalise(q, mctx);
        Expr* num = fmpz_mpoly_to_expr(fmpz_mpoly_q_numref(q), mctx, &fvars);
        Expr* r;
        if (fmpz_mpoly_is_one(fmpz_mpoly_q_denref(q), mctx)) {
            r = num;
        } else {
            Expr* den = fmpz_mpoly_to_expr(fmpz_mpoly_q_denref(q), mctx, &fvars);
            r = expr_new_function(expr_new_symbol(SYM_Times),
                (Expr*[]){ num, expr_new_function(expr_new_symbol(SYM_Power),
                    (Expr*[]){ den, expr_new_integer(-1) }, 2) }, 2);
        }
        Expr* back = ga_subst_back(r, &st);
        expr_free(r);
        out = eval_and_free(back);
    }

    fmpz_mpoly_q_clear(q, mctx);
    fmpz_mpoly_ctx_clear(mctx);
    varset_free(&fvars);
    expr_free(ebar);
    ga_free(&st);
    return out;
}

/* ================================================================== */
/*  Native MULTIVARIATE GCD over a number field K = Q(theta).          */
/*                                                                     */
/*  The engines above are all univariate: absfield_op_core runs        */
/*  gr_poly_gcd over an antic nf_t, which is K[x] and nothing wider.   */
/*  Multivariate input therefore fell through to the classical         */
/*  pseudo-remainder PRS in poly.c, which computes its content with    */
/*  get_int_content -- INTEGER content.  A coefficient in K contributes*/
/*  content 1, so both operands enter the PRS non-primitive over K,    */
/*  and when they share a factor and have equal degree in the main     */
/*  variable the very first pseudo-remainder                           */
/*      lc(B)*A - lc(A)*B                                              */
/*  vanishes identically.  The loop then returns the SECOND OPERAND,   */
/*  which is not a common divisor at all (MATHILDA_DIVERGENCES A26).   */
/*                                                                     */
/*  FLINT has no multivariate GCD over a number field -- gr_mpoly.h    */
/*  declares no arithmetic whatsoever and there is no nf_elem_mpoly.   */
/*  What it does have is fq_nmod_mpoly_gcd, multivariate over a FINITE */
/*  field.  So this is the classical modular (Encarnacion) algorithm:  */
/*  reduce K[x_1..x_n] modulo a prime, let FLINT do the multivariate   */
/*  work in the residue fields, and rebuild the answer by CRT and      */
/*  rational reconstruction.                                           */
/*                                                                     */
/*  Representation: the tau lift shared with Expand / CoefficientRules */
/*  -- K[gens] is Q[gens, tau]/(M(tau)) with tau LAST under ORD_LEX,   */
/*  so the terms of one K-coefficient are adjacent.                    */
/*                                                                     */
/*  Reducing mod p does NOT in general leave a field: M mod p need not */
/*  stay irreducible, and for a non-cyclic Galois group (Q(sqrt2,      */
/*  sqrt3), say) NO prime keeps it irreducible.  So M mod p is split   */
/*  into its distinct irreducible factors m_1..m_r, the gcd is taken   */
/*  in each residue field F_p[t]/(m_i) separately, and the results are */
/*  CRT'd back into F_p[t]/(M) before they mean anything.              */
/*                                                                     */
/*  Every answer is CERTIFIED before it is returned, so an unlucky     */
/*  prime or a premature reconstruction costs an iteration and never a */
/*  wrong answer.  The certificate is one call: the candidate G is     */
/*  monic, so its leading monomial is tau-free, while M's is tau^n --  */
/*  coprime leading monomials, so {G, M} is a Groebner basis by        */
/*  Buchberger's first criterion and fmpq_mpoly_divrem_ideal is an     */
/*  exact DECISION procedure for "G divides A over K".                 */
/* ================================================================== */

/* Prime size and budget.  Both of these were originally chosen far too small.
 *
 * FG_PRIME_START was 1<<29, which gathers only 29 bits per prime; nmod and
 * fq_nmod are happy with any word-size modulus, so a 62-bit prime more than
 * doubles the bits per prime at identical per-prime cost.
 *
 * FG_MAX_PRIMES was 64, i.e. 64*29 = 1856 bits of modulus.  Rational
 * reconstruction needs roughly twice the coefficient size, so the engine
 * silently declined on any gcd whose coefficients exceeded ~900 bits -- and a
 * decline here is not a slow answer but a WORSE one, because poly_gcd_internal's
 * post-check then returns 1.  Measured, the old ceiling was ~831 bits.
 *
 * The cap can be raised freely because the certificate, not the budget, is what
 * makes the answer correct: extra primes only ever cost time.  What made 64
 * expensive was certifying after every one of them; now that the certificate is
 * gated on a stabilised reconstruction (see fg_modular_gcd), an unused prime
 * costs one cheap residue-field gcd, so the cap is a genuine backstop against
 * grinding rather than a correctness-relevant limit. */
#define FG_MAX_PRIMES   512
#define FG_PRIME_START  (UWORD(1) << 62)

/* How many candidate primes to examine before committing to one.  See the prime
 * choice in fg_modular_gcd: the cost of a prime is the number of irreducible
 * factors M has modulo it, so it is worth a few cheap degree-n factorisations to
 * avoid a totally split prime. */
#define FG_PRIME_SCAN   8

/* The prime sequence is a constant of the algorithm -- every call walks the same
 * primes upward from FG_PRIME_START -- so it is generated once and shared.
 *
 * This is not a micro-optimisation.  n_nextprime near 2^62 costs several strong
 * pseudoprime tests on a 62-bit word, and the scan above asks for up to 8 primes
 * per iteration where the old code asked for 1.  Re-deriving them per call made
 * the small cases 4x SLOWER even though the residue-field gcds they were
 * choosing between got 2.6x faster -- the prime generation had become the
 * dominant cost.  Cached, it is paid once per process. */
#define FG_PRIME_POOL   4096            /* FG_MAX_PRIMES * FG_PRIME_SCAN */
static ulong g_fg_primes[FG_PRIME_POOL];
static int   g_fg_nprimes = 0;

/* The i'th prime of the sequence, or 0 when the pool is exhausted. */
static ulong fg_prime(int i) {
    if (i < 0 || i >= FG_PRIME_POOL) return 0;
    while (g_fg_nprimes <= i) {
        ulong prev = g_fg_nprimes ? g_fg_primes[g_fg_nprimes - 1] : FG_PRIME_START;
        g_fg_primes[g_fg_nprimes++] = n_nextprime(prev, 0);
    }
    return g_fg_primes[i];
}

/* ---- optional profile, MATHILDA_FIELD_GCD_STATS=1 ----
 * The engine is a pipeline of six stages with wildly different costs, and the
 * previous round of tuning established that guessing which one dominates is
 * unreliable: the obvious suspect (a per-node qqbar lookup) turned out to cost
 * nothing, while BUILDING the field cost 350x what computing in it did.  So the
 * stages are timed rather than reasoned about.  clock() is used because it is
 * C99 and needs no feature-test macro, unlike clock_gettime. */
typedef struct {
    long calls, declines, primes_tried, primes_used, certs, cert_pass;
    clock_t t_lift, t_resgcd, t_crt, t_recon, t_cert;
} FgStats;
static FgStats g_fg_stats;
static int g_fg_stats_on = -1;          /* -1 = not yet read from the env */

static void fg_stats_dump(void) {
    const FgStats* s = &g_fg_stats;
    double c = (double)CLOCKS_PER_SEC;
    fprintf(stderr, "[field-gcd] calls=%ld declines=%ld primes=%ld/%ld "
                    "certs=%ld/%ld\n", s->calls, s->declines,
            s->primes_used, s->primes_tried, s->cert_pass, s->certs);
    fprintf(stderr, "[field-gcd] lift=%.3fs resgcd=%.3fs crt=%.3fs "
                    "recon=%.3fs cert=%.3fs\n",
            s->t_lift / c, s->t_resgcd / c, s->t_crt / c,
            s->t_recon / c, s->t_cert / c);
}

static int fg_stats_on(void) {
    if (g_fg_stats_on < 0) {
        const char* v = getenv("MATHILDA_FIELD_GCD_STATS");
        g_fg_stats_on = (v && *v && strcmp(v, "0") != 0);
        if (g_fg_stats_on) atexit(fg_stats_dump);
    }
    return g_fg_stats_on;
}

#define FG_TICK(field, t0) do { if (g_fg_stats_on > 0) \
        g_fg_stats.field += clock() - (t0); } while (0)

/* One CRT accumulator: the candidate gcd's monomial support plus, per monomial,
 * its n power-basis coordinates accumulated modulo `modulus`. */
typedef struct {
    slong  nmon;     /* monomials in the candidate                     */
    slong  ngens;    /* exponent-vector length (tau excluded)          */
    slong  n;        /* [K:Q]                                          */
    ulong* mons;     /* nmon * ngens exponents, LEX-descending         */
    fmpz*  co;       /* nmon * n residues                              */
} FgAcc;

/* flint_free is guarded rather than relying on free(NULL): FLINT's allocator is
 * replaceable (flint_set_memory_functions), so a NULL is not guaranteed safe. */
static void fg_acc_clear(FgAcc* A) {
    if (A->co) { for (slong i = 0; i < A->nmon * A->n; i++) fmpz_clear(A->co + i); flint_free(A->co); }
    if (A->mons) flint_free(A->mons);
    A->mons = NULL; A->co = NULL; A->nmon = 0;
}

/* Reset `A` to the support (mons, nmon) with residues `res` taken mod p. */
static int fg_acc_reset(FgAcc* A, const ulong* mons, slong nmon,
                        const ulong* res, slong ngens, slong n) {
    fg_acc_clear(A);
    A->nmon = nmon; A->ngens = ngens; A->n = n;
    slong ne = nmon * ngens, nc = nmon * n;      /* never ask malloc for 0 bytes */
    A->mons = flint_malloc(sizeof(ulong) * (size_t)(ne > 0 ? ne : 1));
    A->co   = flint_malloc(sizeof(fmpz)  * (size_t)(nc > 0 ? nc : 1));
    if (!A->mons || !A->co) return 0;
    memcpy(A->mons, mons, sizeof(ulong) * (size_t)(nmon * ngens));
    for (slong i = 0; i < nmon * n; i++) { fmpz_init(A->co + i); fmpz_set_ui(A->co + i, res[i]); }
    return 1;
}

/* LEX comparison of the leading monomials: <0 if `a` is LEX-smaller. */
static int fg_lead_cmp(const ulong* a, const ulong* b, slong ngens) {
    for (slong i = 0; i < ngens; i++) {
        if (a[i] != b[i]) return a[i] < b[i] ? -1 : 1;
    }
    return 0;
}

/* c mod p, as numerator * denominator^-1.  0 when p divides the denominator
 * (the prime is unusable for this input). */
static int fg_fmpq_mod(const fmpq_t c, ulong p, ulong* out) {
    ulong d = fmpz_fdiv_ui(fmpq_denref(c), p);
    if (d == 0) return 0;
    ulong nnum = fmpz_fdiv_ui(fmpq_numref(c), p);
    nmod_t mod; nmod_init(&mod, p);
    *out = nmod_mul(nnum, n_invmod(d, p), mod);
    return 1;
}

/* P (in Q[gens, tau]) -> fq_nmod_mpoly over F_p[t]/(m), in `gens` variables.
 * LEX with tau last makes the terms of one K-coefficient adjacent, so one pass
 * groups them.  Returns 0 when a coefficient's denominator vanishes mod p. */
static int fg_lift(fq_nmod_mpoly_t out, const fmpq_mpoly_t P,
                   const fmpq_mpoly_ctx_struct* qctx, slong ngens, slong tau_idx,
                   const fq_nmod_mpoly_ctx_t fctx, const fq_nmod_ctx_t fq, ulong p) {
    fq_nmod_mpoly_zero(out, fctx);
    slong len = fmpq_mpoly_length(P, qctx);
    if (len == 0) return 1;

    slong nvars = ngens + 1;
    ulong* e   = flint_malloc(sizeof(ulong) * (size_t)nvars);
    ulong* cur = flint_malloc(sizeof(ulong) * (size_t)nvars);
    fq_nmod_t c; fq_nmod_init(c, fq);
    nmod_poly_t acc; nmod_poly_init(acc, p);
    fmpq_t co; fmpq_init(co);
    int ok = 1, have = 0;

    for (slong i = 0; i < len && ok; i++) {
        fmpq_mpoly_get_term_coeff_fmpq(co, P, i, qctx);
        fmpq_mpoly_get_term_exp_ui(e, P, i, qctx);
        int same = have;
        if (have) {
            for (slong v = 0; v < ngens; v++)
                if (e[v] != cur[v]) { same = 0; break; }
        }
        if (!same) {
            if (have) {
                fq_nmod_set_nmod_poly(c, acc, fq);
                if (!fq_nmod_is_zero(c, fq))
                    fq_nmod_mpoly_push_term_fq_nmod_ui(out, c, cur, fctx);
                nmod_poly_zero(acc);
            }
            memcpy(cur, e, (size_t)nvars * sizeof(ulong));
            have = 1;
        }
        ulong v;
        if (!fg_fmpq_mod(co, p, &v)) { ok = 0; break; }
        nmod_poly_set_coeff_ui(acc, (slong)e[tau_idx], v);
    }
    if (ok && have) {
        fq_nmod_set_nmod_poly(c, acc, fq);
        if (!fq_nmod_is_zero(c, fq))
            fq_nmod_mpoly_push_term_fq_nmod_ui(out, c, cur, fctx);
    }
    /* Pushed rather than keyed-inserted: set_coeff binary-searches and memmoves
     * per term, which is O(L^2) across the image, and P's terms already arrive
     * grouped by gens-monomial in LEX-descending order (tau is the last
     * variable, so it varies fastest).  sort_terms then costs one pass. */
    if (ok) fq_nmod_mpoly_sort_terms(out, fctx);
    fmpq_clear(co); nmod_poly_clear(acc); fq_nmod_clear(c, fq);
    flint_free(e); flint_free(cur);
    return ok;
}

/* M mod p, read off the minimal-polynomial coefficient list.  0 when some
 * coefficient is not an integer Expr (then no prime will work). */
static int fg_minpoly_mod(nmod_poly_t Mp, const Expr* mp, ulong p) {
    size_t nc = mp->data.function.arg_count;
    fmpz_t z; fmpz_init(z);
    int ok = 1;
    for (size_t i = 0; i < nc; i++) {
        if (!fmpz_from_int_expr(z, mp->data.function.args[i])) { ok = 0; break; }
        nmod_poly_set_coeff_ui(Mp, (slong)i, fmpz_fdiv_ui(z, p));
    }
    fmpz_clear(z);
    return ok;
}

/* How many distinct irreducible factors M has mod p; 0 when p is unusable
 * (degree collapse, or M mod p not squarefree, which would make the residue
 * "fields" overlap).  This is the per-prime COST in disguise -- see the prime
 * choice in fg_modular_gcd. */
static slong fg_split_count(const nmod_poly_t Mp, slong n) {
    if (nmod_poly_degree(Mp) != n) return 0;
    nmod_poly_t d, dm;
    nmod_poly_init(d, nmod_poly_modulus(Mp));
    nmod_poly_init(dm, nmod_poly_modulus(Mp));
    nmod_poly_derivative(dm, Mp);
    nmod_poly_gcd(d, Mp, dm);
    int sqfree = (nmod_poly_degree(d) == 0);
    nmod_poly_clear(d); nmod_poly_clear(dm);
    if (!sqfree) return 0;

    nmod_poly_factor_t fac; nmod_poly_factor_init(fac);
    nmod_poly_factor(fac, Mp);
    slong r = fac->num;
    nmod_poly_factor_clear(fac);
    return r;
}

/* Memo for fg_split_count over the shared prime pool.  The split count of M
 * mod the i'th prime is a constant of (M, i), yet the prime scan in
 * fg_modular_gcd re-derived it -- a degree-n factorisation per scanned prime,
 * up to FG_PRIME_SCAN of them per gcd -- on every call.  For small operands
 * that scan, not the residue-field gcds, was the whole cost (about 3/4 of the
 * samples of a univariate gcd over a degree-6 field), and the same few minimal
 * polynomials recur across thousands of gcds.  Bounded, process lifetime, keyed
 * by the coefficient list and confirmed with expr_eq. */
#define FG_SPLIT_SLOTS  16
#define FG_SPLIT_PRIMES 64
typedef struct { uint64_t hash; Expr* mp; signed char r[FG_SPLIT_PRIMES]; } FgSplitSlot;
static FgSplitSlot g_fg_split_memo[FG_SPLIT_SLOTS];

/* fg_split_count of mp modulo fg_prime(pi) == q, memoised for the first
 * FG_SPLIT_PRIMES primes.  -1 when mp has a non-integer coefficient. */
static slong fg_split_count_memo(const Expr* mp, int pi, ulong q, slong n) {
    FgSplitSlot* sl = NULL;
    if (pi >= 0 && pi < FG_SPLIT_PRIMES) {
        uint64_t h = expr_hash(mp);
        sl = &g_fg_split_memo[h % FG_SPLIT_SLOTS];
        if (!(sl->mp && sl->hash == h && expr_eq(sl->mp, (Expr*)mp))) {
            Expr* key = expr_copy((Expr*)mp);
            if (key) {
                if (sl->mp) expr_free(sl->mp);
                sl->mp = key; sl->hash = h;
                memset(sl->r, -1, sizeof sl->r);
            } else {
                sl = NULL;
            }
        }
        if (sl && sl->r[pi] >= 0) return sl->r[pi];
    }
    nmod_poly_t Mc; nmod_poly_init(Mc, q);
    slong r = fg_minpoly_mod(Mc, mp, q) ? fg_split_count(Mc, n) : -1;
    nmod_poly_clear(Mc);
    if (sl && r >= 0 && r < 127) sl->r[pi] = (signed char)r;
    return r;
}

/* The leading gens-monomial of P (term 0 under LEX), tau entry dropped. */
static void fg_lead_mon(ulong* out, const fmpq_mpoly_t P,
                        const fmpq_mpoly_ctx_struct* qctx, slong ngens) {
    ulong* e = flint_malloc(sizeof(ulong) * (size_t)(ngens + 1));
    fmpq_mpoly_get_term_exp_ui(e, P, 0, qctx);
    memcpy(out, e, (size_t)ngens * sizeof(ulong));
    flint_free(e);
}

/* One prime: split M mod p, gcd in each residue field, CRT the components back
 * into F_p[t]/(M).  Fills *mons_out (nmon*ngens) and *res_out (nmon*n).
 * Returns 1 on success, 0 when the prime is unusable (denominator vanishes,
 * degree collapse, component supports disagree). */
/* Memo for the factorisation of M mod p.  fg_gcd_mod_p needs the irreducible
 * factors of M modulo the chosen prime to form the residue fields, and the same
 * (M, p) pairs recur on every gcd over one field: a Together over Q(I, Sqrt[3])
 * makes dozens of coprimality tests, and Cantor-Zassenhaus on M mod p was most
 * of each one.  Bounded, process lifetime, keyed by (p, M mod p); the entry
 * returned is borrowed. */
#define FG_FACTOR_SLOTS 32
typedef struct { ulong p; nmod_poly_t m; nmod_poly_factor_t fac; int live; } FgFactorSlot;
static FgFactorSlot g_fg_factor_memo[FG_FACTOR_SLOTS];

static const nmod_poly_factor_struct* fg_factor_memo(const nmod_poly_t Mp, ulong p) {
    ulong h = p;
    for (slong i = 0; i < nmod_poly_length(Mp); i++) h = h * UWORD(1000003) + nmod_poly_get_coeff_ui(Mp, i);
    FgFactorSlot* sl = &g_fg_factor_memo[h % FG_FACTOR_SLOTS];
    if (sl->live && sl->p == p && nmod_poly_equal(sl->m, Mp)) return sl->fac;
    if (sl->live) { nmod_poly_clear(sl->m); nmod_poly_factor_clear(sl->fac); sl->live = 0; }
    nmod_poly_init(sl->m, p);
    nmod_poly_set(sl->m, Mp);
    nmod_poly_factor_init(sl->fac);
    nmod_poly_factor(sl->fac, Mp);
    sl->p = p; sl->live = 1;
    return sl->fac;
}

static int fg_gcd_mod_p(ulong p, const fmpq_mpoly_t A, const fmpq_mpoly_t B,
                        const fmpq_mpoly_ctx_struct* qctx, slong ngens, slong tau_idx,
                        const nmod_poly_t Mp, slong n,
                        const ulong* leadA, const ulong* leadB,
                        ulong** mons_out, ulong** res_out, slong* nmon_out) {
    *mons_out = NULL; *res_out = NULL; *nmon_out = 0;

    /* M must stay squarefree mod p, else the residue "fields" overlap. */
    {
        nmod_poly_t d, dm; nmod_poly_init(d, p); nmod_poly_init(dm, p);
        nmod_poly_derivative(dm, Mp);
        nmod_poly_gcd(d, Mp, dm);
        int sqfree = (nmod_poly_degree(d) == 0) && (nmod_poly_degree(Mp) == n);
        nmod_poly_clear(d); nmod_poly_clear(dm);
        if (!sqfree) return 0;
    }

    const nmod_poly_factor_struct* fac = fg_factor_memo(Mp, p);
    if (!fac) return 0;
    slong r = fac->num;

    slong nmon = -1;
    ulong* mons = NULL;
    nmod_poly_struct** cc = flint_calloc((size_t)r, sizeof(nmod_poly_struct*));
    int ok = 1;

    for (slong k = 0; k < r && ok; k++) {
        fq_nmod_ctx_t fq;
        fq_nmod_ctx_init_modulus(fq, fac->p + k, "t");
        fq_nmod_mpoly_ctx_t fctx;
        fq_nmod_mpoly_ctx_init(fctx, ngens, ORD_LEX, fq);

        fq_nmod_mpoly_t a, b, g;
        fq_nmod_mpoly_init(a, fctx); fq_nmod_mpoly_init(b, fctx); fq_nmod_mpoly_init(g, fctx);

        clock_t t_l = clock();
        if (!fg_lift(a, A, qctx, ngens, tau_idx, fctx, fq, p) ||
            !fg_lift(b, B, qctx, ngens, tau_idx, fctx, fq, p)) {
            ok = 0;
        }
        FG_TICK(t_lift, t_l);
        /* A degree collapse mod p invalidates the image gcd. */
        if (ok) {
            ulong* e = flint_malloc(sizeof(ulong) * (size_t)ngens);
            if (fq_nmod_mpoly_is_zero(a, fctx) || fq_nmod_mpoly_is_zero(b, fctx)) ok = 0;
            if (ok) {
                fq_nmod_mpoly_get_term_exp_ui(e, a, 0, fctx);
                if (fg_lead_cmp(e, leadA, ngens) != 0) ok = 0;
            }
            if (ok) {
                fq_nmod_mpoly_get_term_exp_ui(e, b, 0, fctx);
                if (fg_lead_cmp(e, leadB, ngens) != 0) ok = 0;
            }
            flint_free(e);
        }
        clock_t t_g = clock();
        if (ok && !fq_nmod_mpoly_gcd(g, a, b, fctx)) ok = 0;
        FG_TICK(t_resgcd, t_g);
        if (ok) {
            fq_nmod_mpoly_make_monic(g, g, fctx);
            slong ng = fq_nmod_mpoly_length(g, fctx);
            if (nmon < 0) {
                nmon = ng;
                slong ne = ng * ngens;
                mons = flint_malloc(sizeof(ulong) * (size_t)(ne > 0 ? ne : 1));
                for (slong i = 0; i < ng; i++)
                    fq_nmod_mpoly_get_term_exp_ui(mons + i * ngens, g, i, fctx);
            } else if (ng != nmon) {
                ok = 0;                      /* components disagree: unlucky p */
            } else {
                ulong* e = flint_malloc(sizeof(ulong) * (size_t)ngens);
                for (slong i = 0; i < ng && ok; i++) {
                    fq_nmod_mpoly_get_term_exp_ui(e, g, i, fctx);
                    if (fg_lead_cmp(e, mons + i * ngens, ngens) != 0) ok = 0;
                }
                flint_free(e);
            }
        }
        if (ok) {
            cc[k] = flint_malloc(sizeof(nmod_poly_struct) * (size_t)(nmon ? nmon : 1));
            for (slong i = 0; i < nmon; i++) {
                fq_nmod_t c; fq_nmod_init(c, fq);
                fq_nmod_mpoly_get_term_coeff_fq_nmod(c, g, i, fctx);
                nmod_poly_init(cc[k] + i, p);
                nmod_poly_set(cc[k] + i, c);        /* fq_nmod_t IS nmod_poly_t */
                fq_nmod_clear(c, fq);
            }
        }
        fq_nmod_mpoly_clear(a, fctx); fq_nmod_mpoly_clear(b, fctx); fq_nmod_mpoly_clear(g, fctx);
        fq_nmod_mpoly_ctx_clear(fctx);
        fq_nmod_ctx_clear(fq);
    }

    /* Lift the r component coefficients of each monomial back into F_p[t]/(M).
     *
     * The moduli m_1..m_r do not depend on the monomial, so the CRT is
     * precomputed ONCE per prime as a straight-line program and then run per
     * monomial.  The previous form recomputed nmod_poly_xgcd(accmod, m_k) inside
     * the monomial loop -- nmon*(r-1) extended gcds where r-1 suffice, on the
     * single most expensive operation in the loop. */
    ulong* res = NULL;
    clock_t t_c = clock();
    if (ok && nmon >= 0) {
        slong nc = nmon * n;
        res = flint_calloc((size_t)(nc > 0 ? nc : 1), sizeof(ulong));
        nmod_poly_multi_crt_t CRT;
        nmod_poly_multi_crt_init(CRT);
        if (!nmod_poly_multi_crt_precompute(CRT, fac->p, r)) {
            ok = 0;                          /* moduli not coprime: unlucky p */
        } else {
            nmod_poly_t acc; nmod_poly_init(acc, p);
            nmod_poly_struct* vals = flint_malloc(sizeof(nmod_poly_struct) * (size_t)(r > 0 ? r : 1));
            for (slong i = 0; i < nmon; i++) {
                for (slong k = 0; k < r; k++) vals[k] = cc[k][i];
                nmod_poly_multi_crt_precomp(acc, CRT, vals);
                for (slong j = 0; j < n; j++)
                    res[i * n + j] = nmod_poly_get_coeff_ui(acc, j);
            }
            flint_free(vals);
            nmod_poly_clear(acc);
        }
        nmod_poly_multi_crt_clear(CRT);
    }
    FG_TICK(t_crt, t_c);

    for (slong k = 0; k < r; k++)
        if (cc[k]) {
            for (slong i = 0; i < nmon; i++) nmod_poly_clear(cc[k] + i);
            flint_free(cc[k]);
        }
    flint_free(cc);

    if (!ok || nmon < 0) {
        if (mons) flint_free(mons);
        if (res) flint_free(res);
        return 0;
    }
    *mons_out = mons; *res_out = res; *nmon_out = nmon;
    return 1;
}

/* Does G divide A over K?  {G, M} is a Groebner basis (coprime leading
 * monomials: G is monic so its lead is tau-free, M's is tau^n), so the ideal
 * remainder is zero exactly when A is in (G, M), i.e. G | A modulo M. */
static int fg_divides(const fmpq_mpoly_t A, const fmpq_mpoly_t G, const fmpq_mpoly_t M,
                      const fmpq_mpoly_ctx_struct* ctx) {
    fmpq_mpoly_t q0, q1, rem;
    fmpq_mpoly_init(q0, ctx); fmpq_mpoly_init(q1, ctx); fmpq_mpoly_init(rem, ctx);
    fmpq_mpoly_struct* gens[2]; gens[0] = (fmpq_mpoly_struct*)G; gens[1] = (fmpq_mpoly_struct*)M;
    fmpq_mpoly_struct* qs[2];   qs[0] = q0; qs[1] = q1;
    fmpq_mpoly_divrem_ideal(qs, rem, A, gens, 2, ctx);
    int z = fmpq_mpoly_is_zero(rem, ctx);
    fmpq_mpoly_clear(q0, ctx); fmpq_mpoly_clear(q1, ctx); fmpq_mpoly_clear(rem, ctx);
    return z;
}

/* NOTE on normalisation.  The answer is left MONIC and is deliberately not
 * rescaled to a primitive integral associate the way the plain-Q kernel is.
 * Clearing denominators would happen in theta's power basis, which is the wrong
 * basis whenever the result is rendered in another one, and the spurious
 * content that introduces is visible: `Expand` folds 2*I into Complex[0, 2], so
 * the atom set of (x + I y)(x + 1) is {I, 2 I} and the primitive element comes
 * back as theta = 3 I — clearing denominators there turned x + I y into
 * 3 x + 3 I y.  The compositum does the same through sqrt2 = (theta^3 - 9 theta)/2.
 * Monic is canonical, is what the residue-field gcds already are, and is what
 * makes {G, M} a Groebner basis for the certificate. */

/* The modular loop: certified gcd of A and B (both already reduced mod M) in
 * Q[gens, tau]/(M).  Returns 1 with G set, 0 on decline. */
static int fg_modular_gcd(fmpq_mpoly_t G, const fmpq_mpoly_t A, const fmpq_mpoly_t B,
                          const fmpq_mpoly_t M, const fmpq_mpoly_ctx_struct* ctx,
                          const Expr* mp, slong ngens, slong tau_idx, slong n) {
    slong nvars = ngens + 1;
    ulong* leadA = flint_malloc(sizeof(ulong) * (size_t)ngens);
    ulong* leadB = flint_malloc(sizeof(ulong) * (size_t)ngens);
    fg_lead_mon(leadA, A, ctx, ngens);
    fg_lead_mon(leadB, B, ctx, ngens);

    FgAcc acc; memset(&acc, 0, sizeof acc);
    fmpz_t modulus; fmpz_init_set_ui(modulus, 1);
    /* The last candidate certified, so an unchanged one is not re-certified. */
    fmpq_mpoly_t Gprev; fmpq_mpoly_init(Gprev, ctx);
    int have_prev = 0;
    int done = 0;

    /* The fewest irreducible factors any prime has yet given M.  The prime is
     * chosen to MINIMISE that count, because fg_gcd_mod_p runs one multivariate
     * gcd per factor and profiling says those gcds are essentially the whole cost
     * of the algorithm: over 200 small calls they were 0.062s against 0.008s for
     * lift, CRT, reconstruction and the certificate combined.
     *
     * The direction is not obvious and was measured rather than assumed.  A
     * totally split prime gives n components over F_p, where coefficient
     * arithmetic is a single word; an inert one gives a single component over
     * F_p^n, where it is degree-n polynomial arithmetic.  Trading n cheap gcds
     * for one expensive gcd is therefore only a win if the per-call cost of
     * fq_nmod_mpoly_gcd -- its context setup, allocation and Zippel/Brown
     * machinery -- outweighs the more expensive coefficients, and at the sizes
     * this engine sees it does, comfortably: choosing the most-split prime
     * instead made the residue work 1.6x slower at n=2 and 2.6x slower at n=8.
     * Should this ever be run on much larger operands, where the coefficient
     * arithmetic could come to dominate the per-call overhead, that balance is
     * worth re-measuring.
     *
     * rmin is learned on the first pass and then stops the scan as soon as a
     * prime matches the best seen.  That matters because the achievable minimum
     * is a property of the Galois group, not a constant: for a non-cyclic group
     * such as Q(sqrt2, sqrt3) no prime is inert at all, so scanning for r == 1
     * would reject every candidate and spend the whole budget. */
    slong rmin = 0;
    int out_of_primes = 0;
    int pi = 0;                          /* index into the shared prime pool */

    for (int it = 0; it < FG_MAX_PRIMES && !done && !out_of_primes; it++) {
        ulong bestp = 0; slong bestr = 0;
        nmod_poly_t Mp;
        for (int s = 0; s < FG_PRIME_SCAN; s++) {
            int qi = pi;
            ulong q = fg_prime(pi++);
            if (q == 0) { out_of_primes = 1; break; }
            if (g_fg_stats_on > 0) g_fg_stats.primes_tried++;
            slong r = fg_split_count_memo(mp, qi, q, n);
            if (r < 0) { out_of_primes = 1; break; }
            if (r > 0 && (bestr == 0 || r < bestr)) { bestr = r; bestp = q; }
            if (bestr == 1 || (rmin > 0 && bestr == rmin)) break;
        }
        if (out_of_primes) break;
        if (bestr == 0) continue;            /* none of the scanned primes usable */
        if (rmin == 0 || bestr < rmin) rmin = bestr;

        /* Every prime the scan looked at is spent: pi only ever advances, because
         * the CRT is valid only over DISTINCT primes. */
        nmod_poly_init(Mp, bestp);
        if (!fg_minpoly_mod(Mp, mp, bestp)) { nmod_poly_clear(Mp); break; }

        ulong *mons = NULL, *res = NULL; slong nmon = 0;
        int got = fg_gcd_mod_p(bestp, A, B, ctx, ngens, tau_idx, Mp, n, leadA, leadB,
                               &mons, &res, &nmon);
        nmod_poly_clear(Mp);
        if (!got) continue;
        if (g_fg_stats_on > 0) g_fg_stats.primes_used++;

        if (acc.nmon == 0 && acc.mons == NULL) {
            if (!fg_acc_reset(&acc, mons, nmon, res, ngens, n)) { if (mons) flint_free(mons); if (res) flint_free(res); break; }
            fmpz_set_ui(modulus, bestp);
        } else {
            int same = (nmon == acc.nmon);
            if (same)
                for (slong i = 0; i < nmon * ngens; i++)
                    if (mons[i] != acc.mons[i]) { same = 0; break; }
            if (!same) {
                /* An unlucky prime can only make the image gcd BIGGER, so the
                 * LEX-smaller leading monomial is the trustworthy one. */
                int c = fg_lead_cmp(mons, acc.mons, ngens);
                if (c <= 0) {
                    if (!fg_acc_reset(&acc, mons, nmon, res, ngens, n)) { if (mons) flint_free(mons); if (res) flint_free(res); break; }
                    fmpz_set_ui(modulus, bestp);
                } else {
                    if (mons) flint_free(mons);
                    if (res) flint_free(res);
                    continue;                      /* this prime is the unlucky one */
                }
            } else {
                for (slong i = 0; i < nmon * n; i++)
                    fmpz_CRT_ui(acc.co + i, acc.co + i, modulus, res[i], bestp, 0);
                fmpz_mul_ui(modulus, modulus, bestp);
            }
        }
        if (mons) flint_free(mons);
        if (res) flint_free(res);

        /* Try to reconstruct, then certify.  Both may fail early; that just
         * means another prime is needed.
         *
         * Terms are pushed rather than keyed-inserted: set_coeff does a binary
         * search and a memmove per term, which is O(L^2) over the whole
         * candidate, and the monomials arrive in LEX-descending order already
         * (acc.mons is in that order and tau ascends within a monomial, which is
         * LEX-descending on the full vector because tau is the LAST variable).
         * sort_terms is kept as the cheap guarantee of the invariant rather than
         * trusting that reasoning at every future edit. */
        clock_t t_r = clock();
        fmpq_mpoly_zero(G, ctx);
        int recon = 1;
        {
            fmpq_t q; fmpq_init(q);
            ulong* e = flint_calloc((size_t)nvars, sizeof(ulong));
            for (slong i = 0; i < acc.nmon && recon; i++) {
                for (slong j = 0; j < n; j++) {
                    if (!fmpq_reconstruct_fmpz(q, acc.co + i * n + j, modulus)) { recon = 0; break; }
                    if (fmpq_is_zero(q)) continue;
                    memcpy(e, acc.mons + i * ngens, (size_t)ngens * sizeof(ulong));
                    e[tau_idx] = (ulong)j;
                    fmpq_mpoly_push_term_fmpq_ui(G, q, e, ctx);
                }
            }
            flint_free(e); fmpq_clear(q);
            if (recon) fmpq_mpoly_sort_terms(G, ctx);
        }
        FG_TICK(t_recon, t_r);
        if (!recon || fmpq_mpoly_is_zero(G, ctx)) continue;

        /* A constant candidate needs no certificate at all: a nonzero element of
         * K is a unit, so it divides both operands trivially and the gcd is 1 up
         * to that unit.  This is the commonest case in practice -- most gcds
         * asked of this engine are of coprime operands -- and taking it here
         * skips the ideal division entirely. */
        if (fmpq_mpoly_is_fmpq(G, ctx)) { done = 1; break; }

        /* Certify each DISTINCT candidate exactly once.
         *
         * Not "once the candidate has stabilised over two primes": measured, the
         * certificate costs ~5us while one prime's residue-field gcds cost
         * ~150us, so waiting for a second prime before certifying doubles the
         * dominant cost to save a negligible one -- it made the small cases 2x
         * slower.  Certifying immediately means an easy input finishes on the
         * FIRST prime.
         *
         * Re-certifying an unchanged candidate is the only thing worth skipping,
         * and it is skippable because fg_divides is exact and deterministic: a G
         * that does not divide A never will, however many primes are added.  A
         * candidate that is still wrong because the modulus is too small does not
         * reach here at all -- fmpq_reconstruct_fmpz fails outright and the loop
         * has already continued. */
        if (!have_prev || !fmpq_mpoly_equal(G, Gprev, ctx)) {
            fmpq_mpoly_set(Gprev, G, ctx);
            have_prev = 1;
            clock_t t_c = clock();
            if (g_fg_stats_on > 0) g_fg_stats.certs++;
            if (fg_divides(A, G, M, ctx) && fg_divides(B, G, M, ctx)) {
                done = 1;
                if (g_fg_stats_on > 0) g_fg_stats.cert_pass++;
            }
            FG_TICK(t_cert, t_c);
        }
    }

    fg_acc_clear(&acc);
    fmpq_mpoly_clear(Gprev, ctx);
    fmpz_clear(modulus);
    flint_free(leadA); flint_free(leadB);
    return done;
}

/* ---- surface normalisation: radicals / Root objects -> one number field ---- */

/* Does `e` contain no free symbol?  Separates a CONSTANT radical (Sqrt[2],
 * Sqrt[1 + Sqrt[2]]) from a PARAMETRIC one (Sqrt[k]) — the latter is a rational
 * function field, not a number field, and belongs to flint_parametric_sqrt_gcd. */
static int fg_symbol_free(const Expr* e) {
    if (!e) return 1;
    if (e->type == EXPR_SYMBOL) return 0;
    if (e->type != EXPR_FUNCTION) return 1;
    /* A symbolic head NAMES an operation (the Plus of Sqrt[1 + Sqrt[2]]); only a
     * compound head could itself carry a variable. */
    const Expr* h = e->data.function.head;
    if (h && h->type != EXPR_SYMBOL && !fg_symbol_free(h)) return 0;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!fg_symbol_free(e->data.function.args[i])) return 0;
    return 1;
}

/* Could `e` be an algebraic CONSTANT?  A cheap structural pre-filter, so the
 * common decline costs a tree walk and not a qqbar construction per node. */
static int fg_maybe_algebraic(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return 0;
    const char* h = fn_head_name(e);
    if (!h) return 0;
    if (h == SYM_Root || h == SYM_AlgebraicNumber ||
        h == SYM_Complex) return 1;
    if (h == SYM_Power && e->data.function.arg_count == 2) {
        const Expr* b = e->data.function.args[0];
        const Expr* x = e->data.function.args[1];
        int xrat = (x->type == EXPR_FUNCTION && fn_head_name(x) &&
                    fn_head_name(x) == SYM_Rational);
        /* Sqrt[2], 2^(1/3), and the nested Sqrt[1 + Sqrt[2]] — but NOT Sqrt[k],
         * whose base carries a symbol and which is a parametric regime. */
        return xrat && fg_symbol_free(b);
    }
    return 0;
}

/* Does `e` carry any algebraic constant at all?  The whole engine declines when
 * this is false, and it is by far the most common case, so it runs first. */
static int fg_has_algebraic(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return 0;
    if (fg_maybe_algebraic(e)) return 1;
    if (fg_has_algebraic(e->data.function.head)) return 1;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (fg_has_algebraic(e->data.function.args[i])) return 1;
    return 0;
}

/* Count distinct free symbols, stopping at `want`.  The engine only exists for
 * the MULTIVARIATE case, so a univariate operand can decline before any of the
 * expensive normalisation runs. */
static void fg_count_syms(const Expr* e, const char** seen, size_t* n, size_t want) {
    if (!e || *n >= want) return;
    if (e->type == EXPR_SYMBOL) {
        for (size_t i = 0; i < *n; i++)
            if (strcmp(seen[i], e->data.symbol.name) == 0) return;
        seen[(*n)++] = e->data.symbol.name;
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    const char* h = fn_head_name(e);
    /* theta is the field's label and the coordinates are rationals: neither
     * contributes a polynomial variable (mirrors collect_variables). */
    if (h && (h == SYM_AlgebraicNumber || h == SYM_Root)) return;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        fg_count_syms(e->data.function.args[i], seen, n, want);
}

/* Memo for "is this Expr an algebraic-constant atom?".  Bounded and process
 * lifetime, in the style of flint_qqbar.c's generator cache; a hash match is
 * confirmed with expr_eq so a collision cannot give a wrong verdict. */
#define FG_ATOM_NO       0
#define FG_ATOM_RATIONAL 1
#define FG_ATOM_YES      2
#define FG_ATOM_CACHE    512
typedef struct { uint64_t hash; Expr* key; int verdict; } FgAtomSlot;
static FgAtomSlot g_fg_atom_cache[FG_ATOM_CACHE];

static int fg_atom_memo_get(const Expr* e) {
    uint64_t h = expr_hash(e);
    FgAtomSlot* s = &g_fg_atom_cache[h % FG_ATOM_CACHE];
    if (s->key && s->hash == h && expr_eq(s->key, (Expr*)e)) return s->verdict;
    return -1;
}

static void fg_atom_memo_put(const Expr* e, int verdict) {
    uint64_t h = expr_hash(e);
    FgAtomSlot* s = &g_fg_atom_cache[h % FG_ATOM_CACHE];
    Expr* copy = expr_copy((Expr*)e);
    if (!copy) return;
    if (s->key) expr_free(s->key);
    s->key = copy; s->hash = h; s->verdict = verdict;
}

/* Collect the distinct non-rational algebraic CONSTANTS of `e` (Sqrt[2],
 * 2^(1/3), Root[..], Complex, ...).  Returns 0 for anything that is not a
 * polynomial over such constants. */
/* An exact rational: Integer, BigInt or Rational[p, q]. */
static int fg_is_rational_atom(const Expr* e) {
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT) return 1;
    return e->type == EXPR_FUNCTION && fn_head_name(e) == SYM_Rational;
}

static int fg_collect_atoms(const Expr* e, Expr*** atoms, size_t* na, size_t* cap) {
    if (!e) return 0;
    switch (e->type) {
        case EXPR_INTEGER: case EXPR_BIGINT: case EXPR_SYMBOL: return 1;
        case EXPR_FUNCTION: break;
        default: return 0;                       /* inexact: not exact over Q */
    }
    const char* h = fn_head_name(e);
    if (!h) return 0;
    if (h == SYM_Rational) return 1;
    if (h == SYM_Plus || h == SYM_Times) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!fg_collect_atoms(e->data.function.args[i], atoms, na, cap)) return 0;
        return 1;
    }
    if (h == SYM_Power && e->data.function.arg_count == 2) {
        const Expr* ex = e->data.function.args[1];
        if (ex->type == EXPR_INTEGER && ex->data.integer >= 0)
            return fg_collect_atoms(e->data.function.args[0], atoms, na, cap);
        /* a rational power of an integer is an algebraic constant: fall through */
    }
    /* A Gaussian constant a + b I (a, b rational) is the one atom I, not an atom
     * of its own: each distinct Complex[a, b] counted as a separate algebraic
     * number made the common field of a Q(I, Sqrt[3]) pair a primitive-element
     * search over 39 "generators", which gave up after 6.4 s (fg_subst_atoms
     * writes a + b I accordingly). */
    if (h == SYM_Complex && e->data.function.arg_count == 2 &&
        fg_is_rational_atom(e->data.function.args[0]) && fg_is_rational_atom(e->data.function.args[1])) {
        Expr* iu = expr_new_function(expr_new_symbol(SYM_Complex),
                                     (Expr*[]){ expr_new_integer(0), expr_new_integer(1) }, 2);
        int found = 0;
        for (size_t i = 0; i < *na && !found; i++)
            if (expr_eq((*atoms)[i], iu)) found = 1;
        if (found) { expr_free(iu); return 1; }
        if (*na == *cap) {
            size_t nc = *cap ? *cap * 2 : 4;
            Expr** np = realloc(*atoms, nc * sizeof(Expr*));
            if (!np) { expr_free(iu); return 0; }
            *atoms = np; *cap = nc;
        }
        (*atoms)[(*na)++] = iu;
        return 1;
    }
    if (!fg_maybe_algebraic(e)) return 0;        /* not a shape qqbar can use */
    /* An algebraic constant iff qqbar accepts it and it is not already rational.
     * Memoised because this runs per candidate node per gcd and the same handful
     * of constants recur across thousands of calls, while qqbar's own genfd
     * cache only remembers SUCCESSES — a node that is not an algebraic atom
     * (qqbar declines, or it is really a rational) paid a fresh construction
     * every time.  On the A40 antiderivative that was 496 constructions. */
    int verdict = fg_atom_memo_get(e);
    if (verdict < 0) {
            Expr* mpc = flint_qqbar_gen_minpoly_coeffs(e);
        int deg1 = (mpc && mpc->type == EXPR_FUNCTION &&
                    mpc->data.function.arg_count <= 2);
        verdict = !mpc ? FG_ATOM_NO : (deg1 ? FG_ATOM_RATIONAL : FG_ATOM_YES);
        if (mpc) expr_free(mpc);
        fg_atom_memo_put(e, verdict);
    }
    if (verdict == FG_ATOM_NO) return 0;
    if (verdict == FG_ATOM_RATIONAL) return 1;   /* degree <= 1: a rational */
    for (size_t i = 0; i < *na; i++)
        if (expr_eq((*atoms)[i], e)) return 1;
    if (*na == *cap) {
        size_t nc = *cap ? *cap * 2 : 4;
        Expr** np = realloc(*atoms, nc * sizeof(Expr*));
        if (!np) return 0;
        *atoms = np; *cap = nc;
    }
    (*atoms)[(*na)++] = expr_copy((Expr*)e);
    return 1;
}

/* Memo for the primitive-element normalisation.  Building the common field of a
 * set of radicals is a qqbar primitive-element search with precision escalation
 * — on the A40 antiderivative it was 113 calls costing 1.065 s, against 0.003 s
 * for all 43 modular GCDs those calls enabled.  The atom set repeats constantly
 * (it is a property of the tower, not of the operands), so it is cached by atom
 * list, the same way the .m layer's FieldDataMemo caches FieldData. */
#define FG_FIELD_CACHE 64
typedef struct {
    uint64_t hash; Expr* key; Expr* imgs;
    int dep;            /* fg_atoms_dependent verdict: -1 not yet computed */
} FgFieldSlot;
static FgFieldSlot g_fg_field_cache[FG_FIELD_CACHE];

/* Are the algebraic atoms of an input DEPENDENT over Q?  `n` is [K:Q] for the
 * common field K = Q(atoms).  Independent atoms have a product basis of size
 * prod(deg alpha_i) == n; anything larger means some atom is a polynomial in
 * the others (q^3 in q, 1/Sqrt[2] in Sqrt[2], a denestable nested radical in
 * the radicals of its radicand), i.e. a relation the indeterminate model of the
 * classical gcd does not see.  An atom whose degree is unknown counts as
 * dependent: routing it to the certified engine is never wrong, only slower. */
static int fg_atoms_dependent(Expr* const* atoms, size_t natoms, slong n) {
    slong prod = 1;
    for (size_t i = 0; i < natoms; i++) {
        Expr* am = flint_qqbar_gen_minpoly_coeffs(atoms[i]);
        slong d = (am && am->type == EXPR_FUNCTION && am->data.function.arg_count >= 2)
                ? (slong)am->data.function.arg_count - 1 : 0;
        expr_free(am);
        if (d < 1) return 1;
        prod *= d;
        if (prod > n) return 1;                  /* stop before any overflow */
    }
    return prod > n;
}

/* [K:Q] read off the images: the degree of the primitive element theta of the
 * first AlgebraicNumber image (all images share theta).  0 when none has one. */
static slong fg_images_field_degree(const Expr* imgs) {
    for (size_t i = 0; i < imgs->data.function.arg_count; i++) {
        const Expr* im = imgs->data.function.args[i];
        if (im->type != EXPR_FUNCTION || fn_head_name(im) != SYM_AlgebraicNumber ||
            im->data.function.arg_count != 2) continue;
        Expr* mp = flint_qqbar_gen_minpoly_coeffs(im->data.function.args[0]);
        slong n = (mp && mp->type == EXPR_FUNCTION && mp->data.function.arg_count >= 2)
                ? (slong)mp->data.function.arg_count - 1 : 0;
        expr_free(mp);
        return n;
    }
    return 0;
}

/* The common-field images of `atoms`, cached.  Returns a borrowed Expr (a List
 * parallel to atoms), or NULL when the field could not be built.  When `dep` is
 * non-NULL it receives whether the atoms are algebraically dependent (see
 * fg_atoms_dependent), computed once per atom set and cached with the images,
 * so the univariate gate of flint_field_gcd costs a cache hit on a repeat. */
static const Expr* fg_field_images_dep(Expr* const* atoms, size_t na, int* dep) {
    Expr** keyargs = malloc(sizeof(Expr*) * (na ? na : 1));
    if (!keyargs) return NULL;
    for (size_t i = 0; i < na; i++) keyargs[i] = expr_copy(atoms[i]);
    Expr* key = expr_new_function(expr_new_symbol(SYM_List), keyargs, na);
    /* expr_new_function consumes keyargs' elements on success only, so a failure
     * here still owns the na copies made above. */
    if (!key) {
        for (size_t i = 0; i < na; i++) expr_free(keyargs[i]);
        free(keyargs);
        return NULL;
    }
    free(keyargs);

    uint64_t h = expr_hash(key);
    FgFieldSlot* sl = &g_fg_field_cache[h % FG_FIELD_CACHE];
    if (sl->key && sl->hash == h && expr_eq(sl->key, key)) {
        expr_free(key);
        if (dep && sl->imgs) {
            if (sl->dep < 0)
                sl->dep = fg_atoms_dependent(atoms, na, fg_images_field_degree(sl->imgs));
            *dep = sl->dep;
        }
        return sl->imgs;                         /* may be NULL: a cached decline */
    }
    Expr* imgs = flint_qqbar_to_number_field_common((const Expr* const*)atoms, na, 0);
    if (imgs && (imgs->type != EXPR_FUNCTION ||
                 imgs->data.function.arg_count != na)) {
        expr_free(imgs); imgs = NULL;
    }
    if (sl->key) expr_free(sl->key);
    if (sl->imgs) expr_free(sl->imgs);
    sl->key = key; sl->hash = h; sl->imgs = imgs; sl->dep = -1;
    if (dep && imgs) {
        sl->dep = fg_atoms_dependent(atoms, na, fg_images_field_degree(imgs));
        *dep = sl->dep;
    }
    return imgs;
}

static const Expr* fg_field_images(Expr* const* atoms, size_t na) {
    return fg_field_images_dep(atoms, na, NULL);
}

/* Replace each atom by its image; every other node copied structurally. */
static Expr* fg_subst_atoms(const Expr* e, Expr* const* atoms, Expr* const* imgs, size_t na) {
    if (!e) return NULL;
    for (size_t i = 0; i < na; i++)
        if (expr_eq((Expr*)e, atoms[i])) return expr_copy(imgs[i]);
    /* a + b I with I an atom (fg_collect_atoms): a + b img(I) */
    if (e->type == EXPR_FUNCTION && fn_head_name(e) == SYM_Complex && e->data.function.arg_count == 2) {
        for (size_t i = 0; i < na; i++) {
            const Expr* at = atoms[i];
            if (at->type == EXPR_FUNCTION && fn_head_name(at) == SYM_Complex &&
                at->data.function.args[0]->type == EXPR_INTEGER && at->data.function.args[0]->data.integer == 0 &&
                at->data.function.args[1]->type == EXPR_INTEGER && at->data.function.args[1]->data.integer == 1)
                return expr_new_function(expr_new_symbol(SYM_Plus),
                    (Expr*[]){ expr_copy(e->data.function.args[0]),
                               expr_new_function(expr_new_symbol(SYM_Times),
                                   (Expr*[]){ expr_copy(e->data.function.args[1]), expr_copy(imgs[i]) }, 2) }, 2);
        }
    }
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    size_t n = e->data.function.arg_count;
    Expr** args = malloc(sizeof(Expr*) * (n ? n : 1));
    if (!args) return NULL;
    for (size_t i = 0; i < n; i++) {
        args[i] = fg_subst_atoms(e->data.function.args[i], atoms, imgs, na);
        if (!args[i]) { for (size_t j = 0; j < i; j++) expr_free(args[j]); free(args); return NULL; }
    }
    Expr* r = expr_new_function(expr_copy(e->data.function.head), args, n);
    free(args);
    return r;
}

/* ---- rendering a K-element back in the caller's own surface spelling ----
 *
 * The engine computes in the canonical representation, where theta is the
 * qqbar primitive element -- and qqbar_to_expr spells anything of degree >= 3
 * as a Root object.  Handing that back would turn a perfectly good
 * `x + 2^(1/3) y` into `x + Root[-2 + #1^3 &, 1] y`, and a Q(sqrt2, sqrt3)
 * answer into a degree-4 Root, which is correct but unreadable and a
 * regression on input that was already spelled in radicals.
 *
 * So the answer is mapped back into the PRODUCT BASIS of the caller's own
 * atoms: the monomials alpha_1^e1 ... alpha_k^ek with e_i < deg(alpha_i).
 * When there are prod(deg alpha_i) == [K:Q] of them they are a Q-basis of K,
 * so the matrix P whose columns are their theta-coordinates is invertible;
 * P^-1 turns theta-coordinates into coordinates over products of the original
 * radicals.  (k == 1 is the same construction with basis {1, a, a^2, ...},
 * which is why a single cube root comes back as a cube root.)  If the atoms
 * do not span -- a dependent or non-maximal set -- the struct stays `ready`
 * == 0 and the caller falls back to expanding in theta, still correct. */
/* FgRender is declared in flint_bridge_internal.h. */

static void fg_render_clear(FgRender* R) {
    if (!R) return;
    if (R->prod) { for (slong i = 0; i < R->nprod; i++) expr_free(R->prod[i]); free(R->prod); }
    if (R->ready) fmpq_mat_clear(R->Pinv);
    R->prod = NULL; R->ready = 0;
}

/* alpha_1^e1 ... alpha_k^ek as a surface Expr (1 when every e_i is 0). */
static Expr* fg_prod_expr(Expr* const* atoms, const slong* e, size_t k) {
    Expr** f = malloc(sizeof(Expr*) * (k ? k : 1));
    size_t nf = 0;
    for (size_t i = 0; i < k; i++) {
        if (e[i] == 0) continue;
        Expr* a = expr_copy(atoms[i]);
        if (e[i] > 1) {
            Expr* pw[2] = { a, expr_new_integer((int64_t)e[i]) };
            a = expr_new_function(expr_new_symbol(SYM_Power), pw, 2);
        }
        f[nf++] = a;
    }
    Expr* r = (nf == 0) ? expr_new_integer(1)
            : (nf == 1) ? f[0]
            : expr_new_function(expr_new_symbol(SYM_Times), f, nf);
    free(f);
    return r;
}

/* Build the product basis of `atoms` (with images `imgs` in Q(theta)) and the
 * change-of-basis inverse.  Leaves R->ready == 0 when it does not span. */
/* Build R over the selected atoms sel[0..nsel) (their degrees in adeg[]):
 * R->ready when their product basis spans K, i.e. P is invertible. */
static void fg_render_try(FgRender* R, Expr* const* atoms, Expr* const* imgs, const size_t* sel,
                          size_t nsel, const slong* adeg, const nf_t nf, slong n) {
    slong deg[8]; nf_elem_t av[8];
    size_t nav = 0;
    int ok = 1;
    size_t k;
    /* Re-express the selection as the dense arrays the basis walk below uses. */
    Expr* satoms[8];
    for (size_t s = 0; s < nsel; s++) {
        size_t i = sel[s];
        deg[s] = adeg[i];
        satoms[s] = atoms[i];
        nf_elem_init(av[s], nf); nav = s + 1;
        fmpq_poly_t p; fmpq_poly_init(p);
        const Expr* im = imgs[i];
        if (im->type == EXPR_FUNCTION && fn_head_name(im) &&
            fn_head_name(im) == SYM_AlgebraicNumber &&
            im->data.function.arg_count == 2) {
            const Expr* co = im->data.function.args[1];
            for (size_t j = 0; j < co->data.function.arg_count; j++) {
                fmpq_t c; fmpq_init(c);
                if (field_expr_to_fmpq(co->data.function.args[j], c))
                    fmpq_poly_set_coeff_fmpq(p, (slong)j, c);
                else ok = 0;
                fmpq_clear(c);
            }
        } else {
            fmpq_t c; fmpq_init(c);
            if (field_expr_to_fmpq(im, c)) fmpq_poly_set_coeff_fmpq(p, 0, c);
            else ok = 0;
            fmpq_clear(c);
        }
        nf_elem_set_fmpq_poly(av[s], p, nf);
        fmpq_poly_clear(p);
        if (!ok) break;
    }
    if (!ok) {
        for (size_t j = 0; j < nav; j++) nf_elem_clear(av[j], nf);
        return;
    }
    k = nsel;                       /* the basis walk runs over the SELECTION */
    atoms = satoms;
    R->nsel = nsel;
    for (size_t s = 0; s < nsel; s++) { R->sel_deg[s] = deg[s]; R->sel_atom[s] = satoms[s]; }

    /* columns of P: the theta-coordinates of each product-basis member */
    fmpq_mat_t P; fmpq_mat_init(P, n, n);
    R->prod = calloc((size_t)n, sizeof(Expr*));
    slong e[8]; memset(e, 0, sizeof e);
    nf_elem_t acc; nf_elem_init(acc, nf);
    fmpq_poly_t co; fmpq_poly_init(co);
    for (slong m = 0; m < n; m++) {
        nf_elem_one(acc, nf);
        for (size_t i = 0; i < k; i++)
            for (slong t = 0; t < e[i]; t++) nf_elem_mul(acc, acc, av[i], nf);
        nf_elem_get_fmpq_poly(co, acc, nf);
        for (slong j = 0; j < n; j++) {
            fmpq_t c; fmpq_init(c);
            fmpq_poly_get_coeff_fmpq(c, co, j);
            fmpq_set(fmpq_mat_entry(P, j, m), c);
            fmpq_clear(c);
        }
        R->prod[m] = fg_prod_expr(atoms, e, k);
        for (size_t i = 0; i < k; i++) {          /* odometer over the exponents */
            if (++e[i] < deg[i]) break;
            e[i] = 0;
        }
    }
    fmpq_poly_clear(co); nf_elem_clear(acc, nf);
    for (size_t i = 0; i < k; i++) nf_elem_clear(av[i], nf);

    fmpq_mat_init(R->Pinv, n, n);
    if (fmpq_mat_inv(R->Pinv, P)) { R->ready = 1; R->nprod = n; }
    else { fmpq_mat_clear(R->Pinv); for (slong i = 0; i < n; i++) expr_free(R->prod[i]);
           free(R->prod); R->prod = NULL; }
    fmpq_mat_clear(P);
}

/* The atoms the render-back may be handed (it selects at most
 * FG_RENDER_MAX_ATOMS of them). */
#define FG_RENDER_MAX_INPUT 32

/* An atom's image (AlgebraicNumber[theta, {..}] or a rational) as an nf_elem;
 * 0 when it is neither. */
static int fg_image_nf(nf_elem_t out, const Expr* im, const nf_t nf) {
    fmpq_poly_t p; fmpq_poly_init(p);
    int ok = 1;
    if (im->type == EXPR_FUNCTION && fn_head_name(im) == SYM_AlgebraicNumber &&
        im->data.function.arg_count == 2) {
        const Expr* co = im->data.function.args[1];
        for (size_t j = 0; j < co->data.function.arg_count && ok; j++) {
            fmpq_t c; fmpq_init(c);
            if (field_expr_to_fmpq(co->data.function.args[j], c)) fmpq_poly_set_coeff_fmpq(p, (slong)j, c);
            else ok = 0;
            fmpq_clear(c);
        }
    } else {
        fmpq_t c; fmpq_init(c);
        if (field_expr_to_fmpq(im, c)) fmpq_poly_set_coeff_fmpq(p, 0, c);
        else ok = 0;
        fmpq_clear(c);
    }
    if (ok) nf_elem_set_fmpq_poly(out, p, nf);
    fmpq_poly_clear(p);
    return ok;
}

/* Greedy selection, largest degree first, of atoms each of FULL degree over
 * the field the earlier ones generate: the products b a^j (b the current
 * product basis, j < deg a) must be linearly independent.  1 with sel/nsel set
 * when the selection reaches [K:Q] = n. */
static int fg_render_select_independent(Expr* const* atoms, Expr* const* imgs, const size_t* ord,
                                        size_t nord, const slong* adeg, const nf_t nf, slong n,
                                        size_t* sel, size_t* nsel) {
    (void)atoms;
    nf_elem_struct* B = malloc((size_t)n * sizeof(nf_elem_struct));
    nf_elem_struct* C = malloc((size_t)n * sizeof(nf_elem_struct));
    for (slong i = 0; i < n; i++) { nf_elem_init(B + i, nf); nf_elem_init(C + i, nf); }
    nf_elem_one(B + 0, nf);
    slong m = 1;
    *nsel = 0;
    nf_elem_t a, ap; nf_elem_init(a, nf); nf_elem_init(ap, nf);
    fmpq_poly_t co; fmpq_poly_init(co);
    for (size_t t = 0; t < nord && m < n && *nsel < FG_RENDER_MAX_ATOMS; t++) {
        size_t i = ord[t];
        slong d = adeg[i];
        if (d < 2 || m * d > n) continue;
        if (!fg_image_nf(a, imgs[i], nf)) continue;
        /* C = { B_b a^j } */
        nf_elem_one(ap, nf);
        for (slong j = 0; j < d; j++) {
            for (slong b = 0; b < m; b++) nf_elem_mul(C + j * m + b, B + b, ap, nf);
            nf_elem_mul(ap, ap, a, nf);
        }
        fmpq_mat_t P; fmpq_mat_init(P, n, m * d);
        for (slong c = 0; c < m * d; c++) {
            nf_elem_get_fmpq_poly(co, C + c, nf);
            for (slong r = 0; r <= fmpq_poly_degree(co) && r < n; r++)
                fmpq_poly_get_coeff_fmpq(fmpq_mat_entry(P, r, c), co, r);
        }
        fmpq_mat_t Rr; fmpq_mat_init(Rr, n, m * d);
        slong rank = fmpq_mat_rref(Rr, P);
        fmpq_mat_clear(Rr);
        fmpq_mat_clear(P);
        if (rank != m * d) continue;
        for (slong c = 0; c < m * d; c++) nf_elem_set(B + c, C + c, nf);
        m *= d;
        sel[(*nsel)++] = i;
    }
    nf_elem_clear(a, nf); nf_elem_clear(ap, nf);
    fmpq_poly_clear(co);
    for (slong i = 0; i < n; i++) { nf_elem_clear(B + i, nf); nf_elem_clear(C + i, nf); }
    free(B); free(C);
    return m == n;
}

static void fg_render_init(FgRender* R, Expr* const* atoms, Expr* const* imgs,
                           size_t k, const Expr* theta, slong n) {
    memset(R, 0, sizeof *R);
    R->n = n;
    if (k == 0 || k > FG_RENDER_MAX_INPUT) return;

    fmpq_poly_t mpq; fmpq_poly_init(mpq);
    if (!field_theta_minpoly(theta, mpq)) { fmpq_poly_clear(mpq); return; }
    nf_t nf; nf_init(nf, mpq); fmpq_poly_clear(mpq);

    /* per-atom degree and its nf_elem image.  `nav` counts how many of av[] are
     * live, so every exit clears exactly those and no more.
     *
     * SELECTION.  The atom set is whatever the operands mention, and that is
     * routinely larger than a basis: Expand folds Sqrt[2] Sqrt[3] into Sqrt[6],
     * so the atoms of a Q(sqrt2, sqrt3) problem are {sqrt2, sqrt3, sqrt6} whose
     * product basis would have 8 members against [K:Q] = 4.  Taking every atom
     * therefore overshot and the render-back was abandoned for exactly the
     * compositum it exists to serve -- the answer came back as a degree-4 Root
     * per coefficient.  So atoms are taken GREEDILY, largest degree first,
     * skipping any that would overshoot, and stopping once the running product
     * reaches n.  Whether the chosen set really spans is not assumed: the
     * invertibility of P below is the test, and it already handles failure. */
    slong total = 1;

    size_t ord[FG_RENDER_MAX_INPUT];
    slong adeg[FG_RENDER_MAX_INPUT];
    size_t nord = 0;
    for (size_t i = 0; i < k; i++) {
        Expr* am = flint_qqbar_gen_minpoly_coeffs(atoms[i]);
        if (!am || am->type != EXPR_FUNCTION || am->data.function.arg_count < 2) {
            expr_free(am);
            nf_clear(nf);
            return;
        }
        adeg[i] = (slong)am->data.function.arg_count - 1;
        expr_free(am);
        ord[nord++] = i;
    }
    for (size_t i = 0; i + 1 < nord; i++)          /* insertion sort, k <= 32 */
        for (size_t j = i + 1; j < nord; j++)
            if (adeg[ord[j]] > adeg[ord[i]]) { size_t t = ord[i]; ord[i] = ord[j]; ord[j] = t; }

    size_t sel[FG_RENDER_MAX_ATOMS], nsel = 0;
    for (size_t t = 0; t < nord && total < n && nsel < FG_RENDER_MAX_ATOMS; t++) {
        size_t i = ord[t];
        if (adeg[i] < 2 || total * adeg[i] > n) continue;
        sel[nsel++] = i;
        total *= adeg[i];
    }
    /* The greedy choice can take an atom of the field the earlier ones
     * already generate (2^(2/3) after 2^(1/3)) and so miss a spanning set
     * that exists ({2^(1/3), (-1)^(2/3), Sqrt[3]} of degree 12): then every
     * subset of the right degree is tried, in the same preference order. */
    if (total == n) fg_render_try(R, atoms, imgs, sel, nsel, adeg, nf, n);
    /* Then greedily again, now taking an atom only when it is independent of
     * the ones taken: its powers times the current product basis must have
     * full rank (the atom has its full degree over the field so far). */
    if (!R->ready) {
        size_t s3[FG_RENDER_MAX_ATOMS], n3 = 0;
        if (fg_render_select_independent(atoms, imgs, ord, nord, adeg, nf, n, s3, &n3))
            fg_render_try(R, atoms, imgs, s3, n3, adeg, nf, n);
    }
    for (unsigned mask = 1; !R->ready && nord <= 10 && mask < (1u << nord); mask++) {
        slong t2 = 1; size_t s2[FG_RENDER_MAX_ATOMS], n2 = 0;
        for (size_t t = 0; t < nord; t++)
            if (mask & (1u << t)) {
                if (adeg[ord[t]] < 2 || n2 == FG_RENDER_MAX_ATOMS) { t2 = 0; break; }
                s2[n2++] = ord[t]; t2 *= adeg[ord[t]];
            }
        if (t2 != n) continue;
        bool same = (n2 == nsel);
        for (size_t t = 0; t < n2 && same; t++) same = (s2[t] == sel[t]);
        if (same) continue;                        /* the greedy set, tried above */
        fg_render_try(R, atoms, imgs, s2, n2, adeg, nf, n);
    }
    nf_clear(nf);
}


/* theta-coordinate list -> sum over the product basis, or NULL when unusable. */
static Expr* fg_render_coords(const FgRender* R, const Expr* coords) {
    if (!R->ready || coords->type != EXPR_FUNCTION) return NULL;
    slong n = R->n;
    fmpq_mat_t v, w; fmpq_mat_init(v, n, 1); fmpq_mat_init(w, n, 1);
    int ok = 1;
    for (slong j = 0; j < n; j++) {
        if (j >= (slong)coords->data.function.arg_count) break;
        if (!field_expr_to_fmpq(coords->data.function.args[j], fmpq_mat_entry(v, j, 0))) { ok = 0; break; }
    }
    Expr* out = NULL;
    if (ok) {
        fmpq_mat_mul(w, R->Pinv, v);
        Expr** terms = malloc(sizeof(Expr*) * (size_t)n);
        size_t nt = 0;
        for (slong m = 0; m < n; m++) {
            if (fmpq_is_zero(fmpq_mat_entry(w, m, 0))) continue;
            Expr* c = expr_from_fmpq_local(fmpq_mat_entry(w, m, 0));
            if (fmpq_is_one(fmpq_mat_entry(w, m, 0)) &&
                !(R->prod[m]->type == EXPR_INTEGER && R->prod[m]->data.integer == 1)) {
                expr_free(c);
                terms[nt++] = expr_copy(R->prod[m]);
            } else if (R->prod[m]->type == EXPR_INTEGER && R->prod[m]->data.integer == 1) {
                terms[nt++] = c;
            } else {
                Expr* mt[2] = { c, expr_copy(R->prod[m]) };
                terms[nt++] = expr_new_function(expr_new_symbol(SYM_Times), mt, 2);
            }
        }
        out = (nt == 0) ? expr_new_integer(0)
            : (nt == 1) ? terms[0]
            : expr_new_function(expr_new_symbol(SYM_Plus), terms, nt);
        free(terms);
    }
    fmpq_mat_clear(v); fmpq_mat_clear(w);
    return out;
}

/* Rewrite every AlgebraicNumber[theta, {..}] of `e` through the product basis. */
static Expr* fg_render_tree(const Expr* e, const FgRender* R) {
    if (!e || e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    const char* h = fn_head_name(e);
    if (h && h == SYM_AlgebraicNumber && e->data.function.arg_count == 2) {
        Expr* r = fg_render_coords(R, e->data.function.args[1]);
        if (r) return r;
    }
    size_t n = e->data.function.arg_count;
    Expr** args = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) args[i] = fg_render_tree(e->data.function.args[i], R);
    Expr* r = expr_new_function(expr_copy(e->data.function.head), args, n);
    free(args);
    return r;
}

/* AlgebraicNumber[theta, {c0..ck}] -> c0 + c1 theta + ... + ck theta^k.  The
 * fallback spelling when the caller's atoms do not form a product basis. */
static Expr* fg_expand_algnum(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    const char* h = fn_head_name(e);
    if (h && h == SYM_AlgebraicNumber && e->data.function.arg_count == 2) {
        const Expr* th = e->data.function.args[0];
        const Expr* co = e->data.function.args[1];
        if (co->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
        size_t k = co->data.function.arg_count;
        if (k == 0) return expr_new_integer(0);
        Expr** terms = malloc(sizeof(Expr*) * k);
        size_t nt = 0;
        for (size_t i = 0; i < k; i++) {
            const Expr* ci = co->data.function.args[i];
            if (ci->type == EXPR_INTEGER && ci->data.integer == 0) continue;
            if (i == 0) { terms[nt++] = expr_copy((Expr*)ci); continue; }
            Expr* tp = expr_copy((Expr*)th);
            if (i > 1) {
                Expr* pw[2] = { tp, expr_new_integer((int64_t)i) };
                tp = expr_new_function(expr_new_symbol(SYM_Power), pw, 2);
            }
            Expr* mt[2] = { expr_copy((Expr*)ci), tp };
            terms[nt++] = expr_new_function(expr_new_symbol(SYM_Times), mt, 2);
        }
        Expr* r = (nt == 0) ? expr_new_integer(0)
                : (nt == 1) ? terms[0]
                : expr_new_function(expr_new_symbol(SYM_Plus), terms, nt);
        free(terms);
        return r;
    }
    size_t n = e->data.function.arg_count;
    Expr** args = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) args[i] = fg_expand_algnum(e->data.function.args[i]);
    Expr* r = expr_new_function(expr_copy(e->data.function.head), args, n);
    free(args);
    return r;
}

static int field_gcd_disabled(void) {
    static int cached = -1;
    if (cached < 0) {
        const char* v = getenv("MATHILDA_NO_FIELD_GCD");
        cached = (v && *v && strcmp(v, "0") != 0) ? 1 : 0;
    }
    return cached;
}

/*
 * GCD over a number field K = Q(theta), any number of polynomial variables.
 * Accepts both coefficient spellings: the canonical AlgebraicNumber[theta,{..}]
 * form, and raw radicals / Root objects (which are first mapped into one common
 * field and rendered back in the caller's own spelling).  NULL on any decline —
 * no algebraic content, more than one incompatible generator, a non-polynomial
 * operand, or a candidate that failed to certify.
 */
static Expr* flint_field_gcd_impl(const Expr* a, const Expr* b, int allow_independent);

Expr* flint_field_gcd(const Expr* a, const Expr* b) { return flint_field_gcd_impl(a, b, 0); }

/* The same, also for a univariate input with INDEPENDENT atoms: for a caller
 * that has already tried the univariate engines (flint_extension_gcd) and seen
 * them decline -- PolynomialGCD over Q(I, Sqrt[3]) with omega spelled
 * (-1 + I Sqrt[3])/2 otherwise fell to the classical Euclidean path, which
 * did not finish in 40 s on a degree-22 pair (PARI: 1 ms). */
Expr* flint_field_gcd_any(const Expr* a, const Expr* b) { return flint_field_gcd_impl(a, b, 1); }

static Expr* flint_field_gcd_impl(const Expr* a, const Expr* b, int allow_independent) {
    if (!a || !b || field_gcd_disabled()) return NULL;

    /* 0. Two cheap gates before anything expensive, because this is called from
     * poly_gcd_internal on EVERY gcd and declines on almost all of them.
     *   - no algebraic constant anywhere: not our case at all;
     *   - no polynomial variable at all: a gcd of constants.
     * A univariate input is usually correct and faster elsewhere (gr_poly over
     * antic for radicals, and the classical PRS for AlgebraicNumber, where a
     * single variable means the un-stripped K-content only scales the answer),
     * so it is taken only in the one regime those get wrong -- see below. */
    if (!fg_has_algebraic(a) && !fg_has_algebraic(b)) return NULL;
    /* UNIVARIATE INPUT is taken only when its algebraic atoms are DEPENDENT --
     * the one univariate regime the other engines get wrong.  They all treat
     * each distinct radical as an independent indeterminate, while Expand
     * applies only SOME of the relations between related atoms: with
     * q = Sqrt[3/4 - 1/Sqrt[2]] it folds q q into 3/4 - 1/Sqrt[2] but leaves
     * q^3 = (3/4 - 1/Sqrt[2])^(3/2) and Sqrt[2] as further "independent"
     * symbols, so a common factor that exists over K = Q(Sqrt[2]) (q denests
     * to 1/Sqrt[2] - 1/2) is invisible and the gcd came back 1 -- a wrong
     * answer.  Dependence is decided below, once the common field is known:
     * the atoms are dependent iff the product of their degrees exceeds [K:Q].
     * A univariate input with at most one atom, or with independent atoms,
     * keeps its existing (faster) route. */
    int univariate = 0;
    {
        const char* seen[2]; size_t ns = 0;
        fg_count_syms(a, seen, &ns, 2);
        fg_count_syms(b, seen, &ns, 2);
        if (ns == 0) return NULL;
        univariate = (ns == 1);
    }

    /* Past the cheap gates this input really is ours, so from here a NULL return
     * is a DECLINE worth counting: the caller then falls back to the classical
     * path, whose post-check answers 1.  Counting calls before the gates would
     * drown that in the millions of unrelated gcds that reach this entry. */
    if (fg_stats_on()) g_fg_stats.calls++;

    /* 1. Find the field.  Already-canonical input needs no normalisation; raw
     * radicals are mapped into a common field first. */
    Expr *na_ = NULL, *nb_ = NULL;
    Expr** atoms = NULL; size_t natoms = 0;      /* the caller's own spelling */
    const Expr* cimgs = NULL;                    /* borrowed from the field cache */
    int radical_in = 0;

#define FG_BAIL() do { \
        for (size_t i_ = 0; i_ < natoms; i_++) expr_free(atoms[i_]); \
        free(atoms); expr_free(na_); expr_free(nb_); \
        if (g_fg_stats_on > 0) g_fg_stats.declines++; \
        return NULL; \
    } while (0)

    {
        FieldScan fs; memset(&fs, 0, sizeof fs);
        field_scan(a, &fs); field_scan(b, &fs);
        if (fs.conflict) return NULL;
        if (univariate && fs.have_alg) return NULL;   /* canonical: never dependent */
        if (!fs.have_alg) {
            /* No AlgebraicNumber: look for radicals/Root objects to normalise. */
            size_t cap = 0;
            if (!fg_collect_atoms(a, &atoms, &natoms, &cap) ||
                !fg_collect_atoms(b, &atoms, &natoms, &cap) || natoms == 0) FG_BAIL();
            if (univariate && natoms < 2 && !allow_independent) FG_BAIL();  /* one atom: nothing to relate */
            int dep = 1;
            cimgs = fg_field_images_dep(atoms, natoms, (univariate && !allow_independent) ? &dep : NULL);
            if (!cimgs) FG_BAIL();
            if (univariate && !dep && !allow_independent) FG_BAIL();   /* independent: existing route */
            na_ = fg_subst_atoms(a, atoms, cimgs->data.function.args, natoms);
            nb_ = fg_subst_atoms(b, atoms, cimgs->data.function.args, natoms);
            if (!na_ || !nb_) FG_BAIL();
            radical_in = 1;
        }
    }
    const Expr* A0 = radical_in ? na_ : a;
    const Expr* B0 = radical_in ? nb_ : b;

    FieldScan fs; memset(&fs, 0, sizeof fs);
    field_scan(A0, &fs); field_scan(B0, &fs);
    if (fs.conflict || !fs.have_alg) FG_BAIL();
    const Expr* theta = fs.theta;
    int gaussian = expr_is_imag_unit(theta);
    if (fs.have_complex && !gaussian) FG_BAIL();

    Expr* mp = flint_qqbar_gen_minpoly_coeffs(theta);
    if (!mp || mp->type != EXPR_FUNCTION || mp->data.function.arg_count < 3) {
        expr_free(mp); FG_BAIL();                /* degree < 2: nothing to do */
    }
    slong n = (slong)mp->data.function.arg_count - 1;
    {   /* theta must be an algebraic INTEGER: the modular reduction of a monic
         * M is what makes F_p[t]/(M) meaningful. */
        const Expr* lc = mp->data.function.args[n];
        if (!(lc->type == EXPR_INTEGER && lc->data.integer == 1)) {
            expr_free(mp); FG_BAIL();
        }
    }
#undef FG_BAIL

    /* 2. tau lift, shared variable set (gens sorted, tau last).
     * NOTE: `theta` is borrowed from A0/B0, so on the normalised path na_/nb_
     * must stay alive until the result has been rendered — everything is freed
     * in the single cleanup at the bottom. */
    Expr* ea = field_subst_tau(A0, gaussian);
    Expr* eb = field_subst_tau(B0, gaussian);
    VarSet vs; memset(&vs, 0, sizeof vs);
    const fmpq_mpoly_ctx_struct* ctx = NULL;
    fmpq_mpoly_t A, B, M, G, Qd;
    int mpoly_live = 0;
    Expr* out = NULL;

    if (!ea || !eb) goto cleanup;
    if (!collect_vars(ea, &vs) || !collect_vars(eb, &vs)) goto cleanup;

    char* tau_ptr = NULL;
    for (size_t i = 0; i < vs.count; i++)
        if (strcmp(vs.names[i], FIELD_TAU_NAME) == 0) { tau_ptr = vs.names[i]; break; }
    if (!tau_ptr || vs.count < 2) goto cleanup;  /* no field content, or no variable */
    {
        char** tmp = malloc(sizeof(char*) * vs.count);
        size_t k = 0;
        for (size_t i = 0; i < vs.count; i++)
            if (vs.names[i] != tau_ptr) tmp[k++] = vs.names[i];
        qsort(tmp, k, sizeof(char*), cmp_str);
        for (size_t i = 0; i < k; i++) vs.names[i] = tmp[i];
        vs.names[k] = tau_ptr;
        free(tmp);
    }
    {
    slong nvars = (slong)vs.count;
    slong tau_idx = nvars - 1;
    slong ngens = nvars - 1;

    ctx = bridge_ctx_lex(nvars);
    fmpq_mpoly_init(A, ctx); fmpq_mpoly_init(B, ctx); fmpq_mpoly_init(M, ctx);
    fmpq_mpoly_init(G, ctx); fmpq_mpoly_init(Qd, ctx);
    mpoly_live = 1;

    if (to_mpoly(ea, A, ctx, &vs) && to_mpoly(eb, B, ctx, &vs) &&
        field_build_minpoly(M, mp, ctx, nvars, tau_idx) &&
        !fmpq_mpoly_is_zero(M, ctx) &&
        !fmpq_mpoly_is_zero(A, ctx) && !fmpq_mpoly_is_zero(B, ctx)) {
        /* Reduce both operands into the power basis before anything else.
         * Through a temporary: aliasing the remainder to the dividend is not a
         * documented guarantee of fmpq_mpoly_divrem. */
        fmpq_mpoly_t T; fmpq_mpoly_init(T, ctx);
        fmpq_mpoly_divrem(Qd, T, A, M, ctx); fmpq_mpoly_swap(A, T, ctx);
        fmpq_mpoly_divrem(Qd, T, B, M, ctx); fmpq_mpoly_swap(B, T, ctx);
        fmpq_mpoly_clear(T, ctx);
        if (!fmpq_mpoly_is_zero(A, ctx) && !fmpq_mpoly_is_zero(B, ctx) &&
            fg_modular_gcd(G, A, B, M, ctx, mp, ngens, tau_idx, n)) {
            out = field_mpoly_to_expr(G, ctx, &vs, tau_idx, n, theta);
            if (out && radical_in) {
                /* Hand the answer back in the caller's own radicals, not in
                 * qqbar's Root spelling of the primitive element. */
                FgRender R;
                fg_render_init(&R, atoms, cimgs->data.function.args, natoms, theta, n);
                Expr* sp = R.ready ? fg_render_tree(out, &R) : fg_expand_algnum(out);
                fg_render_clear(&R);
                expr_free(out);
                out = sp;
            }
            if (out) out = eval_and_free(out);
        }
    }
    }

cleanup:
    if (mpoly_live) {
        fmpq_mpoly_clear(A, ctx); fmpq_mpoly_clear(B, ctx); fmpq_mpoly_clear(M, ctx);
        fmpq_mpoly_clear(G, ctx); fmpq_mpoly_clear(Qd, ctx);
    }
    varset_free(&vs); expr_free(ea); expr_free(eb); expr_free(mp);
    for (size_t i = 0; i < natoms; i++) expr_free(atoms[i]);
    free(atoms);
    expr_free(na_); expr_free(nb_);       /* theta borrowed from these: free last */
    if (!out && g_fg_stats_on > 0) g_fg_stats.declines++;
    return out;
}

/* Algebraic-extension GCD only: Q(sqrt d) -> Q(zeta_n) -> radical tower. Returns
 * NULL when no algebraic generator is present (plain Q[x] / parametric), so a
 * caller can keep its existing path for those. This is the entry consumers like
 * PolynomialGCD use — it engages exactly where the classical path under-reduces. */
Expr* flint_extension_gcd(const Expr* a, const Expr* b) {
    Expr* r = flint_numberfield_gcd(a, b);
    if (r) return r;
    r = flint_cyclotomic_gcd(a, b);
    if (r) return r;
    r = flint_tower_gcd(a, b);
    if (r) return r;
    return flint_parametric_sqrt_gcd(a, b);   /* Q(t..)(sqrt k), k a symbol */
}

/* Full chain: plain rational multivariate first, then the extension fields. */
Expr* flint_polynomial_gcd(const Expr* a, const Expr* b) {
    Expr* r = flint_multivariate_gcd(a, b);
    if (r) return r;
    return flint_extension_gcd(a, b);
}

/* Exact division a/b over the detected extension field (Q(sqrt d), Q(zeta_n),
 * radical tower). Returns NULL when no algebraic generator is present or when b
 * does not divide a exactly — so a consumer (Cancel's divide-back) can fall back
 * to its classical path. */
Expr* flint_extension_divexact(const Expr* a, const Expr* b) {
    Expr* r = numberfield_op(a, b, ABSOP_DIVEXACT);
    if (r) return r;
    r = cyclotomic_op(a, b, ABSOP_DIVEXACT);
    if (r) return r;
    r = tower_op(a, b, ABSOP_DIVEXACT);
    if (r) return r;
    return parametric_sqrt_op(a, b, ABSOP_DIVEXACT);   /* Q(t..)(sqrt k) */
}

/* ================================================================== */
/*  Plain multivariate Q[x..] public wrappers (resultant / factor).    */
/*  GCD is already public (flint_multivariate_gcd/flint_polynomial_gcd).*/
/* ================================================================== */

Expr* flint_polynomial_resultant(const Expr* a, const Expr* b, const Expr* var) {
    if (!var || var->type != EXPR_SYMBOL) return NULL;
    return flint_multivariate_resultant(a, b, var->data.symbol.name);
}

Expr* flint_polynomial_factor(const Expr* p) {
    return flint_multivariate_factor_impl(p, 0);
}

/* ---- the fb_ surface of flint_bridge_internal.h (for flint_trager.c) ---- */

const fmpq_mpoly_ctx_struct* fb_ctx_lex(slong nvars) { return bridge_ctx_lex(nvars); }
int  fb_collect_vars(const Expr* e, VarSet* vs) { return collect_vars(e, vs); }
void fb_varset_free(VarSet* vs) { varset_free(vs); }
int  fb_to_mpoly(const Expr* e, fmpq_mpoly_t out, const fmpq_mpoly_ctx_struct* ctx,
                 const VarSet* vs) { return to_mpoly(e, out, ctx, vs); }
int  fb_expr_to_fmpq(const Expr* e, fmpq_t out) { return field_expr_to_fmpq(e, out); }
Expr* fb_fmpq_to_expr(const fmpq_t q) { return expr_from_fmpq_local(q); }
int  fb_km_is_generic_kernel_head(const char* h) { return km_is_generic_kernel_head(h); }
int  fb_km_is_inert_head_atom(const Expr* e) { return km_is_inert_head_atom(e); }
int  fb_collect_atoms(const Expr* e, Expr*** atoms, size_t* na, size_t* cap) {
    return fg_collect_atoms(e, atoms, na, cap);
}
const Expr* fb_field_images(Expr* const* atoms, size_t na) { return fg_field_images(atoms, na); }
Expr* fb_subst_atoms(const Expr* e, Expr* const* atoms, Expr* const* imgs, size_t na) {
    return fg_subst_atoms(e, atoms, imgs, na);
}
Expr* fb_field_subst_tau(const Expr* e, int gaussian) { return field_subst_tau(e, gaussian); }
int  fb_field_build_minpoly(fmpq_mpoly_t M, const Expr* mp, const fmpq_mpoly_ctx_struct* ctx,
                            slong nvars, slong tau_idx) {
    return field_build_minpoly(M, mp, ctx, nvars, tau_idx);
}
Expr* fb_field_mpoly_to_expr(const fmpq_mpoly_t R, const fmpq_mpoly_ctx_struct* ctx,
                             const VarSet* vs, slong tau_idx, slong n, const Expr* theta) {
    return field_mpoly_to_expr(R, ctx, vs, tau_idx, n, theta);
}
void  fb_render_init(FgRender* R, Expr* const* atoms, Expr* const* imgs, size_t k,
                     const Expr* theta, slong n) { fg_render_init(R, atoms, imgs, k, theta, n); }
void  fb_render_clear(FgRender* R) { fg_render_clear(R); }
Expr* fb_render_tree(const Expr* e, const FgRender* R) { return fg_render_tree(e, R); }
Expr* fb_expand_algnum(const Expr* e) { return fg_expand_algnum(e); }
int  fb_field_mpoly_gcd(fmpq_mpoly_t G, const fmpq_mpoly_t A, const fmpq_mpoly_t B,
                        const fmpq_mpoly_t M, const fmpq_mpoly_ctx_struct* ctx,
                        const Expr* mp, slong ngens, slong tau_idx, slong n) {
    (void)fg_stats_on();
    return fg_modular_gcd(G, A, B, M, ctx, mp, ngens, tau_idx, n);
}

/* Q = A / G in Q[gens, tau]/(M) when G (monic in its LEX-leading gens-monomial)
 * divides A.  {G, M} is a Groebner basis (coprime leading monomials), so the
 * ideal remainder decides divisibility and the G-quotient is the answer. */
int  fb_field_mpoly_divides(fmpq_mpoly_t Q, const fmpq_mpoly_t A, const fmpq_mpoly_t G,
                            const fmpq_mpoly_t M, const fmpq_mpoly_ctx_struct* ctx) {
    fmpq_mpoly_t q0, q1, rem;
    fmpq_mpoly_init(q0, ctx); fmpq_mpoly_init(q1, ctx); fmpq_mpoly_init(rem, ctx);
    fmpq_mpoly_struct* gens[2]; gens[0] = (fmpq_mpoly_struct*)G; gens[1] = (fmpq_mpoly_struct*)M;
    fmpq_mpoly_struct* qs[2];   qs[0] = q0; qs[1] = q1;
    fmpq_mpoly_divrem_ideal(qs, rem, A, gens, 2, ctx);
    int z = fmpq_mpoly_is_zero(rem, ctx);
    if (z && Q) {
        fmpq_mpoly_t t; fmpq_mpoly_init(t, ctx);
        fmpq_mpoly_divrem(t, Q, q0, M, ctx);       /* Q <- q0 mod M */
        fmpq_mpoly_clear(t, ctx);
    }
    fmpq_mpoly_clear(q0, ctx); fmpq_mpoly_clear(q1, ctx); fmpq_mpoly_clear(rem, ctx);
    return z;
}

Expr* flint_polynomial_factor_squarefree(const Expr* p) {
    return flint_multivariate_factor_impl(p, 1);
}

/* fmpz -> Expr (Integer or BigInt, normalised). */
static Expr* fz_to_expr(const fmpz_t z) {
    mpz_t m; mpz_init(m);
    fmpz_get_mpz(m, z);
    Expr* e = expr_bigint_normalize(expr_new_bigint_from_mpz(m));
    mpz_clear(m);
    return e;
}

/* Build the (unevaluated) monomial term  coeff * var^deg  (deg >= 0). The
 * coeff==1 / deg in {0,1} simplifications are left to the caller's eval pass. */
static Expr* uni_term(const fmpz_t coeff, const Expr* var, int deg) {
    Expr* c = fz_to_expr(coeff);
    if (deg == 0) return c;
    Expr* pw = (deg == 1)
        ? expr_copy((Expr*)var)
        : expr_new_function(expr_new_symbol(SYM_Power),
              (Expr*[]){ expr_copy((Expr*)var), expr_new_integer(deg) }, 2);
    return expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ c, pw }, 2);
}

/* One primitive fmpz_poly factor -> (unevaluated) Plus Expr in `var`. */
static Expr* uni_poly_to_expr(const fmpz_poly_t f, const Expr* var) {
    slong d = fmpz_poly_degree(f);
    if (d < 0) return expr_new_integer(0);
    Expr** terms = malloc(sizeof(Expr*) * (size_t)(d + 1));
    size_t nt = 0;
    fmpz_t c; fmpz_init(c);
    for (slong j = 0; j <= d; j++) {
        fmpz_poly_get_coeff_fmpz(c, f, j);
        if (fmpz_is_zero(c)) continue;
        terms[nt++] = uni_term(c, var, (int)j);
    }
    fmpz_clear(c);
    Expr* out;
    if (nt == 0)      out = expr_new_integer(0);
    else if (nt == 1) out = terms[0];
    else              out = expr_new_function(expr_new_symbol(SYM_Plus), terms, nt);
    free(terms);
    return out;
}

/* x^m + s (s = +-1) as a product of cyclotomic polynomials, each irreducible
 * over Q: x^m - 1 = prod_{d | m} Phi_d, x^m + 1 = prod_{d | 2m, d !| m} Phi_d.
 * Appends the factors (exponent 1) to fac.  General factoring of x^2310 - 1
 * takes seconds in van Hoeij recombination; this takes microseconds. */
static void cyclotomic_binomial_factors(fmpz_poly_factor_t fac, ulong m, int s) {
    ulong top = s < 0 ? m : 2 * m;
    fmpz_poly_t phi;
    fmpz_poly_init(phi);
    for (ulong d = 1; d <= top; d++) {
        if (top % d != 0) continue;
        if (s > 0 && m % d == 0) continue;
        fmpz_poly_cyclotomic(phi, d);
        fmpz_poly_factor_insert(fac, phi, 1);
    }
    fmpz_poly_clear(phi);
}

/* Factor a univariate polynomial over Q: content (signed, rational) times
 * primitive irreducible factors with positive leading coefficient.  The
 * polynomial is read in one pass through to_mpoly -- powers are taken in
 * FLINT, no expression is expanded and no coefficient extracted degree by
 * degree (that cost ~105 of 139 ms on a dense degree-200 input). */
static Expr* flint_univariate_factor(const Expr* P, const Expr* var) {
    if (!P || !var || var->type != EXPR_SYMBOL) return NULL;
    VarSet vs;
    memset(&vs, 0, sizeof vs);
    if (!varset_add(&vs, var->data.symbol.name)) { varset_free(&vs); return NULL; }

    fmpq_mpoly_ctx_t ctx;
    fmpq_mpoly_ctx_init(ctx, 1, ORD_LEX);
    fmpq_mpoly_t Q;
    fmpq_mpoly_init(Q, ctx);
    Expr* out = NULL;
    if (!to_mpoly(P, Q, ctx, &vs) || fmpq_mpoly_degree_si(Q, 0, ctx) < 1) goto done;

    {
        /* Q = content * zpoly, zpoly primitive with positive leading coefficient */
        fmpz_poly_t G;
        fmpz_poly_init(G);
        slong len = fmpz_mpoly_length(Q->zpoly, ctx->zctx);
        ulong ex;
        fmpz_t c;
        fmpz_init(c);
        for (slong t = 0; t < len; t++) {
            fmpz_mpoly_get_term_coeff_fmpz(c, Q->zpoly, t, ctx->zctx);
            fmpz_mpoly_get_term_exp_ui(&ex, Q->zpoly, t, ctx->zctx);
            fmpz_poly_set_coeff_fmpz(G, (slong)ex, c);
        }
        fmpz_clear(c);

        fmpz_poly_factor_t fac;
        fmpz_poly_factor_init(fac);
        slong n = fmpz_poly_degree(G);
        slong k = 0;
        while (fmpz_is_zero(G->coeffs + k)) k++;          /* x^k content */
        int binomial = 0;
        if (n > k) {
            binomial = 1;
            for (slong j = k + 1; j < n && binomial; j++)
                if (!fmpz_is_zero(G->coeffs + j)) binomial = 0;
            if (binomial && !fmpz_is_one(G->coeffs + n)) binomial = 0;
            if (binomial && !fmpz_is_pm1(G->coeffs + k)) binomial = 0;
        }
        if (binomial) {
            fmpz_one(&fac->c);
            if (k > 0) {
                fmpz_poly_t xv;
                fmpz_poly_init(xv);
                fmpz_poly_set_coeff_ui(xv, 1, 1);
                fmpz_poly_factor_insert(fac, xv, k);
                fmpz_poly_clear(xv);
            }
            cyclotomic_binomial_factors(fac, (ulong)(n - k),
                                        fmpz_is_one(G->coeffs + k) ? 1 : -1);
        } else {
            fmpz_poly_factor(fac, G);
        }

        /* overall constant = content * (fac's own constant) */
        fmpq_t cc;
        fmpq_init(cc);
        fmpq_set(cc, Q->content);
        fmpq_mul_fmpz(cc, cc, &fac->c);

        size_t cap = (size_t)fac->num + 1;
        Expr** factors = malloc(sizeof(Expr*) * cap);
        size_t nt = 0;
        if (!fmpq_is_one(cc)) factors[nt++] = expr_from_fmpq_local(cc);
        fmpq_clear(cc);
        for (slong i = 0; i < fac->num; i++) {
            Expr* be = uni_poly_to_expr(fac->p + i, var);
            slong e = fac->exp[i];
            factors[nt++] = e == 1 ? be
                : expr_new_function(expr_new_symbol(SYM_Power),
                      (Expr*[]){ be, expr_new_integer((int64_t)e) }, 2);
        }
        if (nt == 0)      out = expr_new_integer(1);
        else if (nt == 1) out = factors[0];
        else              out = expr_new_function(expr_new_symbol(SYM_Times), factors, nt);
        free(factors);
        fmpz_poly_factor_clear(fac);
        fmpz_poly_clear(G);
        out = eval_and_free(out);
    }
done:
    fmpq_mpoly_clear(Q, ctx);
    fmpq_mpoly_ctx_clear(ctx);
    varset_free(&vs);
    return out;
}

Expr* flint_univariate_factor_auto(const Expr* p) {
    if (!p) return NULL;
    /* Detect the variable set with FLINT's own scan (bignum-safe, and it bails
     * on denominators / radicals / out-of-scope heads). We only handle the
     * single-variable case; multivariate stays on the classical path. */
    VarSet vs;
    memset(&vs, 0, sizeof vs);
    if (!collect_vars(p, &vs) || vs.count != 1) { varset_free(&vs); return NULL; }
    Expr* var = expr_new_symbol(vs.names[0]);
    varset_free(&vs);
    Expr* out = flint_univariate_factor(p, var);
    expr_free(var);
    return out;
}

/* ================================================================== */
/*  FLINT` context: direct REPL access to the FLINT-backed kernels.    */
/*  Thin wrappers over the bridge functions; each returns NULL (leaving */
/*  FLINT`f[...] unevaluated) when the argument is out of FLINT's scope.*/
/* ================================================================== */

static Expr* builtin_flint_polynomialgcd(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    return flint_polynomial_gcd(res->data.function.args[0],
                                res->data.function.args[1]);
}

static Expr* builtin_flint_resultant(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 3) return NULL;
    return flint_polynomial_resultant(res->data.function.args[0],
                                      res->data.function.args[1],
                                      res->data.function.args[2]);
}

static Expr* builtin_flint_factor(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    return flint_polynomial_factor(res->data.function.args[0]);
}

static Expr* builtin_flint_factorsquarefree(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    return flint_polynomial_factor_squarefree(res->data.function.args[0]);
}

/* ------------------------------------------------------------------ */
/*  Linear-system coefficient extraction (pmint parallel-Risch solve)  */
/* ------------------------------------------------------------------ */

int flint_linear_system_terms(const Expr* equation,
                              Expr* const* vars, int nvars,
                              Expr* const* unknowns, int nunk,
                              flint_lsys_term_fn cb, void* user) {
    if (!equation || !cb || nvars < 0 || nunk < 0) return 0;
    int nv = nvars, nu = nunk, V = nv + nu;
    if (V == 0) return 0;

    /* Variable set = base vars (indices 0..nv-1) then unknowns
     * (nv..nv+nu-1), in that fixed order.  to_mpoly() below fails on any
     * symbol not in this set, so a foreign parameter (e.g. `a` in
     * Exp[a x]) makes the whole path decline — exactly matching the
     * Q-only domain of the hand-rolled pm_walk builder. */
    VarSet vs = {0};
    for (int i = 0; i < nv; i++) {
        if (vars[i]->type != EXPR_SYMBOL || !varset_add(&vs, vars[i]->data.symbol.name)) {
            varset_free(&vs); return 0;
        }
    }
    for (int j = 0; j < nu; j++) {
        if (unknowns[j]->type != EXPR_SYMBOL || !varset_add(&vs, unknowns[j]->data.symbol.name)) {
            varset_free(&vs); return 0;
        }
    }
    /* Any duplicate name (var repeated, or a var colliding with an
     * unknown) collapses the set and misaligns the index map — bail. */
    if ((int)vs.count != V) { varset_free(&vs); return 0; }

    fmpq_mpoly_ctx_t ctx;
    fmpq_mpoly_ctx_init(ctx, (slong)V, ORD_LEX);
    fmpq_mpoly_t eq;
    fmpq_mpoly_init(eq, ctx);

    int ok = to_mpoly(equation, eq, ctx, &vs);
    if (ok) {
        slong nterms = fmpq_mpoly_length(eq, ctx);
        ulong* exps = (ulong*)malloc(sizeof(ulong) * (size_t)V);
        if (!exps) ok = 0;

        /* Pass 1: validate linearity in the unknowns before emitting a
         * single term, so a caller that resets nothing on failure never
         * sees partial output. */
        for (slong i = 0; ok && i < nterms; i++) {
            fmpq_mpoly_get_term_exp_ui(exps, eq, i, ctx);
            int seen = 0;
            for (int j = 0; j < nu; j++) {
                if (exps[nv + j] > 1) { ok = 0; break; }   /* unknown^2: nonlinear */
                if (exps[nv + j] == 1) seen++;
            }
            if (seen > 1) ok = 0;                          /* product of two unknowns */
        }

        /* Pass 2: emit one callback per term. */
        if (ok) {
            long* base_exp = (long*)malloc(sizeof(long) * (size_t)(nv ? nv : 1));
            fmpq_t c; fmpq_init(c);
            mpq_t mc; mpq_init(mc);
            if (!base_exp) ok = 0;
            for (slong i = 0; ok && i < nterms; i++) {
                fmpq_mpoly_get_term_exp_ui(exps, eq, i, ctx);
                for (int k = 0; k < nv; k++) base_exp[k] = (long)exps[k];
                int col = nu;                              /* default: unknown-free */
                for (int j = 0; j < nu; j++) {
                    if (exps[nv + j] == 1) { col = j; break; }
                }
                fmpq_mpoly_get_term_coeff_fmpq(c, eq, i, ctx);
                fmpq_get_mpq(mc, c);
                cb(base_exp, nv, col, mc, user);
            }
            mpq_clear(mc); fmpq_clear(c);
            free(base_exp);
        }
        free(exps);
    }

    fmpq_mpoly_clear(eq, ctx);
    fmpq_mpoly_ctx_clear(ctx);
    varset_free(&vs);
    return ok;
}

/* Exit: first the static memos that HOLD FLINT values, then FLINT's own pools.
 * The order matters -- clearing an fmpz after flint_cleanup_master would hand
 * its mpz back to a pool that no longer exists. */
static void flint_bridge_exit(void) {
    flint_qqbar_release_caches();
    flint_cleanup_master();
}

void flint_bridge_init(void) {
    /* FLINT keeps thread-local memory pools (fmpz temporaries, prime caches)
     * that it reuses across calls and only releases at thread/program teardown.
     * Without this, valgrind reports them as "possibly lost" pool noise. Release
     * them at normal exit; safe because no FLINT call outlives main(). */
    atexit(flint_bridge_exit);

    symtab_add_builtin(SYM_FLINT_PolynomialGCD, builtin_flint_polynomialgcd);
    symtab_get_def(SYM_FLINT_PolynomialGCD)->attributes |= ATTR_PROTECTED;
    symtab_set_docstring(SYM_FLINT_PolynomialGCD,
        "FLINT`PolynomialGCD[a, b] gives the monic greatest common divisor of "
        "the polynomials a and b over the rationals, computed directly via "
        "FLINT (fmpq_mpoly_gcd). Multivariate. Returns unevaluated if an "
        "argument is not a polynomial over Q.");

    symtab_add_builtin(SYM_FLINT_Resultant, builtin_flint_resultant);
    symtab_get_def(SYM_FLINT_Resultant)->attributes |= ATTR_PROTECTED;
    symtab_set_docstring(SYM_FLINT_Resultant,
        "FLINT`Resultant[a, b, x] gives the resultant of the polynomials a and "
        "b eliminating the variable x, over the rationals, computed directly "
        "via FLINT (fmpq_mpoly_resultant). Other variables are treated as "
        "coefficients. Returns unevaluated if out of scope.");

    symtab_add_builtin(SYM_FLINT_Factor, builtin_flint_factor);
    symtab_get_def(SYM_FLINT_Factor)->attributes |= ATTR_PROTECTED;
    symtab_set_docstring(SYM_FLINT_Factor,
        "FLINT`Factor[p] gives the irreducible factorisation of the polynomial "
        "p over the rationals, computed directly via FLINT "
        "(fmpq_mpoly_factor), as Times[const, factor^exp, ...]. Multivariate. "
        "Returns unevaluated if p is not a polynomial over Q.");

    symtab_add_builtin(SYM_FLINT_FactorSquareFree, builtin_flint_factorsquarefree);
    symtab_get_def(SYM_FLINT_FactorSquareFree)->attributes |= ATTR_PROTECTED;
    symtab_set_docstring(SYM_FLINT_FactorSquareFree,
        "FLINT`FactorSquareFree[p] gives the squarefree factorisation of the "
        "polynomial p over the rationals, computed directly via FLINT "
        "(fmpq_mpoly_factor_squarefree). Returns unevaluated if out of scope.");
}

/* ======================================================================
 *  Modular univariate polynomial arithmetic over F_p (p a word-size prime)
 * ----------------------------------------------------------------------
 *  These back PolynomialQuotient/Remainder/QuotientRemainder, PolynomialGCD
 *  and PolynomialExtendedGCD under `Modulus -> p`. FLINT's nmod_poly makes the
 *  GF(p) Euclidean/division routines native (the classical Expr path is a
 *  CoefficientList->Sum round trip per step; see docs/notes/MATHILDA_DIVERGENCES.md C).
 *  Each declines (NULL) -- caller uses the classical fallback -- when the
 *  input is not a univariate polynomial over Q in `x`, when p is not a
 *  word-size prime (F_p must be a field for gcd/xgcd/divrem), or when a
 *  coefficient's denominator is not invertible mod p.
 * ====================================================================== */

/* Expr (univariate in xname, rational coeffs) -> nmod_poly mod p. Returns 1 on
 * success. Reuses expr_accum_fmpq_poly, then reduces each rational coefficient
 * num/den to (num * den^{-1}) mod p. */
static int expr_to_nmod_poly(const Expr* e, const char* xname,
                             ulong p, nmod_poly_t out) {
    fmpq_poly_t A;
    fmpq_poly_init(A);
    if (!expr_accum_fmpq_poly(e, xname, A)) { fmpq_poly_clear(A); return 0; }
    slong len = fmpq_poly_length(A);
    nmod_poly_zero(out);
    fmpq_t c; fmpq_init(c);
    fmpz_t nz, dz; fmpz_init(nz); fmpz_init(dz);
    int ok = 1;
    for (slong i = 0; i < len; i++) {
        fmpq_poly_get_coeff_fmpq(c, A, i);
        fmpz_set(nz, fmpq_numref(c));
        fmpz_set(dz, fmpq_denref(c));
        ulong nm = fmpz_fdiv_ui(nz, p);            /* numerator mod p, in [0,p) */
        ulong dm = fmpz_fdiv_ui(dz, p);            /* denominator mod p */
        if (dm == 0) { ok = 0; break; }            /* denominator not invertible */
        ulong cm = (dm == 1) ? (nm % p)
                             : nmod_mul(nm, n_invmod(dm, p), out->mod);
        nmod_poly_set_coeff_ui(out, i, cm);
    }
    fmpz_clear(nz); fmpz_clear(dz); fmpq_clear(c);
    fmpq_poly_clear(A);
    return ok;
}

/* nmod_poly -> Expr polynomial in xname (coefficients as Integers in [0,p)). */
static Expr* nmod_poly_to_expr(const nmod_poly_t P, const char* xname) {
    slong len = nmod_poly_length(P);
    if (len == 0) return expr_new_integer(0);
    Expr** terms = malloc(sizeof(Expr*) * (size_t)len);
    size_t nt = 0;
    for (slong i = 0; i < len; i++) {
        ulong c = nmod_poly_get_coeff_ui(P, i);
        if (c == 0) continue;
        Expr* coeff = expr_new_integer((int64_t)c);
        Expr* term;
        if (i == 0) {
            term = coeff;
        } else {
            Expr* mono = (i == 1)
                ? expr_new_symbol(xname)
                : expr_new_function(expr_new_symbol(SYM_Power),
                      (Expr*[]){ expr_new_symbol(xname), expr_new_integer((int64_t)i) }, 2);
            if (c == 1) { expr_free(coeff); term = mono; }
            else term = expr_new_function(expr_new_symbol(SYM_Times),
                      (Expr*[]){ coeff, mono }, 2);
        }
        terms[nt++] = term;
    }
    Expr* r;
    if (nt == 0)      { r = expr_new_integer(0); free(terms); return r; }
    else if (nt == 1) { r = terms[0]; free(terms); }
    else              { r = expr_new_function(expr_new_symbol(SYM_Plus), terms, nt); free(terms); }
    return eval_and_free(r);   /* canonical ordering / normalisation */
}

/* which: 0 -> {Q,R} list, 1 -> Q only, 2 -> R only. */
Expr* flint_nmod_poly_divrem(const Expr* a, const Expr* b, const Expr* x,
                             unsigned long p, int which) {
    if (!x || x->type != EXPR_SYMBOL) return NULL;
    if (p < 2 || !n_is_prime(p)) return NULL;
    const char* xn = x->data.symbol.name;
    nmod_poly_t A, B, Q, R;
    nmod_poly_init(A, p); nmod_poly_init(B, p);
    nmod_poly_init(Q, p); nmod_poly_init(R, p);
    Expr* out = NULL;
    if (expr_to_nmod_poly(a, xn, p, A) && expr_to_nmod_poly(b, xn, p, B)
        && !nmod_poly_is_zero(B)) {
        nmod_poly_divrem(Q, R, A, B);
        if (which == 1)      out = nmod_poly_to_expr(Q, xn);
        else if (which == 2) out = nmod_poly_to_expr(R, xn);
        else {
            Expr* qe = nmod_poly_to_expr(Q, xn);
            Expr* re = nmod_poly_to_expr(R, xn);
            out = expr_new_function(expr_new_symbol(SYM_List),
                                    (Expr*[]){ qe, re }, 2);
        }
    }
    nmod_poly_clear(A); nmod_poly_clear(B); nmod_poly_clear(Q); nmod_poly_clear(R);
    return out;
}

/* Returns {g, {s, t}} with g the monic gcd and s*a + t*b == g in F_p[x]. */
Expr* flint_nmod_poly_xgcd(const Expr* a, const Expr* b, const Expr* x, unsigned long p) {
    if (!x || x->type != EXPR_SYMBOL) return NULL;
    if (p < 2 || !n_is_prime(p)) return NULL;
    const char* xn = x->data.symbol.name;
    nmod_poly_t A, B, G, S, T;
    nmod_poly_init(A, p); nmod_poly_init(B, p); nmod_poly_init(G, p);
    nmod_poly_init(S, p); nmod_poly_init(T, p);
    Expr* out = NULL;
    if (expr_to_nmod_poly(a, xn, p, A) && expr_to_nmod_poly(b, xn, p, B)) {
        nmod_poly_xgcd(G, S, T, A, B);    /* G monic; S*A + T*B = G */
        Expr* ge = nmod_poly_to_expr(G, xn);
        Expr* se = nmod_poly_to_expr(S, xn);
        Expr* te = nmod_poly_to_expr(T, xn);
        Expr* bez = expr_new_function(expr_new_symbol(SYM_List),
                                      (Expr*[]){ se, te }, 2);
        out = expr_new_function(expr_new_symbol(SYM_List),
                                (Expr*[]){ ge, bez }, 2);
    }
    nmod_poly_clear(A); nmod_poly_clear(B); nmod_poly_clear(G);
    nmod_poly_clear(S); nmod_poly_clear(T);
    return out;
}

/* flint_nmod_poly_factor_list[a, x, p]: the factorisation of a over F_p in
 * FactorList's shape, {{c, 1}, {f1, e1}, ...}, with c the leading coefficient
 * and every fi monic irreducible in F_p[x].
 *
 * Factor and FactorList were IGNORING Modulus -> p outright: the option was
 * stripped and the answer came back over Q, so Factor[x^2 + 1, Modulus -> 5]
 * returned 1 + x^2 where over GF(5) it is (x + 2)(x + 3), and
 * Factor[x^4 + 1, Modulus -> 2] returned 1 + x^4 where it is (1 + x)^4.  A
 * silent wrong answer rather than a decline.  FLINT's nmod_poly_factor was
 * already linked and in use inside this file for splitting a minimal
 * polynomial into residue fields; this exposes it. */
Expr* flint_nmod_poly_factor_list(const Expr* a, const Expr* x, unsigned long p) {
    if (!x || x->type != EXPR_SYMBOL) return NULL;
    if (p < 2 || !n_is_prime(p)) return NULL;
    const char* xn = x->data.symbol.name;
    nmod_poly_t A;
    nmod_poly_init(A, p);
    Expr* out = NULL;
    if (expr_to_nmod_poly(a, xn, p, A) && !nmod_poly_is_zero(A)) {
        slong deg = nmod_poly_degree(A);
        ulong lead = nmod_poly_get_coeff_ui(A, (ulong)deg);
        if (deg == 0) {
            /* a constant: the content alone */
            Expr* pair = expr_new_function(expr_new_symbol(SYM_List),
                (Expr*[]){ expr_new_integer((int64_t)lead), expr_new_integer(1) }, 2);
            out = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ pair }, 1);
        } else {
            /* nmod_poly_factor wants a monic input; the content is carried
             * separately so the product of the returned pairs is a again. */
            nmod_poly_t M;
            nmod_poly_init(M, p);
            nmod_poly_make_monic(M, A);
            nmod_poly_factor_t fac;
            nmod_poly_factor_init(fac);
            nmod_poly_factor(fac, M);
            size_t n = (size_t)fac->num;
            Expr** pairs = malloc((n + 1) * sizeof(Expr*));
            if (pairs) {
                pairs[0] = expr_new_function(expr_new_symbol(SYM_List),
                    (Expr*[]){ expr_new_integer((int64_t)lead), expr_new_integer(1) }, 2);
                for (size_t i = 0; i < n; i++) {
                    Expr* fe = nmod_poly_to_expr(fac->p + i, xn);
                    pairs[i + 1] = expr_new_function(expr_new_symbol(SYM_List),
                        (Expr*[]){ fe, expr_new_integer((int64_t)fac->exp[i]) }, 2);
                }
                out = expr_new_function(expr_new_symbol(SYM_List), pairs, n + 1);
                free(pairs);
            }
            nmod_poly_factor_clear(fac);
            nmod_poly_clear(M);
        }
    }
    nmod_poly_clear(A);
    return out;
}

/* ------------------------------------------------------------------ */
/*  Factor / FactorSquareFree over GF(p): Modulus -> p                  */
/* ------------------------------------------------------------------ */

/* An fmpz_mod_mpoly as an Expr, coefficients as residues in [0, p). */
static Expr* fmpz_mod_mpoly_to_expr(const fmpz_mod_mpoly_t P,
                                    const fmpz_mod_mpoly_ctx_t ctx,
                                    const VarSet* vs) {
    slong len = fmpz_mod_mpoly_length(P, ctx);
    if (len == 0) return expr_new_integer(0);
    slong nv = (slong)vs->count;
    ulong* exps = malloc(sizeof(ulong) * (size_t)(nv > 0 ? nv : 1));
    Expr** terms = malloc(sizeof(Expr*) * (size_t)len);
    Expr** factors = malloc(sizeof(Expr*) * (size_t)(nv + 1));
    if (!exps || !terms || !factors) {
        free(exps); free(terms); free(factors);
        return NULL;
    }
    fmpz_t c;
    fmpz_init(c);
    for (slong i = 0; i < len; i++) {
        fmpz_mod_mpoly_get_term_coeff_fmpz(c, P, i, ctx);
        fmpz_mod_mpoly_get_term_exp_ui(exps, P, i, ctx);
        size_t nf = 0;
        if (!fmpz_is_one(c) || nv == 0) {
            fmpq_t q;
            fmpq_init(q);
            fmpz_set(fmpq_numref(q), c); fmpz_one(fmpq_denref(q));
            factors[nf++] = expr_from_fmpq_local(q);
            fmpq_clear(q);
        }
        for (slong v = 0; v < nv; v++) {
            if (exps[v] == 0) continue;
            Expr* var = expr_new_symbol(vs->names[v]);
            factors[nf++] = exps[v] == 1 ? var
                : expr_new_function(expr_new_symbol(SYM_Power),
                      (Expr*[]){ var, expr_new_integer((int64_t)exps[v]) }, 2);
        }
        terms[i] = nf == 0 ? expr_new_integer(1)
                 : nf == 1 ? factors[0]
                 : expr_new_function(expr_new_symbol(SYM_Times), factors, nf);
    }
    fmpz_clear(c);
    free(exps);
    free(factors);
    Expr* out = len == 1 ? terms[0]
              : expr_new_function(expr_new_symbol(SYM_Plus), terms, (size_t)len);
    free(terms);
    return out;
}

/* Factor (or square-free factor, when `squarefree`) the polynomial `p` over
 * GF(m), m prime, in FactorList's shape {{c, 1}, {f1, e1}, ...}: c in [0, m)
 * and every fi monic in FLINT's degree-lexicographic order, coefficients in
 * [0, m).  The polynomial is read over Q first, so a rational coefficient
 * a/b is reduced to a * b^-1 mod m.  Any prime size goes through
 * fmpz_mod_mpoly; that covers the univariate case as well.
 *
 * *status: 0 on success; 1 when `p` is not a polynomial over Q in symbol
 * generators (the caller declines); 2 when a coefficient's denominator is
 * divisible by m (the coefficient has no value mod m). */
Expr* flint_modular_factor_list(const Expr* p, const Expr* modulus,
                                int squarefree, int* status) {
    *status = 1;
    if (!p || !modulus || !expr_is_integer_like(modulus)) return NULL;

    fmpz_t m;
    fmpz_init(m);
    if (!fmpz_from_int_expr(m, modulus) || fmpz_cmp_ui(m, 2) < 0) {
        fmpz_clear(m);
        return NULL;
    }

    VarSet vs;
    memset(&vs, 0, sizeof vs);
    if (!collect_vars(p, &vs)) { varset_free(&vs); fmpz_clear(m); return NULL; }
    qsort(vs.names, vs.count, sizeof(char*), cmp_str);
    slong nv = (slong)vs.count;

    /* Read over Q.  A context with no variables is not allowed in every
     * FLINT version, so a constant still gets one (unused) generator. */
    fmpq_mpoly_ctx_t qctx;
    fmpq_mpoly_ctx_init(qctx, nv > 0 ? nv : 1, ORD_DEGLEX);
    fmpq_mpoly_t Q;
    fmpq_mpoly_init(Q, qctx);
    if (!to_mpoly(p, Q, qctx, &vs)) {
        fmpq_mpoly_clear(Q, qctx);
        fmpq_mpoly_ctx_clear(qctx);
        varset_free(&vs);
        fmpz_clear(m);
        return NULL;
    }

    fmpz_mod_mpoly_ctx_t ctx;
    fmpz_mod_mpoly_ctx_init(ctx, nv > 0 ? nv : 1, ORD_DEGLEX, m);
    fmpz_mod_mpoly_t P;
    fmpz_mod_mpoly_init(P, ctx);

    /* Q = content * zpoly with content = num/den: each integer coefficient
     * of zpoly is scaled by num * den^-1 mod m. */
    int bad_den = 0;
    {
        fmpz_t num, den, inv, c;
        fmpz_init(num); fmpz_init(den); fmpz_init(inv); fmpz_init(c);
        fmpz_set(num, fmpq_numref(Q->content));
        fmpz_set(den, fmpq_denref(Q->content));
        fmpz_mod(den, den, m);
        if (fmpz_is_zero(den) || !fmpz_invmod(inv, den, m)) {
            bad_den = 1;
        } else {
            fmpz_mul(inv, inv, num);
            fmpz_mod(inv, inv, m);
            slong len = fmpz_mpoly_length(Q->zpoly, qctx->zctx);
            ulong* exps = malloc(sizeof(ulong) * (size_t)(nv > 0 ? nv : 1));
            for (slong i = 0; i < len; i++) {
                fmpz_mpoly_get_term_coeff_fmpz(c, Q->zpoly, i, qctx->zctx);
                fmpz_mpoly_get_term_exp_ui(exps, Q->zpoly, i, qctx->zctx);
                fmpz_mul(c, c, inv);
                fmpz_mod(c, c, m);
                if (!fmpz_is_zero(c))
                    fmpz_mod_mpoly_push_term_fmpz_ui(P, c, exps, ctx);
            }
            free(exps);
            fmpz_mod_mpoly_sort_terms(P, ctx);
            fmpz_mod_mpoly_combine_like_terms(P, ctx);
        }
        fmpz_clear(num); fmpz_clear(den); fmpz_clear(inv); fmpz_clear(c);
    }

    Expr* out = NULL;
    if (bad_den) {
        *status = 2;
    } else if (fmpz_mod_mpoly_is_zero(P, ctx)) {
        Expr* pair = expr_new_function(expr_new_symbol(SYM_List),
            (Expr*[]){ expr_new_integer(0), expr_new_integer(1) }, 2);
        out = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ pair }, 1);
        *status = 0;
    } else if (nv == 1 && fmpz_abs_fits_ui(m)) {
        /* Univariate, word-size prime: nmod_poly_factor (Cantor-Zassenhaus /
         * Berlekamp in machine words) is several times faster than the
         * generic multivariate route. */
        ulong mu = fmpz_get_ui(m);
        nmod_poly_t U;
        nmod_poly_init(U, mu);
        slong len = fmpz_mod_mpoly_length(P, ctx);
        ulong ex;
        fmpz_t c;
        fmpz_init(c);
        for (slong t = 0; t < len; t++) {
            fmpz_mod_mpoly_get_term_coeff_fmpz(c, P, t, ctx);
            fmpz_mod_mpoly_get_term_exp_ui(&ex, P, t, ctx);
            nmod_poly_set_coeff_ui(U, (slong)ex, fmpz_get_ui(c));
        }
        fmpz_clear(c);
        ulong lead = nmod_poly_lead(U)[0];
        nmod_poly_make_monic(U, U);
        nmod_poly_factor_t uf;
        nmod_poly_factor_init(uf);
        if (squarefree) nmod_poly_factor_squarefree(uf, U);
        else            nmod_poly_factor(uf, U);     /* monic factors; lead apart */
        Expr** pairs = malloc(sizeof(Expr*) * (size_t)(uf->num + 1));
        pairs[0] = expr_new_function(expr_new_symbol(SYM_List),
            (Expr*[]){ expr_bigint_normalize(expr_new_bigint_from_int64((int64_t)lead)),
                       expr_new_integer(1) }, 2);
        fmpz_mod_mpoly_t fpoly;
        fmpz_mod_mpoly_init(fpoly, ctx);
        for (slong i = 0; i < uf->num; i++) {
            nmod_poly_struct* f = uf->p + i;
            fmpz_mod_mpoly_zero(fpoly, ctx);
            for (slong d = nmod_poly_degree(f); d >= 0; d--) {
                ulong cv = nmod_poly_get_coeff_ui(f, d);
                if (cv == 0) continue;
                ulong e1 = (ulong)d;
                fmpz_t cz; fmpz_init_set_ui(cz, cv);
                fmpz_mod_mpoly_push_term_fmpz_ui(fpoly, cz, &e1, ctx);
                fmpz_clear(cz);
            }
            Expr* be = fmpz_mod_mpoly_to_expr(fpoly, ctx, &vs);
            pairs[i + 1] = expr_new_function(expr_new_symbol(SYM_List),
                (Expr*[]){ be, expr_new_integer((int64_t)uf->exp[i]) }, 2);
        }
        fmpz_mod_mpoly_clear(fpoly, ctx);
        out = expr_new_function(expr_new_symbol(SYM_List), pairs, (size_t)uf->num + 1);
        free(pairs);
        nmod_poly_factor_clear(uf);
        nmod_poly_clear(U);
        *status = 0;
    } else {
        fmpz_mod_mpoly_factor_t fac;
        fmpz_mod_mpoly_factor_init(fac, ctx);
        int ok = squarefree ? fmpz_mod_mpoly_factor_squarefree(fac, P, ctx)
                            : fmpz_mod_mpoly_factor(fac, P, ctx);
        if (ok) {
            slong nf = fac->num;
            Expr** pairs = malloc(sizeof(Expr*) * (size_t)(nf + 1));
            fmpq_t cq;
            fmpq_init(cq);
            fmpz_set(fmpq_numref(cq), fac->constant); fmpz_one(fmpq_denref(cq));
            pairs[0] = expr_new_function(expr_new_symbol(SYM_List),
                (Expr*[]){ expr_from_fmpq_local(cq), expr_new_integer(1) }, 2);
            fmpq_clear(cq);
            for (slong i = 0; i < nf; i++) {
                Expr* be = fmpz_mod_mpoly_to_expr(fac->poly + i, ctx, &vs);
                pairs[i + 1] = expr_new_function(expr_new_symbol(SYM_List),
                    (Expr*[]){ be, expr_new_integer((int64_t)fmpz_get_si(fac->exp + i)) }, 2);
            }
            out = expr_new_function(expr_new_symbol(SYM_List), pairs, (size_t)nf + 1);
            free(pairs);
            *status = 0;
        }
        fmpz_mod_mpoly_factor_clear(fac, ctx);
    }

    fmpz_mod_mpoly_clear(P, ctx);
    fmpz_mod_mpoly_ctx_clear(ctx);
    fmpq_mpoly_clear(Q, qctx);
    fmpq_mpoly_ctx_clear(qctx);
    varset_free(&vs);
    fmpz_clear(m);
    return out;
}

/* ------------------------------------------------------------------ *
 * Reduced row echelon form over Q(t1..tk)(radicals), natively.
 *
 * RowReduce's division-free elimination (rowreduce_divfree, linsolve.c) does
 * every cell update through the evaluator: two Times, a Plus, an Expand and an
 * exact division per cell, each crossing the Expr tree.  On the systems of
 * ParallelMixedTower's parametric ansatz (17 x 6 over Q(a, b, c)(Sqrt[c],
 * Sqrt[(a - 1) b^2 + c]), entries of ~200 terms over a 21-term denominator)
 * that never finished.  Here the same fraction-free Gauss-Jordan runs on
 * fmpz_mpoly, over a PURELY TRANSCENDENTAL field the entries' field is mapped
 * onto:
 *   - a radical of a symbol, s^(p/q): s stands for its own m-th root (m the lcm
 *     of s's exponent denominators), s -> s^m, s^(p/q) -> s^(p m/q).  Faithful,
 *     because s is a free generator, so s^(1/m) is one too;
 *   - a radical of a compound base B, B^(p/q): a fresh generator g with
 *     g^m = B, made free by eliminating a variable v in which B is linear,
 *     B = kappa v + B0: v -> (g^m - B0)/kappa.  Q(.., v, ..)(B^(1/m)) and
 *     Q(.., g, ..) without v are the same field (v is rational in g and back),
 *     so every value, and the RREF, is preserved;
 *   - a radical of a number (Sqrt[2]) or a numeric-constant symbol (Pi,
 *     GoldenRatio) is not free -- g = Sqrt[2] keeps g^2 = 2, which a free
 *     variable forgets -- and declines, as does a compound base with no
 *     variable to eliminate.
 * Then:
 *   1. each row is brought into Z[t] by its denominators' lcm and its integer
 *      content (scaling a row by a nonzero field element leaves the RREF);
 *   2. Bareiss elimination above and below each pivot, the pivot the first row
 *      at or after r with a nonzero entry in the column (the classical order),
 *      every update (p a_ij - a_ic a_rj) / P divided exactly by fmpz_mpoly_divides
 *      (an inexact division would be a bug, and declines);
 *   3. each pivot row divided by its leading entry, in lowest terms
 *      (fmpz_mpoly_q), mapped back (s -> s^(1/m), g -> B^(1/m), in one
 *      simultaneous ReplaceAll) and rendered as Expand[num den^-1], the
 *      classical path's form.
 * The RREF is unique, so the values are the classical path's.  At least one
 * symbol must be present (Q itself is flint_mat_rref's).  NULL otherwise, and
 * the caller's classical path runs.  Does not take ownership of `flat`.
 * ------------------------------------------------------------------ */
#define MMR_MAXB 8

typedef struct {
    VarSet vs;                      /* every symbol, plus the fresh generators */
    int64_t* m; size_t mcap;        /* m[i]: radical index of vs.names[i] (1 = none) */
    Expr* cb[MMR_MAXB];             /* compound radical bases (original form) */
    int64_t cm[MMR_MAXB];           /* their radical indices */
    char cg[MMR_MAXB][24];          /* their fresh generator names */
    const char* cv[MMR_MAXB];       /* the variable each one eliminates */
    Expr* crep[MMR_MAXB];           /* that variable's value, in lifted form */
    size_t ncb;
    int lifting;                    /* 0 while scanning B itself for kappa / B0 */
} MmrCtx;

static int64_t mmr_lcm(int64_t a, int64_t b) {
    int64_t g = a, t = b;
    while (t) { int64_t u = g % t; g = t; t = u; }
    return a / g * b;
}

static int64_t* mmr_mslot(MmrCtx* X, const char* name) {
    varset_add(&X->vs, name);
    size_t k = (size_t)var_index(&X->vs, name);
    while (X->mcap <= k) {
        size_t nc = X->mcap ? X->mcap * 2 : 8;
        X->m = realloc(X->m, sizeof(int64_t) * nc);
        for (size_t t = X->mcap; t < nc; t++) X->m[t] = 1;
        X->mcap = nc;
    }
    return &X->m[k];
}

static int64_t mmr_mof(const MmrCtx* X, const char* name) {
    int k = var_index(&X->vs, name);
    return (k < 0 || (size_t)k >= X->mcap) ? 1 : X->m[k];
}

static int mmr_is_rational(const Expr* x) {
    return x->type == EXPR_FUNCTION && fn_head_name(x) && fn_head_name(x) == SYM_Rational
        && x->data.function.arg_count == 2
        && x->data.function.args[0]->type == EXPR_INTEGER
        && x->data.function.args[1]->type == EXPR_INTEGER;
}

static int mmr_has_symbol(const Expr* e) {
    if (e->type == EXPR_SYMBOL) return 1;
    if (e->type == EXPR_FUNCTION)
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (mmr_has_symbol(e->data.function.args[i])) return 1;
    return 0;
}

/* collect symbols, radical indices and compound bases; 0 = out of scope */
static int mmr_scan(const Expr* e, MmrCtx* X) {
    if (e->type == EXPR_SYMBOL) {
        if (expr_is_numeric_quantity(e)) return 0;
        mmr_mslot(X, e->data.symbol.name);
        return 1;
    }
    if (e->type != EXPR_FUNCTION) return 1;
    const char* h = fn_head_name(e);
    if (h && h == SYM_Power && e->data.function.arg_count == 2
        && mmr_is_rational(e->data.function.args[1])) {
        const Expr* b = e->data.function.args[0];
        int64_t q = e->data.function.args[1]->data.function.args[1]->data.integer;
        if (q <= 0 || q > 64) return 0;
        if (b->type == EXPR_SYMBOL) {
            if (expr_is_numeric_quantity(b)) return 0;
            int64_t* mp = mmr_mslot(X, b->data.symbol.name);
            *mp = mmr_lcm(*mp, q);
            return 1;
        }
        if (!mmr_has_symbol(b)) return 0;          /* Sqrt[2]: not free */
        size_t k = 0;
        while (k < X->ncb && !expr_eq((Expr*)b, X->cb[k])) k++;
        if (k == X->ncb) {
            if (X->ncb == MMR_MAXB) return 0;
            X->cb[k] = expr_copy((Expr*)b); X->cm[k] = 1; X->ncb++;
        }
        X->cm[k] = mmr_lcm(X->cm[k], q);
        /* B's own symbols are symbols of the field; a radical inside B declines
         * in the lift below (expr_to_mpolyq sees a fractional power) */
        return mmr_scan(b, X);
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!mmr_scan(e->data.function.args[i], X)) return 0;
    return 1;
}

static Expr* mmr_pow(Expr* b, int64_t k) {
    return expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){b, expr_new_integer(k)}, 2);
}

/* the map into the transcendental field (see the header comment) */
static Expr* mmr_lift(const Expr* e, const MmrCtx* X) {
    if (e->type == EXPR_SYMBOL) {
        if (X->lifting)
            for (size_t k = 0; k < X->ncb; k++)
                if (X->cv[k] && strcmp(X->cv[k], e->data.symbol.name) == 0) return expr_copy(X->crep[k]);
        int64_t m = mmr_mof(X, e->data.symbol.name);
        return m == 1 ? expr_copy((Expr*)e) : mmr_pow(expr_copy((Expr*)e), m);
    }
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    const char* h = fn_head_name(e);
    if (h && h == SYM_Power && e->data.function.arg_count == 2) {
        const Expr* b = e->data.function.args[0];
        const Expr* x = e->data.function.args[1];
        if (mmr_is_rational(x)) {
            int64_t p = x->data.function.args[0]->data.integer, q = x->data.function.args[1]->data.integer;
            if (b->type == EXPR_SYMBOL)
                return mmr_pow(expr_copy((Expr*)b), p * (mmr_mof(X, b->data.symbol.name) / q));
            for (size_t k = 0; k < X->ncb; k++)
                if (expr_eq((Expr*)b, X->cb[k]))
                    return mmr_pow(expr_new_symbol(X->cg[k]), p * (X->cm[k] / q));
            return expr_copy((Expr*)e);            /* declines in expr_to_mpolyq */
        }
        if (b->type == EXPR_SYMBOL && x->type == EXPR_INTEGER) {
            Expr* lb = mmr_lift(b, X);
            return mmr_pow(lb, x->data.integer);
        }
    }
    size_t na = e->data.function.arg_count;
    Expr** args = malloc(sizeof(Expr*) * (na ? na : 1));
    for (size_t i = 0; i < na; i++) args[i] = mmr_lift(e->data.function.args[i], X);
    Expr* r = expr_new_function(expr_copy(e->data.function.head), args, na);
    free(args);
    return r;
}

/* For each compound base B pick a variable v with B = kappa v + B0 (degree 1,
 * m(v) = 1, absent from the other compound bases) and record
 * v -> (g^m - B0)/kappa in lifted form.  0 when some B has no such v. */
static int mmr_eliminate(MmrCtx* X) {
    if (X->ncb == 0) return 1;
    VarSet* vs = &X->vs;
    fmpz_mpoly_ctx_t ctx;
    fmpz_mpoly_ctx_init(ctx, (slong)vs->count, ORD_LEX);
    fmpz_mpoly_q_t* B = malloc(sizeof(fmpz_mpoly_q_t) * X->ncb);
    int ok = 1;
    X->lifting = 0;
    for (size_t k = 0; k < X->ncb; k++) {
        fmpz_mpoly_q_init(B[k], ctx);
        Expr* bl = mmr_lift(X->cb[k], X);
        if (!expr_to_mpolyq(bl, B[k], ctx, vs) || !fmpz_mpoly_is_one(fmpz_mpoly_q_denref(B[k]), ctx)) ok = 0;
        expr_free(bl);
    }
    fmpz_mpoly_t kap, b0; fmpz_mpoly_init(kap, ctx); fmpz_mpoly_init(b0, ctx);
    for (size_t k = 0; k < X->ncb && ok; k++) {
        const fmpz_mpoly_struct* nb = fmpz_mpoly_q_numref(B[k]);
        int found = -1;
        for (size_t i = 0; i < vs->count && found < 0; i++) {
            if (X->m[i] != 1 || fmpz_mpoly_degree_si(nb, (slong)i, ctx) != 1) continue;
            int used = 0;
            for (size_t j = 0; j < X->ncb; j++) {
                if (j != k && fmpz_mpoly_degree_si(fmpz_mpoly_q_numref(B[j]), (slong)i, ctx) > 0) used = 1;
                if (j < k && X->cv[j] && strcmp(X->cv[j], vs->names[i]) == 0) used = 1;
            }
            if (!used) found = (int)i;
        }
        if (found < 0) { ok = 0; break; }
        slong vi = found; ulong e1 = 1, e0 = 0;
        fmpz_mpoly_get_coeff_vars_ui(kap, nb, &vi, &e1, 1, ctx);
        fmpz_mpoly_get_coeff_vars_ui(b0, nb, &vi, &e0, 1, ctx);
        snprintf(X->cg[k], sizeof X->cg[k], "mmr$g%zu", k + 1);
        X->cv[k] = vs->names[found];
        Expr* num = expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){
            mmr_pow(expr_new_symbol(X->cg[k]), X->cm[k]),
            expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){expr_new_integer(-1),
                fmpz_mpoly_to_expr(b0, ctx, vs)}, 2)}, 2);
        X->crep[k] = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){num,
            mmr_pow(fmpz_mpoly_to_expr(kap, ctx, vs), -1)}, 2);
    }
    fmpz_mpoly_clear(kap, ctx); fmpz_mpoly_clear(b0, ctx);
    for (size_t k = 0; k < X->ncb; k++) fmpz_mpoly_q_clear(B[k], ctx);
    free(B);
    fmpz_mpoly_ctx_clear(ctx);
    X->lifting = 1;
    return ok;
}

/* the inverse map on a rendered polynomial, as one simultaneous ReplaceAll */
static Expr* mmr_lower(Expr* e, const MmrCtx* X) {
    const VarSet* vs = &X->vs;
    Expr** rules = malloc(sizeof(Expr*) * (vs->count + X->ncb + 1));
    size_t nr = 0;
    for (size_t i = 0; i < vs->count; i++) {
        int64_t m = mmr_mof(X, vs->names[i]);
        if (m == 1) continue;
        rules[nr++] = expr_new_function(expr_new_symbol(SYM_Rule), (Expr*[]){
            expr_new_symbol(vs->names[i]),
            expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){expr_new_symbol(vs->names[i]),
                expr_new_function(expr_new_symbol(SYM_Rational),
                    (Expr*[]){expr_new_integer(1), expr_new_integer(m)}, 2)}, 2)}, 2);
    }
    for (size_t k = 0; k < X->ncb; k++)
        rules[nr++] = expr_new_function(expr_new_symbol(SYM_Rule), (Expr*[]){
            expr_new_symbol(X->cg[k]),
            expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){expr_copy(X->cb[k]),
                expr_new_function(expr_new_symbol(SYM_Rational),
                    (Expr*[]){expr_new_integer(1), expr_new_integer(X->cm[k])}, 2)}, 2)}, 2);
    if (nr == 0) { free(rules); return e; }
    Expr* rl = expr_new_function(expr_new_symbol(SYM_List), rules, nr);
    free(rules);
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_ReplaceAll), (Expr*[]){e, rl}, 2));
}

static void mmr_free(MmrCtx* X) {
    for (size_t k = 0; k < X->ncb; k++) { expr_free(X->cb[k]); if (X->crep[k]) expr_free(X->crep[k]); }
    free(X->m);
    varset_free(&X->vs);
}

Expr* flint_mpoly_mat_rref(Expr** flat, int r, int c) {
    if (r <= 0 || c <= 0) return NULL;
    size_t mn = (size_t)r * (size_t)c;
    MmrCtx X;
    memset(&X, 0, sizeof X);
    X.lifting = 1;
    for (size_t k = 0; k < mn; k++)
        if (!mmr_scan(flat[k], &X)) { mmr_free(&X); return NULL; }
    if (X.vs.count == 0) { mmr_free(&X); return NULL; }
    if (!mmr_eliminate(&X)) { mmr_free(&X); return NULL; }
    for (size_t k = 0; k < X.ncb; k++) mmr_mslot(&X, X.cg[k]);
    /* the variable order: names sorted, indices re-keyed with them */
    {
        size_t n = X.vs.count;
        char** names0 = malloc(sizeof(char*) * n);
        int64_t* m0 = malloc(sizeof(int64_t) * n);
        for (size_t i = 0; i < n; i++) { names0[i] = X.vs.names[i]; m0[i] = i < X.mcap ? X.m[i] : 1; }
        qsort(X.vs.names, n, sizeof(char*), cmp_str);
        for (size_t i = 0; i < n; i++)
            for (size_t j = 0; j < n; j++)
                if (X.vs.names[i] == names0[j]) { X.m[i] = m0[j]; break; }
        free(names0); free(m0);
    }
    Expr** lifted = malloc(sizeof(Expr*) * mn);
    for (size_t k = 0; k < mn; k++) lifted[k] = mmr_lift(flat[k], &X);

    fmpz_mpoly_ctx_t ctx;
    fmpz_mpoly_ctx_init(ctx, (slong)X.vs.count, ORD_LEX);
    fmpz_mpoly_struct* A = malloc(sizeof(fmpz_mpoly_struct) * mn);
    for (size_t k = 0; k < mn; k++) fmpz_mpoly_init(A + k, ctx);
    Expr* out = NULL;
    int ok = 1;
    /* Stages 1-2 never call the evaluator: run them abort-protected and poll
     * the deadline per row, so a TimeConstrained timeout returns through the
     * frees below instead of jumping out of a FLINT allocation and leaking the
     * whole matrix (7.5 MB per call under Sum`Hypergeometric; review L1). */
    int timed_out = 0;
    abort_protect_push();

    /* 1. rows into Z[t] */
    {
        fmpz_mpoly_t L, g, t; fmpz_mpoly_init(L, ctx); fmpz_mpoly_init(g, ctx); fmpz_mpoly_init(t, ctx);
        fmpz_mpoly_q_struct* row = malloc(sizeof(fmpz_mpoly_q_struct) * (size_t)c);
        for (int j = 0; j < c; j++) fmpz_mpoly_q_init(row + j, ctx);
        for (int i = 0; i < r && ok; i++) {
            if (tc_deadline_passed()) { ok = 0; timed_out = 1; break; }
            fmpz_mpoly_one(L, ctx);
            for (int j = 0; j < c && ok; j++) {
                if (!expr_to_mpolyq(lifted[(size_t)i * c + j], row + j, ctx, &X.vs)) { ok = 0; break; }
                fmpz_mpoly_q_canonicalise(row + j, ctx);
                /* L = lcm(L, den) = L den / gcd(L, den) */
                fmpz_mpoly_gcd(g, L, fmpz_mpoly_q_denref(row + j), ctx);
                fmpz_mpoly_mul(t, L, fmpz_mpoly_q_denref(row + j), ctx);
                if (!fmpz_mpoly_divides(L, t, g, ctx)) ok = 0;
            }
            for (int j = 0; j < c && ok; j++) {
                fmpz_mpoly_struct* a = A + (size_t)i * c + j;
                if (!fmpz_mpoly_divides(t, L, fmpz_mpoly_q_denref(row + j), ctx)) { ok = 0; break; }
                fmpz_mpoly_mul(a, fmpz_mpoly_q_numref(row + j), t, ctx);
            }
            if (ok) {   /* the row's integer content */
                fmpz_t ct, cj; fmpz_init(ct); fmpz_init(cj);
                for (int j = 0; j < c; j++) {
                    fmpz_mpoly_struct* a = A + (size_t)i * c + j;
                    if (a->length == 0) continue;
                    _fmpz_vec_content(cj, a->coeffs, a->length);
                    fmpz_gcd(ct, ct, cj);
                }
                if (fmpz_cmp_ui(ct, 1) > 0)
                    for (int j = 0; j < c; j++)
                        fmpz_mpoly_scalar_divexact_fmpz(A + (size_t)i * c + j, A + (size_t)i * c + j, ct, ctx);
                fmpz_clear(ct); fmpz_clear(cj);
            }
        }
        for (int j = 0; j < c; j++) fmpz_mpoly_q_clear(row + j, ctx);
        free(row);
        fmpz_mpoly_clear(L, ctx); fmpz_mpoly_clear(g, ctx); fmpz_mpoly_clear(t, ctx);
    }

    /* 2. fraction-free Gauss-Jordan */
    if (ok) {
        fmpz_mpoly_t P, t1, t2;
        fmpz_mpoly_init(P, ctx); fmpz_mpoly_init(t1, ctx); fmpz_mpoly_init(t2, ctx);
        fmpz_mpoly_one(P, ctx);
        int rr = 0;
        for (int col = 0; col < c && rr < r && ok; col++) {
            int piv = -1;
            for (int i = rr; i < r; i++)
                if (!fmpz_mpoly_is_zero(A + (size_t)i * c + col, ctx)) { piv = i; break; }
            if (piv < 0) continue;
            if (piv != rr)
                for (int j = 0; j < c; j++)
                    fmpz_mpoly_swap(A + (size_t)rr * c + j, A + (size_t)piv * c + j, ctx);
            fmpz_mpoly_struct* p = A + (size_t)rr * c + col;
            for (int i = 0; i < r && ok; i++) {
                if (i == rr) continue;
                if (tc_deadline_passed()) { ok = 0; timed_out = 1; break; }
                fmpz_mpoly_struct* aic = A + (size_t)i * c + col;
                for (int j = 0; j < c && ok; j++) {
                    if (j == col) continue;
                    fmpz_mpoly_struct* aij = A + (size_t)i * c + j;
                    fmpz_mpoly_mul(t1, p, aij, ctx);
                    if (!fmpz_mpoly_is_zero(aic, ctx)) {
                        fmpz_mpoly_mul(t2, aic, A + (size_t)rr * c + j, ctx);
                        fmpz_mpoly_sub(t1, t1, t2, ctx);
                    }
                    if (!fmpz_mpoly_divides(aij, t1, P, ctx)) ok = 0;
                }
                fmpz_mpoly_zero(aic, ctx);
            }
            fmpz_mpoly_set(P, p, ctx);
            rr++;
        }
        fmpz_mpoly_clear(P, ctx); fmpz_mpoly_clear(t1, ctx); fmpz_mpoly_clear(t2, ctx);
    }
    abort_protect_pop();
    if (timed_out) tc_note_deadline();

    /* 3. normalise the pivot rows, map back and render */
    if (ok) {
        Expr** rows = malloc(sizeof(Expr*) * (size_t)r);
        fmpz_mpoly_q_t q; fmpz_mpoly_q_init(q, ctx);
        for (int i = 0; i < r; i++) {
            Expr** cells = malloc(sizeof(Expr*) * (size_t)c);
            int lead = -1;
            for (int j = 0; j < c; j++) {
                fmpz_mpoly_struct* a = A + (size_t)i * c + j;
                if (fmpz_mpoly_is_zero(a, ctx)) { cells[j] = expr_new_integer(0); continue; }
                if (lead < 0) { lead = j; cells[j] = expr_new_integer(1); continue; }
                fmpz_mpoly_set(fmpz_mpoly_q_numref(q), a, ctx);
                fmpz_mpoly_set(fmpz_mpoly_q_denref(q), A + (size_t)i * c + lead, ctx);
                fmpz_mpoly_q_canonicalise(q, ctx);
                Expr* num = mmr_lower(fmpz_mpoly_to_expr(fmpz_mpoly_q_numref(q), ctx, &X.vs), &X);
                if (fmpz_mpoly_is_one(fmpz_mpoly_q_denref(q), ctx)) {
                    cells[j] = expr_expand(num);
                    expr_free(num);
                    continue;
                }
                Expr* den = mmr_lower(fmpz_mpoly_to_expr(fmpz_mpoly_q_denref(q), ctx, &X.vs), &X);
                Expr* v = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
                    num, eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
                        (Expr*[]){den, expr_new_integer(-1)}, 2))}, 2));
                cells[j] = expr_expand(v);
                expr_free(v);
            }
            rows[i] = expr_new_function(expr_new_symbol(SYM_List), cells, (size_t)c);
            free(cells);
        }
        fmpz_mpoly_q_clear(q, ctx);
        out = expr_new_function(expr_new_symbol(SYM_List), rows, (size_t)r);
        free(rows);
    }

    for (size_t k = 0; k < mn; k++) { fmpz_mpoly_clear(A + k, ctx); expr_free(lifted[k]); }
    free(A); free(lifted);
    fmpz_mpoly_ctx_clear(ctx);
    mmr_free(&X);
    return out;
}

#else /* !USE_FLINT */

int   flint_bridge_available(void) { return 0; }
Expr* flint_nmod_poly_factor_list(const Expr* a, const Expr* x, unsigned long p) {
    (void)a; (void)x; (void)p; return NULL;
}
Expr* flint_modular_factor_list(const Expr* p, const Expr* modulus,
                                int squarefree, int* status) {
    (void)p; (void)modulus; (void)squarefree;
    *status = 1;
    return NULL;
}
Expr* flint_nmod_poly_divrem(const Expr* a, const Expr* b, const Expr* x,
                             unsigned long p, int which) {
    (void)a; (void)b; (void)x; (void)p; (void)which; return NULL;
}
Expr* flint_nmod_poly_xgcd(const Expr* a, const Expr* b, const Expr* x, unsigned long p) {
    (void)a; (void)b; (void)x; (void)p; return NULL;
}
Expr* flint_multivariate_gcd(const Expr* a, const Expr* b) { (void)a; (void)b; return NULL; }
Expr* flint_expand_polynomial(const Expr* e) { (void)e; return NULL; }
Expr* flint_expand_polynomial_field(const Expr* e) { (void)e; return NULL; }
Expr* flint_expand_polynomial_kernels(const Expr* e) { (void)e; return NULL; }
int flint_series_inv_numerators(Expr* const* a, size_t na, size_t N, Expr** c_out) {
    (void)a; (void)na; (void)N; (void)c_out; return 0;
}
int   flint_field_monomials(const Expr* poly, Expr* const* vars, int nvars,
                            int64_t** exps_out, Expr*** coeffs_out, size_t* count_out) {
    (void)poly; (void)vars; (void)nvars;
    (void)exps_out; (void)coeffs_out; (void)count_out;
    return -1;
}
int   flint_polynomial_monomials(const Expr* poly, Expr* const* vars, int nvars,
                                 int64_t** exps_out, Expr*** coeffs_out, size_t* count_out) {
    (void)poly; (void)vars; (void)nvars;
    (void)exps_out; (void)coeffs_out; (void)count_out;
    return -1;
}
int   flint_is_polynomial_over_q(const Expr* e) { (void)e; return 0; }
int   flint_mpoly_is_zero(const Expr* e) { (void)e; return -1; }
Expr* flint_algebraic_field_normalize(const Expr* e) { (void)e; return NULL; }
Expr* flint_algebraic_field_canonical(const Expr* e) { (void)e; return NULL; }
Expr* flint_algebraic_field_canonical_capped(const Expr* e, long maxdim) { (void)e; (void)maxdim; return NULL; }
Expr* flint_algebraic_field_together(const Expr* e) { (void)e; return NULL; }
Expr* flint_rational_together(const Expr* e) { (void)e; return NULL; }
Expr* flint_rational_cancel(const Expr* e) { (void)e; return NULL; }
Expr* flint_field_together(const Expr* e) { (void)e; return NULL; }
Expr* flint_field_cancel(const Expr* e) { (void)e; return NULL; }
Expr* flint_field_apart(const Expr* e, const Expr* var) { (void)e; (void)var; return NULL; }
Expr* flint_field_gcd(const Expr* a, const Expr* b) { (void)a; (void)b; return NULL; }
Expr* flint_field_gcd_any(const Expr* a, const Expr* b) { (void)a; (void)b; return NULL; }
Expr* flint_tower_reduce(const Expr* frac, const char* const* alg_syms,
                         const Expr* const* relations, int n_alg,
                         const char* const* elim_vars, int n_elim) {
    (void)frac; (void)alg_syms; (void)relations; (void)n_alg;
    (void)elim_vars; (void)n_elim; return NULL;
}
Expr* flint_apart_over_q(const Expr* R, const Expr* const* bases,
                         const int64_t* ks, int m,
                         const Expr* C, const char* var) {
    (void)R; (void)bases; (void)ks; (void)m; (void)C; (void)var; return NULL;
}
int   flint_rde_base_solve_fg(const Expr* f, const Expr* g,
                              const char* xvar, Expr** y_out) {
    (void)f; (void)g; (void)xvar;
    if (y_out) *y_out = NULL;
    return -1;
}
int flint_linear_system_terms(const Expr* equation,
                              Expr* const* vars, int nvars,
                              Expr* const* unknowns, int nunk,
                              flint_lsys_term_fn cb, void* user) {
    (void)equation; (void)vars; (void)nvars; (void)unknowns; (void)nunk;
    (void)cb; (void)user;
    return 0;
}
int flint_polynomial_reduce(const Expr* poly, const Expr* const* divisors,
                            int ndiv, const Expr* const* vars, int nvars,
                            int order_kind, Expr*** quot_out, Expr** rem_out) {
    (void)poly; (void)divisors; (void)ndiv; (void)vars; (void)nvars;
    (void)order_kind; (void)quot_out; (void)rem_out;
    return 0;
}
/* TowerCRE (no FLINT): every entry declines. */
TowerCRE* tcre_new(const char* const* gens, int ngens) { (void)gens; (void)ngens; return NULL; }
void      tcre_free(TowerCRE* t) { (void)t; }
int       tcre_from_expr(TowerCRE* t, const Expr* e) { (void)t; (void)e; return -1; }
Expr*     tcre_to_expr(TowerCRE* t, int h) { (void)t; (void)h; return NULL; }
int       tcre_add(TowerCRE* t, int a, int b) { (void)t; (void)a; (void)b; return -1; }
int       tcre_sub(TowerCRE* t, int a, int b) { (void)t; (void)a; (void)b; return -1; }
int       tcre_mul(TowerCRE* t, int a, int b) { (void)t; (void)a; (void)b; return -1; }
int       tcre_div(TowerCRE* t, int a, int b) { (void)t; (void)a; (void)b; return -1; }
int       tcre_deriv(TowerCRE* t, int a, const char* v) { (void)t; (void)a; (void)v; return -1; }
int       tcre_is_zero(TowerCRE* t, int h) { (void)t; (void)h; return -1; }
int       tcre_equal(TowerCRE* t, int a, int b) { (void)t; (void)a; (void)b; return -1; }

Expr* flint_mpoly_mat_rref(Expr** flat, int r, int c) { (void)flat; (void)r; (void)c; return NULL; }

void  flint_bridge_init(void) { /* no FLINT: nothing to register */ }

#endif /* USE_FLINT */
