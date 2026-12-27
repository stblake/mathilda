/*
 * trig_fourier.c -- exact Fourier (multiple-angle) form of a trigonometric or
 * hyperbolic polynomial.  See trig_fourier.h for the contract.
 *
 * Representation.  With m distinct kernel arguments u_1..u_m, a polynomial in
 * the kernels is a finite sum  Sum_k c_k e^(i k.u)  (circular) or
 * Sum_k c_k e^(k.u)  (hyperbolic), k in Z^m, c_k a Gaussian rational.  It is
 * held as a hash map k -> (re, im), with GMP rationals so every coefficient is
 * exact.  The kernels enter through their binomial series:
 *
 *     Cos[u]^p  = 2^-p        Sum_j C(p,j)            e^( i(2j-p)u)
 *     Sin[u]^p  = 2^-p (-i)^p Sum_j C(p,j) (-1)^(p-j) e^( i(2j-p)u)
 *     Cosh[u]^p = 2^-p        Sum_j C(p,j)            e^(  (2j-p)u)
 *     Sinh[u]^p = 2^-p        Sum_j C(p,j) (-1)^(p-j) e^(  (2j-p)u)
 *
 * a Times is the convolution of its factors' maps and a Plus their sum.  The
 * Fourier form pairs each k with -k:
 *
 *     circular:   c_k e^(ik.u) + c_-k e^(-ik.u)
 *                   = (c_k + c_-k) Cos[k.u] + i (c_k - c_-k) Sin[k.u]
 *     hyperbolic: (c_k + c_-k) Cosh[k.u] + (c_k - c_-k) Sinh[k.u]
 *
 * with k taken in its canonical sign (first nonzero component positive), so
 * Cos[x - y] is never also produced as Cos[-x + y].
 *
 * Cost.  A product of factors of degrees p_1..p_r has at most
 * Prod (p_i + 1) exponential terms and every term is touched once per factor:
 * for the small polynomials Simplify hands it this is microseconds, where the
 * rule-driven TrigReduce takes a fraction of a millisecond even on
 * 2 Cos[y]^2 - 1.  A map that would pass TRF_MAX_TERMS makes the call decline
 * (the caller keeps its form), so the cost is bounded whatever the input.
 */
#include "trig_fourier.h"

#include <gmp.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "arithmetic.h"
#include "eval.h"
#include "sym_names.h"

#define TRF_MAX_ARGS  8      /* distinct kernel arguments                 */
#define TRF_MAX_TERMS 4096   /* exponential terms in one map              */
#define TRF_MAX_POW   64     /* exponent of one Power                     */

enum { TRF_NONE = 0, TRF_CIRC = 1, TRF_HYP = 2 };

typedef struct {
    int32_t k[TRF_MAX_ARGS];
    mpq_t   re, im;
} TrfTerm;

typedef struct {
    TrfTerm* t;
    size_t   n, cap;
    size_t*  slot;           /* open addressing: index + 1, 0 = empty     */
    size_t   nslot;          /* power of two                              */
} TrfMap;

typedef struct {
    const Expr* args[TRF_MAX_ARGS];
    size_t      m;
    int         kind;
} TrfCtx;

/* ------------------------------------------------------------------ map */

static void map_init(TrfMap* M) { memset(M, 0, sizeof *M); }

static void map_free(TrfMap* M) {
    for (size_t i = 0; i < M->n; i++) { mpq_clear(M->t[i].re); mpq_clear(M->t[i].im); }
    free(M->t);
    free(M->slot);
    memset(M, 0, sizeof *M);
}

static uint64_t map_hash(const int32_t* k) {
    uint64_t h = UINT64_C(1469598103934665603);
    for (int i = 0; i < TRF_MAX_ARGS; i++) {
        h ^= (uint64_t)(uint32_t)k[i];
        h *= UINT64_C(1099511628211);
    }
    return h;
}

static void map_rehash(TrfMap* M, size_t nslot) {
    free(M->slot);
    M->slot = calloc(nslot, sizeof(size_t));
    M->nslot = nslot;
    for (size_t i = 0; i < M->n; i++) {
        size_t s = (size_t)(map_hash(M->t[i].k) & (nslot - 1));
        while (M->slot[s]) s = (s + 1) & (nslot - 1);
        M->slot[s] = i + 1;
    }
}

/* Index of k, or (size_t)-1. */
static size_t map_find(const TrfMap* M, const int32_t* k) {
    if (!M->nslot) return (size_t)-1;
    size_t s = (size_t)(map_hash(k) & (M->nslot - 1));
    while (M->slot[s]) {
        size_t i = M->slot[s] - 1;
        if (memcmp(M->t[i].k, k, sizeof M->t[i].k) == 0) return i;
        s = (s + 1) & (M->nslot - 1);
    }
    return (size_t)-1;
}

/* Index of k, inserted with coefficient 0 when absent. */
static size_t map_get(TrfMap* M, const int32_t* k) {
    size_t i = map_find(M, k);
    if (i != (size_t)-1) return i;
    if (M->n == M->cap) {
        M->cap = M->cap ? 2 * M->cap : 8;
        M->t = realloc(M->t, sizeof(TrfTerm) * M->cap);
    }
    i = M->n++;
    memcpy(M->t[i].k, k, sizeof M->t[i].k);
    mpq_init(M->t[i].re);
    mpq_init(M->t[i].im);
    if (2 * M->n > M->nslot) map_rehash(M, M->nslot ? 2 * M->nslot : 16);
    else {
        size_t s = (size_t)(map_hash(k) & (M->nslot - 1));
        while (M->slot[s]) s = (s + 1) & (M->nslot - 1);
        M->slot[s] = i + 1;
    }
    return i;
}

static void map_add(TrfMap* M, const int32_t* k, const mpq_t re, const mpq_t im) {
    size_t i = map_get(M, k);
    mpq_add(M->t[i].re, M->t[i].re, re);
    mpq_add(M->t[i].im, M->t[i].im, im);
}

/* R = A * B (R initialised by the caller, empty).  False past the bound. */
static bool map_mul(const TrfMap* A, const TrfMap* B, TrfMap* R) {
    mpq_t re, im, t;
    mpq_inits(re, im, t, (mpq_ptr)0);
    int32_t k[TRF_MAX_ARGS];
    bool ok = true;
    for (size_t a = 0; a < A->n && ok; a++) {
        const TrfTerm* x = &A->t[a];
        if (!mpq_sgn(x->re) && !mpq_sgn(x->im)) continue;
        for (size_t b = 0; b < B->n; b++) {
            const TrfTerm* y = &B->t[b];
            if (!mpq_sgn(y->re) && !mpq_sgn(y->im)) continue;
            for (int i = 0; i < TRF_MAX_ARGS; i++) k[i] = x->k[i] + y->k[i];
            mpq_mul(re, x->re, y->re); mpq_mul(t, x->im, y->im); mpq_sub(re, re, t);
            mpq_mul(im, x->re, y->im); mpq_mul(t, x->im, y->re); mpq_add(im, im, t);
            map_add(R, k, re, im);
            if (R->n > TRF_MAX_TERMS) { ok = false; break; }
        }
    }
    mpq_clears(re, im, t, (mpq_ptr)0);
    return ok;
}

/* A += B. */
static bool map_accumulate(TrfMap* A, const TrfMap* B) {
    for (size_t b = 0; b < B->n; b++) {
        map_add(A, B->t[b].k, B->t[b].re, B->t[b].im);
        if (A->n > TRF_MAX_TERMS) return false;
    }
    return true;
}

/* ------------------------------------------------------------ the terms */

static bool trf_head(const Expr* e, const char* h) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == h;
}

/* An exact rational number into q; false for anything else. */
static bool trf_rational(const Expr* e, mpq_t q) {
    if (e->type == EXPR_INTEGER) { mth_mpq_set_i64(q, e->data.integer, 1); return true; }
    if (e->type == EXPR_BIGINT) {
        mpz_t z; mpz_init(z); expr_to_mpz(e, z); mpq_set_z(q, z); mpz_clear(z);
        return true;
    }
    if (trf_head(e, SYM_Rational) && e->data.function.arg_count == 2) {
        const Expr* a = e->data.function.args[0];
        const Expr* b = e->data.function.args[1];
        if (!(a->type == EXPR_INTEGER || a->type == EXPR_BIGINT)) return false;
        if (!(b->type == EXPR_INTEGER || b->type == EXPR_BIGINT)) return false;
        mpz_t n, d; mpz_inits(n, d, (mpz_ptr)0);
        expr_to_mpz(a, n); expr_to_mpz(b, d);
        mpq_set_num(q, n); mpq_set_den(q, d); mpq_canonicalize(q);
        mpz_clears(n, d, (mpz_ptr)0);
        return true;
    }
    return false;
}

/* The single-term map of an exact number. */
static bool trf_number(const Expr* e, TrfMap* out) {
    mpq_t re, im;
    mpq_inits(re, im, (mpq_ptr)0);
    bool ok;
    if (trf_head(e, SYM_Complex) && e->data.function.arg_count == 2)
        ok = trf_rational(e->data.function.args[0], re) && trf_rational(e->data.function.args[1], im);
    else
        ok = trf_rational(e, re);
    if (ok) {
        int32_t k0[TRF_MAX_ARGS] = { 0 };
        map_add(out, k0, re, im);
    }
    mpq_clears(re, im, (mpq_ptr)0);
    return ok;
}

/* Kernel kind and argument index of Sin/Cos/Sinh/Cosh[u]; -1 if e is none. */
static int trf_kernel(const Expr* e, TrfCtx* c, bool* is_sin, int* kind) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.arg_count != 1
        || e->data.function.head->type != EXPR_SYMBOL) return -1;
    const char* h = e->data.function.head->data.symbol.name;
    if      (h == SYM_Sin)  { *is_sin = true;  *kind = TRF_CIRC; }
    else if (h == SYM_Cos)  { *is_sin = false; *kind = TRF_CIRC; }
    else if (h == SYM_Sinh) { *is_sin = true;  *kind = TRF_HYP; }
    else if (h == SYM_Cosh) { *is_sin = false; *kind = TRF_HYP; }
    else return -1;
    const Expr* u = e->data.function.args[0];
    for (size_t i = 0; i < c->m; i++)
        if (expr_eq(c->args[i], u)) return (int)i;
    if (c->m == TRF_MAX_ARGS) return -2;            /* too many arguments */
    c->args[c->m] = u;
    return (int)c->m++;
}

/* The map of a kernel to the power p (binomial series, see the top). */
static void trf_series(int idx, bool is_sin, int kind, long p, TrfMap* out) {
    mpz_t bin;
    mpq_t re, im, w;
    mpz_init(bin);
    mpq_inits(re, im, w, (mpq_ptr)0);
    /* 2^-p, times (-i)^p for a circular sine */
    int32_t k[TRF_MAX_ARGS] = { 0 };
    for (long j = 0; j <= p; j++) {
        mpz_bin_uiui(bin, (unsigned long)p, (unsigned long)j);
        if (is_sin && ((p - j) & 1)) mpz_neg(bin, bin);
        mpq_set_z(w, bin);
        mpq_div_2exp(w, w, (mp_bitcnt_t)p);
        mpq_set_ui(re, 0, 1);
        mpq_set_ui(im, 0, 1);
        if (is_sin && kind == TRF_CIRC) {
            switch (p & 3) {                         /* (-i)^p */
                case 0: mpq_set(re, w); break;
                case 1: mpq_neg(im, w); break;
                case 2: mpq_neg(re, w); break;
                default: mpq_set(im, w); break;
            }
        } else {
            mpq_set(re, w);
        }
        k[idx] = (int32_t)(2 * j - p);
        map_add(out, k, re, im);
    }
    mpz_clear(bin);
    mpq_clears(re, im, w, (mpq_ptr)0);
}

/* The map of e into *out (initialised, empty); false to decline. */
static bool trf_of(const Expr* e, TrfCtx* c, TrfMap* out) {
    bool is_sin; int kind;
    int idx = trf_kernel(e, c, &is_sin, &kind);
    if (idx == -2) return false;
    if (idx >= 0) {
        if (c->kind && c->kind != kind) return false;   /* circular with hyperbolic */
        c->kind = kind;
        trf_series(idx, is_sin, kind, 1, out);
        return true;
    }
    if (e->type != EXPR_FUNCTION) return trf_number(e, out);
    if (trf_head(e, SYM_Rational) || trf_head(e, SYM_Complex)) return trf_number(e, out);

    if (trf_head(e, SYM_Power) && e->data.function.arg_count == 2) {
        const Expr* b = e->data.function.args[0];
        const Expr* x = e->data.function.args[1];
        if (x->type != EXPR_INTEGER || x->data.integer < 0 || x->data.integer > TRF_MAX_POW)
            return false;
        long p = (long)x->data.integer;
        idx = trf_kernel(b, c, &is_sin, &kind);
        if (idx == -2) return false;
        if (idx >= 0) {                                 /* the series directly */
            if (c->kind && c->kind != kind) return false;
            c->kind = kind;
            trf_series(idx, is_sin, kind, p, out);
            return true;
        }
        TrfMap base, acc;
        map_init(&base);
        if (!trf_of(b, c, &base)) { map_free(&base); return false; }
        map_init(&acc);
        int32_t k0[TRF_MAX_ARGS] = { 0 };
        mpq_t one, zero;
        mpq_inits(one, zero, (mpq_ptr)0);
        mpq_set_ui(one, 1, 1);
        map_add(&acc, k0, one, zero);
        mpq_clears(one, zero, (mpq_ptr)0);
        bool ok = true;
        for (long i = 0; i < p && ok; i++) {
            TrfMap r;
            map_init(&r);
            ok = map_mul(&acc, &base, &r);
            map_free(&acc);
            acc = r;
        }
        map_free(&base);
        if (ok) ok = map_accumulate(out, &acc);
        map_free(&acc);
        return ok;
    }
    if (trf_head(e, SYM_Times)) {
        TrfMap acc;
        map_init(&acc);
        bool ok = true;
        for (size_t i = 0; i < e->data.function.arg_count && ok; i++) {
            TrfMap f;
            map_init(&f);
            ok = trf_of(e->data.function.args[i], c, &f);
            if (ok && i == 0) { map_free(&acc); acc = f; continue; }
            if (ok) {
                TrfMap r;
                map_init(&r);
                ok = map_mul(&acc, &f, &r);
                map_free(&acc);
                acc = r;
            }
            map_free(&f);
        }
        if (ok) ok = map_accumulate(out, &acc);
        map_free(&acc);
        return ok;
    }
    if (trf_head(e, SYM_Plus)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            TrfMap f;
            map_init(&f);
            bool ok = trf_of(e->data.function.args[i], c, &f) && map_accumulate(out, &f);
            map_free(&f);
            if (!ok) return false;
        }
        return true;
    }
    return false;
}

/* ------------------------------------------------------------ output */

/* re + I im as an exact number Expr. */
static Expr* trf_coef(const mpq_t re, const mpq_t im) {
    Expr* r = make_rational_mpz(mpq_numref(re), mpq_denref(re));
    if (!mpq_sgn(im)) return r;
    Expr* i = make_rational_mpz(mpq_numref(im), mpq_denref(im));
    return make_complex(r, i);
}

/* key * coef * head[k.u], evaluated. */
static Expr* trf_term(const Expr* key, const mpq_t re, const mpq_t im,
                      const char* head, const int32_t* k, const TrfCtx* c) {
    Expr* coef = trf_coef(re, im);
    if (!head) {
        return eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
            (Expr*[]){ coef, expr_copy((Expr*)key) }, 2));
    }
    Expr** s = malloc(sizeof(Expr*) * (c->m ? c->m : 1));
    size_t ns = 0;
    for (size_t i = 0; i < c->m; i++) {
        if (!k[i]) continue;
        s[ns++] = expr_new_function(expr_new_symbol(SYM_Times),
            (Expr*[]){ expr_new_integer(k[i]), expr_copy((Expr*)c->args[i]) }, 2);
    }
    Expr* arg = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), s, ns));
    free(s);
    Expr* ker = eval_and_free(expr_new_function(expr_new_symbol(head), (Expr*[]){ arg }, 1));
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
        (Expr*[]){ coef, expr_copy((Expr*)key), ker }, 3));
}

/* k in its canonical sign: its first nonzero component, in the canonical
 * order of the arguments (perm, by expr_compare), is positive -- so the
 * argument reads x - y, not -x + y, whatever order the kernels were met in.
 * 0 is canonical. */
static bool trf_canonical(const int32_t* k, const int* perm) {
    for (int i = 0; i < TRF_MAX_ARGS; i++)
        if (k[perm[i]]) return k[perm[i]] > 0;
    return true;
}

bool trig_fourier_terms(const Expr* poly, const Expr* key,
                        Expr*** terms, size_t* nterms) {
    *terms = NULL;
    *nterms = 0;
    if (!poly || !key) return false;
    TrfCtx c;
    memset(&c, 0, sizeof c);
    TrfMap M;
    map_init(&M);
    if (!trf_of(poly, &c, &M)) { map_free(&M); return false; }

    /* the canonical order of the arguments (insertion sort: m <= 8) */
    int perm[TRF_MAX_ARGS];
    for (int i = 0; i < TRF_MAX_ARGS; i++) perm[i] = i;
    for (size_t i = 1; i < c.m; i++)
        for (size_t j = i; j > 0 && expr_compare(c.args[perm[j]], c.args[perm[j - 1]]) < 0; j--) {
            int t = perm[j]; perm[j] = perm[j - 1]; perm[j - 1] = t;
        }

    /* every k gets its canonical partner, so a lone c_-k is not missed */
    size_t n0 = M.n;
    for (size_t i = 0; i < n0; i++) {
        if (trf_canonical(M.t[i].k, perm)) continue;
        int32_t nk[TRF_MAX_ARGS];
        for (int j = 0; j < TRF_MAX_ARGS; j++) nk[j] = -M.t[i].k[j];
        (void)map_get(&M, nk);
    }

    const char* hc = c.kind == TRF_HYP ? SYM_Cosh : SYM_Cos;
    const char* hs = c.kind == TRF_HYP ? SYM_Sinh : SYM_Sin;
    Expr** out = malloc(sizeof(Expr*) * (2 * M.n + 1));
    size_t no = 0;
    mpq_t ar, ai, br, bi;
    mpq_inits(ar, ai, br, bi, (mpq_ptr)0);
    for (size_t i = 0; i < M.n; i++) {
        const TrfTerm* t = &M.t[i];
        if (!trf_canonical(t->k, perm)) continue;
        bool zero_k = true;
        for (int j = 0; j < TRF_MAX_ARGS; j++) if (t->k[j]) { zero_k = false; break; }
        if (zero_k) {
            if (mpq_sgn(t->re) || mpq_sgn(t->im)) out[no++] = trf_term(key, t->re, t->im, NULL, t->k, &c);
            continue;
        }
        int32_t nk[TRF_MAX_ARGS];
        for (int j = 0; j < TRF_MAX_ARGS; j++) nk[j] = -t->k[j];
        size_t m = map_find(&M, nk);
        /* A = c_k + c_-k;  D = c_k - c_-k;  B = i D (circular) or D */
        mpq_set(ar, t->re); mpq_set(ai, t->im);
        mpq_set(br, t->re); mpq_set(bi, t->im);
        if (m != (size_t)-1) {
            mpq_add(ar, ar, M.t[m].re); mpq_add(ai, ai, M.t[m].im);
            mpq_sub(br, br, M.t[m].re); mpq_sub(bi, bi, M.t[m].im);
        }
        if (c.kind == TRF_CIRC) {                 /* i (br + i bi) = -bi + i br */
            mpq_swap(br, bi);
            mpq_neg(br, br);
        }
        if (mpq_sgn(ar) || mpq_sgn(ai)) out[no++] = trf_term(key, ar, ai, hc, t->k, &c);
        if (mpq_sgn(br) || mpq_sgn(bi)) out[no++] = trf_term(key, br, bi, hs, t->k, &c);
    }
    mpq_clears(ar, ai, br, bi, (mpq_ptr)0);
    map_free(&M);
    *terms = out;
    *nterms = no;
    return true;
}
