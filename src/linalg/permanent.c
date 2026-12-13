/* permanent.c - Permanent[m], Permanent[m, Modulus -> p], Method -> ...
 *
 *   perm(m) = Sum over sigma in S_n of Prod_i m[[i, sigma(i)]]
 *
 * Unlike the determinant there is no polynomial-time algorithm (computing the
 * permanent is #P-hard, Valiant 1979), so the work is choosing the right
 * exponential algorithm and running it in the cheapest arithmetic.
 *
 * ALGORITHMS (Method -> ...)
 *   "MemoizedExpansion"  top-down expansion along the rows, memoised on the
 *                        set of columns already used: O(n 2^n) dense, but a
 *                        zero entry prunes its whole subtree, so a sparse
 *                        matrix costs only its reachable column sets.  No
 *                        subtraction: exact symbolic answers, no cancellation.
 *   "MixedCoefficient"   perm(m) is the coefficient of x1 x2 ... xn in
 *                        Prod_i (Sum_j m[[i,j]] x_j); computed bottom-up one
 *                        row (factor) at a time, keeping only square-free
 *                        monomials -- a layered DP over column sets.
 *   "Ryser"              Ryser's inclusion-exclusion formula (1963), Gray-code
 *                        ordered so each step updates the n row sums by one
 *                        column: O(n 2^n).
 *   "Glynn"              Glynn's formula (2010), a Gray code over the sign
 *                        vectors delta in {+-1}^(n-1): O(n 2^(n-1)), half of
 *                        Ryser.  Divides by 2^(n-1), so not over Z/p, p even.
 *   Automatic            the cascade below.
 *
 * ARITHMETIC FAMILIES (chosen from the entries)
 *   machine real         hand-specialised double kernels; the same function
 *                        serves the plain List, the packed List, the visible
 *                        NDArray and Compile[] (ndla_permanent), so all four
 *                        surfaces agree bit for bit.  An overflowing result is
 *                        recomputed as a 53-bit MPFR (never inf/nan).
 *   machine complex      double re/im ring.
 *   MPFR real / complex  at the input precision plus guard bits, rounded back.
 *   exact rational       rows scaled to integers, then multi-modular: the
 *                        method runs in Z/p for word primes p < 2^31 and the
 *                        residues are combined by CRT (GMP), with the number
 *                        of primes fixed in advance by |perm| <= Prod_i
 *                        Sum_j |m[[i,j]]|.
 *   Modulus -> p         the method in Z/p directly (p < 2^50); a larger p
 *                        computes the exact value and reduces it.
 *   symbolic             polynomial entries: FLINT fmpq_mpoly over the atoms;
 *                        otherwise Expr arithmetic through the evaluator; the
 *                        result is expanded (unless an entry has a sum in a
 *                        denominator).
 *
 * THE AUTOMATIC CASCADE
 *   n <= 3 or symbolic          MemoizedExpansion (no cancellation)
 *   sparse (< half nonzero)     MixedCoefficient run speculatively under a
 *                               transition budget (Gray steps / 512, floor
 *                               2^16) and a 2^24-set layer cap; if it runs
 *                               over, the Gray method below
 *   dense, or over budget       Glynn; Ryser in Z/p for even p
 *   n > 62                      MixedCoefficient (no Gray walk can finish)
 *
 *   symbolic polynomial entries run in FLINT fmpq_mpoly over their atoms and
 *   come back in canonical order, stamped (no evaluator pass when the atoms
 *   are plain); algebraic constants run in a number field.
 *
 * Every kernel polls the TimeConstrained/interrupt deadline and unwinds
 * cleanly (everything freed, the builtin declines, the evaluator aborts).
 *
 * Memory (SPEC section 4): the call is borrowed; results are fresh.
 */

#include "linalg.h"
#include "ndlinalg.h"
#include "numarray.h"
#include "ndarray.h"
#include "linalg_mod.h"
#include "eval.h"
#include "internal.h"      /* internal_expand */
#include "common.h"        /* head_is, common_scan_inexact */
#include "print.h"
#include "message.h"
#include "core.h"          /* tc_deadline_passed */
#include "sym_names.h"
#include "symtab.h"
#include "attr.h"
#include "mp_parallel.h"   /* mp_parallel_for: blocked Gray walks */
#include "funcprog.h"      /* abort_protect_push/pop: evaluator-free kernels */
#include <gmp.h>
#include <math.h>
#include <float.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include "flint_qqbar.h"      /* flint_qqbar_alg_apply: number-field entries */
#ifdef USE_FLINT
#include <flint/nf.h>
#include <flint/nf_elem.h>
#include <flint/fmpq_mpoly.h>
#endif
#ifdef USE_MPFR
#include <mpfr.h>
#include "numeric.h"          /* get_approx_mpfr */
#include "numeric_complex.h"  /* numeric_mpfr_make_complex */
#endif

/* ------------------------------------------------------------------ */
/*  Methods                                                            */
/* ------------------------------------------------------------------ */

typedef enum { PM_AUTO, PM_MEMO, PM_MIXED, PM_GLYNN, PM_RYSER, PM_TRY } PermMethod;

/* What to run.  PM_TRY: the layered column-set DP (MixedCoefficient) under a
 * transition budget and a layer cap -- the speculative half of the Automatic
 * cascade -- and `fallback` (Glynn or Ryser) if it runs over. */
typedef struct {
    PermMethod m, fallback;
    double budget;
} PermPlan;

/* The Gray-code methods enumerate 2^n (2^(n-1)) subsets in a uint64_t: for
 * n > 62 that enumeration could not finish on any machine, so they hand the
 * matrix to MemoizedExpansion, whose cost is set by the reachable (sparse)
 * column sets rather than by n. */
#define PERM_GRAY_MAX 62

/* Deadline polling period, in kernel steps. */
#define PERM_POLL_MASK 0xfffu

/* ------------------------------------------------------------------ */
/*  The ring interface                                                 */
/* ------------------------------------------------------------------ */
/* Every method is written once against this vtable.  Elements are opaque
 * blocks of `esz` bytes; `d` may alias `a` or `b` in every binary op. */

typedef struct PRing PRing;
struct PRing {
    size_t esz;
    void (*init)(PRing*, void* x);                 /* x := 0 (allocates) */
    void (*clear)(PRing*, void* x);
    void (*set)(PRing*, void* d, const void* s);
    void (*add)(PRing*, void* d, const void* a, const void* b);
    void (*sub)(PRing*, void* d, const void* a, const void* b);
    void (*mul)(PRing*, void* d, const void* a, const void* b);
    bool (*is_zero)(PRing*, const void* x);
    void (*div2k)(PRing*, void* d, int k);         /* d := d / 2^k */
    int64_t p;                                     /* Z/p */
    double pinv;                                   /* 1/p, for mp_mulmod */
    const void* nf;                                /* number field (nf_struct*) */
    const void* mctx;                              /* fmpq_mpoly context */
    bool expand;                                   /* Expr: keep products expanded */
    bool par_ok;                                   /* ops are thread-safe (no evaluator) */
    bool heavy;                                    /* one op can be long: poll after each */
#ifdef USE_MPFR
    mpfr_prec_t bits;                              /* MPFR families */
    mpfr_t t1, t2, t3;                             /* complex-mul scratch */
#endif
};

#define EL(R, base, i) ((void*)((char*)(base) + (size_t)(i) * (R)->esz))

static void* pr_alloc(PRing* R, size_t count) {
    void* a = malloc(count ? count * R->esz : 1);
    for (size_t i = 0; i < count; i++) R->init(R, EL(R, a, i));
    return a;
}

/* Exchange two initialised elements.  Every ring's element owns its storage
 * through plain pointers (an mpz/mpfr limb array, an fmpq_mpoly's term
 * arrays, an Expr*), so swapping the bytes swaps the values -- a move, where
 * R->set copies a whole polynomial. */
static void pr_swap(PRing* R, void* a, void* b) {
    unsigned char tmp[256];
    unsigned char* x = a;
    unsigned char* y = b;
    for (size_t off = 0; off < R->esz; off += sizeof tmp) {
        size_t k = R->esz - off < sizeof tmp ? R->esz - off : sizeof tmp;
        memcpy(tmp, x + off, k); memcpy(x + off, y + off, k); memcpy(y + off, tmp, k);
    }
}

static void pr_free(PRing* R, void* a, size_t count) {
    if (!a) return;
    for (size_t i = 0; i < count; i++) R->clear(R, EL(R, a, i));
    free(a);
}

/* ---- machine real ---- */
static void dr_init(PRing* R, void* x) { (void)R; *(double*)x = 0.0; }
static void dr_clear(PRing* R, void* x) { (void)R; (void)x; }
static void dr_set(PRing* R, void* d, const void* s) { (void)R; *(double*)d = *(const double*)s; }
static void dr_add(PRing* R, void* d, const void* a, const void* b) { (void)R; *(double*)d = *(const double*)a + *(const double*)b; }
static void dr_sub(PRing* R, void* d, const void* a, const void* b) { (void)R; *(double*)d = *(const double*)a - *(const double*)b; }
static void dr_mul(PRing* R, void* d, const void* a, const void* b) { (void)R; *(double*)d = *(const double*)a * *(const double*)b; }
static bool dr_is_zero(PRing* R, const void* x) { (void)R; return *(const double*)x == 0.0; }
static void dr_div2k(PRing* R, void* d, int k) { (void)R; *(double*)d = ldexp(*(double*)d, -k); }

static void ring_machine_real(PRing* R) {
    memset(R, 0, sizeof *R);
    R->esz = sizeof(double);
    R->init = dr_init; R->clear = dr_clear; R->set = dr_set; R->add = dr_add;
    R->sub = dr_sub; R->mul = dr_mul; R->is_zero = dr_is_zero; R->div2k = dr_div2k;
    R->par_ok = true;
}

/* ---- machine complex: double[2] = {re, im} ---- */
static void dc_init(PRing* R, void* x) { (void)R; ((double*)x)[0] = 0.0; ((double*)x)[1] = 0.0; }
static void dc_set(PRing* R, void* d, const void* s) { (void)R; memcpy(d, s, 2 * sizeof(double)); }
static void dc_add(PRing* R, void* d, const void* a, const void* b) {
    (void)R; const double* x = a; const double* y = b; double* z = d;
    double re = x[0] + y[0], im = x[1] + y[1]; z[0] = re; z[1] = im;
}
static void dc_sub(PRing* R, void* d, const void* a, const void* b) {
    (void)R; const double* x = a; const double* y = b; double* z = d;
    double re = x[0] - y[0], im = x[1] - y[1]; z[0] = re; z[1] = im;
}
static void dc_mul(PRing* R, void* d, const void* a, const void* b) {
    (void)R; const double* x = a; const double* y = b; double* z = d;
    double re = x[0] * y[0] - x[1] * y[1], im = x[0] * y[1] + x[1] * y[0];
    z[0] = re; z[1] = im;
}
static bool dc_is_zero(PRing* R, const void* x) { (void)R; return ((const double*)x)[0] == 0.0 && ((const double*)x)[1] == 0.0; }
static void dc_div2k(PRing* R, void* d, int k) { (void)R; double* z = d; z[0] = ldexp(z[0], -k); z[1] = ldexp(z[1], -k); }

static void ring_machine_complex(PRing* R) {
    memset(R, 0, sizeof *R);
    R->esz = 2 * sizeof(double);
    R->init = dc_init; R->clear = dr_clear; R->set = dc_set; R->add = dc_add;
    R->sub = dc_sub; R->mul = dc_mul; R->is_zero = dc_is_zero; R->div2k = dc_div2k;
    R->par_ok = true;
}

/* ---- Z/p, p < 2^31 (a product of two residues fits an int64) ---- */
static int64_t mp_norm(int64_t a, int64_t p) { int64_t r = a % p; return r < 0 ? r + p : r; }
static int64_t mp_inv(int64_t a, int64_t p) {
    int64_t t = 0, nt = 1, r = p, nr = mp_norm(a, p);
    while (nr != 0) {
        int64_t q = r / nr, tmp;
        tmp = t - q * nt; t = nt; nt = tmp;
        tmp = r - q * nr; r = nr; nr = tmp;
    }
    return r == 1 ? mp_norm(t, p) : -1;
}
/* a*b mod p for 0 <= a, b < p < 2^50, without a division: the quotient is
 * estimated in doubles (relative error ~3 * 2^-53, so off by at most one for
 * ab/p < 2^51) and the remainder is formed in wrapping 64-bit arithmetic,
 * where it is exact; one correction either way.  ~4x faster than `%`, and it
 * lets the multi-modular path use 50-bit primes (fewer of them). */
#define PERM_MODP_MAX (INT64_C(1) << 50)
static inline int64_t mp_mulmod(int64_t a, int64_t b, int64_t p, double pinv) {
    uint64_t q = (uint64_t)((double)a * (double)b * pinv);
    int64_t r = (int64_t)((uint64_t)a * (uint64_t)b - q * (uint64_t)p);
    if (r < 0) r += p;
    else if (r >= p) r -= p;
    return r;
}

static void mp_init(PRing* R, void* x) { (void)R; *(int64_t*)x = 0; }
static void mp_set(PRing* R, void* d, const void* s) { (void)R; *(int64_t*)d = *(const int64_t*)s; }
static void mp_add(PRing* R, void* d, const void* a, const void* b) {
    int64_t s = *(const int64_t*)a + *(const int64_t*)b;
    *(int64_t*)d = s >= R->p ? s - R->p : s;
}
static void mp_sub(PRing* R, void* d, const void* a, const void* b) {
    int64_t s = *(const int64_t*)a - *(const int64_t*)b;
    *(int64_t*)d = s < 0 ? s + R->p : s;
}
static void mp_mul(PRing* R, void* d, const void* a, const void* b) {
    *(int64_t*)d = mp_mulmod(*(const int64_t*)a, *(const int64_t*)b, R->p, R->pinv);
}
static bool mp_is_zero(PRing* R, const void* x) { (void)R; return *(const int64_t*)x == 0; }
static void mp_div2k(PRing* R, void* d, int k) {
    int64_t inv2 = (R->p + 1) / 2, f = 1;        /* p odd: 2^-1 = (p+1)/2 */
    for (int i = 0; i < k; i++) f = mp_mulmod(f, inv2, R->p, R->pinv);
    *(int64_t*)d = mp_mulmod(*(int64_t*)d, f, R->p, R->pinv);
}

static void ring_modp(PRing* R, int64_t p) {
    memset(R, 0, sizeof *R);
    R->esz = sizeof(int64_t); R->p = p; R->pinv = 1.0 / (double)p;
    R->init = mp_init; R->clear = dr_clear; R->set = mp_set; R->add = mp_add;
    R->sub = mp_sub; R->mul = mp_mul; R->is_zero = mp_is_zero; R->div2k = mp_div2k;
}

static Expr* perm_div(Expr* num, Expr* den);
static bool perm_contains_plus(const Expr* e);

/* ---- Z, GMP integers: the memo methods on an exact matrix, which visit few
 *      column sets and gain nothing from a modular image per prime ---- */
static void z_init(PRing* R, void* x) { (void)R; mpz_init((mpz_ptr)x); }
static void z_clear(PRing* R, void* x) { (void)R; mpz_clear((mpz_ptr)x); }
static void z_set(PRing* R, void* d, const void* s) { (void)R; mpz_set((mpz_ptr)d, (mpz_srcptr)s); }
static void z_add(PRing* R, void* d, const void* a, const void* b) { (void)R; mpz_add((mpz_ptr)d, (mpz_srcptr)a, (mpz_srcptr)b); }
static void z_sub(PRing* R, void* d, const void* a, const void* b) { (void)R; mpz_sub((mpz_ptr)d, (mpz_srcptr)a, (mpz_srcptr)b); }
static void z_mul(PRing* R, void* d, const void* a, const void* b) { (void)R; mpz_mul((mpz_ptr)d, (mpz_srcptr)a, (mpz_srcptr)b); }
static bool z_is_zero(PRing* R, const void* x) { (void)R; return mpz_sgn((mpz_srcptr)x) == 0; }
static void z_div2k(PRing* R, void* d, int k) { (void)R; mpz_tdiv_q_2exp((mpz_ptr)d, (mpz_srcptr)d, (mp_bitcnt_t)k); }

static void ring_mpz(PRing* R) {
    memset(R, 0, sizeof *R);
    R->esz = sizeof(mpz_t);
    R->init = z_init; R->clear = z_clear; R->set = z_set; R->add = z_add;
    R->sub = z_sub; R->mul = z_mul; R->is_zero = z_is_zero; R->div2k = z_div2k;
    R->heavy = true;
}

/* ---- symbolic: Expr* through the evaluator ---- */
static void ex_init(PRing* R, void* x) { (void)R; *(Expr**)x = expr_new_integer(0); }
static void ex_clear(PRing* R, void* x) { (void)R; if (*(Expr**)x) expr_free(*(Expr**)x); *(Expr**)x = NULL; }
static void ex_set(PRing* R, void* d, const void* s) {
    (void)R;
    Expr* src = *(Expr* const*)s;
    if (*(Expr**)d == src) return;
    Expr* c = expr_copy(src);
    expr_free(*(Expr**)d);
    *(Expr**)d = c;
}
static void ex_bin(void* d, const void* a, const void* b, const char* head, bool negate_b) {
    Expr* y = expr_copy(*(Expr* const*)b);
    if (negate_b) {
        Expr* t[2] = { expr_new_integer(-1), y };
        y = expr_new_function(expr_new_symbol(SYM_Times), t, 2);
    }
    Expr* args[2] = { expr_copy(*(Expr* const*)a), y };
    Expr* r = eval_and_free(expr_new_function(expr_new_symbol(head), args, 2));
    expr_free(*(Expr**)d);
    *(Expr**)d = r;
}
static void ex_add(PRing* R, void* d, const void* a, const void* b) { (void)R; ex_bin(d, a, b, SYM_Plus, false); }
static void ex_sub(PRing* R, void* d, const void* a, const void* b) { (void)R; ex_bin(d, a, b, SYM_Plus, true); }
/* A product of two sums is expanded as it is formed (when no entry has a sum
 * in a denominator): the memo methods share subresults, and a nested,
 * unexpanded value would expand to exponentially many terms at the end --
 * a banded 70 x 70 matrix's permanent (a degree-70 polynomial) as 2^70. */
static void ex_mul(PRing* R, void* d, const void* a, const void* b) {
    ex_bin(d, a, b, SYM_Times, false);
    Expr* r = *(Expr**)d;
    if (R->expand && r->type == EXPR_FUNCTION && perm_contains_plus(r) && !head_is(r, SYM_Plus))
        *(Expr**)d = eval_and_free(internal_expand((Expr*[]){ r }, 1));
    else if (R->expand && head_is(r, SYM_Plus)) {
        /* a sum whose terms are products of sums */
        bool nested = false;
        for (size_t i = 0; i < r->data.function.arg_count && !nested; i++)
            nested = perm_contains_plus(r->data.function.args[i]);
        if (nested) *(Expr**)d = eval_and_free(internal_expand((Expr*[]){ r }, 1));
    }
}
static bool ex_is_zero(PRing* R, const void* x) {
    (void)R;
    const Expr* e = *(Expr* const*)x;
    return e->type == EXPR_INTEGER && e->data.integer == 0;
}
static void ex_div2k(PRing* R, void* d, int k) {
    (void)R;
    mpz_t z; mpz_init(z); mpz_ui_pow_ui(z, 2, (unsigned long)k);
    Expr* pw = expr_bigint_normalize(expr_new_bigint_from_mpz(z));
    mpz_clear(z);
    *(Expr**)d = perm_div(*(Expr**)d, pw);
}

static void ring_expr(PRing* R) {
    memset(R, 0, sizeof *R);
    R->esz = sizeof(Expr*);
    R->init = ex_init; R->clear = ex_clear; R->set = ex_set; R->add = ex_add;
    R->sub = ex_sub; R->mul = ex_mul; R->is_zero = ex_is_zero; R->div2k = ex_div2k;
    R->heavy = true;
}

#ifdef USE_FLINT
/* ---- a number field K = Q(phi): algebraic entries (roots of unity,
 *      radicals, Root objects) in native nf_elem arithmetic ---- */
#define NFP(R) ((const nf_struct*)(R)->nf)
static void nf_r_init(PRing* R, void* x) { nf_elem_init((nf_elem_struct*)x, NFP(R)); nf_elem_zero((nf_elem_struct*)x, NFP(R)); }
static void nf_r_clear(PRing* R, void* x) { nf_elem_clear((nf_elem_struct*)x, NFP(R)); }
static void nf_r_set(PRing* R, void* d, const void* s) { if (d != s) nf_elem_set((nf_elem_struct*)d, (const nf_elem_struct*)s, NFP(R)); }
static void nf_r_add(PRing* R, void* d, const void* a, const void* b) { nf_elem_add((nf_elem_struct*)d, (const nf_elem_struct*)a, (const nf_elem_struct*)b, NFP(R)); }
static void nf_r_sub(PRing* R, void* d, const void* a, const void* b) { nf_elem_sub((nf_elem_struct*)d, (const nf_elem_struct*)a, (const nf_elem_struct*)b, NFP(R)); }
static void nf_r_mul(PRing* R, void* d, const void* a, const void* b) { nf_elem_mul((nf_elem_struct*)d, (const nf_elem_struct*)a, (const nf_elem_struct*)b, NFP(R)); }
static bool nf_r_is_zero(PRing* R, const void* x) { return nf_elem_is_zero((const nf_elem_struct*)x, NFP(R)) != 0; }
static void nf_r_div2k(PRing* R, void* d, int k) {
    while (k > 0) {
        int s = k > 30 ? 30 : k;
        nf_elem_scalar_div_si((nf_elem_struct*)d, (const nf_elem_struct*)d, (slong)1 << s, NFP(R));
        k -= s;
    }
}
/* ---- Q[atoms]: symbolic entries as FLINT polynomials in their atoms ---- */
#define MQC(R) ((const fmpq_mpoly_ctx_struct*)(R)->mctx)
static void mq_init(PRing* R, void* x) { fmpq_mpoly_init((fmpq_mpoly_struct*)x, MQC(R)); }
static void mq_clear(PRing* R, void* x) { fmpq_mpoly_clear((fmpq_mpoly_struct*)x, MQC(R)); }
static void mq_set(PRing* R, void* d, const void* s) { if (d != s) fmpq_mpoly_set((fmpq_mpoly_struct*)d, (const fmpq_mpoly_struct*)s, MQC(R)); }
static void mq_add(PRing* R, void* d, const void* a, const void* b) { fmpq_mpoly_add((fmpq_mpoly_struct*)d, (const fmpq_mpoly_struct*)a, (const fmpq_mpoly_struct*)b, MQC(R)); }
static void mq_sub(PRing* R, void* d, const void* a, const void* b) { fmpq_mpoly_sub((fmpq_mpoly_struct*)d, (const fmpq_mpoly_struct*)a, (const fmpq_mpoly_struct*)b, MQC(R)); }
static void mq_mul(PRing* R, void* d, const void* a, const void* b) { fmpq_mpoly_mul((fmpq_mpoly_struct*)d, (const fmpq_mpoly_struct*)a, (const fmpq_mpoly_struct*)b, MQC(R)); }
static bool mq_is_zero(PRing* R, const void* x) { return fmpq_mpoly_is_zero((const fmpq_mpoly_struct*)x, MQC(R)) != 0; }
static void mq_div2k(PRing* R, void* d, int k) {
    fmpz_t t; fmpz_init(t); fmpz_one(t); fmpz_mul_2exp(t, t, (ulong)k);
    fmpq_mpoly_scalar_div_fmpz((fmpq_mpoly_struct*)d, (const fmpq_mpoly_struct*)d, t, MQC(R));
    fmpz_clear(t);
}
static void ring_mpoly(PRing* R, const void* ctx) {
    memset(R, 0, sizeof *R);
    R->esz = sizeof(fmpq_mpoly_struct); R->mctx = ctx;
    R->init = mq_init; R->clear = mq_clear; R->set = mq_set; R->add = mq_add;
    R->sub = mq_sub; R->mul = mq_mul; R->is_zero = mq_is_zero; R->div2k = mq_div2k;
    R->heavy = true;
}

static void ring_nf(PRing* R, const void* nf) {
    memset(R, 0, sizeof *R);
    R->esz = sizeof(nf_elem_struct); R->nf = nf;
    R->init = nf_r_init; R->clear = nf_r_clear; R->set = nf_r_set; R->add = nf_r_add;
    R->sub = nf_r_sub; R->mul = nf_r_mul; R->is_zero = nf_r_is_zero; R->div2k = nf_r_div2k;
    R->heavy = true;
}
#endif

#ifdef USE_MPFR
/* ---- MPFR real ---- */
static void fr_init(PRing* R, void* x) { mpfr_ptr m = x; mpfr_init2(m, R->bits); mpfr_set_zero(m, 1); }
static void fr_clear(PRing* R, void* x) { (void)R; mpfr_clear((mpfr_ptr)x); }
static void fr_set(PRing* R, void* d, const void* s) { (void)R; mpfr_set((mpfr_ptr)d, (mpfr_srcptr)s, MPFR_RNDN); }
static void fr_add(PRing* R, void* d, const void* a, const void* b) { (void)R; mpfr_add((mpfr_ptr)d, (mpfr_srcptr)a, (mpfr_srcptr)b, MPFR_RNDN); }
static void fr_sub(PRing* R, void* d, const void* a, const void* b) { (void)R; mpfr_sub((mpfr_ptr)d, (mpfr_srcptr)a, (mpfr_srcptr)b, MPFR_RNDN); }
static void fr_mul(PRing* R, void* d, const void* a, const void* b) { (void)R; mpfr_mul((mpfr_ptr)d, (mpfr_srcptr)a, (mpfr_srcptr)b, MPFR_RNDN); }
static bool fr_is_zero(PRing* R, const void* x) { (void)R; return mpfr_zero_p((mpfr_srcptr)x) != 0; }
static void fr_div2k(PRing* R, void* d, int k) { (void)R; mpfr_div_2ui((mpfr_ptr)d, (mpfr_srcptr)d, (unsigned long)k, MPFR_RNDN); }

/* ---- MPFR complex: two consecutive mpfr_t ---- */
typedef struct { mpfr_t re, im; } PCplx;
static void fc_init(PRing* R, void* x) { PCplx* z = x; mpfr_init2(z->re, R->bits); mpfr_init2(z->im, R->bits); mpfr_set_zero(z->re, 1); mpfr_set_zero(z->im, 1); }
static void fc_clear(PRing* R, void* x) { (void)R; PCplx* z = x; mpfr_clear(z->re); mpfr_clear(z->im); }
static void fc_set(PRing* R, void* d, const void* s) { (void)R; PCplx* z = d; const PCplx* a = s; mpfr_set(z->re, a->re, MPFR_RNDN); mpfr_set(z->im, a->im, MPFR_RNDN); }
static void fc_add(PRing* R, void* d, const void* a, const void* b) { (void)R; PCplx* z = d; const PCplx* x = a; const PCplx* y = b; mpfr_add(z->re, x->re, y->re, MPFR_RNDN); mpfr_add(z->im, x->im, y->im, MPFR_RNDN); }
static void fc_sub(PRing* R, void* d, const void* a, const void* b) { (void)R; PCplx* z = d; const PCplx* x = a; const PCplx* y = b; mpfr_sub(z->re, x->re, y->re, MPFR_RNDN); mpfr_sub(z->im, x->im, y->im, MPFR_RNDN); }
static void fc_mul(PRing* R, void* d, const void* a, const void* b) {
    PCplx* z = d; const PCplx* x = a; const PCplx* y = b;
    mpfr_mul(R->t1, x->re, y->re, MPFR_RNDN);
    mpfr_mul(R->t2, x->im, y->im, MPFR_RNDN);
    mpfr_mul(R->t3, x->re, y->im, MPFR_RNDN);
    mpfr_fma(z->im, x->im, y->re, R->t3, MPFR_RNDN);   /* x.im y.re + x.re y.im */
    mpfr_sub(z->re, R->t1, R->t2, MPFR_RNDN);
}
static bool fc_is_zero(PRing* R, const void* x) { (void)R; const PCplx* z = x; return mpfr_zero_p(z->re) && mpfr_zero_p(z->im); }
static void fc_div2k(PRing* R, void* d, int k) { (void)R; PCplx* z = d; mpfr_div_2ui(z->re, z->re, (unsigned long)k, MPFR_RNDN); mpfr_div_2ui(z->im, z->im, (unsigned long)k, MPFR_RNDN); }

static void ring_mpfr(PRing* R, mpfr_prec_t bits, bool cplx) {
    memset(R, 0, sizeof *R);
    R->bits = bits;
    if (!cplx) {
        R->esz = sizeof(mpfr_t);
        R->init = fr_init; R->clear = fr_clear; R->set = fr_set; R->add = fr_add;
        R->sub = fr_sub; R->mul = fr_mul; R->is_zero = fr_is_zero; R->div2k = fr_div2k;
    } else {
        R->esz = sizeof(PCplx);
        R->init = fc_init; R->clear = fc_clear; R->set = fc_set; R->add = fc_add;
        R->sub = fc_sub; R->mul = fc_mul; R->is_zero = fc_is_zero; R->div2k = fc_div2k;
    }
    mpfr_init2(R->t1, bits); mpfr_init2(R->t2, bits); mpfr_init2(R->t3, bits);
    R->par_ok = true;            /* mp_parallel_for itself stays serial if MPFR is not thread-safe */
}
static void ring_mpfr_done(PRing* R) { mpfr_clear(R->t1); mpfr_clear(R->t2); mpfr_clear(R->t3); }
#endif

/* ------------------------------------------------------------------ */
/*  Kernel context and deadline                                        */
/* ------------------------------------------------------------------ */

typedef struct {
    PRing* R;
    int n;
    const void* A;        /* n*n ring elements, row-major */
    unsigned poll;
    bool aborted;
    double budget;        /* > 0: the DP's transition budget (PM_TRY) */
    double work;
    bool over;            /* the DP ran over its budget or layer cap */
} PCtx;

/* Poll the deadline every PERM_POLL_MASK + 1 steps, or every step for a ring
 * whose operations run the evaluator (each one can take long, and the
 * evaluator's own deadline backstop would jump past this kernel's frees). */
static bool pc_tick(PCtx* c) {
    if (c->aborted) return false;
    if (((++c->poll & PERM_POLL_MASK) == 0 || c->R->heavy) && tc_deadline_passed())
        c->aborted = true;
    return !c->aborted;
}

#define AT(c, i, j) EL((c)->R, (c)->A, (size_t)(i) * (size_t)(c)->n + (size_t)(j))

/* ------------------------------------------------------------------ */
/*  Bitset-keyed hash map (column sets of any width)                   */
/* ------------------------------------------------------------------ */
/* Open addressing; keys are W = ceil(n/64) words, so the memo methods have no
 * n <= 32/64 limit -- a banded 200 x 200 matrix has few reachable sets. */

typedef struct {
    PRing* R;
    int W;
    size_t cap, n;
    uint64_t* keys;
    unsigned char* used;
    unsigned char* vals;
} BsMap;

static uint64_t bs_hash(const uint64_t* k, int W) {
    uint64_t h = UINT64_C(0x9e3779b97f4a7c15);
    for (int i = 0; i < W; i++) {
        uint64_t x = k[i] + h;
        x = (x ^ (x >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
        x = (x ^ (x >> 27)) * UINT64_C(0x94d049bb133111eb);
        h = x ^ (x >> 31);
    }
    return h;
}

static void bs_init(BsMap* m, PRing* R, int W, size_t cap) {
    size_t c = 16;
    while (c < cap) c <<= 1;
    m->R = R; m->W = W; m->cap = c; m->n = 0;
    m->keys = calloc(c * (size_t)W, sizeof(uint64_t));
    m->used = calloc(c, 1);
    m->vals = malloc(c * R->esz);
}

static void bs_free(BsMap* m) {
    for (size_t i = 0; i < m->cap; i++)
        if (m->used[i]) m->R->clear(m->R, m->vals + i * m->R->esz);
    free(m->keys); free(m->used); free(m->vals);
    m->keys = NULL; m->used = NULL; m->vals = NULL; m->cap = m->n = 0;
}

static size_t bs_probe(const BsMap* m, const uint64_t* key, bool* found) {
    size_t i = (size_t)bs_hash(key, m->W) & (m->cap - 1);
    while (m->used[i]) {
        if (memcmp(m->keys + i * (size_t)m->W, key, sizeof(uint64_t) * (size_t)m->W) == 0) {
            *found = true;
            return i;
        }
        i = (i + 1) & (m->cap - 1);
    }
    *found = false;
    return i;
}

/* Element blocks are moved bytewise on a rehash: each is owned by exactly one
 * slot, and the old table is freed without clearing. */
static void bs_grow(BsMap* m) {
    BsMap g;
    g.R = m->R; g.W = m->W; g.cap = m->cap * 2; g.n = m->n;
    g.keys = calloc(g.cap * (size_t)g.W, sizeof(uint64_t));
    g.used = calloc(g.cap, 1);
    g.vals = malloc(g.cap * g.R->esz);
    for (size_t i = 0; i < m->cap; i++) {
        if (!m->used[i]) continue;
        bool f;
        size_t j = bs_probe(&g, m->keys + i * (size_t)m->W, &f);
        g.used[j] = 1;
        memcpy(g.keys + j * (size_t)g.W, m->keys + i * (size_t)m->W, sizeof(uint64_t) * (size_t)m->W);
        memcpy(g.vals + j * g.R->esz, m->vals + i * m->R->esz, m->R->esz);
    }
    free(m->keys); free(m->used); free(m->vals);
    *m = g;
}

static void* bs_get(BsMap* m, const uint64_t* key) {
    bool f;
    size_t i = bs_probe(m, key, &f);
    return f ? m->vals + i * m->R->esz : NULL;
}

/* The slot for key, created as 0 when absent. */
static void* bs_upsert(BsMap* m, const uint64_t* key) {
    if (2 * (m->n + 1) > m->cap) bs_grow(m);
    bool f;
    size_t i = bs_probe(m, key, &f);
    if (!f) {
        m->used[i] = 1;
        memcpy(m->keys + i * (size_t)m->W, key, sizeof(uint64_t) * (size_t)m->W);
        m->R->init(m->R, m->vals + i * m->R->esz);
        m->n++;
    }
    return m->vals + i * m->R->esz;
}

#define BS_HAS(k, j) (((k)[(j) >> 6] >> ((j) & 63)) & 1u)
#define BS_SET(k, j) ((k)[(j) >> 6] |= (UINT64_C(1) << ((j) & 63)))
#define BS_CLR(k, j) ((k)[(j) >> 6] &= ~(UINT64_C(1) << ((j) & 63)))

/* ------------------------------------------------------------------ */
/*  MemoizedExpansion                                                  */
/* ------------------------------------------------------------------ */

typedef struct {
    PCtx* c;
    BsMap memo;
    uint64_t* used;      /* the current column set (W words) */
    void* acc;           /* per-level accumulator, n elements */
    void* tmp;           /* per-level product, n elements */
    bool det;            /* alternating signs: the determinant (linalg_det_mpoly) */
} MemoState;

/* perm of rows row..n-1 restricted to the columns not in st->used, into out. */
static bool memo_rec(MemoState* st, int row, void* out) {
    PCtx* c = st->c;
    PRing* R = c->R;
    int n = c->n;
    if (!pc_tick(c)) return false;
    if (row == n - 1) {                       /* one column left */
        for (int j = 0; j < n; j++)
            if (!BS_HAS(st->used, j)) { R->set(R, out, AT(c, row, j)); return true; }
        return true;
    }
    if (row > 0) {
        void* hit = bs_get(&st->memo, st->used);
        if (hit) { R->set(R, out, hit); return true; }
    }
    void* acc = EL(R, st->acc, row);
    void* tmp = EL(R, st->tmp, row);
    bool any = false;
    int pos = -1;                             /* j's place among the free columns */
    for (int j = 0; j < n; j++) {
        if (BS_HAS(st->used, j)) continue;
        pos++;
        const void* a = AT(c, row, j);
        if (R->is_zero(R, a)) continue;       /* a zero entry prunes the subtree */
        BS_SET(st->used, j);
        bool ok = memo_rec(st, row + 1, tmp);
        BS_CLR(st->used, j);
        if (!ok) return false;
        if (R->is_zero(R, tmp)) continue;
        R->mul(R, tmp, a, tmp);
        /* the cofactor sign of the minor's (1, pos + 1) entry */
        bool neg = st->det && (pos & 1);
        if (!any && !neg) { R->set(R, acc, tmp); any = true; }
        else {
            if (!any) { R->clear(R, acc); R->init(R, acc); any = true; }
            if (neg) R->sub(R, acc, acc, tmp); else R->add(R, acc, acc, tmp);
        }
        if (R->heavy && !pc_tick(c)) return false;
    }
    if (!any) {                               /* every branch was zero */
        void* z = EL(R, st->tmp, row);
        R->clear(R, z); R->init(R, z);
        acc = z;
    }
    if (row > 0) {
        /* move the value into the memo, copy it out once */
        void* slot = bs_upsert(&st->memo, st->used);
        pr_swap(R, slot, acc);
        R->set(R, out, slot);
    } else pr_swap(R, out, acc);
    return true;
}

static bool perm_memo_run(PCtx* c, void* out, bool det) {
    PRing* R = c->R;
    int n = c->n, W = (n + 63) / 64;
    MemoState st;
    st.c = c;
    st.det = det;
    bs_init(&st.memo, R, W, 64);
    st.used = calloc((size_t)W, sizeof(uint64_t));
    st.acc = pr_alloc(R, (size_t)n);
    st.tmp = pr_alloc(R, (size_t)n);
    bool ok = memo_rec(&st, 0, out);
    pr_free(R, st.acc, (size_t)n);
    pr_free(R, st.tmp, (size_t)n);
    free(st.used);
    bs_free(&st.memo);
    return ok;
}

static bool perm_memo(PCtx* c, void* out) { return perm_memo_run(c, out, false); }

/* ------------------------------------------------------------------ */
/*  MixedCoefficient                                                   */
/* ------------------------------------------------------------------ */
/* Multiply the linear forms L_i = Sum_j a_ij x_j one at a time, dropping every
 * monomial with a repeated variable: after r factors the surviving monomials
 * are the r-subsets of the columns, and the coefficient of x_1 ... x_n after
 * all n factors is the permanent. */

/* A layer this wide would need gigabytes of DP values: a budgeted (PM_TRY)
 * run stops and the Gray-code method takes over (a memory bound, not a
 * correctness one). */
#define PERM_DP_MAX_LAYER ((size_t)1 << 24)

static bool perm_mixed(PCtx* c, void* out) {
    PRing* R = c->R;
    int n = c->n, W = (n + 63) / 64;
    uint64_t* key = calloc((size_t)W, sizeof(uint64_t));
    void* t = pr_alloc(R, 1);
    BsMap cur, nxt;
    bs_init(&cur, R, W, (size_t)n * 2);
    for (int j = 0; j < n; j++) {                     /* the first factor */
        if (R->is_zero(R, AT(c, 0, j))) continue;
        memset(key, 0, sizeof(uint64_t) * (size_t)W);
        BS_SET(key, j);
        R->set(R, bs_upsert(&cur, key), AT(c, 0, j));
    }
    bool ok = true;
    for (int r = 1; r < n && ok; r++) {
        bs_init(&nxt, R, W, cur.n * 2);
        for (size_t s = 0; s < cur.cap && ok; s++) {
            if (!cur.used[s]) continue;
            const void* v = cur.vals + s * R->esz;
            if (R->is_zero(R, v)) continue;
            memcpy(key, cur.keys + s * (size_t)W, sizeof(uint64_t) * (size_t)W);
            for (int j = 0; j < n; j++) {
                if (BS_HAS(key, j)) continue;
                const void* a = AT(c, r, j);
                if (R->is_zero(R, a)) continue;
                if (!pc_tick(c)) { ok = false; break; }
                if (c->budget > 0 && (++c->work > c->budget || nxt.n > PERM_DP_MAX_LAYER)) {
                    c->over = true; ok = false; break;
                }
                BS_SET(key, j);
                void* slot = bs_upsert(&nxt, key);
                BS_CLR(key, j);
                R->mul(R, t, v, a);
                R->add(R, slot, slot, t);
            }
        }
        bs_free(&cur);
        cur = nxt;
    }
    if (ok) {
        for (int j = 0; j < W; j++) key[j] = 0;
        for (int j = 0; j < n; j++) BS_SET(key, j);
        void* full = bs_get(&cur, key);
        if (full) R->set(R, out, full);
        else { R->clear(R, out); R->init(R, out); }
    }
    bs_free(&cur);
    pr_free(R, t, 1);
    free(key);
    return ok;
}

/* ------------------------------------------------------------------ */
/*  Ryser and Glynn: blocked Gray-code walks                           */
/* ------------------------------------------------------------------ */
/* Both formulas are sums over a Gray-code sequence of 2^m states (Ryser: the
 * column sets, m = n; Glynn: the sign vectors delta_1..delta_{n-1}, m = n-1),
 * each term a product of n running sums that one step updates by one row or
 * column.  The range is cut into a FIXED number of power-of-two blocks; a block
 * starting at k builds its sums from gray(k) = k ^ (k >> 1) directly and walks
 * on.  Blocks run on worker threads (mp_parallel_for) and their partial sums
 * are added in block order, so the answer is the same bits whatever the
 * thread count -- the List / packed / NDArray / Compile surfaces stay
 * bit-identical on every machine.
 *
 * Ryser:  perm = Sum_{k} (-1)^(n-|g_k|) Prod_i Sum_{j in g_k} a_ij
 *         (k = 0 is the empty set, whose product is 0).
 * Glynn:  perm = 2^-(n-1) Sum_{k} (-1)^|g_k| Prod_j Sum_i delta_i a_ij,
 *         delta_0 = +1, delta_i = -1 iff bit i-1 of g_k is set. */

static int ctz64(uint64_t x) {
    int k = 0;
    while (!(x & 1u)) { x >>= 1; k++; }
    return k;
}

static int popcount64(uint64_t x) {
    int k = 0;
    while (x) { x &= x - 1; k++; }
    return k;
}

/* Blocks per walk: enough for MP_PAR_MAX threads with slack for load balance,
 * and a power of two dividing every walk long enough to be split. */
#define PERM_BLOCKS 64
#define PERM_SPLIT_MIN (UINT64_C(1) << 10)

typedef enum { GK_DBL, GK_CDBL, GK_MODP, GK_RING } GrayKind;

typedef struct {
    GrayKind kind;
    bool glynn;
    int n;
    const void* A;        /* n*n entries (double / int64 / ring elements) */
    const void* A2;       /* Glynn: 2*A, same layout */
    int64_t p;
    PRing* R;
    uint64_t total, blk;  /* walk length, block length */
    void* parts;          /* one partial per block */
    volatile int abort;
} GrayJob;

/* Product of v[0..n) as four interleaved chains: the multiplies of one chain
 * wait on each other (latency-bound), four chains keep the pipeline full.
 * Fixed association, so every caller gets the same bits. */
static inline double prod4_dbl(const double* v, int n) {
    double a = v[0], b = 1.0, c = 1.0, d = 1.0;
    int j = 1;
    for (; j + 3 < n; j += 4) { b *= v[j]; c *= v[j + 1]; d *= v[j + 2]; a *= v[j + 3]; }
    for (; j < n; j++) a *= v[j];
    return (a * b) * (c * d);
}

static inline int64_t prod4_modp(const int64_t* v, int n, int64_t p, double pinv) {
    int64_t a = v[0], b = 1, c = 1, d = 1;
    int j = 1;
    for (; j + 3 < n; j += 4) {
        b = mp_mulmod(b, v[j], p, pinv);     c = mp_mulmod(c, v[j + 1], p, pinv);
        d = mp_mulmod(d, v[j + 2], p, pinv); a = mp_mulmod(a, v[j + 3], p, pinv);
    }
    for (; j < n; j++) a = mp_mulmod(a, v[j], p, pinv);
    return mp_mulmod(mp_mulmod(a, b, p, pinv), mp_mulmod(c, d, p, pinv), p, pinv);
}

/* Running sums of the Gray state g, from scratch: Glynn's column sums
 * Sum_i delta_i a_ij or Ryser's row sums Sum_{j in g} a_ij.  `w` doubles per
 * entry (1 real, 2 complex, interleaved). */
static void dbl_sums_from_gray(const GrayJob* J, uint64_t g, double* v, int w) {
    int n = J->n;
    const double* A = J->A;
    if (J->glynn) {
        for (int j = 0; j < n * w; j++) v[j] = A[j];
        for (int i = 1; i < n; i++) {
            const double* row = A + (size_t)i * n * w;
            if ((g >> (i - 1)) & 1u) for (int j = 0; j < n * w; j++) v[j] -= row[j];
            else                     for (int j = 0; j < n * w; j++) v[j] += row[j];
        }
    } else {
        for (int i = 0; i < n * w; i++) v[i] = 0.0;
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                if ((g >> j) & 1u)
                    for (int c = 0; c < w; c++) v[i * w + c] += A[((size_t)i * n + j) * w + c];
    }
}

/* Neumaier's compensated sum: s + c carries the running total. */
static inline void neumaier(double* s, double* c, double x) {
    double t = *s + x;
    *c += fabs(*s) >= fabs(x) ? (*s - t) + x : (x - t) + *s;
    *s = t;
}

/* Every PERM_RESYNC steps the running sums are rebuilt from the Gray state:
 * incremental updates otherwise carry their rounding along the whole walk
 * (at n = 26 the drift cost three digits against a resynchronised walk). */
#define PERM_RESYNC UINT64_C(0x3ff)

/* ---- machine real ---- */
static double gray_block_dbl(GrayJob* J, uint64_t lo, uint64_t hi) {
    int n = J->n;
    const double* A = J->A;
    const double* A2 = J->A2;
    double s[64 + 1];
    double* v = n <= 64 ? s : malloc(sizeof(double) * (size_t)n);
    uint64_t g = lo ^ (lo >> 1);
    double tot = 0.0, comp = 0.0;
    dbl_sums_from_gray(J, g, v, 1);
    if (J->glynn) {
        int sgn = (popcount64(g) & 1) ? -1 : 1;
        for (uint64_t k = lo; k < hi; k++) {
            if (k > lo) {
                int r = ctz64(k) + 1;
                g ^= UINT64_C(1) << (r - 1);
                sgn = -sgn;
                if ((k & PERM_RESYNC) == 0) {
                    if ((k & PERM_POLL_MASK) == 0 && (J->abort || tc_deadline_passed())) { J->abort = 1; break; }
                    dbl_sums_from_gray(J, g, v, 1);
                } else {
                    const double* row = A2 + (size_t)r * n;
                    if ((g >> (r - 1)) & 1u) for (int j = 0; j < n; j++) v[j] -= row[j];
                    else                     for (int j = 0; j < n; j++) v[j] += row[j];
                }
            }
            double q = prod4_dbl(v, n);
            neumaier(&tot, &comp, sgn > 0 ? q : -q);
        }
    } else {
        for (uint64_t k = lo; k < hi; k++) {
            if (k > lo) {
                int j = ctz64(k);
                g ^= UINT64_C(1) << j;
                if ((k & PERM_RESYNC) == 0) {
                    if ((k & PERM_POLL_MASK) == 0 && (J->abort || tc_deadline_passed())) { J->abort = 1; break; }
                    dbl_sums_from_gray(J, g, v, 1);
                } else if ((g >> j) & 1u) for (int i = 0; i < n; i++) v[i] += A[(size_t)i * n + j];
                else                      for (int i = 0; i < n; i++) v[i] -= A[(size_t)i * n + j];
            }
            double q = prod4_dbl(v, n);
            neumaier(&tot, &comp, ((n - popcount64(g)) & 1) ? -q : q);
        }
    }
    if (v != s) free(v);
    return tot + comp;
}

/* ---- machine complex: interleaved (re, im) ---- */
static inline void prod_cdbl(const double* v, int n, double* pr, double* pi) {
    /* two interleaved chains for the pipeline */
    double ar = v[0], ai = v[1], br = 1.0, bi = 0.0;
    int j = 1;
    for (; j + 1 < n; j += 2) {
        double xr = v[2 * j], xi = v[2 * j + 1], yr = v[2 * j + 2], yi = v[2 * j + 3];
        double t = ar * xr - ai * xi; ai = ar * xi + ai * xr; ar = t;
        t = br * yr - bi * yi; bi = br * yi + bi * yr; br = t;
    }
    for (; j < n; j++) {
        double xr = v[2 * j], xi = v[2 * j + 1];
        double t = ar * xr - ai * xi; ai = ar * xi + ai * xr; ar = t;
    }
    *pr = ar * br - ai * bi;
    *pi = ar * bi + ai * br;
}

static void gray_block_cdbl(GrayJob* J, uint64_t lo, uint64_t hi, double* out) {
    int n = J->n;
    const double* A = J->A;
    const double* A2 = J->A2;
    double s[2 * 64 + 2];
    double* v = n <= 64 ? s : malloc(sizeof(double) * 2 * (size_t)n);
    uint64_t g = lo ^ (lo >> 1);
    double tr = 0.0, cr = 0.0, ti = 0.0, ci = 0.0;
    dbl_sums_from_gray(J, g, v, 2);
    int sgn = (popcount64(g) & 1) ? -1 : 1;
    for (uint64_t k = lo; k < hi; k++) {
        if (k > lo) {
            if (J->glynn) {
                int r = ctz64(k) + 1;
                g ^= UINT64_C(1) << (r - 1);
                sgn = -sgn;
                if ((k & PERM_RESYNC) == 0) {
                    if ((k & PERM_POLL_MASK) == 0 && (J->abort || tc_deadline_passed())) { J->abort = 1; break; }
                    dbl_sums_from_gray(J, g, v, 2);
                } else {
                    const double* row = A2 + (size_t)r * n * 2;
                    if ((g >> (r - 1)) & 1u) for (int j = 0; j < 2 * n; j++) v[j] -= row[j];
                    else                     for (int j = 0; j < 2 * n; j++) v[j] += row[j];
                }
            } else {
                int j = ctz64(k);
                g ^= UINT64_C(1) << j;
                if ((k & PERM_RESYNC) == 0) {
                    if ((k & PERM_POLL_MASK) == 0 && (J->abort || tc_deadline_passed())) { J->abort = 1; break; }
                    dbl_sums_from_gray(J, g, v, 2);
                } else {
                    bool add = (g >> j) & 1u;
                    for (int i = 0; i < n; i++) {
                        const double* a = A + ((size_t)i * n + j) * 2;
                        if (add) { v[2 * i] += a[0]; v[2 * i + 1] += a[1]; }
                        else     { v[2 * i] -= a[0]; v[2 * i + 1] -= a[1]; }
                    }
                }
            }
        }
        double qr, qi;
        prod_cdbl(v, n, &qr, &qi);
        int neg = J->glynn ? sgn < 0 : ((n - popcount64(g)) & 1);
        neumaier(&tr, &cr, neg ? -qr : qr);
        neumaier(&ti, &ci, neg ? -qi : qi);
    }
    if (v != s) free(v);
    out[0] = tr + cr;
    out[1] = ti + ci;
}

/* ---- Z/p, p < 2^31 ---- */
static int64_t gray_block_modp(GrayJob* J, uint64_t lo, uint64_t hi) {
    int n = J->n;
    int64_t p = J->p;
    double pinv = 1.0 / (double)p;
    const int64_t* A = J->A;
    const int64_t* A2 = J->A2;
    int64_t s[64 + 1];
    int64_t* v = n <= 64 ? s : malloc(sizeof(int64_t) * (size_t)n);
    uint64_t g = lo ^ (lo >> 1);
    int64_t tot = 0;
    if (J->glynn) {
        for (int j = 0; j < n; j++) {
            int64_t c = A[j];
            for (int i = 1; i < n; i++) {
                int64_t a = A[(size_t)i * n + j];
                c += ((g >> (i - 1)) & 1u) ? p - a : a;
                if (c >= p) c -= p;
            }
            v[j] = c;
        }
        int sgn = (popcount64(g) & 1) ? -1 : 1;
        for (uint64_t k = lo; k < hi; k++) {
            if (k > lo) {
                if ((k & PERM_POLL_MASK) == 0 && (J->abort || tc_deadline_passed())) { J->abort = 1; break; }
                int r = ctz64(k) + 1;
                const int64_t* row = A2 + (size_t)r * n;
                if ((g >> (r - 1)) & 1u) for (int j = 0; j < n; j++) { int64_t t = v[j] + row[j]; v[j] = t >= p ? t - p : t; }
                else                     for (int j = 0; j < n; j++) { int64_t t = v[j] - row[j]; v[j] = t < 0 ? t + p : t; }
                g ^= UINT64_C(1) << (r - 1);
                sgn = -sgn;
            }
            int64_t q = prod4_modp(v, n, p, pinv);
            if (sgn > 0) { tot += q; if (tot >= p) tot -= p; }
            else         { tot -= q; if (tot < 0) tot += p; }
        }
    } else {
        for (int i = 0; i < n; i++) {
            int64_t c = 0;
            for (int j = 0; j < n; j++) if ((g >> j) & 1u) { c += A[(size_t)i * n + j]; if (c >= p) c -= p; }
            v[i] = c;
        }
        for (uint64_t k = lo; k < hi; k++) {
            if (k > lo) {
                if ((k & PERM_POLL_MASK) == 0 && (J->abort || tc_deadline_passed())) { J->abort = 1; break; }
                int j = ctz64(k);
                if ((g >> j) & 1u) for (int i = 0; i < n; i++) { int64_t t = v[i] - A[(size_t)i * n + j]; v[i] = t < 0 ? t + p : t; }
                else               for (int i = 0; i < n; i++) { int64_t t = v[i] + A[(size_t)i * n + j]; v[i] = t >= p ? t - p : t; }
                g ^= UINT64_C(1) << j;
            }
            int64_t q = prod4_modp(v, n, p, pinv);
            if ((n - popcount64(g)) & 1) { tot -= q; if (tot < 0) tot += p; }
            else                         { tot += q; if (tot >= p) tot -= p; }
        }
    }
    if (v != s) free(v);
    return tot;
}

/* ---- any ring (machine complex, MPFR, number field, Expr) ---- */
static void gray_block_ring(GrayJob* J, PRing* R, uint64_t lo, uint64_t hi, void* out) {
    int n = J->n;
    const void* A = J->A;
    const void* A2 = J->A2;
    void* v = pr_alloc(R, (size_t)n);
    void* q = pr_alloc(R, 1);
    uint64_t g = lo ^ (lo >> 1);
#define RA(i, j) EL(R, A, (size_t)(i) * (size_t)n + (size_t)(j))
#define RA2(i, j) EL(R, A2, (size_t)(i) * (size_t)n + (size_t)(j))
    if (J->glynn) {
        for (int j = 0; j < n; j++) {
            void* c = EL(R, v, j);
            R->set(R, c, RA(0, j));
            for (int i = 1; i < n; i++) {
                if ((g >> (i - 1)) & 1u) R->sub(R, c, c, RA(i, j));
                else                     R->add(R, c, c, RA(i, j));
            }
        }
        int sgn = (popcount64(g) & 1) ? -1 : 1;
        for (uint64_t k = lo; k < hi; k++) {
            if (k > lo) {
                if ((k & PERM_POLL_MASK) == 0 && (J->abort || tc_deadline_passed())) { J->abort = 1; break; }
                int r = ctz64(k) + 1;
                bool neg = (g >> (r - 1)) & 1u;      /* delta_r is -1: flips to +1 */
                for (int j = 0; j < n; j++) {
                    void* c = EL(R, v, j);
                    if (neg) R->add(R, c, c, RA2(r, j));
                    else     R->sub(R, c, c, RA2(r, j));
                }
                g ^= UINT64_C(1) << (r - 1);
                sgn = -sgn;
            }
            R->set(R, q, v);
            for (int j = 1; j < n && !R->is_zero(R, q); j++) R->mul(R, q, q, EL(R, v, j));
            if (sgn > 0) R->add(R, out, out, q);
            else         R->sub(R, out, out, q);
        }
    } else {
        for (int k = 0; k < n; k++) R->clear(R, EL(R, v, k)), R->init(R, EL(R, v, k));
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                if ((g >> j) & 1u) R->add(R, EL(R, v, i), EL(R, v, i), RA(i, j));
        for (uint64_t k = lo; k < hi; k++) {
            if (k > lo) {
                if ((k & PERM_POLL_MASK) == 0 && (J->abort || tc_deadline_passed())) { J->abort = 1; break; }
                int j = ctz64(k);
                bool removed = (g >> j) & 1u;
                for (int i = 0; i < n; i++) {
                    void* c = EL(R, v, i);
                    if (removed) R->sub(R, c, c, RA(i, j));
                    else         R->add(R, c, c, RA(i, j));
                }
                g ^= UINT64_C(1) << j;
            }
            R->set(R, q, v);
            for (int i = 1; i < n && !R->is_zero(R, q); i++) R->mul(R, q, q, EL(R, v, i));
            if ((n - popcount64(g)) & 1) R->sub(R, out, out, q);
            else                         R->add(R, out, out, q);
        }
    }
#undef RA
#undef RA2
    pr_free(R, v, (size_t)n);
    pr_free(R, q, 1);
}

/* A worker's private copy of the ring: the MPFR rings carry scratch. */
static void ring_worker_open(const PRing* src, PRing* dst) {
    *dst = *src;
#ifdef USE_MPFR
    if (src->bits) { mpfr_init2(dst->t1, src->bits); mpfr_init2(dst->t2, src->bits); mpfr_init2(dst->t3, src->bits); }
#endif
}
static void ring_worker_close(PRing* R) {
#ifdef USE_MPFR
    if (R->bits) { mpfr_clear(R->t1); mpfr_clear(R->t2); mpfr_clear(R->t3); }
#else
    (void)R;
#endif
}

static void gray_range(void* ctx, int64_t lo, int64_t hi, int chunk) {
    GrayJob* J = ctx;
    (void)chunk;
    PRing local;
    if (J->kind == GK_RING) ring_worker_open(J->R, &local);
    for (int64_t b = lo; b < hi && !J->abort; b++) {
        uint64_t klo = (uint64_t)b * J->blk, khi = klo + J->blk;
        if (J->kind == GK_DBL) ((double*)J->parts)[b] = gray_block_dbl(J, klo, khi);
        else if (J->kind == GK_CDBL) gray_block_cdbl(J, klo, khi, (double*)J->parts + 2 * b);
        else if (J->kind == GK_MODP) ((int64_t*)J->parts)[b] = gray_block_modp(J, klo, khi);
        else gray_block_ring(J, &local, klo, khi, EL(J->R, J->parts, b));
    }
    if (J->kind == GK_RING) ring_worker_close(&local);
}

/* Run the walk: split, run, add the partials in block order.  `par` is false
 * for a ring that must stay on the calling thread (Expr, number field).
 * `opcost` is one step's cost in limb-products per product term. */
static bool gray_run(GrayJob* J, bool par, double opcost) {
    uint64_t nblk = (J->total >= PERM_SPLIT_MIN) ? PERM_BLOCKS : 1;
    J->blk = J->total / nblk;
    J->abort = 0;
    if (par && nblk > 1)
        mp_parallel_for(gray_range, J, (int64_t)nblk, (double)J->total * (double)J->n * opcost);
    else
        gray_range(J, 0, (int64_t)nblk, 0);
    return !J->abort;
}

static uint64_t gray_total(bool glynn, int n) {
    return UINT64_C(1) << (glynn ? n - 1 : n);
}

/* Machine Glynn / Ryser; A interleaved (re, im) when cplx; out[0..w). */
static bool dbl_gray(const double* A, int n, bool cplx, bool glynn, double* out) {
    int w = cplx ? 2 : 1;
    size_t nn = (size_t)n * (size_t)n * (size_t)w;
    double* A2 = NULL;
    if (glynn) { A2 = malloc(sizeof(double) * nn); for (size_t k = 0; k < nn; k++) A2[k] = 2.0 * A[k]; }
    GrayJob J; memset(&J, 0, sizeof J);
    J.kind = cplx ? GK_CDBL : GK_DBL; J.glynn = glynn; J.n = n; J.A = A; J.A2 = A2;
    J.total = gray_total(glynn, n);
    J.parts = calloc((size_t)PERM_BLOCKS * (size_t)w, sizeof(double));
    abort_protect_push();
    bool ok = gray_run(&J, true, cplx ? 4.0 : 1.0);
    abort_protect_pop();
    if (ok) {
        for (int c = 0; c < w; c++) {
            double t = 0.0, e = 0.0;
            for (int b = 0; b < PERM_BLOCKS; b++) neumaier(&t, &e, ((double*)J.parts)[b * w + c]);
            t += e;
            out[c] = glynn && n > 1 ? ldexp(t, -(n - 1)) : t;
        }
    }
    free(J.parts); free(A2);
    return ok;
}

/* Z/p Glynn (p odd) / Ryser. */
static bool modp_gray(const int64_t* A, int n, int64_t p, bool glynn, int64_t* out) {
    size_t nn = (size_t)n * (size_t)n;
    int64_t* A2 = NULL;
    if (glynn) { A2 = malloc(sizeof(int64_t) * nn); for (size_t k = 0; k < nn; k++) { int64_t t = 2 * A[k]; A2[k] = t >= p ? t - p : t; } }
    GrayJob J; memset(&J, 0, sizeof J);
    J.kind = GK_MODP; J.glynn = glynn; J.n = n; J.A = A; J.A2 = A2; J.p = p;
    J.total = gray_total(glynn, n);
    J.parts = calloc(PERM_BLOCKS, sizeof(int64_t));
    abort_protect_push();
    bool ok = gray_run(&J, true, 2.0);
    abort_protect_pop();
    if (ok) {
        int64_t t = 0;
        double pinv = 1.0 / (double)p;
        for (int b = 0; b < PERM_BLOCKS; b++) { t += ((int64_t*)J.parts)[b]; if (t >= p) t -= p; }
        if (glynn && n > 1) {
            int64_t inv2 = (p + 1) / 2, f = 1;
            for (int i = 0; i < n - 1; i++) f = mp_mulmod(f, inv2, p, pinv);
            t = mp_mulmod(t, f, p, pinv);
        }
        *out = t;
    }
    free(J.parts); free(A2);
    return ok;
}

/* Any ring.  Threads only for rings with no shared mutable state. */
static bool ring_gray(PCtx* c, bool glynn, void* out) {
    PRing* R = c->R;
    int n = c->n;
    size_t nn = (size_t)n * (size_t)n;
    void* A2 = NULL;
    if (glynn) {
        A2 = pr_alloc(R, nn);
        for (size_t k = 0; k < nn; k++) R->add(R, EL(R, A2, k), EL(R, c->A, k), EL(R, c->A, k));
    }
    GrayJob J; memset(&J, 0, sizeof J);
    J.kind = GK_RING; J.glynn = glynn; J.n = n; J.A = c->A; J.A2 = A2; J.R = R;
    J.total = gray_total(glynn, n);
    J.parts = pr_alloc(R, PERM_BLOCKS);
    bool par = R->par_ok;
    double opcost = 4.0;
#ifdef USE_MPFR
    /* an MPFR operation costs ~50-100 limb products of call, allocation-free
     * rounding and normalisation overhead before its quadratic part */
    if (R->bits) opcost = 64.0 * (1.0 + ((double)R->bits / 64.0) * ((double)R->bits / 64.0));
#endif
    bool ok = gray_run(&J, par, opcost);
    if (ok) {
        R->set(R, out, J.parts);
        for (int b = 1; b < PERM_BLOCKS; b++) R->add(R, out, out, EL(R, J.parts, b));
        if (glynn && n > 1) R->div2k(R, out, n - 1);
    }
    pr_free(R, J.parts, PERM_BLOCKS);
    if (A2) pr_free(R, A2, nn);
    c->aborted = c->aborted || !ok;
    return ok;
}

static bool perm_ryser(PCtx* c, void* out) { return ring_gray(c, false, out); }
static bool perm_glynn(PCtx* c, void* out) { return ring_gray(c, true, out); }

/* ------------------------------------------------------------------ */
/*  Structure: zero pattern, row order, the Automatic choice           */
/* ------------------------------------------------------------------ */

/* From the nonzero pattern nz (n*n, row-major): false when a row or a column
 * is entirely zero (the permanent is 0).  Otherwise fills order[] with a row
 * order for the column-set methods and *nnz_out with the nonzero count.
 *
 * The permanent is invariant under row permutations, and the number of column
 * sets the memo/DP methods reach depends heavily on the order: after rows
 * r_1..r_k, a set can differ only in the columns those rows touch.  Greedy:
 * take next the row bringing the fewest columns not yet touched (ties: fewest
 * nonzeros, then index).  A banded matrix stays in band order -- each row
 * brings one new column, so the sets stay O(bandwidth) wide -- where a sort by
 * nonzero count moved the short edge rows to the front and kept both ends of
 * the band open for the whole sweep.  O(n^3), against an exponential method. */
static bool perm_structure(const unsigned char* nz, int n, int* order, size_t* nnz_out) {
    int* cnt = malloc(sizeof(int) * (size_t)n);
    unsigned char* colhit = calloc((size_t)n, 1);
    unsigned char* used = calloc((size_t)n, 1);
    unsigned char* touched = calloc((size_t)n, 1);
    size_t nnz = 0;
    bool ok = true;
    for (int i = 0; i < n; i++) {
        cnt[i] = 0;
        for (int j = 0; j < n; j++)
            if (nz[(size_t)i * n + j]) { cnt[i]++; colhit[j] = 1; }
        if (cnt[i] == 0) ok = false;
        nnz += (size_t)cnt[i];
    }
    for (int j = 0; j < n; j++) if (!colhit[j]) ok = false;
    for (int k = 0; k < n; k++) {
        int best = -1, best_new = 0;
        for (int i = 0; i < n; i++) {
            if (used[i]) continue;
            int fresh = 0;
            for (int j = 0; j < n; j++) if (nz[(size_t)i * n + j] && !touched[j]) fresh++;
            if (best < 0 || fresh < best_new || (fresh == best_new && cnt[i] < cnt[best])) {
                best = i; best_new = fresh;
            }
        }
        order[k] = best;
        used[best] = 1;
        for (int j = 0; j < n; j++) if (nz[(size_t)best * n + j]) touched[j] = 1;
    }
    free(cnt); free(colhit); free(used); free(touched);
    *nnz_out = nnz;
    return ok;
}

/* The Automatic cascade (see the header comment).
 *
 * A dense pattern (half or more of the entries nonzero) reaches ~C(n, n/2)
 * column sets in its middle layer: Glynn (Ryser modulo an even number).  Any
 * other pattern first runs the layered DP SPECULATIVELY, under a transition
 * budget: if it finishes, that is the answer at no extra cost; if not, the
 * Gray walk runs and at most the budget was spent.  A DP transition (a hash
 * insert and a multiply-add, one thread) costs ~512 threaded Gray operations,
 * hence budget = Gray steps / 512, with a floor of 2^16 transitions (~3 ms)
 * because at small n the walk is far from its threaded speed (rand3-020: the
 * walk 9 ms, the DP 0.8 ms).  An a-priori estimate (min(C(n, r), prod nnz))
 * was loose by orders of magnitude (pentadiagonal 30 x 30: 52.9 s on Glynn
 * against 2.5 ms); a separate probe of the zero pattern cost a third of the DP
 * it was predicting. */
static PermPlan perm_plan(PermMethod m, int n, const unsigned char* nz, bool symbolic,
                          bool even_modulus) {
    PermPlan p = { m, PM_GLYNN, 0.0 };
    PermMethod gray = even_modulus ? PM_RYSER : PM_GLYNN;
    if (m == PM_AUTO) {
        if (n <= 3 || symbolic) p.m = PM_MEMO;
        else if (n > PERM_GRAY_MAX) p.m = PM_MIXED;
        else {
            size_t cnt = 0;
            for (size_t k = 0; k < (size_t)n * (size_t)n; k++) cnt += nz[k] ? 1u : 0u;
            if (2 * cnt >= (size_t)n * (size_t)n) p.m = gray;
            else {
                double steps = (double)n * ldexp(1.0, even_modulus ? n : n - 1);
                p.m = PM_TRY;
                p.fallback = gray;
                p.budget = steps / 512.0 < 65536.0 ? 65536.0 : steps / 512.0;
            }
        }
    }
    if (p.m == PM_GLYNN && even_modulus) p.m = PM_RYSER;     /* 2 is not invertible */
    if ((p.m == PM_GLYNN || p.m == PM_RYSER) && n > PERM_GRAY_MAX) p.m = PM_MIXED;
    return p;
}

/* Every kernel except the Expr ring's runs no evaluator code and polls the
 * deadline itself, so it runs abort-protected (abort_protect_push): the
 * TimeConstrained backstop cannot unwind through it and leak its buffers --
 * a 30 x 30 symbolic permanent's FLINT products leaked 388 MB per timeout. */
/* PM_TRY's DP: false with *over set when it ran over its budget (nothing to
 * clean up: the caller runs plan.fallback); false without it on a deadline. */
static bool perm_try_dp(PRing* R, int n, const void* A, double budget, void* out, bool* over) {
    PCtx c = { R, n, A, 0, false, budget, 0.0, false };
    abort_protect_push();
    bool ok = perm_mixed(&c, out);
    abort_protect_pop();
    *over = c.over;
    return ok;
}

static bool perm_run(PRing* R, int n, const void* A, PermMethod m, void* out) {
    PCtx c = { R, n, A, 0, false, 0.0, 0.0, false };
    bool protect = R->init != ex_init;
    if (protect) abort_protect_push();
    bool ok;
    switch (m) {
        case PM_MIXED: ok = perm_mixed(&c, out); break;
        case PM_RYSER: ok = perm_ryser(&c, out); break;
        case PM_GLYNN: ok = perm_glynn(&c, out); break;
        default:       ok = perm_memo(&c, out); break;
    }
    if (protect) abort_protect_pop();
    return ok;
}

/* ------------------------------------------------------------------ */
/*  Machine family                                                     */
/* ------------------------------------------------------------------ */

#ifdef USE_MPFR
/* The machine matrix recomputed as 53-bit MPFR: an answer outside the normal
 * double range is an MPFR number, never inf or a subnormal (SPEC numeric
 * tower policy). */
static Expr* perm_machine_as_mpfr(const double* A, int n, bool cplx, PermMethod m) {
    PRing R;
    ring_mpfr(&R, 53 + 2 * n + 16, cplx);
    void* M = pr_alloc(&R, (size_t)n * (size_t)n);
    for (size_t k = 0; k < (size_t)n * (size_t)n; k++) {
        if (cplx) {
            PCplx* z = EL(&R, M, k);
            mpfr_set_d(z->re, A[2 * k], MPFR_RNDN);
            mpfr_set_d(z->im, A[2 * k + 1], MPFR_RNDN);
        } else mpfr_set_d((mpfr_ptr)EL(&R, M, k), A[k], MPFR_RNDN);
    }
    void* out = pr_alloc(&R, 1);
    Expr* res = NULL;
    if (perm_run(&R, n, M, m, out)) {
        mpfr_t re, im;
        mpfr_init2(re, 53); mpfr_init2(im, 53);
        if (cplx) {
            PCplx* z = out;
            mpfr_set(re, z->re, MPFR_RNDN); mpfr_set(im, z->im, MPFR_RNDN);
        } else {
            mpfr_set(re, (mpfr_ptr)out, MPFR_RNDN); mpfr_set_zero(im, 1);
        }
        res = numeric_mpfr_make_complex(re, im);
        mpfr_clear(re); mpfr_clear(im);
    }
    pr_free(&R, out, 1);
    pr_free(&R, M, (size_t)n * (size_t)n);
    ring_mpfr_done(&R);
    return res;
}
#endif

static bool dbl_representable(double x) {
    return isfinite(x) && (x == 0.0 || fabs(x) >= DBL_MIN);
}

/* The permanent of an n x n machine matrix A (row-major; interleaved re/im
 * when cplx).  This one function is the List, packed, NDArray and Compile[]
 * surface.  NULL only on a deadline. */
static Expr* perm_machine(const double* A, int n, bool cplx, PermMethod method) {
    size_t nn = (size_t)n * (size_t)n;
    unsigned char* nz = malloc(nn);
    for (size_t k = 0; k < nn; k++)
        nz[k] = cplx ? (A[2 * k] != 0.0 || A[2 * k + 1] != 0.0) : (A[k] != 0.0);
    int* order = malloc(sizeof(int) * (size_t)n);
    size_t nnz;
    if (!perm_structure(nz, n, order, &nnz)) {
        free(nz); free(order);
        return expr_new_real(0.0);
    }
    PermPlan plan = perm_plan(method, n, nz, false, false);
    PermMethod m = plan.m;
    size_t es = cplx ? 2 : 1;
    double* P = malloc(sizeof(double) * nn * es);           /* rows reordered */
    for (int i = 0; i < n; i++)
        memcpy(P + (size_t)i * n * es, A + (size_t)order[i] * n * es, sizeof(double) * (size_t)n * es);
    free(nz); free(order);

    double re = 0.0, im = 0.0;
    bool ok = false;
    PRing R;
    if (cplx) ring_machine_complex(&R); else ring_machine_real(&R);
    if (m == PM_TRY) {
        double z[2] = { 0.0, 0.0 };
        bool over = false;
        ok = perm_try_dp(&R, n, P, plan.budget, z, &over);
        if (ok) { re = z[0]; im = cplx ? z[1] : 0.0; m = PM_MIXED; }
        else if (over) m = plan.fallback;
        else m = PM_AUTO;                          /* a deadline */
    }
    if (m == PM_GLYNN || m == PM_RYSER) {
        double z[2] = { 0.0, 0.0 };
        ok = dbl_gray(P, n, cplx, m == PM_GLYNN, z);
        re = z[0]; im = cplx ? z[1] : 0.0;
    }
    else if (m == PM_MEMO || (m == PM_MIXED && !ok)) {
        double z[2] = { 0.0, 0.0 };
        ok = perm_run(&R, n, P, m, z);
        re = z[0]; im = cplx ? z[1] : 0.0;
    }
    Expr* res = NULL;
    if (ok) {
        if (dbl_representable(re) && dbl_representable(im))
            res = cplx ? (im == 0.0 ? expr_new_real(re) : na_scalar(re, im)) : expr_new_real(re);
#ifdef USE_MPFR
        else res = perm_machine_as_mpfr(P, n, cplx, m);
#else
        else res = cplx ? na_scalar(re, im) : expr_new_real(re);
#endif
    }
    free(P);
    return res;
}

/* ------------------------------------------------------------------ */
/*  Entry classification                                               */
/* ------------------------------------------------------------------ */

static bool is_exact_rational(const Expr* e) {
    return e->type == EXPR_INTEGER || e->type == EXPR_BIGINT ||
           (head_is(e, SYM_Rational) && e->data.function.arg_count == 2);
}

static bool is_number_leaf(const Expr* e) {
    if (is_exact_rational(e) || e->type == EXPR_REAL) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    if (head_is(e, SYM_Complex) && e->data.function.arg_count == 2)
        return is_number_leaf(e->data.function.args[0]) && is_number_leaf(e->data.function.args[1]);
    return false;
}

static bool is_exact_zero(const Expr* e) {
    return e->type == EXPR_INTEGER && e->data.integer == 0;
}

/* Numerator/denominator of an exact rational entry. */
static void rat_parts(const Expr* e, mpz_t num, mpz_t den) {
    if (e->type == EXPR_FUNCTION) {          /* Rational[a, b] */
        expr_set_mpz(e->data.function.args[0], num);   /* num, den already initialised */
        expr_set_mpz(e->data.function.args[1], den);
    } else {
        expr_set_mpz(e, num);
        mpz_set_ui(den, 1);
    }
}

static Expr* mpz_to_expr(const mpz_t z) {
    return expr_bigint_normalize(expr_new_bigint_from_mpz(z));
}

/* num / den, evaluated; consumes both. */
static Expr* perm_div(Expr* num, Expr* den) {
    Expr* pw[2] = { den, expr_new_integer(-1) };
    Expr* t[2] = { num, expr_new_function(expr_new_symbol(SYM_Power), pw, 2) };
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), t, 2));
}

/* ------------------------------------------------------------------ */
/*  Exact family: Z/p kernels and multi-modular CRT                    */
/* ------------------------------------------------------------------ */

/* z mod p in [0, p), for any int64 p > 0 (mpz_fdiv_ui takes an unsigned
 * long, which is 32 bits on LLP64 Windows). */
static int64_t mpz_mod_i64(mpz_srcptr z, int64_t p) {
    if (p <= INT64_C(0xffffffff)) return (int64_t)mpz_fdiv_ui(z, (unsigned long)p);
    mpz_t pz, r;
    mpz_init(r);
    mth_mpz_init_set_i64(pz, p);
    mpz_fdiv_r(r, z, pz);
    int64_t v = 0;
    expr_mpz_get_int64(r, &v);
    mpz_clear(r); mpz_clear(pz);
    return v;
}

/* z := z * c for an int64 c >= 0. */
static void mpz_mul_i64(mpz_ptr z, mpz_srcptr a, int64_t c) {
    mpz_t cz;
    mth_mpz_init_set_i64(cz, c);
    mpz_mul(z, a, cz);
    mpz_clear(cz);
}

static bool perm_modp_run(const int64_t* A, int n, int64_t p, PermPlan plan, int64_t* out) {
    PermMethod m = plan.m;
    PRing R;
    ring_modp(&R, p);
    int64_t r = 0;
    if (m == PM_TRY) {
        bool over = false;
        if (perm_try_dp(&R, n, A, plan.budget, &r, &over)) { *out = r; return true; }
        if (!over) return false;                   /* a deadline */
        m = plan.fallback;
    }
    if (m == PM_GLYNN || m == PM_RYSER) return modp_gray(A, n, p, m == PM_GLYNN, out);
    bool ok = perm_run(&R, n, A, m, &r);
    *out = r;
    return ok;
}

/* Primality of a word-sized odd q (GMP's test: q is far beyond trial division). */
static bool is_prime_word(uint64_t q) {
    mpz_t z;
    mpz_init(z);
    mpz_import(z, 1, 1, sizeof(uint64_t), 0, 0, &q);
    bool r = mpz_probab_prime_p(z, 30) > 0;
    mpz_clear(z);
    return r;
}

/* perm of the integer matrix Z (rows already ordered) by CRT over odd primes
 * just below 2^50 (mp_mulmod's range).  Result in `res`.  False on a deadline. */
static bool perm_integer_crt(mpz_t* Z, int n, PermMethod m, mpz_t res) {
    size_t nn = (size_t)n * (size_t)n;
    /* |perm| <= Prod_i Sum_j |z_ij| =: B; the residues determine perm once the
     * modulus product exceeds 2B. */
    mpz_t B, rowsum, M, x, t;
    mpz_inits(B, rowsum, M, x, t, NULL);
    mpz_set_ui(B, 1);
    for (int i = 0; i < n; i++) {
        mpz_set_ui(rowsum, 0);
        for (int j = 0; j < n; j++) {
            mpz_abs(t, Z[(size_t)i * n + j]);
            mpz_add(rowsum, rowsum, t);
        }
        mpz_mul(B, B, rowsum);
    }
    mpz_mul_2exp(B, B, 1);
    mpz_set_ui(M, 1);
    mpz_set_ui(x, 0);
    int64_t* A = malloc(sizeof(int64_t) * nn);
    uint64_t q = ((uint64_t)PERM_MODP_MAX) - 1;
    bool ok = true;
    while (mpz_cmp(M, B) <= 0) {
        while (!is_prime_word(q)) q -= 2;
        int64_t p = (int64_t)q;
        q -= 2;
        for (size_t k = 0; k < nn; k++) A[k] = mpz_mod_i64(Z[k], p);
        int64_t r;
        PermPlan one = { m, m, 0.0 };
        if (!perm_modp_run(A, n, p, one, &r)) { ok = false; break; }
        /* x := x + M * ((r - x) M^-1 mod p) */
        int64_t xm = mpz_mod_i64(x, p);
        int64_t mm = mpz_mod_i64(M, p);
        int64_t h = mp_mulmod(mp_norm(r - xm, p), mp_inv(mm, p), p, 1.0 / (double)p);
        mpz_mul_i64(t, M, h);
        mpz_add(x, x, t);
        mpz_mul_i64(M, M, p);
    }
    if (ok) {
        mpz_fdiv_q_2exp(t, M, 1);           /* symmetric residue */
        if (mpz_cmp(x, t) > 0) mpz_sub(x, x, M);
        mpz_set(res, x);
    }
    free(A);
    mpz_clears(B, rowsum, M, x, t, NULL);
    return ok;
}

/* Exact rational matrix (flat entries, rows in `order`): rows scaled to
 * integers, CRT, divided back.  NULL on a deadline. */
static Expr* perm_exact(Expr** flat, const int* order, int n, PermPlan plan) {
    PermMethod m = plan.m;
    size_t nn = (size_t)n * (size_t)n;
    mpz_t* Z = malloc(sizeof(mpz_t) * nn);
    mpz_t num, den, L, D, res;
    mpz_inits(num, den, L, D, res, NULL);
    for (size_t k = 0; k < nn; k++) mpz_init(Z[k]);
    mpz_set_ui(D, 1);
    for (int i = 0; i < n; i++) {
        Expr** row = flat + (size_t)order[i] * n;
        mpz_set_ui(L, 1);
        for (int j = 0; j < n; j++) { rat_parts(row[j], num, den); mpz_lcm(L, L, den); }
        for (int j = 0; j < n; j++) {
            rat_parts(row[j], num, den);
            mpz_divexact(den, L, den);
            mpz_mul(Z[(size_t)i * n + j], num, den);
        }
        mpz_mul(D, D, L);
    }
    Expr* out = NULL;
    /* The memo methods visit each reachable column set once, so one pass over
     * Z beats a pass per prime; the Gray-code methods do 2^n word products
     * per prime and win modularly. */
    bool ok = false, done = false;
    if (m == PM_TRY) {
        PRing R;
        ring_mpz(&R);
        bool over = false;
        ok = perm_try_dp(&R, n, Z, plan.budget, res, &over);
        done = ok || !over;                        /* answered, or a deadline */
        m = plan.fallback;
    }
    if (!done) {
        if (m == PM_MEMO || m == PM_MIXED) {
            PRing R;
            ring_mpz(&R);
            ok = perm_run(&R, n, Z, m, res);
        } else ok = perm_integer_crt(Z, n, m, res);
    }
    if (ok) {
        if (mpz_cmp_ui(D, 1) == 0) out = mpz_to_expr(res);
        else out = perm_div(mpz_to_expr(res), mpz_to_expr(D));
    }
    for (size_t k = 0; k < nn; k++) mpz_clear(Z[k]);
    free(Z);
    mpz_clears(num, den, L, D, res, NULL);
    return out;
}

/* Entry as a residue mod p; false when it is not reducible (a symbol, or a
 * denominator sharing a factor with p). */
static bool modp_entry(const Expr* e, int64_t p, int64_t* out) {
    if (!is_exact_rational(e)) return false;
    mpz_t num, den;
    mpz_inits(num, den, NULL);
    rat_parts(e, num, den);
    int64_t a = mpz_mod_i64(num, p);
    int64_t b = mpz_mod_i64(den, p);
    mpz_clears(num, den, NULL);
    int64_t bi = mp_inv(b, p);
    if (bi < 0) return false;
    *out = mp_mulmod(a, bi, p, 1.0 / (double)p);
    return true;
}

/* ------------------------------------------------------------------ */
/*  Symbolic family                                                    */
/* ------------------------------------------------------------------ */

static bool perm_contains_plus(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return false;
    if (head_is(e, SYM_Plus)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (perm_contains_plus(e->data.function.args[i])) return true;
    return false;
}

/* A negative power of a sum: Expand would distribute every numerator over it
 * (the same guard Det uses). */
static bool perm_has_sum_denominator(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return false;
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2) {
        const Expr* x = e->data.function.args[1];
        bool neg = (x->type == EXPR_INTEGER && x->data.integer < 0) ||
                   (x->type == EXPR_BIGINT && mpz_sgn(x->data.bigint) < 0) ||
                   (head_is(x, SYM_Rational) && x->data.function.args[0]->type == EXPR_INTEGER &&
                    x->data.function.args[0]->data.integer < 0);
        if (neg && perm_contains_plus(e->data.function.args[0])) return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (perm_has_sum_denominator(e->data.function.args[i])) return true;
    return false;
}

#ifdef USE_FLINT
typedef struct { int n; PermMethod m; } NfJob;
static bool perm_run(PRing* R, int n, const void* A, PermMethod m, void* out);
static int perm_nf_kernel(void* ctx, const void* nf, void* M, void* out) {
    NfJob* j = ctx;
    PRing R;
    ring_nf(&R, nf);
    return perm_run(&R, j->n, M, j->m, out) ? 1 : 0;
}
#endif

#ifdef USE_FLINT
/* ---- symbolic entries as polynomials over Q in their atoms ----
 *
 * An atom is any subexpression that is not a rational number, a Plus, a
 * Times, or a Power with a positive integer exponent: a symbol, Subscript[a,
 * 1, 2], Sin[x], Sqrt[y], ...  The permanent is then a polynomial identity in
 * the atoms, computed in FLINT's fmpq_mpoly instead of through the evaluator
 * (the evaluator remains the arbiter of any relation among atoms: the result
 * is rendered back and evaluated once, so Sqrt[y]^2 still becomes y).
 * Declines (0) on an inexact or complex number, which the Expr ring keeps. */

typedef struct {
    Expr** atom;
    uint64_t* hash;
    size_t n, cap;
} AtomTab;

static slong atom_find(AtomTab* T, const Expr* e, bool add) {
    uint64_t h = (uint64_t)expr_hash((Expr*)e);
    for (size_t i = 0; i < T->n; i++)
        if (T->hash[i] == h && expr_eq(T->atom[i], e)) return (slong)i;
    if (!add) return -1;
    if (T->n == T->cap) {
        T->cap = T->cap ? 2 * T->cap : 16;
        T->atom = realloc(T->atom, sizeof(Expr*) * T->cap);
        T->hash = realloc(T->hash, sizeof(uint64_t) * T->cap);
    }
    T->atom[T->n] = (Expr*)e;            /* borrowed from the matrix */
    T->hash[T->n] = h;
    return (slong)T->n++;
}

static bool mq_is_posint_power(const Expr* e) {
    if (!head_is(e, SYM_Power) || e->data.function.arg_count != 2) return false;
    const Expr* k = e->data.function.args[1];
    return k->type == EXPR_INTEGER && k->data.integer > 0;
}

/* Pass 1: collect the atoms; false on a number Q cannot hold. */
static bool mq_collect(const Expr* e, AtomTab* T) {
    if (is_exact_rational(e)) return true;
    if (is_number_leaf(e)) return false;                  /* Real, MPFR, Complex */
    if (head_is(e, SYM_Plus) || head_is(e, SYM_Times)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!mq_collect(e->data.function.args[i], T)) return false;
        return true;
    }
    if (mq_is_posint_power(e)) return mq_collect(e->data.function.args[0], T);
    atom_find(T, e, true);
    return true;
}

/* Pass 2: the polynomial of e. */
static bool mq_from_expr(const Expr* e, fmpq_mpoly_t out, AtomTab* T, const fmpq_mpoly_ctx_struct* ctx) {
    if (is_exact_rational(e)) {
        mpz_t a, b; mpz_inits(a, b, NULL);
        rat_parts(e, a, b);
        fmpq_t q; fmpq_init(q);
        fmpz_set_mpz(fmpq_numref(q), a); fmpz_set_mpz(fmpq_denref(q), b);
        fmpq_canonicalise(q);
        fmpq_mpoly_set_fmpq(out, q, ctx);
        fmpq_clear(q); mpz_clears(a, b, NULL);
        return true;
    }
    bool plus = head_is(e, SYM_Plus);
    if (plus || head_is(e, SYM_Times)) {
        fmpq_mpoly_t t; fmpq_mpoly_init(t, ctx);
        if (plus) fmpq_mpoly_zero(out, ctx); else fmpq_mpoly_one(out, ctx);
        bool ok = true;
        for (size_t i = 0; i < e->data.function.arg_count && ok; i++) {
            ok = mq_from_expr(e->data.function.args[i], t, T, ctx);
            if (ok) { if (plus) fmpq_mpoly_add(out, out, t, ctx); else fmpq_mpoly_mul(out, out, t, ctx); }
        }
        fmpq_mpoly_clear(t, ctx);
        return ok;
    }
    if (mq_is_posint_power(e)) {
        fmpq_mpoly_t b; fmpq_mpoly_init(b, ctx);
        bool ok = mq_from_expr(e->data.function.args[0], b, T, ctx) &&
                  fmpq_mpoly_pow_ui(out, b, (ulong)e->data.function.args[1]->data.integer, ctx);
        fmpq_mpoly_clear(b, ctx);
        return ok;
    }
    slong v = atom_find(T, e, false);
    if (v < 0) return false;
    fmpq_mpoly_gen(out, v, ctx);
    return true;
}

/* ---- canonical build: when nothing can rewrite the answer ----
 *
 * Rendering 40320 monomials through the evaluator cost twice the arithmetic
 * (each Times re-sorted and re-checked).  When Plus, Times and Power carry
 * only their builtins and every atom is a symbol, or a call of a head with no
 * builtin, values or UpValues (Subscript[a, 1, 2], x[i, j]), the evaluator
 * would only sort: so the answer is built in canonical order (expr_compare,
 * the comparator Times and Plus sort by) and stamped as a fixed point. */
static bool mq_head_plain(const char* name) {
    const SymbolDef* d = symtab_lookup(name);
    return !d || (!d->own_values && !d->down_values && !d->up_values && !d->sub_values);
}

static bool mq_atom_plain(const Expr* a) {
    if (a->type == EXPR_SYMBOL) {
        const char* nm = a->data.symbol.name;
        if (nm == SYM_Indeterminate || nm == SYM_ComplexInfinity || nm == SYM_Infinity) return false;
        const SymbolDef* d = symtab_lookup(nm);
        return !d || (!d->own_values && !d->up_values);
    }
    if (a->type != EXPR_FUNCTION) return false;
    const Expr* h = a->data.function.head;
    if (h->type != EXPR_SYMBOL) return false;
    const SymbolDef* d = symtab_lookup(h->data.symbol.name);
    return !d || (!d->builtin_func && !d->own_values && !d->down_values &&
                  !d->up_values && !d->sub_values);
}

static int mq_expr_cmp(const void* a, const void* b) {
    return expr_compare(*(Expr* const*)a, *(Expr* const*)b);
}

/* Multilinear terms of one length h over distinct canonically-sorted atoms:
 * the canonical order of such Times terms in a Plus is reverse-lexicographic
 * on their ascending atom ids (the last factor is the most significant key),
 * whatever the coefficients -- as Experimental`FeynCalc`DiracTr relies on --
 * so they are radix-sorted on integer ids instead of compared with
 * expr_compare (40320 Times nodes for the generic 8 x 8). */

/* The polynomial back as an evaluated expression: one Plus of monomials. */
static Expr* mq_to_expr(const fmpq_mpoly_t P, const AtomTab* T, const fmpq_mpoly_ctx_struct* ctx) {
    slong len = fmpq_mpoly_length(P, ctx);
    if (len == 0) return expr_new_integer(0);
    Expr** terms = malloc(sizeof(Expr*) * (size_t)len);
    ulong* ex = malloc(sizeof(ulong) * (T->n ? T->n : 1));
    Expr** fac = malloc(sizeof(Expr*) * (T->n + 1));
    fmpq_t c; fmpq_init(c);
    mpz_t z; mpz_init(z);
    bool plain = mq_head_plain(SYM_Plus) && mq_head_plain(SYM_Times) && mq_head_plain(SYM_Power);
    for (size_t v = 0; v < T->n && plain; v++) plain = mq_atom_plain(T->atom[v]);
    /* multilinear, equal-length terms: integer-keyed order (see mq_row_cmp) */
    /* ml: every exponent <= 1, so factors come out in atom (= Times) order.
     * same_len (checked while building): every term has h = the total degree
     * factors, which makes the radix order of the terms valid too. */
    size_t h = 0;
    bool ml = plain && len > 1 && T->n > 0;
    if (ml) {
        slong* deg = malloc(sizeof(slong) * T->n);
        fmpq_mpoly_degrees_si(deg, P, ctx);
        for (size_t v = 0; v < T->n && ml; v++) ml = deg[v] <= 1;
        free(deg);
        /* h from the first term (fmpq_mpoly_total_degree_si sums every
         * term's exponents in fmpz and cost more than the whole render);
         * same_len, checked per term below, covers the rest */
        if (ml) {
            fmpq_mpoly_get_term_exp_ui(ex, P, 0, ctx);
            for (size_t v = 0; v < T->n; v++) h += ex[v];
        }
        ml = ml && h > 0;
    }
    bool same_len = ml;
    /* the integer key is valid only when id order is the canonical atom order:
     * T was sorted by expr_compare; confirm it is strictly increasing */
    for (size_t v = 1; v < T->n && ml; v++) ml = expr_compare(T->atom[v - 1], T->atom[v]) < 0;
    uint32_t* rows = ml ? malloc(sizeof(uint32_t) * (size_t)len * h) : NULL;
    /* the atoms all carry one stamp: then a proven multilinear term's verdict
     * transfers to every other term of its shape (eval_mark_fixed_point_like) */
    bool atoms_uniform = plain;
    for (size_t v = 1; v < T->n && atoms_uniform; v++)
        atoms_uniform = T->atom[v]->last_evaluated_at == T->atom[0]->last_evaluated_at;
    const Expr* like = NULL;
    for (slong i = 0; i < len; i++) {
        fmpq_mpoly_get_term_coeff_fmpq(c, P, i, ctx);
        fmpq_mpoly_get_term_exp_ui(ex, P, i, ctx);
        size_t k = 0;
        Expr* num;
        if (plain && fmpz_is_one(fmpq_numref(c)) && fmpz_is_one(fmpq_denref(c))) num = NULL;
        else if (fmpz_fits_si(fmpq_numref(c))) num = expr_new_integer((int64_t)fmpz_get_si(fmpq_numref(c)));
        else { fmpz_get_mpz(z, fmpq_numref(c)); num = mpz_to_expr(z); }
        if (plain) {
            /* canonical: coefficient first (omitted when 1), factors sorted */
            if (!num || fmpz_is_one(fmpq_denref(c))) {
                /* an integer coefficient, or none */
            } else {
                fmpz_get_mpz(z, fmpq_denref(c));
                Expr* ra[2] = { num, mpz_to_expr(z) };
                num = expr_new_function(expr_new_symbol(SYM_Rational), ra, 2);
                eval_mark_fixed_point(num);
            }
            if (num) fac[k++] = num;
            size_t f0 = k;
            for (size_t v = 0; v < T->n; v++) {
                if (ex[v] == 0) continue;
                if (same_len) {
                    if (k - f0 < h) rows[(size_t)i * h + (k - f0)] = (uint32_t)v;
                    else same_len = false;
                }
                Expr* a = expr_copy(T->atom[v]);
                if (ex[v] == 1) fac[k++] = a;
                else {
                    Expr* pa[2] = { a, expr_new_integer((int64_t)ex[v]) };
                    Expr* pw = expr_new_function(expr_new_symbol(SYM_Power), pa, 2);
                    eval_mark_fixed_point(pw);
                    fac[k++] = pw;
                }
            }
            /* multilinear: factors already ascend by atom id, the Times order */
            if (!ml) qsort(fac + f0, k - f0, sizeof(Expr*), mq_expr_cmp);
            if (same_len && k - f0 != h) same_len = false;
            if (k == 0) terms[i] = expr_new_integer(1);
            else if (k == 1) terms[i] = fac[0];
            else {
                terms[i] = expr_new_function(expr_new_symbol(SYM_Times), fac, k);
                /* Multilinear coefficient-free terms over atoms that all carry
                 * one stamp: one shape, so one proof (the verdict
                 * eval_mark_fixed_point would reach is the same for each). */
                bool same_shape = ml && like && num == NULL;
                if (same_shape) eval_mark_fixed_point_like(terms[i], like);
                else {
                    eval_mark_fixed_point(terms[i]);
                    if (ml && atoms_uniform && !like && num == NULL) like = terms[i];
                }
            }
            continue;
        }
        if (fmpz_is_one(fmpq_denref(c))) fac[k++] = num;
        else {
            fmpz_get_mpz(z, fmpq_denref(c));
            Expr* ra[2] = { num, mpz_to_expr(z) };
            fac[k++] = expr_new_function(expr_new_symbol(SYM_Rational), ra, 2);
        }
        for (size_t v = 0; v < T->n; v++) {
            if (ex[v] == 0) continue;
            Expr* a = expr_copy(T->atom[v]);
            if (ex[v] == 1) fac[k++] = a;
            else {
                Expr* pa[2] = { a, expr_new_integer((int64_t)ex[v]) };
                fac[k++] = expr_new_function(expr_new_symbol(SYM_Power), pa, 2);
            }
        }
        terms[i] = expr_new_function(expr_new_symbol(SYM_Times), fac, k);
    }
    fmpq_clear(c); mpz_clear(z);
    free(ex); free(fac);
    if (plain) {
        Expr* sum;
        if (len == 1) sum = terms[0];
        else {
            if (same_len) {
                /* LSD radix sort, least significant position (the first
                 * factor) first: reverse-lexicographic, O(len (h + atoms)) */
                size_t L = (size_t)len, nb = T->n;
                uint32_t* idx = malloc(sizeof(uint32_t) * L);
                uint32_t* tmp = malloc(sizeof(uint32_t) * L);
                size_t* cnt = malloc(sizeof(size_t) * (nb + 1));
                for (size_t i = 0; i < L; i++) idx[i] = (uint32_t)i;
                for (size_t f = 0; f < h; f++) {
                    memset(cnt, 0, sizeof(size_t) * (nb + 1));
                    for (size_t i = 0; i < L; i++) cnt[rows[(size_t)idx[i] * h + f] + 1]++;
                    for (size_t b = 1; b <= nb; b++) cnt[b] += cnt[b - 1];
                    for (size_t i = 0; i < L; i++) tmp[cnt[rows[(size_t)idx[i] * h + f]]++] = idx[i];
                    uint32_t* sw = idx; idx = tmp; tmp = sw;
                }
                free(tmp); free(cnt);
                Expr** sorted = malloc(sizeof(Expr*) * (size_t)len);
                for (slong i = 0; i < len; i++) sorted[i] = terms[idx[i]];
                free(idx);
                free(terms);
                terms = sorted;
            } else qsort(terms, (size_t)len, sizeof(Expr*), mq_expr_cmp);
            sum = expr_new_function(expr_new_symbol(SYM_Plus), terms, (size_t)len);
            eval_mark_fixed_point(sum);
        }
        free(terms);
        free(rows);
        return sum;
    }
    Expr* sum = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), terms, (size_t)len));
    free(terms);
    return sum;
}

/* Atoms in canonical order, so each rendered monomial's factors are already
 * sorted and its Times evaluates without reordering (40320 monomials of the
 * generic 8 x 8: 81 ms -> see the changelog). */
static int atom_cmp(const void* a, const void* b) {
    return expr_compare(*(Expr* const*)a, *(Expr* const*)b);
}

/* The permanent over Q[atoms]; NULL to decline (a non-rational number). */
static Expr* perm_mpoly(Expr** P, int n, PermMethod m) {
    size_t nn = (size_t)n * (size_t)n;
    AtomTab T; memset(&T, 0, sizeof T);
    bool ok = true;
    for (size_t k = 0; k < nn && ok; k++) ok = mq_collect(P[k], &T);
    if (ok && T.n > 1) {
        qsort(T.atom, T.n, sizeof(Expr*), atom_cmp);
        for (size_t i = 0; i < T.n; i++) T.hash[i] = (uint64_t)expr_hash(T.atom[i]);
    }
    Expr* res = NULL;
    if (ok && T.n > 0) {
        fmpq_mpoly_ctx_t ctx;
        fmpq_mpoly_ctx_init(ctx, (slong)T.n, ORD_LEX);
        PRing R;
        ring_mpoly(&R, ctx);
        void* M = pr_alloc(&R, nn);
        for (size_t k = 0; k < nn && ok; k++) ok = mq_from_expr(P[k], (fmpq_mpoly_struct*)EL(&R, M, k), &T, ctx);
        void* out = pr_alloc(&R, 1);
        if (ok && perm_run(&R, n, M, m, out)) res = mq_to_expr((fmpq_mpoly_struct*)out, &T, ctx);
        pr_free(&R, out, 1);
        pr_free(&R, M, nn);
        fmpq_mpoly_ctx_clear(ctx);
    }
    free(T.atom); free(T.hash);
    return res;
}

/* Det of an n x n matrix whose entries are polynomials over Q in their atoms
 * (see above), expanded: the memoised cofactor expansion (n 2^(n-1) minors;
 * a zero entry prunes its subtree, so a sparse matrix visits only its
 * reachable column sets) in fmpq_mpoly, rendered by mq_to_expr -- built in
 * canonical order and stamped when the atoms are plain.  The same polynomial
 * as expanding the Expr cofactor expansion, which spent nearly all its time
 * evaluating the n! rendered monomials: Det of the generic 9 x 9 took
 * 2.9 s.  NULL to decline: a non-rational number, no atom, or a deadline. */
Expr* linalg_det_mpoly(Expr** flat, int n) {
    if (n < 2 || n > 62) return NULL;
    size_t nn = (size_t)n * (size_t)n;
    AtomTab T; memset(&T, 0, sizeof T);
    bool ok = true;
    for (size_t k = 0; k < nn && ok; k++) ok = mq_collect(flat[k], &T);
    /* Only plain atoms (symbols, inert calls such as a[i, j] or Subscript[b,
     * i, j]): the polynomial ring treats every atom as an indeterminate, which
     * is exact only when the evaluator would relate no two of them.  A Power
     * atom (x^-1, (1 + x^2)^(1/4)) or a builtin call has relations the ring
     * cannot see, and its determinant goes the evaluator-arithmetic way, whose
     * form Trager's norms (Field.m, Arithmetic.m) were built on: rendering
     * those through FLINT cost the E1 family its continuity repair (v0.7200). */
    for (size_t v = 0; v < T.n && ok; v++) ok = mq_atom_plain(T.atom[v]);
    if (ok && T.n > 1) {
        qsort(T.atom, T.n, sizeof(Expr*), atom_cmp);
        for (size_t i = 0; i < T.n; i++) T.hash[i] = (uint64_t)expr_hash(T.atom[i]);
    }
    Expr* res = NULL;
    if (ok && T.n > 0) {
        fmpq_mpoly_ctx_t ctx;
        fmpq_mpoly_ctx_init(ctx, (slong)T.n, ORD_LEX);
        PRing R;
        ring_mpoly(&R, ctx);
        void* M = pr_alloc(&R, nn);
        for (size_t k = 0; k < nn && ok; k++) ok = mq_from_expr(flat[k], (fmpq_mpoly_struct*)EL(&R, M, k), &T, ctx);
        void* out = pr_alloc(&R, 1);
        if (ok) {
            PCtx c = { &R, n, M, 0, false, 0.0, 0.0, false };
            abort_protect_push();
            ok = perm_memo_run(&c, out, true);
            abort_protect_pop();
            if (ok) res = mq_to_expr((fmpq_mpoly_struct*)out, &T, ctx);
        }
        pr_free(&R, out, 1);
        pr_free(&R, M, nn);
        fmpq_mpoly_ctx_clear(ctx);
    }
    free(T.atom); free(T.hash);
    return res;
}
#else
Expr* linalg_det_mpoly(Expr** flat, int n) { (void)flat; (void)n; return NULL; }
#endif

static Expr* perm_symbolic(Expr** flat, const int* order, int n, PermMethod m, const Expr* matrix) {
    PRing R;
    ring_expr(&R);
    R.expand = !perm_has_sum_denominator(matrix);
    size_t nn = (size_t)n * (size_t)n;
    Expr** P = malloc(sizeof(Expr*) * nn);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            P[(size_t)i * n + j] = expr_copy(flat[(size_t)order[i] * n + j]);
#ifdef USE_FLINT
    /* Constant algebraic entries (roots of unity, radicals, I, Root objects):
     * exact arithmetic in the number field their atoms generate, rendered in
     * the atoms' monomial basis -- no evaluator, no expression swell.  Declines
     * for free symbols, inexact or purely rational entries. */
    if (n > 1) {
        NfJob job = { n, m };
        Expr* nfres = flint_qqbar_alg_apply(P, (long)nn, perm_nf_kernel, &job);
        /* Polynomial entries: FLINT multivariate arithmetic in the atoms.  A
         * sum in a denominator keeps the Expr path's unexpanded form. */
        if (!nfres && !tc_deadline_passed() && R.expand) nfres = perm_mpoly(P, n, m);
        if (nfres || tc_deadline_passed()) {
            for (size_t k = 0; k < nn; k++) expr_free(P[k]);
            free(P);
            return nfres;
        }
    }
#endif
    Expr* out = expr_new_integer(0);
    bool ok = perm_run(&R, n, P, m, &out);
    for (size_t k = 0; k < nn; k++) expr_free(P[k]);
    free(P);
    if (!ok) { expr_free(out); return NULL; }
    if (n > 1 && out->type == EXPR_FUNCTION && !perm_has_sum_denominator(matrix))
        out = eval_and_free(internal_expand((Expr*[]){ out }, 1));
    return out;
}

/* ------------------------------------------------------------------ */
/*  MPFR family                                                        */
/* ------------------------------------------------------------------ */

#ifdef USE_MPFR
static Expr* perm_mpfr(Expr** flat, const int* order, int n, PermPlan plan, long bits_in) {
    PermMethod m = plan.m;
    bool cplx = false;
    size_t nn = (size_t)n * (size_t)n;
    for (size_t k = 0; k < nn && !cplx; k++) cplx = head_is(flat[k], SYM_Complex);
    /* Guard bits: the subtractive methods lose up to ~n bits to cancellation
     * on a positive matrix; the additive ones only rounding, ~log2(n!). */
    long guard = (m == PM_GLYNN || m == PM_RYSER || m == PM_TRY) ? n + 16
               : 2 * (long)(log2((double)n + 1.0)) + 16;
    mpfr_prec_t work = (mpfr_prec_t)(bits_in + guard);
    PRing R;
    ring_mpfr(&R, work, cplx);
    void* M = pr_alloc(&R, nn);
    mpfr_t re, im;
    mpfr_init2(re, work); mpfr_init2(im, work);
    bool ok = true;
    for (int i = 0; i < n && ok; i++)
        for (int j = 0; j < n && ok; j++) {
            bool inexact = false;
            mpfr_set_zero(im, 1);
            if (!get_approx_mpfr(flat[(size_t)order[i] * n + j], re, im, &inexact)) { ok = false; break; }
            void* d = EL(&R, M, (size_t)i * n + j);
            if (cplx) { PCplx* z = d; mpfr_set(z->re, re, MPFR_RNDN); mpfr_set(z->im, im, MPFR_RNDN); }
            else mpfr_set((mpfr_ptr)d, re, MPFR_RNDN);
        }
    Expr* res = NULL;
    void* out = pr_alloc(&R, 1);
    if (ok && m == PM_TRY) {
        bool over = false;
        if (perm_try_dp(&R, n, M, plan.budget, out, &over)) m = PM_MIXED;     /* answered */
        else if (over) { m = plan.fallback; ok = perm_run(&R, n, M, m, out); }
        else ok = false;                                                   /* a deadline */
    } else if (ok) ok = perm_run(&R, n, M, m, out);
    if (ok) {
        mpfr_t ore, oim;
        mpfr_init2(ore, (mpfr_prec_t)bits_in); mpfr_init2(oim, (mpfr_prec_t)bits_in);
        if (cplx) { PCplx* z = out; mpfr_set(ore, z->re, MPFR_RNDN); mpfr_set(oim, z->im, MPFR_RNDN); }
        else { mpfr_set(ore, (mpfr_ptr)out, MPFR_RNDN); mpfr_set_zero(oim, 1); }
        res = numeric_mpfr_make_complex(ore, oim);
        mpfr_clear(ore); mpfr_clear(oim);
    }
    pr_free(&R, out, 1);
    pr_free(&R, M, nn);
    mpfr_clear(re); mpfr_clear(im);
    ring_mpfr_done(&R);
    return res;
}
#endif

/* ------------------------------------------------------------------ */
/*  Options                                                            */
/* ------------------------------------------------------------------ */

typedef struct {
    PermMethod method;
    bool has_mod;
    Expr* modulus;        /* borrowed; an Integer/BigInt >= 2 */
} PermOpts;

static bool perm_is_rule(const Expr* e) {
    return e->type == EXPR_FUNCTION && e->data.function.arg_count == 2 &&
           (head_is(e, SYM_Rule) || head_is(e, SYM_RuleDelayed));
}

static void perm_opt_message(const char* tag, const char* what, const Expr* v) {
    char* s = expr_to_string((Expr*)v);
    if (strcmp(tag, "bdmtd") == 0)
        mth_message("Permanent", tag, "Value of option Method -> %s is not Automatic, "
                    "\"MemoizedExpansion\", \"MixedCoefficient\", \"Glynn\", or \"Ryser\".", s);
    else
        mth_message("Permanent", tag, "Value of option %s -> %s should be a non-negative "
                    "integer other than 1.", what, s);
    free(s);
}

/* 1 parsed, 0 not an option sequence (decline silently), -1 bad value
 * (message emitted). */
static int perm_parse_opts(Expr* res, PermOpts* o) {
    o->method = PM_AUTO; o->has_mod = false; o->modulus = NULL;
    for (size_t k = 1; k < res->data.function.arg_count; k++) {
        Expr* opt = res->data.function.args[k];
        if (!perm_is_rule(opt)) return 0;
        Expr* lhs = opt->data.function.args[0];
        Expr* v = opt->data.function.args[1];
        const char* key = lhs->type == EXPR_SYMBOL ? lhs->data.symbol.name
                        : lhs->type == EXPR_STRING ? lhs->data.string : NULL;
        if (!key) return 0;
        if (key == SYM_Method || strcmp(key, "Method") == 0) {
            const Expr* mv = v;
            if (mv->type == EXPR_FUNCTION && head_is(mv, SYM_List) && mv->data.function.arg_count >= 1)
                mv = mv->data.function.args[0];
            if (mv->type == EXPR_SYMBOL && mv->data.symbol.name == SYM_Automatic) o->method = PM_AUTO;
            else if (mv->type == EXPR_STRING && strcmp(mv->data.string, "MemoizedExpansion") == 0) o->method = PM_MEMO;
            else if (mv->type == EXPR_STRING && strcmp(mv->data.string, "MixedCoefficient") == 0) o->method = PM_MIXED;
            else if (mv->type == EXPR_STRING && strcmp(mv->data.string, "Glynn") == 0) o->method = PM_GLYNN;
            else if (mv->type == EXPR_STRING && strcmp(mv->data.string, "Ryser") == 0) o->method = PM_RYSER;
            else { perm_opt_message("bdmtd", "Method", v); return -1; }
        } else if (key == SYM_Modulus || strcmp(key, "Modulus") == 0) {
            bool okv = (v->type == EXPR_INTEGER && v->data.integer >= 0 && v->data.integer != 1) ||
                       (v->type == EXPR_BIGINT && mpz_sgn(v->data.bigint) > 0);
            if (!okv) { perm_opt_message("modp", "Modulus", v); return -1; }
            if (v->type == EXPR_INTEGER && v->data.integer == 0) { o->has_mod = false; o->modulus = NULL; }
            else { o->has_mod = true; o->modulus = v; }
        } else {
            return 0;            /* unknown option: the arity table reports it */
        }
    }
    return 1;
}

/* ------------------------------------------------------------------ */
/*  NDArray / packed / Compile[] surface                               */
/* ------------------------------------------------------------------ */

/* Permanent of a machine matrix held in an NDArray `arg` (packed or
 * visible).  NULL when the buffer path does not apply (the caller delists). */
static Expr* perm_ndarray(const Expr* arg, PermMethod m, bool* declined) {
    *declined = true;
    if (!is_ndarray(arg) || arg->data.ndarray.rank != 2 ||
        arg->data.ndarray.dims[0] != arg->data.ndarray.dims[1] ||
        arg->data.ndarray.dims[0] == 0)
        return NULL;                         /* the List path emits ::matsq */
    /* An int64 buffer has an exact Integer permanent, beyond int64 and the
     * 53-bit mantissa: the exact path owns it. */
    if (arg->data.ndarray.dtype == NDT_INT64) return NULL;
    bool cplx = ndt_is_complex(arg->data.ndarray.dtype);
    int r, c;
    double* A = NULL;
    if (!na_load_matrix(arg, cplx, false, &r, &c, &A)) return NULL;
    *declined = false;
    Expr* out = perm_machine(A, r, cplx, m);
    free(A);
    return out;
}

Expr* ndla_permanent(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1)
        return linalg_delist_and_reeval(res);
    bool declined;
    Expr* out = perm_ndarray(res->data.function.args[0], PM_AUTO, &declined);
    if (declined) return linalg_delist_and_reeval(res);
    return out;                                /* NULL: a deadline */
}

/* ------------------------------------------------------------------ */
/*  The builtin                                                        */
/* ------------------------------------------------------------------ */

static Expr* perm_matsq(const Expr* arg) {
    char* s = expr_to_string((Expr*)arg);
    mth_message("Permanent", "matsq", "Argument %s at position 1 is not a non-empty square matrix.", s);
    free(s);
    return NULL;
}

/* Permanent[m, Modulus -> p] with p too large for a word, or with entries Z/p
 * cannot hold: the exact permanent, reduced. */
static Expr* perm_reduce_exact(Expr* m, PermMethod method, const Expr* modulus) {
    Expr* inner_args[2] = { expr_copy(m), NULL };
    size_t na = 1;
    static const char* const names[] = { NULL, "MemoizedExpansion", "MixedCoefficient", "Glynn", "Ryser" };
    if (method != PM_AUTO) {
        Expr* r[2] = { expr_new_symbol(SYM_Method), expr_new_string(names[method]) };
        inner_args[na++] = expr_new_function(expr_new_symbol(SYM_Rule), r, 2);
    }
    Expr* call = expr_new_function(expr_new_symbol(SYM_Permanent), inner_args, na);
    Expr* val = eval_and_free(call);
    if (val->type == EXPR_FUNCTION && head_is(val, SYM_Permanent)) { expr_free(val); return NULL; }
    Expr* pm[2] = { val, expr_copy((Expr*)modulus) };
    bool integral = val->type == EXPR_INTEGER || val->type == EXPR_BIGINT;
    return eval_and_free(expr_new_function(expr_new_symbol(integral ? SYM_Mod : SYM_PolynomialMod), pm, 2));
}

Expr* builtin_permanent(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 1) return NULL;
    PermOpts o;
    int pr = perm_parse_opts(res, &o);
    if (pr <= 0) return NULL;
    Expr* arg = res->data.function.args[0];

    if (is_ndarray(arg)) {
        if (!o.has_mod) {
            bool declined;
            Expr* out = perm_ndarray(arg, o.method, &declined);
            if (!declined) return out;
        }
        return linalg_delist_and_reeval(res);
    }

    int64_t dims[64];
    int rank = get_tensor_dims(arg, dims);
    if (rank != 2 || dims[0] != dims[1] || dims[0] == 0) return perm_matsq(arg);
    int n = (int)dims[0];
    size_t nn = (size_t)n * (size_t)n;
    Expr** flat = malloc(sizeof(Expr*) * nn);
    size_t idx = 0;
    flatten_tensor(arg, flat, &idx);

    bool all_exact = true, all_number = true;
    for (size_t k = 0; k < nn; k++) {
        if (!is_exact_rational(flat[k])) all_exact = false;
        if (!is_number_leaf(flat[k])) all_number = false;
    }

    Expr* out = NULL;
    bool done = false;

    /* ---- Modulus -> p ---- */
    if (o.has_mod) {
        bool word = o.modulus->type == EXPR_INTEGER && o.modulus->data.integer < PERM_MODP_MAX;
        if (word && all_exact) {
            int64_t p = o.modulus->data.integer;
            int64_t* A = malloc(sizeof(int64_t) * nn);
            unsigned char* nz = calloc(nn, 1);
            bool red = true;
            for (size_t k = 0; k < nn && red; k++) {
                red = modp_entry(flat[k], p, &A[k]);
                if (red) nz[k] = A[k] != 0;
            }
            if (red) {
                int* order = malloc(sizeof(int) * (size_t)n);
                size_t nnz;
                if (!perm_structure(nz, n, order, &nnz)) out = expr_new_integer(0);
                else {
                    PermPlan m = perm_plan(o.method, n, nz, false, (p & 1) == 0);
                    int64_t* P = malloc(sizeof(int64_t) * nn);
                    for (int i = 0; i < n; i++)
                        memcpy(P + (size_t)i * n, A + (size_t)order[i] * n, sizeof(int64_t) * (size_t)n);
                    int64_t r;
                    if (perm_modp_run(P, n, p, m, &r)) out = expr_new_integer(r);
                    free(P);
                }
                free(order);
                done = true;
            }
            free(A); free(nz);
        }
        if (!done) {
            out = perm_reduce_exact(arg, o.method, o.modulus);
            done = true;
        }
    }

    if (!done) {
        unsigned char* nz = calloc(nn, 1);
        for (size_t k = 0; k < nn; k++) {
            const Expr* e = flat[k];
            nz[k] = !(is_exact_zero(e) || (e->type == EXPR_REAL && e->data.real == 0.0));
        }
        int* order = malloc(sizeof(int) * (size_t)n);
        size_t nnz;
        bool nonzero = perm_structure(nz, n, order, &nnz);
        CommonInexactInfo inf = all_number && !all_exact ? common_scan_inexact(arg)
                                                         : (CommonInexactInfo){ false, 0 };
        if (all_exact) {
            if (!nonzero) out = expr_new_integer(0);
            else out = perm_exact(flat, order, n, perm_plan(o.method, n, nz, false, false));
        } else if (all_number && inf.has_inexact && inf.min_bits <= 53) {
            /* Machine: the same kernel as the packed / NDArray / Compile path. */
            bool cplx = false;
            for (size_t k = 0; k < nn && !cplx; k++) cplx = head_is(flat[k], SYM_Complex);
            double* A = malloc(sizeof(double) * nn * (cplx ? 2 : 1));
            bool ok = true;
            for (size_t k = 0; k < nn && ok; k++) {
                double re, im = 0.0;
                ok = na_read_scalar(flat[k], &re, &im);
                if (cplx) { A[2 * k] = re; A[2 * k + 1] = im; } else A[k] = re;
            }
            if (ok) out = perm_machine(A, n, cplx, o.method);
            free(A);
            if (!ok) out = perm_symbolic(flat, order, n,
                                         perm_plan(o.method, n, nz, true, false).m, arg);
        }
#ifdef USE_MPFR
        else if (all_number && inf.has_inexact) {
            if (!nonzero) {
                mpfr_t z, zi;
                mpfr_init2(z, (mpfr_prec_t)inf.min_bits); mpfr_init2(zi, (mpfr_prec_t)inf.min_bits);
                mpfr_set_zero(z, 1); mpfr_set_zero(zi, 1);
                out = numeric_mpfr_make_complex(z, zi);
                mpfr_clear(z); mpfr_clear(zi);
            } else {
                out = perm_mpfr(flat, order, n, perm_plan(o.method, n, nz, false, false),
                                inf.min_bits);
            }
        }
#endif
        else {
            if (!nonzero) out = expr_new_integer(0);
            else out = perm_symbolic(flat, order, n,
                                     perm_plan(o.method, n, nz, true, false).m, arg);
        }
        free(nz); free(order);
    }

    for (size_t k = 0; k < idx; k++) expr_free(flat[k]);
    free(flat);
    /* A kernel that stopped on the deadline has freed everything and declined:
     * record the timeout (no jump) so the evaluator aborts cleanly. */
    if (!out && tc_deadline_passed()) tc_note_deadline();
    return out;
}
