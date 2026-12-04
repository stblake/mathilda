/* linalg_mod.c - exact linear algebra over Z/p: the Modulus -> p option.
 *
 *   Det[m, Modulus -> p]        Det[m] reduced mod p (any p >= 2)
 *   Inverse[m, Modulus -> p]    the inverse over Z/p; Inverse::sing if none
 *   NullSpace[m, Modulus -> p]  a basis of the kernel over Z/p
 *   RowReduce[m, Modulus -> p]  the reduced row echelon form over Z/p
 *   LinearSolve[m, b, Modulus -> p]  a solution of m.x == b over Z/p, every
 *                               free variable 0; LinearSolve::nosol if none
 *
 * Entries must be integers or rationals whose denominator is invertible mod p;
 * results are residues in [0, p). Modulus -> 0 is the ordinary computation and
 * never reaches this file. The elimination is Gauss-Jordan on int64 residues
 * (p <= 2^31 - 1 without FLINT; with it any word p < 2^63, products through
 * n_mulmod2, and a prime p eliminates in nmod_mat_rref). A composite p is a ring,
 * not a field: a pivot must be a unit, and a column whose only nonzero entries
 * are zero divisors leaves the call unevaluated rather than guessing.
 *
 * Det does not eliminate at all: the exact determinant of an integer (or
 * rational) matrix reduced mod p is the determinant over Z/p for every p, prime
 * or not, and the exact Det already has a polynomial-time FLINT path.
 *
 * Memory (SPEC section 4): every argument is borrowed; results are fresh.
 */

#include "linalg_mod.h"
#include "linalg.h"
#include "eval.h"
#include "message.h"
#include "print.h"
#include "sym_names.h"
#include "common.h"
#include <gmp.h>
#include <stdbool.h>
#include <stdlib.h>
#ifdef USE_FLINT
#include <flint/flint.h>
#include <flint/nmod.h>
#include <flint/nmod_mat.h>
#include <flint/ulong_extras.h>
#endif

int linalg_mod_parse_option(const Expr* opt, int64_t* p) {
    if (!opt || opt->type != EXPR_FUNCTION || opt->data.function.arg_count != 2) return 0;
    if (!head_is(opt, SYM_Rule) && !head_is(opt, SYM_RuleDelayed)) return 0;
    const Expr* k = opt->data.function.args[0];
    if (k->type != EXPR_SYMBOL || k->data.symbol.name != SYM_Modulus) return 0;
    const Expr* v = opt->data.function.args[1];
    if (v->type != EXPR_INTEGER || v->data.integer < 0 || v->data.integer == 1 ||
        v->data.integer > LINALG_MOD_MAX)
        return -1;
    *p = v->data.integer;
    return 1;
}

/* a mod p in [0, p). */
static int64_t mod_norm(int64_t a, int64_t p) {
    int64_t r = a % p;
    return r < 0 ? r + p : r;
}

/* a b mod p for residues a, b in [0, p). With FLINT the product goes through
 * n_mulmod2_preinv, so p may be any word below 2^63; without it p <= 2^31 - 1
 * (LINALG_MOD_MAX) and the plain product fits an int64. */
static int64_t mod_mul(int64_t a, int64_t b, int64_t p) {
#ifdef USE_FLINT
    return (int64_t)n_mulmod2((ulong)a, (ulong)b, (ulong)p);
#else
    return (a * b) % p;
#endif
}

/* The inverse of a mod p, or -1 when gcd(a, p) != 1. */
static int64_t mod_inv(int64_t a, int64_t p) {
    int64_t t = 0, nt = 1, r = p, nr = mod_norm(a, p);
    while (nr != 0) {
        int64_t q = r / nr, tmp;
        tmp = t - q * nt; t = nt; nt = tmp;
        tmp = r - q * nr; r = nr; nr = tmp;
    }
    if (r != 1) return -1;
    return mod_norm(t, p);
}

/* An integer / BigInt / Rational entry as a residue; false otherwise. */
static bool mod_entry(const Expr* e, int64_t p, int64_t* out) {
    if (e->type == EXPR_INTEGER) { *out = mod_norm(e->data.integer, p); return true; }
    if (e->type == EXPR_BIGINT) {
        /* 64-bit-clean: p may now be past 2^32, where unsigned long ends on
         * Windows. */
        *out = (int64_t)mth_mpz_fdiv_u64(e->data.bigint, (uint64_t)p);
        return true;
    }
    if (head_is(e, SYM_Rational) && e->data.function.arg_count == 2) {
        int64_t a, b;
        if (!mod_entry(e->data.function.args[0], p, &a) ||
            !mod_entry(e->data.function.args[1], p, &b)) return false;
        int64_t bi = mod_inv(b, p);
        if (bi < 0) return false;
        *out = mod_mul(a, bi, p);
        return true;
    }
    return false;
}

/* m as an r x c row-major residue array (malloc'd), or NULL. */
static int64_t* mod_read(Expr* m, int64_t p, int* r, int* c) {
    int64_t dims[64];
    if (get_tensor_dims(m, dims) != 2 || dims[0] == 0 || dims[1] == 0) return NULL;
    *r = (int)dims[0];
    *c = (int)dims[1];
    int64_t* a = malloc(sizeof(int64_t) * (size_t)(*r) * (size_t)(*c));
    if (!a) return NULL;
    for (int i = 0; i < *r; i++) {
        const Expr* row = m->data.function.args[i];
        for (int j = 0; j < *c; j++)
            if (!mod_entry(row->data.function.args[j], p, &a[(size_t)i * (size_t)(*c) + (size_t)j])) {
                free(a);
                return NULL;
            }
    }
    return a;
}

/* In-place Gauss-Jordan RREF of a[r][c] mod p over the first `ncols`
 * columns. Fills piv[k] = pivot column of row k and returns the rank, or -1
 * when a column has nonzero entries but no unit among them (composite p). */
#ifdef USE_FLINT
/* mod_rref for a PRIME p: FLINT's nmod_mat_rref (blocked, Strassen-backed
 * elimination with lazy reductions) on the whole r x c array. The reduced row
 * echelon form over a field is unique, so it is the matrix the loop below
 * would build over the same columns -- with one difference that cannot change
 * an answer: when ncols < c (LinearSolve's [m | b]), FLINT may also pivot in a
 * b column. Rows are in pivot-column order, so such a row lands at or after
 * position `rank`, with a zero coefficient part and a nonzero b part: exactly
 * the inconsistent row the caller looks for. A consistent system has no such
 * pivot and so the identical reduced matrix. */
static int mod_rref_nmod(int64_t* a, int r, int c, int ncols, int64_t p, int* piv) {
    nmod_mat_t M;
    nmod_mat_init(M, (slong)r, (slong)c, (ulong)p);
    for (int i = 0; i < r; i++)
        for (int j = 0; j < c; j++)
            nmod_mat_entry(M, i, j) = (ulong)a[(size_t)i * c + j];
    nmod_mat_rref(M);
    int rank = 0;
    for (int i = 0; i < r; i++) {
        for (int j = 0; j < c; j++) a[(size_t)i * c + j] = (int64_t)nmod_mat_entry(M, i, j);
        for (int j = 0; j < ncols; j++)
            if (a[(size_t)i * c + j]) { if (rank == i) piv[rank++] = j; break; }
    }
    nmod_mat_clear(M);
    return rank;
}
#endif

static int mod_rref(int64_t* a, int r, int c, int ncols, int64_t p, int* piv) {
#ifdef USE_FLINT
    if (n_is_prime((ulong)p)) return mod_rref_nmod(a, r, c, ncols, p, piv);
#endif
    int rank = 0;
    for (int col = 0; col < ncols && rank < r; col++) {
        int pr = -1;
        bool nonzero = false;
        int64_t inv = -1;
        for (int i = rank; i < r; i++) {
            int64_t v = a[(size_t)i * c + col];
            if (v == 0) continue;
            nonzero = true;
            inv = mod_inv(v, p);
            if (inv >= 0) { pr = i; break; }
        }
        if (pr < 0) {
            if (nonzero) return -1;
            continue;
        }
        if (pr != rank)
            for (int j = 0; j < c; j++) {
                int64_t t = a[(size_t)pr * c + j];
                a[(size_t)pr * c + j] = a[(size_t)rank * c + j];
                a[(size_t)rank * c + j] = t;
            }
        for (int j = 0; j < c; j++)
            a[(size_t)rank * c + j] = mod_mul(a[(size_t)rank * c + j], inv, p);
        for (int i = 0; i < r; i++) {
            if (i == rank) continue;
            int64_t f = a[(size_t)i * c + col];
            if (f == 0) continue;
            for (int j = 0; j < c; j++)
                a[(size_t)i * c + j] =
                    mod_norm(a[(size_t)i * c + j] - mod_mul(f, a[(size_t)rank * c + j], p), p);
        }
        piv[rank++] = col;
    }
    return rank;
}

/* Rows [r0, r0+nr) x columns [c0, c0+nc) of a (row stride c) as a List matrix. */
static Expr* mod_to_matrix(const int64_t* a, int c, int r0, int nr, int c0, int nc) {
    Expr** rows = malloc(sizeof(Expr*) * (size_t)(nr > 0 ? nr : 1));
    for (int i = 0; i < nr; i++) {
        Expr** el = malloc(sizeof(Expr*) * (size_t)(nc > 0 ? nc : 1));
        for (int j = 0; j < nc; j++)
            el[j] = expr_new_integer(a[(size_t)(r0 + i) * c + (c0 + j)]);
        rows[i] = expr_new_function(expr_new_symbol(SYM_List), el, (size_t)nc);
        free(el);
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), rows, (size_t)nr);
    free(rows);
    return out;
}

Expr* linalg_mod_det(Expr* m, int64_t p) {
    int64_t dims[64];
    if (get_tensor_dims(m, dims) != 2 || dims[0] != dims[1] || dims[0] == 0) return NULL;
    int r, c;
    int64_t* a = mod_read(m, p, &r, &c);       /* entry check only */
    if (!a) return NULL;
    free(a);
    Expr* arg = expr_copy(m);
    Expr* d = eval_and_free(expr_new_function(expr_new_symbol(SYM_Det), &arg, 1));
    int64_t v;
    bool ok = mod_entry(d, p, &v);
    expr_free(d);
    return ok ? expr_new_integer(v) : NULL;
}

Expr* linalg_mod_rowreduce(Expr* m, int64_t p, const char* head) {
    (void)head;
    int r, c;
    int64_t* a = mod_read(m, p, &r, &c);
    if (!a) return NULL;
    int* piv = malloc(sizeof(int) * (size_t)r);
    int rank = piv ? mod_rref(a, r, c, c, p, piv) : -1;
    Expr* out = (rank >= 0) ? mod_to_matrix(a, c, 0, r, 0, c) : NULL;
    free(piv);
    free(a);
    return out;
}

Expr* linalg_mod_inverse(Expr* m, int64_t p) {
    int r, c;
    int64_t* a0 = mod_read(m, p, &r, &c);
    if (!a0) return NULL;
    if (r != c) { free(a0); return NULL; }
    int n = r, w = 2 * n;
    int64_t* a = calloc((size_t)n * (size_t)w, sizeof(int64_t));
    int* piv = malloc(sizeof(int) * (size_t)n);
    if (!a || !piv) { free(a0); free(a); free(piv); return NULL; }
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) a[(size_t)i * w + j] = a0[(size_t)i * n + j];
        a[(size_t)i * w + n + i] = 1;
    }
    free(a0);
    int rank = mod_rref(a, n, w, n, p, piv);
    Expr* out = NULL;
    if (rank == n) {
        out = mod_to_matrix(a, w, 0, n, n, n);
    } else if (rank >= 0) {
        char* s = expr_to_string(m);
        mth_message("Inverse", "sing", "Matrix %s is singular.", s);
        free(s);
    }
    free(a); free(piv);
    return out;
}

Expr* linalg_mod_nullspace(Expr* m, int64_t p) {
    int r, c;
    int64_t* a = mod_read(m, p, &r, &c);
    if (!a) return NULL;
    int* piv = malloc(sizeof(int) * (size_t)(r > 0 ? r : 1));
    char* is_piv = calloc((size_t)c, 1);
    int rank = (piv && is_piv) ? mod_rref(a, r, c, c, p, piv) : -1;
    Expr* out = NULL;
    if (rank >= 0) {
        for (int k = 0; k < rank; k++) is_piv[piv[k]] = 1;
        int nfree = c - rank;
        Expr** vecs = malloc(sizeof(Expr*) * (size_t)(nfree > 0 ? nfree : 1));
        int nv = 0;
        /* One basis vector per free column, the last free column first (the
         * order of the exact NullSpace). */
        for (int f = c - 1; f >= 0; f--) {
            if (is_piv[f]) continue;
            Expr** el = malloc(sizeof(Expr*) * (size_t)c);
            for (int j = 0; j < c; j++) el[j] = NULL;
            el[f] = expr_new_integer(1);
            for (int k = 0; k < rank; k++)
                el[piv[k]] = expr_new_integer(mod_norm(-a[(size_t)k * c + f], p));
            for (int j = 0; j < c; j++) if (!el[j]) el[j] = expr_new_integer(0);
            vecs[nv++] = expr_new_function(expr_new_symbol(SYM_List), el, (size_t)c);
            free(el);
        }
        out = expr_new_function(expr_new_symbol(SYM_List), vecs, (size_t)nv);
        free(vecs);
    }
    free(piv); free(is_piv); free(a);
    return out;
}

/* LinearSolve[m, b, Modulus -> p]: Gauss-Jordan on [m | b] over the first c
 * columns.  b is a vector (length r) or a matrix (r x k); the answer has the
 * matching shape {c} or {c, k}.  A row left with a zero coefficient part and a
 * nonzero right-hand side is an inconsistent equation: LinearSolve::nosol and
 * NULL.  Pivot columns take the reduced right-hand side, free columns 0 -- the
 * same particular solution the exact LinearSolve gives. */
Expr* linalg_mod_linearsolve(Expr* m, Expr* b, int64_t p) {
    int r, c;
    int64_t* a0 = mod_read(m, p, &r, &c);
    if (!a0) return NULL;
    int64_t bd[64];
    int brank = get_tensor_dims(b, bd);
    int k;
    int64_t* b0 = NULL;
    if (brank == 1 && bd[0] == r) {
        k = 1;
        b0 = malloc(sizeof(int64_t) * (size_t)r);
        for (int i = 0; b0 && i < r; i++)
            if (!mod_entry(b->data.function.args[i], p, &b0[i])) { free(b0); b0 = NULL; }
    } else if (brank == 2 && bd[0] == r && bd[1] > 0) {
        int rb;
        b0 = mod_read(b, p, &rb, &k);
    }
    if (!b0) { free(a0); return NULL; }
    int w = c + k;
    int64_t* a = malloc(sizeof(int64_t) * (size_t)r * (size_t)w);
    int* piv = malloc(sizeof(int) * (size_t)r);
    if (!a || !piv) { free(a0); free(b0); free(a); free(piv); return NULL; }
    for (int i = 0; i < r; i++) {
        for (int j = 0; j < c; j++) a[(size_t)i * w + j] = a0[(size_t)i * c + j];
        for (int j = 0; j < k; j++) a[(size_t)i * w + c + j] = b0[(size_t)i * k + j];
    }
    free(a0); free(b0);
    int rank = mod_rref(a, r, w, c, p, piv);
    Expr* out = NULL;
    bool consistent = rank >= 0;
    for (int i = rank; consistent && i < r; i++)
        for (int j = 0; j < k; j++)
            if (a[(size_t)i * w + c + j]) { consistent = false; break; }
    if (consistent) {
        int64_t* x = calloc((size_t)c * (size_t)k, sizeof(int64_t));
        for (int t = 0; t < rank; t++)
            for (int j = 0; j < k; j++) x[(size_t)piv[t] * k + j] = a[(size_t)t * w + c + j];
        if (brank == 1) {
            Expr** el = malloc(sizeof(Expr*) * (size_t)c);
            for (int j = 0; j < c; j++) el[j] = expr_new_integer(x[j]);
            out = expr_new_function(expr_new_symbol(SYM_List), el, (size_t)c);
            free(el);
        } else {
            out = mod_to_matrix(x, k, 0, c, 0, k);
        }
        free(x);
    } else if (rank >= 0) {
        mth_message("LinearSolve", "nosol", "Linear equation encountered that has no solution.");
    }
    free(a); free(piv);
    return out;
}
