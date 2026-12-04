/* poly_dense_q.c -- dense univariate division over Q on FLINT fmpq_poly.
 *
 * PolynomialQuotient / PolynomialRemainder / PolynomialQuotientRemainder of
 * two polynomials in ONE variable x with rational coefficients. The classical
 * poly_div_rem walks Expr coefficients and evaluates a Plus per step, which
 * cost 1.1 s for a degree-254 product reduced mod x^128 + 1 (the negacyclic
 * ring multiply of the NTT benchmark); fmpq_poly_divrem is microseconds.
 *
 * The quotient and remainder over Q[x] are unique, so this changes speed and
 * nothing else: the result is rebuilt as the canonical Plus of c x^k terms the
 * classical path also produces. Anything else declines and the caller runs the
 * classical code: a second symbol, a non-rational coefficient (Sqrt[2], 1.5),
 * a term that is not c x^k (an unexpanded product, x^(1/2), 1/x), or a degree
 * past POLY_DENSE_MAX_DEG (x^(10^9) would allocate the whole dense vector).
 *
 * Gated on degree (POLY_DENSE_MIN_DEG): low-degree divisions are already
 * quick, and leaving them on the classical path keeps their exact output form
 * untouched by construction.
 *
 * Memory: every argument is borrowed; results are fresh. */

#include "poly_dense_q.h"
#include "expr.h"
#include "eval.h"
#include "sym_names.h"
#include "common.h"
#include <gmp.h>
#include <stdbool.h>
#include <stdlib.h>

#ifdef USE_FLINT
#include <flint/flint.h>
#include <flint/fmpq.h>
#include <flint/fmpq_poly.h>

#define POLY_DENSE_MIN_DEG 16
#define POLY_DENSE_MAX_DEG (1L << 20)

/* An Integer, BigInt or Rational as an mpq; false for anything else. */
static bool num_to_mpq(const Expr* e, mpq_t out) {
    if (e->type == EXPR_INTEGER) { mpq_set_si(out, (long)0, 1);
        mpz_t z; mpz_init(z); mth_mpz_set_i64(z, e->data.integer); mpq_set_z(out, z); mpz_clear(z);
        return true; }
    if (e->type == EXPR_BIGINT) { mpq_set_z(out, e->data.bigint); return true; }
    if (head_is(e, SYM_Rational) && e->data.function.arg_count == 2) {
        mpq_t d; mpq_init(d);
        bool ok = num_to_mpq(e->data.function.args[0], out) &&
                  num_to_mpq(e->data.function.args[1], d) && mpq_sgn(d) != 0;
        if (ok) mpq_div(out, out, d);
        mpq_clear(d);
        return ok;
    }
    return false;
}

/* x or x^k (k a positive machine integer within the cap): its degree, else -1. */
static long x_power(const Expr* t, const Expr* x) {
    if (expr_eq(t, x)) return 1;
    if (head_is(t, SYM_Power) && t->data.function.arg_count == 2 &&
        expr_eq(t->data.function.args[0], x)) {
        const Expr* k = t->data.function.args[1];
        if (k->type == EXPR_INTEGER && k->data.integer >= 1 && k->data.integer <= POLY_DENSE_MAX_DEG)
            return (long)k->data.integer;
    }
    return -1;
}

/* One term c x^k into (c, k); false when it is not of that shape. */
static bool read_term(const Expr* t, const Expr* x, mpq_t c, long* k) {
    if (num_to_mpq(t, c)) { *k = 0; return true; }
    long d = x_power(t, x);
    if (d > 0) { mpq_set_ui(c, 1, 1); *k = d; return true; }
    if (head_is(t, SYM_Times) && t->data.function.arg_count == 2) {
        if (!num_to_mpq(t->data.function.args[0], c)) return false;
        d = x_power(t->data.function.args[1], x);
        if (d <= 0) return false;
        *k = d;
        return true;
    }
    return false;
}

/* e as a dense fmpq_poly in x; false (out left zero) when e is not one. */
static bool read_poly(const Expr* e, const Expr* x, fmpq_poly_t out) {
    fmpq_poly_zero(out);
    bool sum = head_is(e, SYM_Plus);
    size_t n = sum ? e->data.function.arg_count : 1;
    mpq_t c;
    fmpq_t fc, acc;
    mpq_init(c); fmpq_init(fc); fmpq_init(acc);
    bool ok = true;
    for (size_t i = 0; i < n && ok; i++) {
        long k;
        const Expr* t = sum ? e->data.function.args[i] : e;
        if (!read_term(t, x, c, &k)) { ok = false; break; }
        fmpq_set_mpq(fc, c);
        fmpq_poly_get_coeff_fmpq(acc, out, (slong)k);       /* a repeated degree adds */
        fmpq_add(acc, acc, fc);
        fmpq_poly_set_coeff_fmpq(out, (slong)k, acc);
    }
    mpq_clear(c); fmpq_clear(fc); fmpq_clear(acc);
    if (!ok) fmpq_poly_zero(out);
    return ok;
}

/* The canonical expression of a dense polynomial: Plus of c x^k, evaluated. */
static Expr* write_poly(const fmpq_poly_t p, const Expr* x) {
    slong len = fmpq_poly_length(p);
    if (len == 0) return expr_new_integer(0);
    Expr** terms = malloc(sizeof(Expr*) * (size_t)len);
    size_t nt = 0;
    mpq_t c;
    fmpq_t fc;
    mpq_init(c); fmpq_init(fc);
    for (slong k = 0; k < len; k++) {
        fmpq_poly_get_coeff_fmpq(fc, p, k);
        fmpq_get_mpq(c, fc);
        if (mpq_sgn(c) == 0) continue;
        Expr* coef = mpz_cmp_ui(mpq_denref(c), 1) == 0
            ? expr_bigint_normalize(expr_new_bigint_from_mpz(mpq_numref(c)))
            : expr_new_function(expr_new_symbol(SYM_Rational),
                  (Expr*[]){ expr_bigint_normalize(expr_new_bigint_from_mpz(mpq_numref(c))),
                             expr_bigint_normalize(expr_new_bigint_from_mpz(mpq_denref(c))) }, 2);
        if (k == 0) { terms[nt++] = coef; continue; }
        Expr* xp = (k == 1) ? expr_copy((Expr*)x)
            : expr_new_function(expr_new_symbol(SYM_Power),
                                (Expr*[]){ expr_copy((Expr*)x), expr_new_integer((int64_t)k) }, 2);
        terms[nt++] = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ coef, xp }, 2);
    }
    mpq_clear(c); fmpq_clear(fc);
    Expr* sum = expr_new_function(expr_new_symbol(SYM_Plus), terms, nt);
    free(terms);
    return eval_and_free(sum);
}

Expr* poly_dense_q_divrem(Expr* p, Expr* q, Expr* x, int which) {
    if (!x || x->type != EXPR_SYMBOL) return NULL;
    fmpq_poly_t P, Q, D, R;
    fmpq_poly_init(P); fmpq_poly_init(D);
    Expr* out = NULL;
    if (read_poly(p, x, P) && read_poly(q, x, D) && !fmpq_poly_is_zero(D) &&
        (fmpq_poly_degree(P) >= POLY_DENSE_MIN_DEG || fmpq_poly_degree(D) >= POLY_DENSE_MIN_DEG)) {
        fmpq_poly_init(Q); fmpq_poly_init(R);
        fmpq_poly_divrem(Q, R, P, D);
        if (which == 1) out = write_poly(Q, x);
        else if (which == 2) out = write_poly(R, x);
        else out = expr_new_function(expr_new_symbol(SYM_List),
                                     (Expr*[]){ write_poly(Q, x), write_poly(R, x) }, 2);
        fmpq_poly_clear(Q); fmpq_poly_clear(R);
    }
    fmpq_poly_clear(P); fmpq_poly_clear(D);
    return out;
}

#else  /* !USE_FLINT */

Expr* poly_dense_q_divrem(Expr* p, Expr* q, Expr* x, int which) {
    (void)p; (void)q; (void)x; (void)which;
    return NULL;
}

#endif
