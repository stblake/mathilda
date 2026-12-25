/*
 * series_ratpoly.c -- truncated power-series arithmetic over Q on FLINT's
 * fmpq_poly, for the series engine.  See series_ratpoly.h for the contract.
 *
 * The conversions are the only per-coefficient work: a coefficient array is
 * loaded by scaling every numerator to the lcm L of the denominators (one
 * fmpz_poly, then one division by L, so the load is linear rather than the
 * quadratic cost of setting rational coefficients one at a time), and stored
 * back one canonical fmpq at a time.  Everything in between -- mullow,
 * inv_series, pow_trunc, compose_series -- is FLINT's quasi-linear arithmetic.
 */
#include "series_ratpoly.h"
#include "sym_names.h"
#include "core.h"        /* tc_deadline_passed: the long conversion and recurrence loops poll it */

#include <stdlib.h>

int srp_is_rational(const Expr* e) {
    if (!e) return 0;
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT) return 1;
    if (e->type != EXPR_FUNCTION || e->data.function.arg_count != 2) return 0;
    const Expr* h = e->data.function.head;
    if (h->type != EXPR_SYMBOL || h->data.symbol.name != SYM_Rational) return 0;
    const Expr* n = e->data.function.args[0];
    const Expr* d = e->data.function.args[1];
    return (n->type == EXPR_INTEGER || n->type == EXPR_BIGINT) &&
           (d->type == EXPR_INTEGER || d->type == EXPR_BIGINT);
}

#ifdef USE_FLINT

#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/fmpq.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpz_vec.h>
#include "../poly/flint_bridge_internal.h"   /* fb_expr_to_fmpq / fb_fmpq_to_expr */

static int all_rational(Expr* const* c, size_t n) {
    for (size_t i = 0; i < n; i++)
        if (!srp_is_rational(c[i])) return 0;
    return 1;
}

/* c[0..n-1] (all rational, checked by the caller) -> out. */
static void load(Expr* const* c, size_t n, fmpq_poly_t out) {
    fmpq* q = flint_malloc(sizeof(fmpq) * (n ? n : 1));
    fmpz_t L, s;
    fmpz_init_set_ui(L, 1);
    fmpz_init(s);
    for (size_t i = 0; i < n; i++) {
        fmpq_init(q + i);
        fb_expr_to_fmpq(c[i], q + i);
        const fmpz* d = fmpq_denref(q + i);
        /* The denominators of a Taylor series usually form a divisibility
         * chain (k!, 2^k k!, ...): a divisibility test is one exact division,
         * where an lcm is a gcd of two numbers of the size of L. */
        if (fmpz_is_one(d) || fmpz_divisible(L, d)) continue;
        if (fmpz_divisible(d, L)) fmpz_set(L, d);
        else fmpz_lcm(L, L, d);
    }
    fmpz_poly_t P;
    fmpz_poly_init2(P, (slong)n);
    for (size_t i = 0; i < n; i++) {
        if (fmpz_is_zero(fmpq_numref(q + i))) continue;
        fmpz_divexact(s, L, fmpq_denref(q + i));
        fmpz_mul(s, s, fmpq_numref(q + i));
        fmpz_poly_set_coeff_fmpz(P, (slong)i, s);
    }
    fmpq_poly_set_fmpz_poly(out, P);
    if (!fmpz_is_one(L)) fmpq_poly_scalar_div_fmpz(out, out, L);
    fmpz_poly_clear(P);
    for (size_t i = 0; i < n; i++) fmpq_clear(q + i);
    flint_free(q);
    fmpz_clear(L);
    fmpz_clear(s);
}

/* p's coefficients of t^0 .. t^(n-1) -> out (fresh owned Exprs). */
static void store(const fmpq_poly_t p, size_t n, Expr** out) {
    fmpq_t c;
    fmpq_init(c);
    slong len = fmpq_poly_length(p);
    bool stop = false;
    for (size_t i = 0; i < n; i++) {
        /* A passed deadline zero-fills the rest: the caller's own poll sees
         * the same deadline and discards the result (series.c, SO_OVF_ABORT). */
        if ((i & 4095) == 4095 && !stop && tc_deadline_passed()) stop = true;
        if (stop || (slong)i >= len) { out[i] = expr_new_integer(0); continue; }
        fmpq_poly_get_coeff_fmpq(c, p, (slong)i);
        out[i] = fb_fmpq_to_expr(c);
    }
    fmpq_clear(c);
}

/* c[0..n) -> integer numerators P over the common denominator L = D[n-1],
 * with D[i] the lcm of the denominators of c_0 .. c_i (the PREFIX lcm) and
 * Q[i] = L / D[i]. */
static void load_prefix(Expr* const* c, size_t n, fmpz_poly_t P, fmpz* D, fmpz* Q) {
    fmpq_t q;
    fmpq_init(q);
    fmpz_t s;
    fmpz_init(s);
    fmpz_poly_zero(P);
    fmpz_poly_fit_length(P, (slong)n);
    for (size_t i = 0; i < n; i++) {
        fb_expr_to_fmpq(c[i], q);
        const fmpz* d = fmpq_denref(q);
        if (i == 0) fmpz_set(D + 0, d);
        else if (fmpz_divisible(D + i - 1, d)) fmpz_set(D + i, D + i - 1);
        else if (fmpz_divisible(d, D + i - 1)) fmpz_set(D + i, d);
        else fmpz_lcm(D + i, D + i - 1, d);
    }
    const fmpz* L = D + n - 1;
    for (size_t i = 0; i < n; i++) {
        if (i > 0 && fmpz_equal(D + i, D + i - 1)) fmpz_set(Q + i, Q + i - 1);
        else fmpz_divexact(Q + i, L, D + i);
        fb_expr_to_fmpq(c[i], q);
        if (fmpz_is_zero(fmpq_numref(q))) continue;
        fmpz_divexact(s, L, fmpq_denref(q));
        fmpz_mul(s, s, fmpq_numref(q));
        fmpz_poly_set_coeff_fmpz(P, (slong)i, s);
    }
    fmpq_clear(q);
    fmpz_clear(s);
}

/* The product, coefficient by coefficient over the smallest denominator it
 * can have.  Coefficient i of a b involves only a_0..a_i and b_0..b_i, so
 * Da[i] Db[i] (prefix lcms) times it is an integer: it is read off the
 * integer product R = (La a)(Lb b) by one exact division by Qa[i] Qb[i], and
 * reduced by a gcd with Da[i] Db[i] -- not with La Lb.  For a Taylor series
 * the prefix lcm grows with i (k!), so every reduction is on numbers of the
 * size of the coefficient itself rather than of the last one, and the
 * fmpq_poly canonicalisation (a content gcd over the whole vector) is never
 * run: Sin[x]/(1 + x^2) to order 10^4 spent most of its time there. */
int srp_mullow(Expr* const* a, size_t na, Expr* const* b, size_t nb,
               size_t n, Expr** out) {
    if (!all_rational(a, na) || !all_rational(b, nb)) return 0;
    if (n == 0) return 1;
    if (na == 0 || nb == 0) {
        for (size_t i = 0; i < n; i++) out[i] = expr_new_integer(0);
        return 1;
    }
    fmpz* Da = _fmpz_vec_init((slong)na);
    fmpz* Qa = _fmpz_vec_init((slong)na);
    fmpz* Db = _fmpz_vec_init((slong)nb);
    fmpz* Qb = _fmpz_vec_init((slong)nb);
    fmpz_poly_t A, B, R;
    fmpz_poly_init(A); fmpz_poly_init(B); fmpz_poly_init(R);
    load_prefix(a, na, A, Da, Qa);
    load_prefix(b, nb, B, Db, Qb);
    if (!fmpz_poly_is_zero(A) && !fmpz_poly_is_zero(B))
        fmpz_poly_mullow(R, A, B, (slong)n);
    fmpz_t M, P, Qt, g;
    fmpz_init(M); fmpz_init(P); fmpz_init(Qt); fmpz_init(g);
    fmpq_t c;
    fmpq_init(c);
    slong len = fmpz_poly_length(R);
    bool stop = false;
    for (size_t i = 0; i < n; i++) {
        if ((i & 4095) == 4095 && !stop && tc_deadline_passed()) stop = true;
        if (stop || (slong)i >= len || fmpz_is_zero(R->coeffs + i)) { out[i] = expr_new_integer(0); continue; }
        size_t ia = i < na ? i : na - 1, ib = i < nb ? i : nb - 1;
        fmpz_mul(Qt, Qa + ia, Qb + ib);
        fmpz_divexact(M, R->coeffs + i, Qt);
        fmpz_mul(P, Da + ia, Db + ib);
        fmpz_gcd(g, M, P);
        fmpz_divexact(fmpq_numref(c), M, g);
        fmpz_divexact(fmpq_denref(c), P, g);
        out[i] = fb_fmpq_to_expr(c);
    }
    fmpq_clear(c);
    fmpz_clear(M); fmpz_clear(P); fmpz_clear(Qt); fmpz_clear(g);
    fmpz_poly_clear(A); fmpz_poly_clear(B); fmpz_poly_clear(R);
    _fmpz_vec_clear(Da, (slong)na); _fmpz_vec_clear(Qa, (slong)na);
    _fmpz_vec_clear(Db, (slong)nb); _fmpz_vec_clear(Qb, (slong)nb);
    return 1;
}

int srp_div_sparse(Expr* const* a, size_t na, Expr* const* b, size_t nb, size_t n,
                   Expr** out) {
    if (nb == 0 || (a && !all_rational(a, na)) || !all_rational(b, nb)) return 0;
    size_t nz = 0;
    for (size_t i = 1; i < nb && i < n; i++)
        if (!(b[i]->type == EXPR_INTEGER && b[i]->data.integer == 0)) nz++;
    slong* idx = flint_malloc(sizeof(slong) * (nz ? nz : 1));
    fmpq* bv = flint_malloc(sizeof(fmpq) * (nz ? nz : 1));
    fmpq_t b0, s, t;
    fmpq_init(b0); fmpq_init(s); fmpq_init(t);
    fb_expr_to_fmpq(b[0], b0);
    if (fmpq_is_zero(b0)) {
        fmpq_clear(b0); fmpq_clear(s); fmpq_clear(t);
        flint_free(idx); flint_free(bv);
        return 0;
    }
    size_t k = 0;
    for (size_t i = 1; i < nb && i < n; i++) {
        if (b[i]->type == EXPR_INTEGER && b[i]->data.integer == 0) continue;
        idx[k] = (slong)i;
        fmpq_init(bv + k);
        fb_expr_to_fmpq(b[i], bv + k);
        k++;
    }
    fmpq* r = flint_malloc(sizeof(fmpq) * (n ? n : 1));
    for (size_t j = 0; j < n; j++) fmpq_init(r + j);
    bool unit = fmpq_is_one(b0);
    fmpz_t qt, g;
    fmpz_init(qt); fmpz_init(g);
    bool aborted = false;
    for (size_t j = 0; j < n; j++) {
        if ((j & 1023) == 1023 && tc_deadline_passed()) { aborted = true; break; }
        if (a && j < na) fb_expr_to_fmpq(a[j], s);
        else if (!a && j == 0) fmpq_one(s);
        else fmpq_zero(s);
        /* s -= b_i r_(j-i), accumulated unreduced over the larger of two
         * denominators that divide one another (the usual case: k!, (k-2)!)
         * and reduced by ONE gcd at the end -- fmpq_sub would take a gcd of
         * the two denominators and another of the result per term. */
        bool dirty = false;
        for (size_t q = 0; q < nz && idx[q] <= (slong)j; q++) {
            const fmpq* prev = r + (j - (size_t)idx[q]);
            if (fmpq_is_zero(prev)) continue;
            fmpq_mul(t, bv + q, prev);
            if (fmpz_divisible(fmpq_denref(s), fmpq_denref(t))) {
                fmpz_divexact(qt, fmpq_denref(s), fmpq_denref(t));
                fmpz_submul(fmpq_numref(s), fmpq_numref(t), qt);
                dirty = true;
            } else if (fmpz_divisible(fmpq_denref(t), fmpq_denref(s))) {
                fmpz_divexact(qt, fmpq_denref(t), fmpq_denref(s));
                fmpz_mul(fmpq_numref(s), fmpq_numref(s), qt);
                fmpz_sub(fmpq_numref(s), fmpq_numref(s), fmpq_numref(t));
                fmpz_set(fmpq_denref(s), fmpq_denref(t));
                dirty = true;
            } else {
                if (dirty) { fmpq_canonicalise(s); dirty = false; }
                fmpq_sub(s, s, t);
            }
        }
        if (dirty) {
            fmpz_gcd(g, fmpq_numref(s), fmpq_denref(s));
            if (fmpz_is_zero(fmpq_numref(s))) fmpz_one(fmpq_denref(s));
            else if (!fmpz_is_one(g)) {
                fmpz_divexact(fmpq_numref(s), fmpq_numref(s), g);
                fmpz_divexact(fmpq_denref(s), fmpq_denref(s), g);
            }
        }
        if (unit) fmpq_swap(r + j, s);
        else fmpq_div(r + j, s, b0);
    }
    fmpz_clear(qt); fmpz_clear(g);
    for (size_t j = 0; j < n; j++) {
        if (!aborted) out[j] = fb_fmpq_to_expr(r + j);
        fmpq_clear(r + j);
    }
    for (size_t q = 0; q < nz; q++) fmpq_clear(bv + q);
    flint_free(r); flint_free(idx); flint_free(bv);
    fmpq_clear(b0); fmpq_clear(s); fmpq_clear(t);
    return aborted ? 0 : 1;
}

int srp_inv_series(Expr* const* a, size_t na, size_t n, Expr** out) {
    if (na == 0 || !all_rational(a, na)) return 0;
    fmpq_poly_t A, R;
    fmpq_poly_init(A); fmpq_poly_init(R);
    load(a, na, A);
    int ok = 0;
    fmpq_t a0;
    fmpq_init(a0);
    fmpq_poly_get_coeff_fmpq(a0, A, 0);
    if (!fmpq_is_zero(a0)) {
        if (n > 0) fmpq_poly_inv_series(R, A, (slong)n);
        store(R, n, out);
        ok = 1;
    }
    fmpq_clear(a0);
    fmpq_poly_clear(A); fmpq_poly_clear(R);
    return ok;
}

int srp_pow_trunc(Expr* const* a, size_t na, uint64_t e, size_t n, Expr** out) {
    if (!all_rational(a, na)) return 0;
    fmpq_poly_t A, R;
    fmpq_poly_init(A); fmpq_poly_init(R);
    load(a, na, A);
    if (n > 0) fmpq_poly_pow_trunc(R, A, (ulong)e, (slong)n);
    store(R, n, out);
    fmpq_poly_clear(A); fmpq_poly_clear(R);
    return 1;
}

int srp_compose_series(Expr* const* k, size_t nk, Expr* const* u, size_t nu,
                       size_t n, Expr** out) {
    if (!all_rational(k, nk) || !all_rational(u, nu)) return 0;
    fmpq_poly_t K, U, R;
    fmpq_poly_init(K); fmpq_poly_init(U); fmpq_poly_init(R);
    load(k, nk, K);
    load(u, nu, U);
    int ok = 0;
    fmpq_t u0;
    fmpq_init(u0);
    fmpq_poly_get_coeff_fmpq(u0, U, 0);
    if (fmpq_is_zero(u0)) {
        if (n > 0) fmpq_poly_compose_series(R, K, U, (slong)n);
        store(R, n, out);
        ok = 1;
    }
    fmpq_clear(u0);
    fmpq_poly_clear(K); fmpq_poly_clear(U); fmpq_poly_clear(R);
    return ok;
}

int srp_pow_rational(Expr* const* a, size_t na, int64_t p, int64_t q, size_t n,
                     Expr** out) {
    if (na == 0 || q < 1 || !all_rational(a, na)) return 0;
    fmpq_poly_t A;
    fmpq_poly_init(A);
    load(a, na, A);
    fmpq_t a0;
    fmpq_init(a0);
    fmpq_poly_get_coeff_fmpq(a0, A, 0);
    int ok = fmpq_is_one(a0);
    fmpq_clear(a0);
    if (!ok) { fmpq_poly_clear(A); return 0; }
    if (n == 0) { fmpq_poly_clear(A); return 1; }
    slong len = fmpq_poly_length(A);
    if (len > (slong)n) { fmpq_poly_truncate(A, (slong)n); len = (slong)n; }
    /* Nonzero coefficients of t^1 .. t^(len-1). */
    slong nnz = 0;
    for (slong k = 1; k < len; k++) {
        fmpq_t c; fmpq_init(c);
        fmpq_poly_get_coeff_fmpq(c, A, k);
        if (!fmpq_is_zero(c)) nnz++;
        fmpq_clear(c);
    }
    if (nnz == 0 || p == 0) {
        out[0] = expr_new_integer(1);
        for (size_t i = 1; i < n; i++) out[i] = expr_new_integer(0);
        fmpq_poly_clear(A);
        return 1;
    }
    if (nnz <= 16) {
        /* g = f^alpha, f(0) = 1:  m g_m = sum_k (alpha k - (m - k)) f_k g_(m-k),
         * i.e. g_m = sum_k (p k - q (m - k)) f_k g_(m-k) / (q m). */
        slong* idx = flint_malloc(sizeof(slong) * (size_t)nnz);
        fmpq* f = flint_malloc(sizeof(fmpq) * (size_t)nnz);
        fmpq* g = flint_malloc(sizeof(fmpq) * n);
        slong j = 0;
        for (slong k = 1; k < len; k++) {
            fmpq_t c; fmpq_init(c);
            fmpq_poly_get_coeff_fmpq(c, A, k);
            if (!fmpq_is_zero(c)) {
                idx[j] = k;
                fmpq_init(f + j);
                fmpq_set(f + j, c);
                j++;
            }
            fmpq_clear(c);
        }
        for (size_t m = 0; m < n; m++) fmpq_init(g + m);
        fmpq_one(g + 0);
        fmpq_t s, t;
        fmpz_t w, v;
        fmpq_init(s); fmpq_init(t); fmpz_init(w); fmpz_init(v);
        for (slong m = 1; m < (slong)n; m++) {
            fmpq_zero(s);
            for (slong i = 0; i < nnz && idx[i] <= m; i++) {
                slong k = idx[i];
                if (fmpq_is_zero(g + (m - k))) continue;
                /* w = p k - q (m - k), exact in fmpz (no int64 overflow). */
                fmpz_set_si(w, p);
                fmpz_mul_si(w, w, k);
                fmpz_set_si(v, q);
                fmpz_mul_si(v, v, m - k);
                fmpz_sub(w, w, v);
                if (fmpz_is_zero(w)) continue;
                fmpq_mul(t, f + i, g + (m - k));
                fmpq_mul_fmpz(t, t, w);
                fmpq_add(s, s, t);
            }
            fmpz_set_si(w, q);
            fmpz_mul_si(w, w, m);
            fmpq_div_fmpz(g + m, s, w);
        }
        for (size_t m = 0; m < n; m++) {
            out[m] = fb_fmpq_to_expr(g + m);
            fmpq_clear(g + m);
        }
        for (slong i = 0; i < nnz; i++) fmpq_clear(f + i);
        fmpq_clear(s); fmpq_clear(t); fmpz_clear(w); fmpz_clear(v);
        flint_free(idx); flint_free(f); flint_free(g);
        fmpq_poly_clear(A);
        return 1;
    }
    /* Dense: exp(alpha log f), both exact over Q since f(0) = 1. */
    fmpq_poly_t L, R;
    fmpq_poly_init(L); fmpq_poly_init(R);
    fmpq_poly_log_series(L, A, (slong)n);
    fmpq_t al;
    fmpq_init(al);
    fmpq_set_si(al, p, (ulong)q);
    fmpq_poly_scalar_mul_fmpq(L, L, al);
    fmpq_clear(al);
    fmpq_poly_exp_series(R, L, (slong)n);
    store(R, n, out);
    fmpq_poly_clear(L); fmpq_poly_clear(R);
    fmpq_poly_clear(A);
    return 1;
}

int srp_elem_series(int fn, Expr* const* u, size_t nu, size_t n, Expr** out) {
    if (nu == 0 || !all_rational(u, nu)) return 0;
    fmpq_poly_t U, R;
    fmpq_poly_init(U); fmpq_poly_init(R);
    load(u, nu, U);
    fmpq_t u0;
    fmpq_init(u0);
    fmpq_poly_get_coeff_fmpq(u0, U, 0);
    int ok = fmpq_is_zero(u0);
    fmpq_clear(u0);
    if (ok && n > 0) {
        slong N = (slong)n;
        switch (fn) {
            case SRP_EXP:   fmpq_poly_exp_series(R, U, N); break;
            case SRP_LOG1P: {
                fmpq_poly_t V; fmpq_poly_init(V);
                fmpq_poly_set(V, U);
                fmpq_t one; fmpq_init(one); fmpq_one(one);
                fmpq_poly_set_coeff_fmpq(V, 0, one);
                fmpq_clear(one);
                fmpq_poly_log_series(R, V, N);
                fmpq_poly_clear(V);
                break;
            }
            case SRP_SIN:   fmpq_poly_sin_series(R, U, N); break;
            case SRP_COS:   fmpq_poly_cos_series(R, U, N); break;
            case SRP_SINH:  fmpq_poly_sinh_series(R, U, N); break;
            case SRP_COSH:  fmpq_poly_cosh_series(R, U, N); break;
            case SRP_TAN:   fmpq_poly_tan_series(R, U, N); break;
            case SRP_TANH:  fmpq_poly_tanh_series(R, U, N); break;
            case SRP_ATAN:  fmpq_poly_atan_series(R, U, N); break;
            case SRP_ATANH: fmpq_poly_atanh_series(R, U, N); break;
            case SRP_ASIN:  fmpq_poly_asin_series(R, U, N); break;
            case SRP_ASINH: fmpq_poly_asinh_series(R, U, N); break;
            default: ok = 0; break;
        }
    }
    if (ok) store(R, n, out);
    fmpq_poly_clear(U); fmpq_poly_clear(R);
    return ok;
}

static Expr* binop(const Expr* a, const Expr* b, int mul) {
    if (!srp_is_rational(a) || !srp_is_rational(b)) return NULL;
    fmpq_t x, y;
    fmpq_init(x); fmpq_init(y);
    fb_expr_to_fmpq(a, x);
    fb_expr_to_fmpq(b, y);
    if (mul) fmpq_mul(x, x, y); else fmpq_add(x, x, y);
    Expr* r = fb_fmpq_to_expr(x);
    fmpq_clear(x); fmpq_clear(y);
    return r;
}

Expr* srp_add2(const Expr* a, const Expr* b) { return binop(a, b, 0); }
Expr* srp_mul2(const Expr* a, const Expr* b) { return binop(a, b, 1); }

#else /* !USE_FLINT */

int srp_mullow(Expr* const* a, size_t na, Expr* const* b, size_t nb,
               size_t n, Expr** out) {
    (void)a; (void)na; (void)b; (void)nb; (void)n; (void)out; return 0;
}
int srp_inv_series(Expr* const* a, size_t na, size_t n, Expr** out) {
    (void)a; (void)na; (void)n; (void)out; return 0;
}
int srp_div_sparse(Expr* const* a, size_t na, Expr* const* b, size_t nb, size_t n,
                   Expr** out) {
    (void)a; (void)na; (void)b; (void)nb; (void)n; (void)out; return 0;
}
int srp_pow_trunc(Expr* const* a, size_t na, uint64_t e, size_t n, Expr** out) {
    (void)a; (void)na; (void)e; (void)n; (void)out; return 0;
}
int srp_compose_series(Expr* const* k, size_t nk, Expr* const* u, size_t nu,
                       size_t n, Expr** out) {
    (void)k; (void)nk; (void)u; (void)nu; (void)n; (void)out; return 0;
}
int srp_pow_rational(Expr* const* a, size_t na, int64_t p, int64_t q, size_t n,
                     Expr** out) {
    (void)a; (void)na; (void)p; (void)q; (void)n; (void)out; return 0;
}
int srp_elem_series(int fn, Expr* const* u, size_t nu, size_t n, Expr** out) {
    (void)fn; (void)u; (void)nu; (void)n; (void)out; return 0;
}
Expr* srp_add2(const Expr* a, const Expr* b) { (void)a; (void)b; return NULL; }
Expr* srp_mul2(const Expr* a, const Expr* b) { (void)a; (void)b; return NULL; }

#endif /* USE_FLINT */
