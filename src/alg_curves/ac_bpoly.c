/*
 * ac_bpoly.c
 * ----------
 * The bivariate kernel of the algebraic-curves package: a curve polynomial
 * f in Z[x][y], stored dense in y as an array of fmpz_poly coefficients in x.
 *
 * WHY DENSE IN y.  Every algorithm of the package is organised around the
 * projection (x, y) -> x: Newton polygons and Puiseux expansions are taken in
 * y over a point of the x-line, the integral basis is a K[x]-module basis of
 * K[x][y]/(f), branch points are roots of disc_y(f), and analytic continuation
 * follows the fibre over a path in x.  A y-dense array of univariate x
 * coefficients makes those projections array walks, and hands each coefficient
 * to FLINT's (asymptotically fast) univariate fmpz_poly arithmetic.  The
 * fmpz_mpoly views exist for the operations FLINT only offers multivariately
 * (discriminants, resultants, factoring).
 */
#include "ac_internal.h"

#include "sym_names.h"   /* both branches register property symbols */
#ifdef USE_FLINT

#include <stdlib.h>
#include <string.h>

#include <flint/fmpq_mpoly.h>

#include "eval.h"
#include "flint_bridge_internal.h"
#include "checked_alloc.h"   /* mth_x*alloc: internal buffers never NULL */

/* ------------------------------------------------------------------ */
/*  Memory                                                             */
/* ------------------------------------------------------------------ */

void ac_bpoly_init(ac_bpoly_t B) {
    B->c = NULL;
    B->len = 0;
    B->alloc = 0;
}

void ac_bpoly_clear(ac_bpoly_t B) {
    for (slong i = 0; i < B->alloc; i++) fmpz_poly_clear(B->c + i);
    flint_free(B->c);
    B->c = NULL;
    B->len = B->alloc = 0;
}

void ac_bpoly_fit_length(ac_bpoly_t B, slong len) {
    if (len <= B->alloc) return;
    slong na = FLINT_MAX(len, 2 * B->alloc);
    B->c = flint_realloc(B->c, (size_t)na * sizeof(fmpz_poly_struct));
    for (slong i = B->alloc; i < na; i++) fmpz_poly_init(B->c + i);
    B->alloc = na;
}

void ac_bpoly_normalise(ac_bpoly_t B) {
    while (B->len > 0 && fmpz_poly_is_zero(B->c + B->len - 1)) B->len--;
}

void ac_bpoly_zero(ac_bpoly_t B) {
    for (slong i = 0; i < B->len; i++) fmpz_poly_zero(B->c + i);
    B->len = 0;
}

void ac_bpoly_set(ac_bpoly_t R, const ac_bpoly_t B) {
    if (R == B) return;
    ac_bpoly_fit_length(R, B->len);
    for (slong i = 0; i < B->len; i++) fmpz_poly_set(R->c + i, B->c + i);
    for (slong i = B->len; i < R->len; i++) fmpz_poly_zero(R->c + i);
    R->len = B->len;
}

int ac_bpoly_equal(const ac_bpoly_t A, const ac_bpoly_t B) {
    if (A->len != B->len) return 0;
    for (slong i = 0; i < A->len; i++)
        if (!fmpz_poly_equal(A->c + i, B->c + i)) return 0;
    return 1;
}

/* ------------------------------------------------------------------ */
/*  Degrees and coefficients                                           */
/* ------------------------------------------------------------------ */

slong ac_bpoly_deg_x(const ac_bpoly_t B) {
    slong d = -1;
    for (slong i = 0; i < B->len; i++) d = FLINT_MAX(d, fmpz_poly_degree(B->c + i));
    return d;
}

slong ac_bpoly_total_degree(const ac_bpoly_t B) {
    slong d = -1;
    for (slong i = 0; i < B->len; i++) {
        slong dx = fmpz_poly_degree(B->c + i);
        if (dx >= 0) d = FLINT_MAX(d, dx + i);
    }
    return d;
}

void ac_bpoly_get_coeff(fmpz_t c, const ac_bpoly_t B, slong i, slong j) {
    if (j < 0 || j >= B->len) { fmpz_zero(c); return; }
    fmpz_poly_get_coeff_fmpz(c, B->c + j, i);
}

void ac_bpoly_set_coeff(ac_bpoly_t B, slong i, slong j, const fmpz_t c) {
    if (j >= B->len) {
        if (fmpz_is_zero(c)) return;
        ac_bpoly_fit_length(B, j + 1);
        for (slong k = B->len; k <= j; k++) fmpz_poly_zero(B->c + k);
        B->len = j + 1;
    }
    fmpz_poly_set_coeff_fmpz(B->c + j, i, c);
    ac_bpoly_normalise(B);
}

/* ------------------------------------------------------------------ */
/*  Calculus and evaluation                                            */
/* ------------------------------------------------------------------ */

void ac_bpoly_deriv_y(ac_bpoly_t R, const ac_bpoly_t B) {
    if (B->len <= 1) { ac_bpoly_zero(R); return; }
    ac_bpoly_t T;
    ac_bpoly_init(T);
    ac_bpoly_fit_length(T, B->len - 1);
    for (slong i = 1; i < B->len; i++) fmpz_poly_scalar_mul_si(T->c + i - 1, B->c + i, i);
    T->len = B->len - 1;
    ac_bpoly_normalise(T);
    ac_bpoly_set(R, T);
    ac_bpoly_clear(T);
}

void ac_bpoly_deriv_x(ac_bpoly_t R, const ac_bpoly_t B) {
    ac_bpoly_t T;
    ac_bpoly_init(T);
    ac_bpoly_fit_length(T, B->len);
    for (slong i = 0; i < B->len; i++) fmpz_poly_derivative(T->c + i, B->c + i);
    T->len = B->len;
    ac_bpoly_normalise(T);
    ac_bpoly_set(R, T);
    ac_bpoly_clear(T);
}

void ac_bpoly_eval_x(fmpz_poly_t r, const ac_bpoly_t B, const fmpz_t a) {
    fmpz_t v;
    fmpz_init(v);
    fmpz_poly_zero(r);
    for (slong i = 0; i < B->len; i++) {
        fmpz_poly_evaluate_fmpz(v, B->c + i, a);
        fmpz_poly_set_coeff_fmpz(r, i, v);
    }
    fmpz_clear(v);
}

void ac_bpoly_eval_y(fmpz_poly_t r, const ac_bpoly_t B, const fmpz_t b) {
    /* Horner in y over Z[x]. */
    fmpz_poly_t acc;
    fmpz_poly_init(acc);
    for (slong i = B->len - 1; i >= 0; i--) {
        fmpz_poly_scalar_mul_fmpz(acc, acc, b);
        fmpz_poly_add(acc, acc, B->c + i);
    }
    fmpz_poly_swap(r, acc);
    fmpz_poly_clear(acc);
}

void ac_bpoly_swap_xy(ac_bpoly_t R, const ac_bpoly_t B) {
    ac_bpoly_t T;
    ac_bpoly_init(T);
    slong dx = ac_bpoly_deg_x(B);
    if (dx >= 0) {
        ac_bpoly_fit_length(T, dx + 1);
        T->len = dx + 1;
        fmpz_t c;
        fmpz_init(c);
        for (slong j = 0; j < B->len; j++) {
            slong dj = fmpz_poly_degree(B->c + j);
            for (slong i = 0; i <= dj; i++) {
                fmpz_poly_get_coeff_fmpz(c, B->c + j, i);
                if (!fmpz_is_zero(c)) fmpz_poly_set_coeff_fmpz(T->c + i, j, c);
            }
        }
        fmpz_clear(c);
        ac_bpoly_normalise(T);
    }
    ac_bpoly_set(R, T);
    ac_bpoly_clear(T);
}

void ac_bpoly_primitive(ac_bpoly_t R, const ac_bpoly_t B) {
    ac_bpoly_set(R, B);
    if (R->len == 0) return;
    fmpz_t g, t;
    fmpz_init(g);
    fmpz_init(t);
    for (slong i = 0; i < R->len && !fmpz_is_one(g); i++) {
        fmpz_poly_content(t, R->c + i);
        fmpz_gcd(g, g, t);
    }
    /* Leading coefficient: the highest y power, then the highest x power. */
    const fmpz_poly_struct* lc = R->c + R->len - 1;
    if (fmpz_sgn(fmpz_poly_lead(lc)) < 0) fmpz_neg(g, g);
    if (!fmpz_is_one(g))
        for (slong i = 0; i < R->len; i++) fmpz_poly_scalar_divexact_fmpz(R->c + i, R->c + i, g);
    fmpz_clear(g);
    fmpz_clear(t);
}

/* ------------------------------------------------------------------ */
/*  fmpz_mpoly views                                                   */
/* ------------------------------------------------------------------ */

static fmpz_mpoly_ctx_t g_ctx2, g_ctx3;
static int g_ctx_ready = 0;

static void ac_ctx_init(void) {
    if (g_ctx_ready) return;
    fmpz_mpoly_ctx_init(g_ctx2, 2, ORD_LEX);
    fmpz_mpoly_ctx_init(g_ctx3, 3, ORD_LEX);
    g_ctx_ready = 1;
}

const fmpz_mpoly_ctx_struct* ac_mctx2(void) { ac_ctx_init(); return g_ctx2; }
const fmpz_mpoly_ctx_struct* ac_mctx3(void) { ac_ctx_init(); return g_ctx3; }

void ac_bpoly_to_mpoly(fmpz_mpoly_t r, const ac_bpoly_t B) {
    const fmpz_mpoly_ctx_struct* ctx = ac_mctx2();
    fmpz_mpoly_zero(r, ctx);
    fmpz_t c;
    fmpz_init(c);
    ulong e[2];
    for (slong j = 0; j < B->len; j++) {
        slong dj = fmpz_poly_degree(B->c + j);
        for (slong i = 0; i <= dj; i++) {
            fmpz_poly_get_coeff_fmpz(c, B->c + j, i);
            if (fmpz_is_zero(c)) continue;
            e[0] = (ulong)i;
            e[1] = (ulong)j;
            fmpz_mpoly_push_term_fmpz_ui(r, c, e, ctx);
        }
    }
    fmpz_clear(c);
    fmpz_mpoly_sort_terms(r, ctx);
    fmpz_mpoly_combine_like_terms(r, ctx);
}

void ac_bpoly_from_mpoly(ac_bpoly_t B, const fmpz_mpoly_t f) {
    const fmpz_mpoly_ctx_struct* ctx = ac_mctx2();
    ac_bpoly_zero(B);
    slong n = fmpz_mpoly_length(f, ctx);
    fmpz_t c;
    fmpz_init(c);
    ulong e[2];
    for (slong k = 0; k < n; k++) {
        fmpz_mpoly_get_term_coeff_fmpz(c, f, k, ctx);
        fmpz_mpoly_get_term_exp_ui(e, f, k, ctx);
        slong j = (slong)e[1];
        if (j >= B->len) {
            ac_bpoly_fit_length(B, j + 1);
            for (slong t = B->len; t <= j; t++) fmpz_poly_zero(B->c + t);
            B->len = j + 1;
        }
        fmpz_poly_set_coeff_fmpz(B->c + j, (slong)e[0], c);
    }
    fmpz_clear(c);
    ac_bpoly_normalise(B);
}

void ac_bpoly_homogenize(fmpz_mpoly_t F, const ac_bpoly_t B) {
    const fmpz_mpoly_ctx_struct* ctx = ac_mctx3();
    fmpz_mpoly_zero(F, ctx);
    slong d = ac_bpoly_total_degree(B);
    fmpz_t c;
    fmpz_init(c);
    ulong e[3];
    for (slong j = 0; j < B->len; j++) {
        slong dj = fmpz_poly_degree(B->c + j);
        for (slong i = 0; i <= dj; i++) {
            fmpz_poly_get_coeff_fmpz(c, B->c + j, i);
            if (fmpz_is_zero(c)) continue;
            e[0] = (ulong)i;
            e[1] = (ulong)j;
            e[2] = (ulong)(d - i - j);
            fmpz_mpoly_push_term_fmpz_ui(F, c, e, ctx);
        }
    }
    fmpz_clear(c);
    fmpz_mpoly_sort_terms(F, ctx);
    fmpz_mpoly_combine_like_terms(F, ctx);
}

/* An mpoly in x alone (variable 0 of ac_mctx2) -> fmpz_poly. */
static int mpoly_x_to_poly(fmpz_poly_t r, const fmpz_mpoly_t m) {
    const fmpz_mpoly_ctx_struct* ctx = ac_mctx2();
    fmpz_poly_zero(r);
    slong n = fmpz_mpoly_length(m, ctx);
    fmpz_t c;
    fmpz_init(c);
    ulong e[2];
    int ok = 1;
    for (slong k = 0; k < n; k++) {
        fmpz_mpoly_get_term_exp_ui(e, m, k, ctx);
        if (e[1] != 0) { ok = 0; break; }
        fmpz_mpoly_get_term_coeff_fmpz(c, m, k, ctx);
        fmpz_poly_set_coeff_fmpz(r, (slong)e[0], c);
    }
    fmpz_clear(c);
    return ok;
}

int ac_bpoly_disc_y(fmpz_poly_t d, const ac_bpoly_t B) {
    const fmpz_mpoly_ctx_struct* ctx = ac_mctx2();
    fmpz_mpoly_t f, r;
    fmpz_mpoly_init(f, ctx);
    fmpz_mpoly_init(r, ctx);
    ac_bpoly_to_mpoly(f, B);
    int ok = fmpz_mpoly_discriminant(r, f, 1, ctx) && mpoly_x_to_poly(d, r);
    fmpz_mpoly_clear(f, ctx);
    fmpz_mpoly_clear(r, ctx);
    return ok;
}

int ac_bpoly_resultant_y(fmpz_poly_t res, const ac_bpoly_t A, const ac_bpoly_t B) {
    const fmpz_mpoly_ctx_struct* ctx = ac_mctx2();
    fmpz_mpoly_t a, b, r;
    fmpz_mpoly_init(a, ctx);
    fmpz_mpoly_init(b, ctx);
    fmpz_mpoly_init(r, ctx);
    ac_bpoly_to_mpoly(a, A);
    ac_bpoly_to_mpoly(b, B);
    int ok = fmpz_mpoly_resultant(r, a, b, 1, ctx) && mpoly_x_to_poly(res, r);
    fmpz_mpoly_clear(a, ctx);
    fmpz_mpoly_clear(b, ctx);
    fmpz_mpoly_clear(r, ctx);
    return ok;
}

/* ------------------------------------------------------------------ */
/*  Expr conversion                                                    */
/* ------------------------------------------------------------------ */

int ac_bpoly_from_expr_content(ac_bpoly_t B, const Expr* f, const Expr* x, const Expr* y,
                               fmpq_t content) {
    if (!x || !y || x->type != EXPR_SYMBOL || y->type != EXPR_SYMBOL) return 0;
    if (x->data.symbol.name == y->data.symbol.name) return 0;
    VarSet vs;
    char* names[2];
    names[0] = (char*)x->data.symbol.name;
    names[1] = (char*)y->data.symbol.name;
    vs.names = names;
    vs.count = 2;
    vs.cap = 2;
    const fmpq_mpoly_ctx_struct* qctx = fb_ctx_lex(2);
    fmpq_mpoly_t q;
    fmpq_mpoly_init(q, qctx);
    int ok = fb_to_mpoly(f, q, qctx, &vs);
    if (ok) {
        /* q = content * zpoly with zpoly primitive integral. */
        const fmpz_mpoly_ctx_struct* zctx = ac_mctx2();
        fmpz_mpoly_t z;
        fmpz_mpoly_init(z, zctx);
        slong n = fmpq_mpoly_length(q, qctx);
        fmpq_t c;
        fmpq_init(c);
        fmpz_t L, t;
        fmpz_init(L);
        fmpz_init(t);
        fmpz_one(L);
        for (slong k = 0; k < n; k++) {
            fmpq_mpoly_get_term_coeff_fmpq(c, q, k, qctx);
            fmpz_lcm(L, L, fmpq_denref(c));
        }
        ulong e[2];
        for (slong k = 0; k < n; k++) {
            fmpq_mpoly_get_term_coeff_fmpq(c, q, k, qctx);
            fmpq_mpoly_get_term_exp_ui(e, q, k, qctx);
            fmpz_divexact(t, L, fmpq_denref(c));
            fmpz_mul(t, t, fmpq_numref(c));
            fmpz_mpoly_push_term_fmpz_ui(z, t, e, zctx);
        }
        fmpz_mpoly_sort_terms(z, zctx);
        fmpz_mpoly_combine_like_terms(z, zctx);
        ac_bpoly_from_mpoly(B, z);
        if (content) {
            /* z = L f;  B = z / g  =>  f = (g / L) B */
            ac_bpoly_t P;
            ac_bpoly_init(P);
            ac_bpoly_primitive(P, B);
            fmpz_t gq;
            fmpz_init(gq);
            if (P->len > 0) {
                const fmpz_poly_struct* lz = B->c + B->len - 1;
                const fmpz_poly_struct* lp = P->c + P->len - 1;
                fmpz_divexact(gq, fmpz_poly_lead(lz), fmpz_poly_lead(lp));
            } else {
                fmpz_zero(gq);
            }
            fmpq_set_fmpz_frac(content, gq, L);
            fmpz_clear(gq);
            ac_bpoly_swap(B, P);
            ac_bpoly_clear(P);
        } else {
            ac_bpoly_primitive(B, B);
        }
        fmpq_clear(c);
        fmpz_clear(L);
        fmpz_clear(t);
        fmpz_mpoly_clear(z, zctx);
    }
    fmpq_mpoly_clear(q, qctx);
    return ok;
}

int ac_bpoly_from_expr(ac_bpoly_t B, const Expr* f, const Expr* x, const Expr* y) {
    return ac_bpoly_from_expr_content(B, f, x, y, NULL);
}

void ac_bpoly_swap(ac_bpoly_t A, ac_bpoly_t B) {
    ac_bpoly_struct t = *A;
    *A = *B;
    *B = t;
}

/* c x^i y^j as an unevaluated Times. */
static Expr* monomial_expr(const fmpz_t c, const Expr* x, slong i, const Expr* y, slong j) {
    Expr* f[3];
    size_t n = 0;
    f[n++] = ac_fmpz_to_expr(c);
    if (i > 0)
        f[n++] = i == 1 ? expr_copy((Expr*)x)
                        : ac_fn(SYM_Power, 2, expr_copy((Expr*)x), expr_new_integer(i));
    if (j > 0)
        f[n++] = j == 1 ? expr_copy((Expr*)y)
                        : ac_fn(SYM_Power, 2, expr_copy((Expr*)y), expr_new_integer(j));
    return expr_new_function(expr_new_symbol(SYM_Times), f, n);
}

Expr* ac_bpoly_to_expr(const ac_bpoly_t B, const Expr* x, const Expr* y) {
    size_t cap = 0;
    for (slong j = 0; j < B->len; j++) cap += (size_t)fmpz_poly_length(B->c + j);
    if (cap == 0) return expr_new_integer(0);
    Expr** terms = mth_xmalloc(cap * sizeof(Expr*));
    size_t n = 0;
    fmpz_t c;
    fmpz_init(c);
    for (slong j = 0; j < B->len; j++) {
        slong dj = fmpz_poly_degree(B->c + j);
        for (slong i = 0; i <= dj; i++) {
            fmpz_poly_get_coeff_fmpz(c, B->c + j, i);
            if (!fmpz_is_zero(c)) terms[n++] = monomial_expr(c, x, i, y, j);
        }
    }
    fmpz_clear(c);
    Expr* s = expr_new_function(expr_new_symbol(SYM_Plus), terms, n);
    free(terms);
    return ac_eval(s);
}

Expr* ac_fmpz_poly_to_expr(const fmpz_poly_t p, const Expr* x) {
    slong d = fmpz_poly_degree(p);
    if (d < 0) return expr_new_integer(0);
    Expr** terms = mth_xmalloc((size_t)(d + 1) * sizeof(Expr*));
    size_t n = 0;
    fmpz_t c;
    fmpz_init(c);
    for (slong i = 0; i <= d; i++) {
        fmpz_poly_get_coeff_fmpz(c, p, i);
        if (!fmpz_is_zero(c)) terms[n++] = monomial_expr(c, x, i, x, 0);
    }
    fmpz_clear(c);
    Expr* s = expr_new_function(expr_new_symbol(SYM_Plus), terms, n);
    free(terms);
    return ac_eval(s);
}

Expr* ac_mpoly3_to_expr(const fmpz_mpoly_t F, const Expr* x, const Expr* y, const Expr* z) {
    const fmpz_mpoly_ctx_struct* ctx = ac_mctx3();
    slong n = fmpz_mpoly_length(F, ctx);
    if (n == 0) return expr_new_integer(0);
    Expr** terms = mth_xmalloc((size_t)n * sizeof(Expr*));
    fmpz_t c;
    fmpz_init(c);
    ulong e[3];
    for (slong k = 0; k < n; k++) {
        fmpz_mpoly_get_term_coeff_fmpz(c, F, k, ctx);
        fmpz_mpoly_get_term_exp_ui(e, F, k, ctx);
        Expr* t = monomial_expr(c, x, (slong)e[0], y, (slong)e[1]);
        if (e[2] > 0) {
            Expr* zp = e[2] == 1 ? expr_copy((Expr*)z)
                                 : ac_fn(SYM_Power, 2, expr_copy((Expr*)z), expr_new_integer((int64_t)e[2]));
            t = ac_fn(SYM_Times, 2, t, zp);
        }
        terms[k] = t;
    }
    fmpz_clear(c);
    Expr* s = expr_new_function(expr_new_symbol(SYM_Plus), terms, (size_t)n);
    free(terms);
    return ac_eval(s);
}

#endif /* USE_FLINT */
