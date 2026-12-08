/*
 * ac_intbasis.c
 * -------------
 * IntegralBasis: a basis of the integral closure of Q[x] in the function field
 * Q(x)[y]/(f), as a free Q[x]-module.
 *
 * MONIC MODEL.  With a = lc_y(f) and w = a y, g(x, w) = a^(n-1) f(x, w/a) is
 * monic in w with integer coefficients, and w is integral; the basis is
 * computed in w and reported in y (w -> a y).
 *
 * VAN HOEIJ (J. Symbolic Comput. 18 (1994)).  The basis is built triangular,
 * b_d = (w^d + lower terms) / D_d with D_0 | D_1 | ... :  starting from
 * b_d = w b_(d-1), for each prime p of Q[x] whose square divides disc_w(g),
 * the element is divided by p as long as some
 *     (b_d + sum_(i<d) c_i(x) b_i) / p,   deg c_i < deg p,
 * is integral at p.  Integrality at p means v_T >= 0 on every branch over the
 * roots of p; with the Puiseux branches x = alpha + gamma T^e, w = w(T) of
 * g (one per Galois class, ac_fibre_branches), the condition on the rational
 * coefficients of the c_i is linear: the numerator must vanish to order
 * e * v_p(D_d p).  The greedy choice yields an integral basis (van Hoeij,
 * Theorem 1).
 *
 * CERTIFICATE.  The index of Z[x][w] in the maximal order is prod D_i, and
 *     deg disc_w(g) = 2 sum deg D_i + sum over finite places of (e - 1),
 * the Dedekind relation; the ramification is computed independently by the
 * Riemann-Hurwitz walk (ac_singular.c), and a mismatch is ::intern.
 */
#include "ac_internal.h"
#include "ac_local.h"
#include "ac_linalg.h"
#include "alg_curves.h"

#include "sym_names.h"   /* both branches register property symbols */
#ifdef USE_FLINT

#include <stdlib.h>
#include <string.h>

#include <flint/fmpq_mpoly.h>
#include <flint/fmpz_poly_factor.h>

#include "eval.h"
#include "core.h"     /* tc_deadline_passed / tc_note_deadline */

typedef struct {
    slong              n;        /* deg_w g                                 */
    fmpq_mpoly_ctx_t   ctx;      /* (x, w)                                  */
    fmpq_mpoly_struct* N;        /* numerators                               */
    fmpz_poly_struct*  D;        /* denominators                             */
} IBasis;

/* ---- one integrality step at a prime ----------------------------------- */

typedef struct {
    IBasis*  B;
    slong    d;           /* the element being improved                    */
    slong    dp;          /* deg p                                         */
    slong    k;           /* target: divisible by p^k                       */
    const fmpz_poly_struct* Dd;   /* D_d                                   */
    AcQRows  rows;
    int      ok;
} StepCtx;

/* Series of an fmpq_mpoly in (x, w) at x = X(T), w = W(T), mod T^n. */
static int mpoly_series(gr_poly_t out, const fmpq_mpoly_t P, const fmpq_mpoly_ctx_t ctx,
                        gr_poly_struct* PX, gr_poly_struct* PW, slong n, AcNF* F) {
    gr_ctx_struct* K = F->K;
    int st = gr_poly_zero(out, K);
    gr_poly_t t;
    gr_poly_init(t, K);
    gr_ptr c = ac_nf_elem_new(F);
    fmpq_t q;
    fmpq_init(q);
    ulong e[2];
    slong nt = fmpq_mpoly_length(P, ctx);
    for (slong i = 0; i < nt; i++) {
        fmpq_mpoly_get_term_coeff_fmpq(q, P, i, ctx);
        fmpq_mpoly_get_term_exp_ui(e, P, i, ctx);
        st |= gr_poly_mullow(t, PX + e[0], PW + e[1], n, K);
        st |= gr_set_fmpq(c, q, K);
        st |= gr_poly_mul_scalar(t, t, c, K);
        st |= gr_poly_add(out, out, t, K);
    }
    fmpq_clear(q);
    ac_nf_elem_free(c, F);
    gr_poly_clear(t, K);
    return st == GR_SUCCESS;
}

static int step_branch(void* ud, const AcBranchData* b) {
    StepCtx* S = ud;
    IBasis* B = S->B;
    AcNF* F = b->F;
    gr_ctx_struct* K = F->K;
    if (b->inf_y) return 0;                  /* g is monic: no such branch */
    slong prec = b->e * S->k;                 /* vanishing order required   */
    if (prec > b->prec) return 0;
    int st = GR_SUCCESS;
    /* X = alpha + gamma T^e, W = w0 + v */
    gr_poly_t X, W;
    gr_poly_init(X, K);
    gr_poly_init(W, K);
    st |= gr_poly_set_scalar(X, b->carry[0], K);
    st |= gr_poly_set_coeff_scalar(X, b->e, b->gamma, K);
    st |= gr_poly_set(W, b->v, K);
    if (W->length == 0) st |= gr_poly_set_scalar(W, b->carry[1], K);
    else st |= gr_add(gr_poly_coeff_ptr(W, 0, K), gr_poly_coeff_ptr(W, 0, K), b->carry[1], K);
    st |= gr_poly_truncate(W, W, prec, K);
    /* power tables */
    slong mx = 0, mw = 0;
    for (slong i = 0; i <= S->d; i++) {
        mx = FLINT_MAX(mx, fmpq_mpoly_degree_si(B->N + i, 0, B->ctx));
        mw = FLINT_MAX(mw, fmpq_mpoly_degree_si(B->N + i, 1, B->ctx));
    }
    mx += fmpz_poly_degree(S->Dd) + S->dp + 1;
    gr_poly_struct* PX = flint_malloc((size_t)(mx + 1) * sizeof(gr_poly_struct));
    gr_poly_struct* PW = flint_malloc((size_t)(mw + 1) * sizeof(gr_poly_struct));
    for (slong i = 0; i <= mx; i++) {
        gr_poly_init(PX + i, K);
        if (i == 0) st |= gr_poly_one(PX, K);
        else st |= gr_poly_mullow(PX + i, PX + i - 1, X, prec, K);
    }
    for (slong i = 0; i <= mw; i++) {
        gr_poly_init(PW + i, K);
        if (i == 0) st |= gr_poly_one(PW, K);
        else st |= gr_poly_mullow(PW + i, PW + i - 1, W, prec, K);
    }
    /* columns: c_(i,t) for i < d, t < dp, then the constant (N_d) */
    slong nu = S->d * S->dp;
    gr_poly_struct* col = flint_malloc((size_t)(nu + 1) * sizeof(gr_poly_struct));
    for (slong j = 0; j <= nu; j++) gr_poly_init(col + j, K);
    int ok = 1;
    gr_poly_t M, Q;
    gr_poly_init(M, K);
    gr_poly_init(Q, K);
    fmpz_poly_t qq, rr;
    fmpz_poly_init(qq);
    fmpz_poly_init(rr);
    for (slong i = 0; i < S->d && ok; i++) {
        /* x^t N_i (D_d / D_i) */
        fmpz_poly_divrem(qq, rr, S->Dd, B->D + i);
        ok = ok && mpoly_series(M, B->N + i, B->ctx, PX, PW, prec, F) &&
             ac_series_compose_fmpz(Q, qq, X, prec, F);
        st |= gr_poly_mullow(M, M, Q, prec, K);
        for (slong t = 0; t < S->dp; t++)
            st |= gr_poly_mullow(col + i * S->dp + t, M, PX + t, prec, K);
    }
    ok = ok && mpoly_series(col + nu, B->N + S->d, B->ctx, PX, PW, prec, F);
    fmpz_poly_clear(qq);
    fmpz_poly_clear(rr);
    gr_srcptr* coef = flint_malloc((size_t)(nu + 1) * sizeof(gr_srcptr));
    gr_ptr zero = ac_nf_elem_new(F);
    st |= gr_zero(zero, K);
    for (slong s = 0; ok && s < prec; s++) {
        for (slong j = 0; j <= nu; j++)
            coef[j] = s < col[j].length ? gr_poly_coeff_srcptr(col + j, s, K) : zero;
        acq_add_field_equation(&S->rows, coef, F);
    }
    ac_nf_elem_free(zero, F);
    flint_free(coef);
    for (slong j = 0; j <= nu; j++) gr_poly_clear(col + j, K);
    flint_free(col);
    gr_poly_clear(M, K);
    gr_poly_clear(Q, K);
    for (slong i = 0; i <= mx; i++) gr_poly_clear(PX + i, K);
    for (slong i = 0; i <= mw; i++) gr_poly_clear(PW + i, K);
    flint_free(PX);
    flint_free(PW);
    gr_poly_clear(X, K);
    gr_poly_clear(W, K);
    return ok && st == GR_SUCCESS;
}

/* Try to divide b_d by p once more; 1 if it was, 0 if not, -1 on failure. */
static int try_divide(IBasis* B, const ac_bpoly_t g, slong d, const fmpz_poly_t p) {
    StepCtx S;
    memset(&S, 0, sizeof S);
    S.B = B;
    S.d = d;
    S.dp = fmpz_poly_degree(p);
    S.Dd = B->D + d;
    /* k = v_p(D_d) + 1 */
    fmpz_poly_t t, q, r;
    fmpz_poly_init(t);
    fmpz_poly_init(q);
    fmpz_poly_init(r);
    fmpz_poly_set(t, B->D + d);
    slong k = 1;
    for (;;) {
        fmpz_poly_divrem(q, r, t, p);
        if (!fmpz_poly_is_zero(r)) break;
        fmpz_poly_swap(t, q);
        k++;
    }
    S.k = k;
    slong nu = d * S.dp;
    acq_init(&S.rows, nu + 1);
    int res = -1;
    if (ac_fibre_branches(g, p, B->n * k + 1, step_branch, &S)) {
        fmpq_mat_t Nm;
        slong dim = acq_nullspace(Nm, &S.rows);
        res = 0;
        for (slong col = 0; col < dim && !res; col++) {
            const fmpq* last = fmpq_mat_entry(Nm, nu, col);
            if (fmpq_is_zero(last)) continue;
            /* normalise the constant column to 1 and update b_d */
            fmpq_t sc, cf;
            fmpq_init(sc);
            fmpq_init(cf);
            fmpq_inv(sc, last);
            fmpq_mpoly_t acc, term;
            fmpq_mpoly_init(acc, B->ctx);
            fmpq_mpoly_init(term, B->ctx);
            fmpq_mpoly_set(acc, B->N + d, B->ctx);
            fmpz_poly_t quo, rem;
            fmpz_poly_init(quo);
            fmpz_poly_init(rem);
            for (slong i = 0; i < d; i++) {
                fmpz_poly_divrem(quo, rem, B->D + d, B->D + i);
                /* c_i(x) * (D_d / D_i) as mpoly in x */
                fmpq_mpoly_t ci;
                fmpq_mpoly_init(ci, B->ctx);
                ulong e[2] = {0, 0};
                for (slong tt = 0; tt < S.dp; tt++) {
                    fmpq_mul(cf, fmpq_mat_entry(Nm, i * S.dp + tt, col), sc);
                    if (fmpq_is_zero(cf)) continue;
                    e[0] = (ulong)tt;
                    fmpq_mpoly_zero(term, B->ctx);
                    fmpq_mpoly_set_coeff_fmpq_ui(term, cf, e, B->ctx);
                    fmpq_mpoly_add(ci, ci, term, B->ctx);
                }
                fmpq_mpoly_zero(term, B->ctx);
                for (slong tt = 0; tt <= fmpz_poly_degree(quo); tt++) {
                    fmpq_t z;
                    fmpq_init(z);
                    fmpz_poly_get_coeff_fmpz(fmpq_numref(z), quo, tt);
                    e[0] = (ulong)tt;
                    if (!fmpq_is_zero(z)) {
                        fmpq_mpoly_t mono;
                        fmpq_mpoly_init(mono, B->ctx);
                        fmpq_mpoly_set_coeff_fmpq_ui(mono, z, e, B->ctx);
                        fmpq_mpoly_add(term, term, mono, B->ctx);
                        fmpq_mpoly_clear(mono, B->ctx);
                    }
                    fmpq_clear(z);
                }
                fmpq_mpoly_mul(ci, ci, term, B->ctx);
                fmpq_mpoly_mul(ci, ci, B->N + i, B->ctx);
                fmpq_mpoly_add(acc, acc, ci, B->ctx);
                fmpq_mpoly_clear(ci, B->ctx);
            }
            fmpq_mpoly_swap(B->N + d, acc, B->ctx);
            fmpz_poly_mul(B->D + d, B->D + d, p);
            fmpz_poly_clear(quo);
            fmpz_poly_clear(rem);
            fmpq_mpoly_clear(acc, B->ctx);
            fmpq_mpoly_clear(term, B->ctx);
            fmpq_clear(sc);
            fmpq_clear(cf);
            res = 1;
        }
        fmpq_mat_clear(Nm);
    }
    acq_clear(&S.rows);
    fmpz_poly_clear(t);
    fmpz_poly_clear(q);
    fmpz_poly_clear(r);
    return res;
}

/* g = a^(n-1) f(x, w/a), a = lc_y(f). */
static void monic_model(ac_bpoly_t g, const ac_bpoly_t f) {
    slong n = f->len - 1;
    const fmpz_poly_struct* a = f->c + n;
    ac_bpoly_set(g, f);
    fmpz_poly_t pw;
    fmpz_poly_init(pw);
    for (slong j = 0; j <= n; j++) {
        fmpz_poly_pow(pw, a, (ulong)(n > j + 1 ? n - 1 - j : 0));
        if (j <= n - 1) fmpz_poly_mul(g->c + j, f->c + j, pw);
        else fmpz_poly_one(g->c + j);
    }
    fmpz_poly_clear(pw);
}

/* Compute the basis once and cache it as exact data (returns an owned copy): a List of pairs
 * {N_d(x, y), D_d(x)} with b_d = N_d / D_d, N_d a polynomial with rational
 * coefficients (expanded, in y -- not in the monic-model variable w = a y)
 * and D_d in Z[x].  NULL after a message on failure. */
static Expr* integral_basis_data(AcCurve* c) {
    Expr* v = ac_slot_get(c, AC_SLOT_INTEGRAL_BASIS_DATA);
    if (v) return v;
    const char* H = ac_call_head(SYM_IntegralBasis);
    ac_bpoly_t g;
    ac_bpoly_init(g);
    monic_model(g, c->f);
    IBasis B;
    B.n = g->len - 1;
    fmpq_mpoly_ctx_init(B.ctx, 2, ORD_LEX);
    B.N = flint_malloc((size_t)B.n * sizeof(fmpq_mpoly_struct));
    B.D = flint_malloc((size_t)B.n * sizeof(fmpz_poly_struct));
    ulong e[2];
    for (slong d = 0; d < B.n; d++) {
        fmpq_mpoly_init(B.N + d, B.ctx);
        fmpz_poly_init(B.D + d);
        fmpz_poly_one(B.D + d);
        e[0] = 0;
        e[1] = (ulong)d;
        fmpq_t one;
        fmpq_init(one);
        fmpq_one(one);
        fmpq_mpoly_set_coeff_fmpq_ui(B.N + d, one, e, B.ctx);
        fmpq_clear(one);
    }
    int ok = 1, timed_out = 0;
    fmpz_poly_t disc;
    fmpz_poly_init(disc);
    ok = ac_bpoly_disc_y(disc, g);
    fmpz_poly_factor_t fac;
    fmpz_poly_factor_init(fac);
    if (ok && fmpz_poly_degree(disc) > 0) fmpz_poly_factor(fac, disc);
    for (slong d = 1; ok && d < B.n; d++) {
        /* b_d = w b_(d-1): numerator w N_(d-1), denominator D_(d-1) */
        fmpq_mpoly_t w;
        fmpq_mpoly_init(w, B.ctx);
        fmpq_mpoly_gen(w, 1, B.ctx);
        fmpq_mpoly_mul(B.N + d, B.N + d - 1, w, B.ctx);
        fmpq_mpoly_clear(w, B.ctx);
        fmpz_poly_set(B.D + d, B.D + d - 1);
        for (slong i = 0; ok && i < fac->num; i++) {
            if (fac->exp[i] < 2) continue;
            slong vmax = fac->exp[i] / 2;      /* the index exponent at p is <= v_p(disc)/2 */
            for (slong guard = 0; guard <= vmax; guard++) {
                /* a TimeConstrained deadline: clean return (locals freed
                 * below), the evaluator raises the abort at its next poll */
                if (tc_deadline_passed()) { tc_note_deadline(); timed_out = 1; ok = 0; break; }
                int rr = try_divide(&B, g, d, fac->p + i);
                if (rr < 0) { ok = 0; break; }
                if (rr == 0) break;
            }
        }
    }
    /* certificate */
    slong sumdeg = 0;
    for (slong d = 0; d < B.n; d++) sumdeg += fmpz_poly_degree(B.D + d);
    slong ram = -1;
    if (ok) ok = ac_finite_ramification(g, &ram);
    if (ok && fmpz_poly_degree(disc) - 2 * sumdeg != ram) {
        ac_msg(H, "intern", "Internal inconsistency: index degree %ld, discriminant degree %ld, finite ramification %ld.",
               (long)sumdeg, (long)fmpz_poly_degree(disc), (long)ram);
        ok = 0;
    } else if (!ok && !timed_out) {
        ac_msg(H, "fail", "%s", "The integral basis computation failed.");
    }
    Expr* out = NULL;
    if (ok) {
        /* w -> a y */
        Expr* ae = ac_fmpz_poly_to_expr(c->f->c + c->f->len - 1, c->x);
        Expr** items = malloc((size_t)B.n * sizeof(Expr*));
        fmpq_t q;
        fmpq_init(q);
        for (slong d = 0; d < B.n; d++) {
            slong nt = fmpq_mpoly_length(B.N + d, B.ctx);
            Expr** terms = malloc((size_t)(nt > 0 ? nt : 1) * sizeof(Expr*));
            for (slong t = 0; t < nt; t++) {
                fmpq_mpoly_get_term_coeff_fmpq(q, B.N + d, t, B.ctx);
                fmpq_mpoly_get_term_exp_ui(e, B.N + d, t, B.ctx);
                terms[t] = ac_fn(SYM_Times, 3, ac_fmpq_to_expr(q),
                    ac_fn(SYM_Power, 2, expr_copy((Expr*)c->x), expr_new_integer((int64_t)e[0])),
                    ac_fn(SYM_Power, 2, ac_fn(SYM_Times, 2, expr_copy(ae), expr_copy((Expr*)c->y)),
                          expr_new_integer((int64_t)e[1])));
            }
            Expr* num = ac_eval(ac_fn(SYM_Expand, 1, expr_new_function(expr_new_symbol(SYM_Plus), terms, (size_t)nt)));
            free(terms);
            Expr* den = ac_fmpz_poly_to_expr(B.D + d, c->x);
            items[d] = ac_fn(SYM_List, 2, num, den);
        }
        fmpq_clear(q);
        expr_free(ae);
        out = ac_list(items, (size_t)B.n);
        free(items);
    }
    fmpz_poly_factor_clear(fac);
    fmpz_poly_clear(disc);
    for (slong d = 0; d < B.n; d++) {
        fmpq_mpoly_clear(B.N + d, B.ctx);
        fmpz_poly_clear(B.D + d);
    }
    flint_free(B.N);
    flint_free(B.D);
    fmpq_mpoly_ctx_clear(B.ctx);
    ac_bpoly_clear(g);
    return out ? ac_slot_set(c, AC_SLOT_INTEGRAL_BASIS_DATA, out) : NULL;
}

/* An optional trailing Modulus -> p: 0 when absent, the prime when given, -1
 * after a message on a malformed option. */
static int64_t modulus_option(Expr* const* r, size_t n, const char* H) {
    if (n == 0) return 0;
    const Expr* o = r[0];
    if (n == 1 && (ac_is_head(o, SYM_Rule) || ac_is_head(o, SYM_RuleDelayed)) &&
        o->data.function.arg_count == 2 &&
        o->data.function.args[0]->type == EXPR_SYMBOL &&
        o->data.function.args[0]->data.symbol.name == SYM_Modulus) {
        const Expr* v = o->data.function.args[1];
        if (v->type == EXPR_INTEGER && v->data.integer == 0) return 0;   /* Modulus -> 0: Q */
        if (v->type == EXPR_INTEGER && v->data.integer >= 2 && v->data.integer < ((int64_t)1 << 62))
            return v->data.integer;
        char* s = ac_str(v);
        ac_msg(H, "modp", "The modulus %s should be 0 or a prime.", s);
        free(s);
        return -1;
    }
    char* s = ac_str(o);
    ac_msg(H, "optx", "Unknown option %s; the only option is Modulus -> p.", s);
    free(s);
    return -1;
}

static Expr* prop_integral_basis_data(AcCurve* c, Expr* const* r, size_t n) {
    const char* H = ac_call_head(SYM_IntegralBasis);
    int64_t p = modulus_option(r, n, H);
    if (p < 0) return NULL;
    if (p > 0) return ac_integral_basis_data_mod(c, (ulong)p, H);
    return integral_basis_data(c);   /* owned */
}

/* {N_d, D_d} pairs -> the functions N_d / D_d. */
static Expr* basis_from_data(Expr* data) {
    size_t len = data->data.function.arg_count;
    Expr** items = malloc((len > 0 ? len : 1) * sizeof(Expr*));
    for (size_t d = 0; d < len; d++) {
        Expr* pr = data->data.function.args[d];
        items[d] = ac_eval(ac_fn(SYM_Times, 2, expr_copy(pr->data.function.args[0]),
                                 ac_fn(SYM_Power, 2, expr_copy(pr->data.function.args[1]),
                                       expr_new_integer(-1))));
    }
    Expr* out = ac_list(items, len);
    free(items);
    expr_free(data);
    return out;
}

static Expr* prop_integral_basis(AcCurve* c, Expr* const* r, size_t n) {
    const char* H = ac_call_head(SYM_IntegralBasis);
    int64_t p = modulus_option(r, n, H);
    if (p < 0) return NULL;
    if (p > 0) {
        Expr* data = ac_integral_basis_data_mod(c, (ulong)p, H);
        return data ? basis_from_data(data) : NULL;
    }
    Expr* v = ac_slot_get(c, AC_SLOT_INTEGRAL_BASIS);
    if (v) return v;
    Expr* data = integral_basis_data(c);   /* owned copy */
    if (!data) return NULL;
    return ac_slot_set(c, AC_SLOT_INTEGRAL_BASIS, basis_from_data(data));
}

static const char* DOC_IB =
    "IntegralBasis[c] gives an integral basis of the function field of the plane curve c: a list of n "
    "functions b_0 = 1, b_1, ..., b_(n-1) (n the degree of f in y) forming a basis, as a free module over "
    "Q[x], of the integral closure of Q[x] in Q(x)[y]/(f) -- the functions with no poles over the finite "
    "x-line. The curve c is an AlgebraicCurve[f, {x, y}] or AlgebraicCurve[F, {x, y, z}] object, or the "
    "two arguments f, {x, y}; f is a polynomial with rational coefficients, irreducible over the rationals. "
    "The basis is triangular, b_d = (a^d y^d + lower powers of y) / D_d(x) with D_0 | D_1 | ... and "
    "a = lc_y(f) (y itself is integral only when f is monic in y; the computation runs in the monic "
    "model w = a y). Algorithm (van Hoeij 1994): b_d starts as w b_(d-1) and, for each prime p of Q[x] whose "
    "square divides the discriminant, is replaced by (b_d + sum c_i b_i)/p, deg c_i < deg p, while some "
    "choice keeps it integral at every Puiseux branch over the roots of p -- an exact linear condition on "
    "the rational coefficients, written at one branch per Galois class (Duval's rational Newton-Puiseux "
    "over exact number fields). The result is certified by the Dedekind relation deg disc_w = "
    "2 sum deg D_i + (ramification over the finite x-line), the ramification computed independently "
    "(::intern on a mismatch). Corresponds to Maple's algcurves[integral_basis]. The same as "
    "c[\"IntegralBasis\"]. IntegralBasis[c, Modulus -> p] gives the integral basis of the curve reduced mod "
    "the prime p > deg_y f (GF(p)[x] in place of Q[x]; coefficients 0..p-1): the same algorithm over GF(p^k) "
    "residue fields, certified by the tame Dedekind relation; ::modp when p is not prime, p <= deg_y f, the "
    "leading coefficient in y vanishes mod p, or f is not squarefree mod p.";

void ac_intbasis_register(void) {
    ac_register_property("IntegralBasis", SYM_IntegralBasis, prop_integral_basis, 0, 1, DOC_IB);
    /* c["IntegralBasisData"]: the same basis as exact {N_d(x, y), D_d(x)} pairs,
     * for consumers that need the numerators and denominators apart (Trager). */
    ac_register_property("IntegralBasisData", NULL, prop_integral_basis_data, 0, 1, NULL);
}

#else /* !USE_FLINT */

void ac_intbasis_register(void) {
    ac_register_property("IntegralBasis", SYM_IntegralBasis, NULL, 0, 0,
        "IntegralBasis[c] gives an integral basis of the function field of the curve c.");
}

#endif /* USE_FLINT */
