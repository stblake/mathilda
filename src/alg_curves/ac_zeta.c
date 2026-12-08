/*
 * ac_zeta.c
 * ---------
 * Rational places of a curve over finite fields: c["PlaceCounts", r, Modulus -> p]
 * is {N_1, ..., N_r}, N_k the number of places of degree 1 of the function field
 * GF(p^k)(x)[y]/(f mod p) -- the points of the smooth projective model over
 * GF(p^k).  From N_1..N_g the L-polynomial of the zeta function follows by
 * Newton's identities, and h = L(1) is the order of the degree-0 class group
 * Jac(C)(GF(p)) (Weil); Trager's torsion test (src/internal/trager,
 * TorsionModP.m) reads the order of a residue divisor off h.
 *
 * COUNTING.  The places over each x0 in P^1(GF(q)), q = p^k:
 *   - an ORDINARY fibre (x0 finite, lc_y f(x0) != 0, disc_y f(x0) != 0) has one
 *     place per simple root of f(x0, y), and the degree-1 places are the roots
 *     in GF(q) (fq_nmod_poly_roots);
 *   - every other fibre -- the finitely many roots of lc * disc, and x0 = oo
 *     (the fibre over 0 of x^dx f(1/x, y)) -- goes through Duval's rational
 *     Puiseux expansions over GF(q) (ac_branches_at_point with an
 *     AC_NF_KIND_FQ field): at each root y0 in GF(q) of f(x0, y), and at y = oo
 *     when deg_y f(x0, y) < deg_y f.  A rational branch class whose expansion
 *     needs no extension of GF(q) is exactly one place of degree 1; a class
 *     that extends the field is a place of higher degree (not counted).
 * p > deg_y f keeps every ramification tame, where Duval's algorithm holds as
 * in characteristic 0.  The curve should be absolutely irreducible mod p (the
 * caller's good-prime test); otherwise the counts are those of the
 * normalisation of a reducible curve.
 */
#include "ac_internal.h"
#include "ac_local.h"
#include "alg_curves.h"

#include "sym_names.h"
#ifdef USE_FLINT

#include <stdlib.h>
#include <string.h>

#include <flint/nmod_poly.h>
#include <flint/fq_nmod.h>
#include <flint/fq_nmod_poly.h>
#include <flint/fq_nmod_poly_factor.h>
#include <flint/ulong_extras.h>

#include "eval.h"
#include "core.h"

typedef struct { slong n; slong kdeg; } ZCount;

static int zc_branch(void* ud, const AcBranchData* b) {
    ZCount* Z = ud;
    if (b->F->deg == Z->kdeg) Z->n++;
    return 1;
}

/* The element of GF(q) (q = p^k) with base-p digits of i. */
static void fq_from_index(gr_ptr a, ulong i, AcNF* K) {
    nmod_poly_struct* e = (nmod_poly_struct*)a;
    nmod_poly_zero(e);
    for (slong t = 0; i > 0; t++, i /= K->p) nmod_poly_set_coeff_ui(e, t, i % K->p);
}

/* Degree-1 places over x0 at a non-ordinary fibre of f (x0 in K). */
static int bad_fibre_count(const ac_bpoly_t f, AcNF* K, gr_srcptr x0, slong* out) {
    gr_ctx_struct* R = K->K;
    slong n = f->len - 1;
    int st = GR_SUCCESS;
    gr_poly_t c, fa;
    gr_poly_init(c, R);
    gr_poly_init(fa, R);
    gr_ptr v = ac_nf_elem_new(K);
    for (slong j = 0; j <= n; j++) {
        st |= gr_poly_set_fmpz_poly(c, f->c + j, R);
        st |= gr_poly_evaluate(v, c, x0, R);
        st |= gr_poly_set_coeff_scalar(fa, j, v, R);
    }
    int ok = st == GR_SUCCESS;
    ZCount Z = {0, K->deg};
    if (ok && fa->length >= 2) {
        /* the distinct roots y0 in GF(q) */
        fq_nmod_poly_t P;
        fq_nmod_poly_init(P, K->fq);
        for (slong j = 0; j < fa->length; j++)
            fq_nmod_poly_set_coeff(P, j, (const fq_nmod_struct*)gr_poly_coeff_srcptr(fa, j, R), K->fq);
        fq_nmod_poly_factor_t rt;
        fq_nmod_poly_factor_init(rt, K->fq);
        fq_nmod_poly_roots(rt, P, 0, K->fq);
        gr_ptr y0 = ac_nf_elem_new(K);
        for (slong i = 0; ok && i < rt->num; i++) {
            /* rt->poly + i = y - y0, monic */
            fq_nmod_poly_get_coeff((fq_nmod_struct*)y0, rt->poly + i, 0, K->fq);
            fq_nmod_neg((fq_nmod_struct*)y0, (fq_nmod_struct*)y0, K->fq);
            ok = ac_branches_at_point(f, K, x0, y0, NULL, 0, 2, 0, zc_branch, &Z);
        }
        ac_nf_elem_free(y0, K);
        fq_nmod_poly_factor_clear(rt, K->fq);
        fq_nmod_poly_clear(P, K->fq);
    }
    /* y = infinity over x0 */
    if (ok && fa->length - 1 < n) {
        gr_ptr zero = ac_nf_elem_new(K);
        ok = gr_zero(zero, R) == GR_SUCCESS &&
             ac_branches_at_point(f, K, x0, zero, NULL, 0, 2, 1, zc_branch, &Z);
        ac_nf_elem_free(zero, K);
    }
    ac_nf_elem_free(v, K);
    gr_poly_clear(c, R);
    gr_poly_clear(fa, R);
    *out = Z.n;
    return ok;
}

/* x^dx f(1/x, y): the chart of x = oo (its fibre over x = 0). */
static void reverse_x(ac_bpoly_t R, const ac_bpoly_t f) {
    slong dx = ac_bpoly_deg_x(f);
    ac_bpoly_set(R, f);
    for (slong j = 0; j < f->len; j++) {
        fmpz_poly_t t;
        fmpz_poly_init(t);
        fmpz_poly_set(t, f->c + j);
        fmpz_poly_reverse(R->c + j, t, dx + 1);
        fmpz_poly_clear(t);
    }
}

int ac_place_counts(const ac_bpoly_t f, ulong p, slong rmax, slong* N) {
    slong n = f->len - 1;
    fmpz_poly_t discz;
    fmpz_poly_init(discz);
    int ok = ac_bpoly_disc_y(discz, f);
    nmod_poly_t bad, lc;
    nmod_poly_init(bad, p);
    nmod_poly_init(lc, p);
    if (ok) {
        fmpz_poly_get_nmod_poly(bad, discz);
        fmpz_poly_get_nmod_poly(lc, f->c + n);
        nmod_poly_mul(bad, bad, lc);
        if (nmod_poly_is_zero(bad)) ok = 0;   /* not squarefree mod p */
    }
    fmpz_poly_clear(discz);
    ac_bpoly_t finv;
    ac_bpoly_init(finv);
    reverse_x(finv, f);
    for (slong k = 1; ok && k <= rmax; k++) {
        AcNF* K;
        {
            fq_nmod_ctx_t tmp;
            fq_nmod_ctx_init_ui(tmp, p, k, "t");
            K = ac_nf_new_fq(p, fq_nmod_ctx_modulus(tmp));
            fq_nmod_ctx_clear(tmp);
        }
        gr_ctx_struct* R = K->K;
        ulong q = n_pow(p, (ulong)k);
        slong count = 0;
        gr_ptr x0 = ac_nf_elem_new(K), v = ac_nf_elem_new(K);
        gr_poly_t c;
        gr_poly_init(c, R);
        fq_nmod_poly_t P;
        fq_nmod_poly_init(P, K->fq);
        fq_nmod_poly_factor_t rt;
        fq_nmod_poly_factor_init(rt, K->fq);
        for (ulong i = 0; ok && i < q; i++) {
            if ((i & 255) == 255 && tc_deadline_passed()) { tc_note_deadline(); ok = 0; break; }
            fq_from_index(x0, i, K);
            /* ordinary? lc * disc at x0 */
            int st = GR_SUCCESS;
            {
                gr_poly_t bq;
                gr_poly_init(bq, R);
                for (slong t = 0; t <= nmod_poly_degree(bad); t++)
                    st |= gr_poly_set_coeff_ui(bq, t, nmod_poly_get_coeff_ui(bad, t), R);
                st |= gr_poly_evaluate(v, bq, x0, R);
                gr_poly_clear(bq, R);
            }
            if (st != GR_SUCCESS) { ok = 0; break; }
            if (gr_is_zero(v, R) == T_TRUE) {
                slong m;
                ok = bad_fibre_count(f, K, x0, &m);
                count += m;
                continue;
            }
            fq_nmod_poly_zero(P, K->fq);
            for (slong j = 0; j <= n; j++) {
                st |= gr_poly_set_fmpz_poly(c, f->c + j, R);
                st |= gr_poly_evaluate(v, c, x0, R);
                fq_nmod_poly_set_coeff(P, j, (const fq_nmod_struct*)v, K->fq);
            }
            if (st != GR_SUCCESS) { ok = 0; break; }
            fq_nmod_poly_roots(rt, P, 0, K->fq);
            count += rt->num;
            /* reset the root list for the next fibre */
            fq_nmod_poly_factor_clear(rt, K->fq);
            fq_nmod_poly_factor_init(rt, K->fq);
        }
        /* x = infinity */
        if (ok) {
            slong m;
            ok = gr_zero(x0, R) == GR_SUCCESS && bad_fibre_count(finv, K, x0, &m);
            count += m;
        }
        fq_nmod_poly_factor_clear(rt, K->fq);
        fq_nmod_poly_clear(P, K->fq);
        gr_poly_clear(c, R);
        ac_nf_elem_free(x0, K);
        ac_nf_elem_free(v, K);
        ac_nf_free(K);
        N[k - 1] = count;
    }
    ac_bpoly_clear(finv);
    nmod_poly_clear(bad);
    nmod_poly_clear(lc);
    return ok;
}

/* c["PlaceCounts", r, Modulus -> p] */
static Expr* prop_place_counts(AcCurve* c, Expr* const* r, size_t n) {
    const char* H = ac_call_head(SYM_AlgebraicCurve);
    if (n != 2 || r[0]->type != EXPR_INTEGER || r[0]->data.integer < 1 || r[0]->data.integer > 12 ||
        !(ac_is_head(r[1], SYM_Rule) && r[1]->data.function.arg_count == 2 &&
          r[1]->data.function.args[0]->type == EXPR_SYMBOL &&
          r[1]->data.function.args[0]->data.symbol.name == SYM_Modulus &&
          r[1]->data.function.args[1]->type == EXPR_INTEGER)) {
        ac_msg(H, "pcnt", "%s", "PlaceCounts takes a count 1 <= r <= 12 and Modulus -> p.");
        return NULL;
    }
    slong rmax = (slong)r[0]->data.integer;
    int64_t pp = r[1]->data.function.args[1]->data.integer;
    slong deg = c->f->len - 1;
    if (pp < 2 || pp >= ((int64_t)1 << 31) || !n_is_prime((ulong)pp) || pp <= deg) {
        ac_msg(H, "modp", "The modulus %lld must be a prime exceeding the degree %ld in %s.",
               (long long)pp, (long)deg, c->y->data.symbol.name);
        return NULL;
    }
    /* q^rmax fibres: keep it bounded */
    double work = 1.0;
    for (slong k = 0; k < rmax; k++) work *= (double)pp;
    if (work > 4.0e7) {
        ac_msg(H, "pcnt", "%s", "PlaceCounts: p^r exceeds the enumeration bound 4*10^7.");
        return NULL;
    }
    slong* N = flint_calloc((size_t)rmax, sizeof(slong));
    int ok = ac_place_counts(c->f, (ulong)pp, rmax, N);
    Expr* out = NULL;
    if (ok) {
        Expr** items = malloc((size_t)rmax * sizeof(Expr*));
        for (slong k = 0; k < rmax; k++) items[k] = expr_new_integer((int64_t)N[k]);
        out = ac_list(items, (size_t)rmax);
        free(items);
    } else if (!tc_deadline_passed()) {
        ac_msg(H, "modp", "The curve is not squarefree in %s mod %lld, or the place count failed.",
               c->y->data.symbol.name, (long long)pp);
    }
    flint_free(N);
    return out;
}

void ac_zeta_register(void) {
    ac_register_property("PlaceCounts", NULL, prop_place_counts, 2, 2, NULL);
}

#else

void ac_zeta_register(void) {}

#endif /* USE_FLINT */
