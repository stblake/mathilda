/*
 * ac_singular.c
 * -------------
 * Singularities, genus and Newton polygons of an AlgebraicCurve (wave W1).
 *
 * FIBRE WALK.  Every interesting point of the curve lies over a root of
 *     D(x) = disc_y(f) * lc_y(f)
 * (a multiple root of f(x0, y), or a root escaping to y = infinity) or over
 * x = infinity.  D is factored over Q; each irreducible factor p is one Galois
 * class of x-values, analysed ONCE at a root alpha of p in K0 = Q(alpha) --
 * every invariant (ramification, delta, multiplicity, branch count) is the
 * same at the conjugates, so the class contributes deg p times.  Over alpha,
 * f(alpha, y) is factored over K0; each factor r of multiplicity >= 2 is a
 * class of deg r points (alpha, y0), analysed at one representative by the
 * Duval engine (ac_local.c) after extending K0 by a root of r.
 *
 * GENUS, TWO WAYS (they must agree, or the call stays unevaluated):
 *   Riemann-Hurwitz over the x-line:   2g - 2 = -2n + sum_places (e - 1)
 *   Plucker with delta invariants:      g = (d-1)(d-2)/2 - sum_P delta_P
 * The first counts ramification over every x in P^1 (y = infinity included);
 * the second the singular points of the projective closure (the line at
 * infinity included, through the charts y = 1 and x = 1).
 */
#include "ac_internal.h"
#include "ac_local.h"
#include "alg_curves.h"

#include "sym_names.h"   /* both branches register property symbols */
#ifdef USE_FLINT

#include <stdlib.h>
#include <string.h>

#include <flint/fmpz_poly_factor.h>
#include <flint/fmpq_mpoly.h>
#include <flint/qqbar.h>

#include "eval.h"
#include "flint_qqbar.h"
#include "checked_alloc.h"   /* mth_x*alloc: internal buffers never NULL */

/* ------------------------------------------------------------------ */
/*  Singular point classes                                             */
/* ------------------------------------------------------------------ */

/* A Galois class of singular points: x0 a root of p, y0 a root of r(x0, y)
 * (r with coefficients polynomials in x0, as R(t, y) over Q). */
typedef struct {
    int          chart;
    fmpz_poly_t  p;
    fmpq_mpoly_t R;          /* in ctx (t, y)                                */
    slong        rdeg;       /* deg_y R                                      */
    slong        mult;       /* multiplicity of the point                    */
    slong        delta;
    slong        branches;
} AcSingClass;

typedef struct {
    slong         n;
    AcSingClass*  c;
    fmpq_mpoly_ctx_t ctx;
} AcSingList;

static void sing_init(AcSingList* L) {
    L->n = 0;
    L->c = NULL;
    fmpq_mpoly_ctx_init(L->ctx, 2, ORD_LEX);
}

static void sing_clear(AcSingList* L) {
    for (slong i = 0; i < L->n; i++) {
        fmpz_poly_clear(L->c[i].p);
        fmpq_mpoly_clear(L->c[i].R, L->ctx);
    }
    flint_free(L->c);
    fmpq_mpoly_ctx_clear(L->ctx);
}

/* r in K0[y] -> R(t, y) */
static void kpoly_to_mpoly(fmpq_mpoly_t R, const gr_poly_t r, AcNF* K0, const fmpq_mpoly_ctx_t ctx) {
    fmpq_mpoly_zero(R, ctx);
    fmpq_poly_t c;
    fmpq_poly_init(c);
    fmpq_t q;
    fmpq_init(q);
    ulong e[2];
    for (slong k = 0; k < r->length; k++) {
        ac_nf_get_fmpq_poly(c, mth_gr_poly_coeff_srcptr(r, k, K0->K), K0);
        for (slong i = 0; i <= fmpq_poly_degree(c); i++) {
            fmpq_poly_get_coeff_fmpq(q, c, i);
            if (fmpq_is_zero(q)) continue;
            e[0] = (ulong)(K0->deg == 1 ? 0 : i);
            e[1] = (ulong)k;
            fmpq_mpoly_t mono;
            fmpq_mpoly_init(mono, ctx);
            fmpq_mpoly_set_coeff_fmpq_ui(mono, q, e, ctx);
            fmpq_mpoly_add(R, R, mono, ctx);
            fmpq_mpoly_clear(mono, ctx);
        }
    }
    fmpq_clear(q);
    fmpq_poly_clear(c);
}

static void sing_push(AcSingList* L, int chart, const fmpz_poly_t p, const gr_poly_t r,
                      AcNF* K0, slong mult, slong delta, slong branches) {
    L->c = flint_realloc(L->c, (size_t)(L->n + 1) * sizeof(AcSingClass));
    AcSingClass* s = L->c + L->n++;
    s->chart = chart;
    fmpz_poly_init(s->p);
    fmpz_poly_set(s->p, p);
    fmpq_mpoly_init(s->R, L->ctx);
    kpoly_to_mpoly(s->R, r, K0, L->ctx);
    s->rdeg = r->length - 1;
    s->mult = mult;
    s->delta = delta;
    s->branches = branches;
}

/* ------------------------------------------------------------------ */
/*  The fibre walk                                                     */
/* ------------------------------------------------------------------ */

typedef struct {
    int     want_ram;     /* accumulate ramification (incl. y = infinity)    */
    int     want_sing;    /* collect singular classes                        */
    int     only_zero;    /* analyse only the point y0 = 0                    */
    int     chart;
    AcSingFn on_sing;     /* optional: called at each singular class         */
    void*   ud;
} WalkMode;

/* Evaluate an integer bpoly at (x0, y0) in field E. */
static int bpoly_eval2(gr_ptr out, const ac_bpoly_t B, gr_srcptr x0, gr_srcptr y0, AcNF* E) {
    int st = gr_zero(out, E->K);
    gr_poly_t c;
    gr_poly_init(c, E->K);
    gr_ptr v = ac_nf_elem_new(E);
    for (slong j = B->len - 1; j >= 0; j--) {
        st |= gr_mul(out, out, y0, E->K);
        st |= gr_poly_set_fmpz_poly(c, B->c + j, E->K);
        st |= gr_poly_evaluate(v, c, x0, E->K);
        st |= gr_add(out, out, v, E->K);
    }
    ac_nf_elem_free(v, E);
    gr_poly_clear(c, E->K);
    return st;
}

/* Analyse the fibre of f over the class of roots of p.  Adds deg(p) * the
 * fibre's ramification to *ram and pushes singular classes. */
static int fibre_walk(const ac_bpoly_t f, const fmpz_poly_t p, WalkMode mode,
                      slong* ram, AcSingList* sing) {
    fmpq_poly_t mq;
    fmpq_poly_init(mq);
    fmpq_poly_set_fmpz_poly(mq, p);
    AcNF* K0 = ac_nf_new(mq);
    fmpq_poly_clear(mq);
    slong kp = fmpz_poly_degree(p);
    int st = GR_SUCCESS, ok = 1;
    gr_ptr alpha = ac_nf_elem_new(K0);
    st |= ac_nf_gen(alpha, K0);
    /* f(alpha, y) */
    gr_poly_t fa, c;
    gr_poly_init(fa, K0->K);
    gr_poly_init(c, K0->K);
    gr_ptr v = ac_nf_elem_new(K0);
    for (slong j = 0; j < f->len; j++) {
        st |= gr_poly_set_fmpz_poly(c, f->c + j, K0->K);
        st |= gr_poly_evaluate(v, c, alpha, K0->K);
        st |= gr_poly_set_coeff_scalar(fa, j, v, K0->K);
    }
    gr_poly_clear(c, K0->K);
    ac_nf_elem_free(v, K0);
    ok = st == GR_SUCCESS;
    slong n = f->len - 1;
    slong dfa = fa->length - 1;
    ac_bpoly_t fx;
    ac_bpoly_init(fx);
    ac_bpoly_deriv_x(fx, f);
    slong local_ram = 0;

    AcNFFactor fac;
    memset(&fac, 0, sizeof fac);
    if (ok && dfa >= 1) ok = ac_nf_factor(&fac, fa, K0);
    for (slong t = 0; ok && t < fac.num; t++) {
        if (fac.mult[t] < 2) continue;
        const gr_poly_struct* r = fac.fac + t;
        slong dr = r->length - 1;
        AcNF* K1 = K0;
        gr_ptr y0 = NULL, a1 = NULL, th = NULL;
        if (dr == 1) {
            y0 = ac_nf_elem_new(K0);
            ok = gr_neg(y0, mth_gr_poly_coeff_srcptr(r, 0, K0->K), K0->K) == GR_SUCCESS;
            a1 = ac_nf_elem_new(K0);
            ok = ok && gr_set(a1, alpha, K0->K) == GR_SUCCESS;
        } else {
            K1 = ac_nf_extend(K0, r, fac.norm + t, fac.shift[t], &th, &y0);
            if (!K1) { ok = 0; break; }
            a1 = ac_nf_elem_new(K1);
            ok = ac_nf_map(a1, K1, alpha, K0, th) == GR_SUCCESS;
        }
        int is_zero = gr_is_zero(y0, K1->K) == T_TRUE;
        if (ok && (!mode.only_zero || is_zero)) {
            AcLoc G;
            ac_loc_init(&G, K1);
            AcLocResult R;
            ac_locres_init(&R);
            ok = ac_loc_from_bpoly_shift(&G, f, a1, y0) && ac_loc_analyze(&R, &G);
            if (ok) ok = R.roots == fac.mult[t];
            if (ok && mode.want_ram) local_ram += dr * ac_locres_ramification(&R);
            if (ok && mode.want_sing) {
                gr_ptr w = ac_nf_elem_new(K1);
                ok = bpoly_eval2(w, fx, a1, y0, K1) == GR_SUCCESS;
                if (ok && gr_is_zero(w, K1->K) == T_TRUE) {
                    slong delta;
                    ok = ac_locres_delta(&delta, &R);
                    if (ok) sing_push(sing, mode.chart, p, r, K0, ac_loc_order(&G), delta,
                                      ac_locres_places(&R));
                    if (ok && mode.on_sing)
                        ok = mode.on_sing(mode.ud, mode.chart, f, K1, a1, y0, delta,
                                          ac_locres_ramification(&R));
                }
                ac_nf_elem_free(w, K1);
            }
            ac_locres_clear(&R);
            ac_loc_clear(&G);
        }
        ac_nf_elem_free(y0, K1);
        ac_nf_elem_free(a1, K1);
        if (K1 != K0) {
            ac_nf_elem_free(th, K1);
            ac_nf_free(K1);
        }
    }
    if (fac.num) ac_nf_factor_clear(&fac);
    /* y = infinity */
    if (ok && mode.want_ram && n - dfa >= 2) {
        AcLoc G;
        ac_loc_init(&G, K0);
        AcLocResult R;
        ac_locres_init(&R);
        ok = ac_loc_from_bpoly_inf(&G, f, alpha) && ac_loc_analyze(&R, &G);
        if (ok) ok = R.roots == n - dfa;
        if (ok) local_ram += ac_locres_ramification(&R);
        ac_locres_clear(&R);
        ac_loc_clear(&G);
    }
    if (ok) *ram += kp * local_ram;
    ac_bpoly_clear(fx);
    gr_poly_clear(fa, K0->K);
    ac_nf_elem_free(alpha, K0);
    ac_nf_free(K0);
    return ok;
}

/* The distinct irreducible factors of D (D nonzero). */
static void distinct_factors(fmpz_poly_factor_t out, const fmpz_poly_t D) {
    fmpz_poly_factor(out, D);
}

/* x^dx f(1/x, y) */
static void bpoly_reverse_x(ac_bpoly_t R, const ac_bpoly_t f) {
    slong dx = ac_bpoly_deg_x(f);
    ac_bpoly_set(R, f);
    for (slong j = 0; j < R->len; j++) fmpz_poly_reverse(R->c + j, R->c + j, dx + 1);
    ac_bpoly_normalise(R);
}

/* The charts at infinity of the projective closure of f (total degree d):
 *   Y1(z, t) = F(t, 1, z)  as a bpoly in "x" = z, "y" = t;
 *   X1(z, y) = F(1, y, z)  as a bpoly in "x" = z, "y" = y. */
void ac_charts_at_infinity(ac_bpoly_t Y1, ac_bpoly_t X1, const ac_bpoly_t f) {
    ac_charts_at_infinity_deg(Y1, X1, f, ac_bpoly_total_degree(f));
}

void ac_charts_at_infinity_deg(ac_bpoly_t Y1, ac_bpoly_t X1, const ac_bpoly_t f, slong d) {
    ac_bpoly_zero(Y1);
    ac_bpoly_zero(X1);
    fmpz_t c, o;
    fmpz_init(c);
    fmpz_init(o);
    for (slong j = 0; j < f->len; j++) {
        slong dj = fmpz_poly_degree(f->c + j);
        for (slong i = 0; i <= dj; i++) {
            fmpz_poly_get_coeff_fmpz(c, f->c + j, i);
            if (fmpz_is_zero(c)) continue;
            slong zpow = d - i - j;
            /* Y1: t^i z^zpow  -> bpoly coeff (x-exp zpow, y-exp i) */
            ac_bpoly_get_coeff(o, Y1, zpow, i);
            fmpz_add(o, o, c);
            ac_bpoly_set_coeff(Y1, zpow, i, o);
            /* X1: y^j z^zpow -> (zpow, j) */
            ac_bpoly_get_coeff(o, X1, zpow, j);
            fmpz_add(o, o, c);
            ac_bpoly_set_coeff(X1, zpow, j, o);
        }
    }
    fmpz_clear(c);
    fmpz_clear(o);
}

/* The invariants computed by one full walk. */
typedef struct {
    int    ok;
    AcSingFn on_sing;     /* optional singular-point hook                */
    void*  ud;
    slong  ram;           /* total ramification over P^1_x               */
    slong  n;             /* deg_y f                                      */
    slong  d;             /* total degree                                 */
    AcSingList sing;
} AcWalk;

static int curve_walk_ex(AcWalk* W, const ac_bpoly_t f, int want_ram, int want_sing, int skip_inf) {
    W->ram = 0;
    W->n = f->len - 1;
    W->d = ac_bpoly_total_degree(f);
    sing_init(&W->sing);
    int ok = 1;
    /* finite x */
    fmpz_poly_t D, lc;
    fmpz_poly_init(D);
    fmpz_poly_init(lc);
    ok = ac_bpoly_disc_y(D, f);
    fmpz_poly_set(lc, f->c + f->len - 1);
    fmpz_poly_mul(D, D, lc);
    if (ok && !fmpz_poly_is_zero(D) && fmpz_poly_degree(D) > 0) {
        fmpz_poly_factor_t fac;
        fmpz_poly_factor_init(fac);
        distinct_factors(fac, D);
        WalkMode m = { want_ram, want_sing, 0, AC_CHART_AFFINE, W->on_sing, W->ud };
        fmpz_poly_t disc, qt, rm;
        fmpz_poly_init(disc);
        fmpz_poly_init(qt);
        fmpz_poly_init(rm);
        ok = ac_bpoly_disc_y(disc, f);
        for (slong i = 0; ok && i < fac->num; i++) {
            const fmpz_poly_struct* p = fac->p + i;
            /* SIMPLE BRANCH POINT SHORTCUT.  If p divides disc_y(f) exactly
             * once and not lc_y(f), then at each root alpha of p
             *     1 = v_alpha(disc) = 2 delta + sum (e - 1)
             * forces delta = 0 and one place with e = 2: the fibre holds one
             * smooth simple branch point.  No number field is needed -- the
             * common case for every generic factor of the discriminant. */
            fmpz_poly_divrem(qt, rm, lc, p);
            int p_divides_lc = fmpz_poly_is_zero(rm);
            fmpz_poly_divrem(qt, rm, disc, p);
            int once = fmpz_poly_is_zero(rm);
            if (once) {
                fmpz_poly_divrem(qt, rm, qt, p);
                once = !fmpz_poly_is_zero(rm);
            }
            if (!p_divides_lc && once) {
                W->ram += fmpz_poly_degree(p);
                continue;
            }
            ok = fibre_walk(f, p, m, &W->ram, &W->sing);
        }
        fmpz_poly_clear(disc);
        fmpz_poly_clear(qt);
        fmpz_poly_clear(rm);
        fmpz_poly_factor_clear(fac);
    }
    fmpz_poly_clear(D);
    fmpz_poly_clear(lc);
    /* x = infinity: ramification only */
    if (ok && want_ram && !skip_inf) {
        ac_bpoly_t fr;
        ac_bpoly_init(fr);
        bpoly_reverse_x(fr, f);
        fmpz_poly_t px;
        fmpz_poly_init(px);
        fmpz_poly_set_coeff_si(px, 1, 1);
        WalkMode m = { 1, 0, 0, AC_CHART_AFFINE, NULL, NULL };
        ok = fibre_walk(fr, px, m, &W->ram, &W->sing);
        fmpz_poly_clear(px);
        ac_bpoly_clear(fr);
    }
    /* singular points at infinity */
    if (ok && want_sing) {
        ac_bpoly_t Y1, X1;
        ac_bpoly_init(Y1);
        ac_bpoly_init(X1);
        ac_charts_at_infinity(Y1, X1, f);
        fmpz_poly_t pz;
        fmpz_poly_init(pz);
        fmpz_poly_set_coeff_si(pz, 1, 1);
        if (Y1->len >= 3) {   /* a multiple root needs t-degree >= 2 */
            WalkMode m = { 0, 1, 0, AC_CHART_INF_Y1, W->on_sing, W->ud };
            ok = fibre_walk(Y1, pz, m, &W->ram, &W->sing);
        }
        if (ok && X1->len >= 3) {
            WalkMode m = { 0, 1, 1, AC_CHART_INF_X1, W->on_sing, W->ud };
            ok = fibre_walk(X1, pz, m, &W->ram, &W->sing);
        }
        fmpz_poly_clear(pz);
        ac_bpoly_clear(Y1);
        ac_bpoly_clear(X1);
    }
    W->ok = ok;
    return ok;
}

static int curve_walk(AcWalk* W, const ac_bpoly_t f, int want_ram, int want_sing) {
    return curve_walk_ex(W, f, want_ram, want_sing, 0);
}

int ac_finite_ramification(const ac_bpoly_t f, slong* ram) {
    AcWalk W;
    memset(&W, 0, sizeof W);
    int ok = curve_walk_ex(&W, f, 1, 0, 1);
    sing_clear(&W.sing);
    if (ok) *ram = W.ram;
    return ok;
}

int ac_walk_singular_points(const ac_bpoly_t f, AcSingFn fn, void* ud) {
    AcWalk W;
    memset(&W, 0, sizeof W);
    W.on_sing = fn;
    W.ud = ud;
    int ok = curve_walk(&W, f, 0, 1);
    sing_clear(&W.sing);
    return ok;
}

/* ------------------------------------------------------------------ */
/*  Exact coordinates                                                  */
/* ------------------------------------------------------------------ */

/* The points of a class, as qqbar pairs (x0, y0). */
static slong class_points(qqbar_ptr* xs, qqbar_ptr* ys, const AcSingClass* s,
                          const fmpq_mpoly_ctx_t ctx) {
    slong kp = fmpz_poly_degree(s->p);
    qqbar_ptr al = _qqbar_vec_init(kp);
    qqbar_roots_fmpz_poly(al, s->p, QQBAR_ROOTS_IRREDUCIBLE);
    slong total = kp * s->rdeg;
    *xs = _qqbar_vec_init(total);
    *ys = _qqbar_vec_init(total);
    slong np = 0;
    /* coefficient polynomials R_k(t) */
    slong dy = s->rdeg;
    fmpq_poly_struct* Rk = flint_malloc((size_t)(dy + 1) * sizeof(fmpq_poly_struct));
    for (slong k = 0; k <= dy; k++) fmpq_poly_init(Rk + k);
    {
        slong nt = fmpq_mpoly_length(s->R, ctx);
        fmpq_t q;
        fmpq_init(q);
        ulong e[2];
        for (slong i = 0; i < nt; i++) {
            fmpq_mpoly_get_term_coeff_fmpq(q, s->R, i, ctx);
            fmpq_mpoly_get_term_exp_ui(e, s->R, i, ctx);
            fmpq_poly_set_coeff_fmpq(Rk + e[1], (slong)e[0], q);
        }
        fmpq_clear(q);
    }
    /* y0 rational in x0 (deg_y R == 1): y0 = -R_0(x0)/R_1(x0) directly, no
     * norm, root isolation or matching -- the common case. */
    if (dy == 1) {
        qqbar_t num, den;
        qqbar_init(num);
        qqbar_init(den);
        for (slong a = 0; a < kp; a++) {
            qqbar_evaluate_fmpq_poly(num, Rk + 0, al + a);
            qqbar_evaluate_fmpq_poly(den, Rk + 1, al + a);
            if (qqbar_is_zero(den)) continue;
            qqbar_div((*ys) + np, num, den);
            qqbar_neg((*ys) + np, (*ys) + np);
            qqbar_set((*xs) + np, al + a);
            np++;
        }
        qqbar_clear(num);
        qqbar_clear(den);
        for (slong k = 0; k <= dy; k++) fmpq_poly_clear(Rk + k);
        flint_free(Rk);
        _qqbar_vec_clear(al, kp);
        return np;
    }
    /* candidate y-values: roots of the norm Res_t(p(t), R(t, y)) */
    qqbar_ptr cand = NULL;
    slong ncand = 0;
    if (dy >= 1) {
        if (kp == 1) {
            /* R has rational coefficients after substituting the rational x0 */
            fmpq_poly_t ry;
            fmpq_poly_init(ry);
            qqbar_t cv;
            qqbar_init(cv);
            for (slong k = 0; k <= dy; k++) {
                qqbar_evaluate_fmpq_poly(cv, Rk + k, al + 0);
                fmpq_t q;
                fmpq_init(q);
                qqbar_get_fmpq(q, cv);
                fmpq_poly_set_coeff_fmpq(ry, k, q);
                fmpq_clear(q);
            }
            fmpz_poly_t rz;
            fmpz_poly_init(rz);
            fmpq_poly_get_numerator(rz, ry);
            ncand = fmpz_poly_degree(rz);
            cand = _qqbar_vec_init(ncand);
            qqbar_roots_fmpz_poly(cand, rz, 0);
            fmpz_poly_clear(rz);
            qqbar_clear(cv);
            fmpq_poly_clear(ry);
        } else {
            fmpq_mpoly_t P, Res;
            fmpq_mpoly_init(P, ctx);
            fmpq_mpoly_init(Res, ctx);
            ulong e[2];
            for (slong i = 0; i <= fmpz_poly_degree(s->p); i++) {
                fmpq_t q;
                fmpq_init(q);
                fmpz_poly_get_coeff_fmpz(fmpq_numref(q), s->p, i);
                e[0] = (ulong)i; e[1] = 0;
                if (!fmpq_is_zero(q)) fmpq_mpoly_set_coeff_fmpq_ui(P, q, e, ctx);
                fmpq_clear(q);
            }
            if (fmpq_mpoly_resultant(Res, P, s->R, 0, ctx)) {
                fmpq_poly_t N;
                fmpq_poly_init(N);
                slong nt = fmpq_mpoly_length(Res, ctx);
                fmpq_t q;
                fmpq_init(q);
                for (slong i = 0; i < nt; i++) {
                    fmpq_mpoly_get_term_coeff_fmpq(q, Res, i, ctx);
                    fmpq_mpoly_get_term_exp_ui(e, Res, i, ctx);
                    fmpq_poly_set_coeff_fmpq(N, (slong)e[1], q);
                }
                fmpq_clear(q);
                /* squarefree part */
                fmpq_poly_t dN, g;
                fmpq_poly_init(dN);
                fmpq_poly_init(g);
                fmpq_poly_derivative(dN, N);
                fmpq_poly_gcd(g, N, dN);
                fmpq_poly_div(N, N, g);
                fmpz_poly_t Nz;
                fmpz_poly_init(Nz);
                fmpq_poly_get_numerator(Nz, N);
                ncand = fmpz_poly_degree(Nz);
                if (ncand > 0) {
                    cand = _qqbar_vec_init(ncand);
                    qqbar_roots_fmpz_poly(cand, Nz, 0);
                }
                fmpz_poly_clear(Nz);
                fmpq_poly_clear(dN);
                fmpq_poly_clear(g);
                fmpq_poly_clear(N);
            }
            fmpq_mpoly_clear(P, ctx);
            fmpq_mpoly_clear(Res, ctx);
        }
    }
    qqbar_t acc, cv, pw;
    qqbar_init(acc);
    qqbar_init(cv);
    qqbar_init(pw);
    for (slong a = 0; a < kp; a++) {
        for (slong b = 0; b < ncand && np < total; b++) {
            /* R(alpha_a, cand_b) == 0 ? */
            qqbar_zero(acc);
            qqbar_one(pw);
            for (slong k = 0; k <= dy; k++) {
                qqbar_evaluate_fmpq_poly(cv, Rk + k, al + a);
                qqbar_mul(cv, cv, pw);
                qqbar_add(acc, acc, cv);
                qqbar_mul(pw, pw, cand + b);
            }
            if (qqbar_is_zero(acc)) {
                qqbar_set((*xs) + np, al + a);
                qqbar_set((*ys) + np, cand + b);
                np++;
            }
        }
    }
    qqbar_clear(acc);
    qqbar_clear(cv);
    qqbar_clear(pw);
    if (cand) _qqbar_vec_clear(cand, ncand);
    for (slong k = 0; k <= dy; k++) fmpq_poly_clear(Rk + k);
    flint_free(Rk);
    _qqbar_vec_clear(al, kp);
    return np;
}

static Expr* sing_point_expr(const AcSingClass* s, const qqbar_t x0, const qqbar_t y0) {
    Expr* coords[3];
    switch (s->chart) {
    case AC_CHART_AFFINE:
        coords[0] = flint_qqbar_get_expr(x0);
        coords[1] = flint_qqbar_get_expr(y0);
        coords[2] = expr_new_integer(1);
        break;
    case AC_CHART_INF_Y1:          /* [t0 : 1 : 0], t0 = y0 of the chart */
        coords[0] = flint_qqbar_get_expr(y0);
        coords[1] = expr_new_integer(1);
        coords[2] = expr_new_integer(0);
        break;
    default:                        /* [1 : 0 : 0] */
        coords[0] = expr_new_integer(1);
        coords[1] = expr_new_integer(0);
        coords[2] = expr_new_integer(0);
        break;
    }
    Expr* rules[4];
    rules[0] = ac_srule("Point", ac_list(coords, 3));
    rules[1] = ac_srule("Multiplicity", expr_new_integer((int64_t)s->mult));
    rules[2] = ac_srule("Delta", expr_new_integer((int64_t)s->delta));
    rules[3] = ac_srule("Branches", expr_new_integer((int64_t)s->branches));
    return ac_eval(expr_new_function(expr_new_symbol(SYM_Association), rules, 4));
}

static Expr* sing_list_expr(const AcSingList* L) {
    size_t cap = 0;
    for (slong i = 0; i < L->n; i++) cap += (size_t)(fmpz_poly_degree(L->c[i].p) * L->c[i].rdeg);
    Expr** items = mth_xmalloc((cap > 0 ? cap : 1) * sizeof(Expr*));
    size_t k = 0;
    int ok = 1;
    for (slong i = 0; i < L->n && ok; i++) {
        qqbar_ptr xs, ys;
        slong want = fmpz_poly_degree(L->c[i].p) * L->c[i].rdeg;
        slong np = class_points(&xs, &ys, L->c + i, L->ctx);
        if (np != want) ok = 0;
        for (slong j = 0; j < np && ok; j++) items[k++] = sing_point_expr(L->c + i, xs + j, ys + j);
        _qqbar_vec_clear(xs, want);
        _qqbar_vec_clear(ys, want);
    }
    if (!ok) {
        for (size_t i = 0; i < k; i++) expr_free(items[i]);
        free(items);
        return NULL;
    }
    Expr* l = ac_list(items, k);
    free(items);
    return l;
}

/* The exact projective coordinates {x, y, z} of every point of a Galois class
 * (chart, x0 a root of p, y0 a root of r over K0 = Q(x0)); NULL on failure. */
Expr* ac_class_coordinates(int chart, const fmpz_poly_t p, const gr_poly_t r, AcNF* K0) {
    AcSingList L;
    sing_init(&L);
    sing_push(&L, chart, p, r, K0, 0, 0, 0);
    qqbar_ptr xs, ys;
    slong want = fmpz_poly_degree(p) * L.c[0].rdeg;
    slong np = class_points(&xs, &ys, L.c + 0, L.ctx);
    Expr* out = NULL;
    if (np == want) {
        Expr** pts = mth_xmalloc((size_t)(np > 0 ? np : 1) * sizeof(Expr*));
        for (slong j = 0; j < np; j++) {
            Expr* a = sing_point_expr(L.c + 0, xs + j, ys + j);   /* an Association */
            Expr* pt = ac_eval(ac_fn(SYM_Lookup, 2, a, expr_new_string("Point")));
            pts[j] = pt;
        }
        out = ac_list(pts, (size_t)np);
        free(pts);
    }
    _qqbar_vec_clear(xs, want);
    _qqbar_vec_clear(ys, want);
    sing_clear(&L);
    return out;
}

/* ------------------------------------------------------------------ */
/*  Properties                                                         */
/* ------------------------------------------------------------------ */

static int require_abs_irred(AcCurve* c, const char* head) {
    Expr* q = ac_apply_property(c, "AbsolutelyIrreducibleQ");
    int ok = q && q->type == EXPR_SYMBOL && q->data.symbol.name == SYM_True;
    if (q && !ok) {
        char* s = ac_str(c->key->data.function.args[0]);
        ac_msg(ac_call_head(head), "absirr", "%s is not absolutely irreducible; the invariant is defined for each component separately.", s);
        free(s);
    }
    if (q) expr_free(q);
    return ok;
}

static Expr* prop_singularities(AcCurve* c, Expr* const* r, size_t n) {
    (void)r; (void)n;
    Expr* v = ac_slot_get(c, AC_SLOT_SINGULARITIES);
    if (v) return v;
    AcWalk W;
    memset(&W, 0, sizeof W);
    if (!curve_walk(&W, c->f, 0, 1)) {
        sing_clear(&W.sing);
        ac_msg(SYM_AlgebraicCurveSingularities, "fail", "%s", "The local analysis failed.");
        return NULL;
    }
    Expr* out = sing_list_expr(&W.sing);
    sing_clear(&W.sing);
    if (!out) {
        ac_msg(SYM_AlgebraicCurveSingularities, "fail", "%s", "The exact singular points could not be isolated.");
        return NULL;
    }
    return ac_slot_set(c, AC_SLOT_SINGULARITIES, out);
}

/* Riemann-Hurwitz over the x-line: 2g - 2 = -2n + sum_places (e - 1). */
static int genus_riemann_hurwitz(AcCurve* c, slong* g) {
    AcWalk W;
    memset(&W, 0, sizeof W);
    int ok = curve_walk(&W, c->f, 1, 0);
    sing_clear(&W.sing);
    if (!ok || W.ram % 2 != 0) return 0;
    *g = W.ram / 2 - W.n + 1;
    return *g >= 0;
}

/* Plucker: g = (d - 1)(d - 2)/2 - sum over singular points of delta. */
static int genus_plucker(AcCurve* c, slong* g) {
    AcWalk W;
    memset(&W, 0, sizeof W);
    int ok = curve_walk(&W, c->f, 0, 1);
    slong sum_delta = 0;
    for (slong i = 0; ok && i < W.sing.n; i++)
        sum_delta += fmpz_poly_degree(W.sing.c[i].p) * W.sing.c[i].rdeg * W.sing.c[i].delta;
    sing_clear(&W.sing);
    if (!ok) return 0;
    *g = (W.d - 1) * (W.d - 2) / 2 - sum_delta;
    return *g >= 0;
}

static Expr* genus_by(AcCurve* c, const char* head, int (*route)(AcCurve*, slong*)) {
    if (!require_abs_irred(c, head)) return NULL;
    slong g;
    if (!route(c, &g)) {
        ac_msg(head, "fail", "%s", "The local analysis failed.");
        return NULL;
    }
    return expr_new_integer((int64_t)g);
}

static Expr* prop_genus_rh(AcCurve* c, Expr* const* r, size_t n) {
    (void)r; (void)n;
    return genus_by(c, "AlgebraicCurveGenus`RiemannHurwitz", genus_riemann_hurwitz);
}

static Expr* prop_genus_plucker(AcCurve* c, Expr* const* r, size_t n) {
    (void)r; (void)n;
    return genus_by(c, "AlgebraicCurveGenus`Plucker", genus_plucker);
}

/* Automatic: both routes, which must agree. */
static Expr* prop_genus(AcCurve* c, Expr* const* r, size_t n) {
    (void)r; (void)n;
    Expr* v = ac_slot_get(c, AC_SLOT_GENUS);
    if (v) return v;
    if (!require_abs_irred(c, SYM_AlgebraicCurveGenus)) return NULL;
    slong grh = -1, gd = -2;
    if (!genus_riemann_hurwitz(c, &grh) || !genus_plucker(c, &gd)) {
        ac_msg(SYM_AlgebraicCurveGenus, "fail", "%s", "The local analysis failed.");
        return NULL;
    }
    if (grh != gd) {
        ac_msg(SYM_AlgebraicCurveGenus, "intern",
               "Internal inconsistency: Riemann-Hurwitz gives %ld, the delta invariants give %ld.",
               (long)grh, (long)gd);
        return NULL;
    }
    return ac_slot_set(c, AC_SLOT_GENUS, expr_new_integer((int64_t)grh));
}

/* "GenusCertificate": both routes, for tests and diagnostics. */
static Expr* prop_genus_routes(AcCurve* c, Expr* const* r, size_t n) {
    (void)r; (void)n;
    if (!require_abs_irred(c, SYM_AlgebraicCurveGenus)) return NULL;
    slong grh = -1, gd = -1;
    if (!genus_riemann_hurwitz(c, &grh) || !genus_plucker(c, &gd)) return NULL;
    Expr* rules[2];
    rules[0] = ac_srule("RiemannHurwitz", expr_new_integer((int64_t)grh));
    rules[1] = ac_srule("Plucker", expr_new_integer((int64_t)gd));
    return ac_eval(expr_new_function(expr_new_symbol(SYM_Association), rules, 2));
}

/* NewtonPolygon[c, {x, x0}]: the lower convex hull of the support of
 * f(x0 + u, y) in the (y-exponent, u-exponent) plane. */
static Expr* prop_newton_polygon(AcCurve* c, Expr* const* r, size_t n) {
    if (n != 1 || !ac_is_head(r[0], SYM_List) || r[0]->data.function.arg_count != 2 ||
        r[0]->data.function.args[0]->type != EXPR_SYMBOL ||
        r[0]->data.function.args[0]->data.symbol.name != c->x->data.symbol.name) {
        if (n == 1) {
            char* s = ac_str(r[0]);
            ac_msg(SYM_NewtonPolygon, "pt", "%s is not a point specification {x, x0} in the curve's first variable.", s);
            free(s);
        }
        return NULL;
    }
    const Expr* x0 = r[0]->data.function.args[1];
    /* x0 = Infinity: x^dx f(1/x, y) at 0 */
    int at_inf = ac_is_head(x0, SYM_DirectedInfinity) ||
                 (x0->type == EXPR_SYMBOL && x0->data.symbol.name == SYM_Infinity);
    ac_bpoly_t f;
    ac_bpoly_init(f);
    fmpz_poly_t p;
    fmpz_poly_init(p);
    int ok = 1;
    if (at_inf) {
        bpoly_reverse_x(f, c->f);
        fmpz_poly_set_coeff_si(p, 1, 1);
    } else {
        ac_bpoly_set(f, c->f);
        fmpq_t q;
        fmpq_init(q);
        if (ac_expr_to_fmpq(x0, q)) {
            fmpz_poly_set_coeff_fmpz(p, 1, fmpq_denref(q));
            fmpz_neg(fmpq_numref(q), fmpq_numref(q));
            fmpz_poly_set_coeff_fmpz(p, 0, fmpq_numref(q));
        } else {
            /* algebraic x0: its minimal polynomial (the polygon is the same at
             * every conjugate) */
            Expr* t = expr_new_symbol("$ACMinPolyVar");
            Expr* mp = ac_eval(ac_fn(SYM_MinimalPolynomial, 2, expr_copy((Expr*)x0), expr_copy(t)));
            ac_bpoly_t B;
            ac_bpoly_init(B);
            Expr* y = expr_new_symbol("$ACMinPolyDummy");
            ok = mp && ac_bpoly_from_expr(B, mp, t, y) && B->len == 1 &&
                 fmpz_poly_degree(B->c + 0) >= 1;
            if (ok) fmpz_poly_set(p, B->c + 0);
            ac_bpoly_clear(B);
            if (mp) expr_free(mp);
            expr_free(t);
            expr_free(y);
        }
        fmpq_clear(q);
    }
    Expr* out = NULL;
    if (ok) {
        fmpq_poly_t mq;
        fmpq_poly_init(mq);
        fmpq_poly_set_fmpz_poly(mq, p);
        AcNF* K = ac_nf_new(mq);
        fmpq_poly_clear(mq);
        gr_ptr a = ac_nf_elem_new(K), z = ac_nf_elem_new(K);
        AcLoc G;
        ac_loc_init(&G, K);
        if (ac_nf_gen(a, K) == GR_SUCCESS && gr_zero(z, K->K) == GR_SUCCESS &&
            ac_loc_from_bpoly_shift(&G, f, a, z)) {
            slong *vj, *vi;
            slong k = ac_loc_newton_polygon(&G, &vj, &vi);
            Expr** verts = mth_xmalloc((size_t)(k > 0 ? k : 1) * sizeof(Expr*));
            for (slong t = 0; t < k; t++)
                verts[t] = ac_list((Expr*[]){ expr_new_integer(vj[t]), expr_new_integer(vi[t]) }, 2);
            Expr** ex = mth_xmalloc((size_t)(k > 0 ? k : 1) * sizeof(Expr*));
            Expr** ct = mth_xmalloc((size_t)(k > 0 ? k : 1) * sizeof(Expr*));
            for (slong t = 0; t + 1 < k; t++) {
                fmpq_t s;
                fmpq_init(s);
                fmpq_set_si(s, vi[t] - vi[t + 1], (ulong)(vj[t + 1] - vj[t]));
                ex[t] = ac_fmpq_to_expr(s);
                ct[t] = expr_new_integer(vj[t + 1] - vj[t]);
                fmpq_clear(s);
            }
            Expr* rules[3];
            rules[0] = ac_srule("Vertices", ac_list(verts, (size_t)k));
            rules[1] = ac_srule("Exponents", ac_list(ex, (size_t)(k > 0 ? k - 1 : 0)));
            rules[2] = ac_srule("Multiplicities", ac_list(ct, (size_t)(k > 0 ? k - 1 : 0)));
            out = ac_eval(expr_new_function(expr_new_symbol(SYM_Association), rules, 3));
            free(verts);
            free(ex);
            free(ct);
            flint_free(vj);
            flint_free(vi);
        }
        ac_loc_clear(&G);
        ac_nf_elem_free(a, K);
        ac_nf_elem_free(z, K);
        ac_nf_free(K);
    } else {
        char* s = ac_str(x0);
        ac_msg(SYM_NewtonPolygon, "pt", "%s is not an exact algebraic number or Infinity.", s);
        free(s);
    }
    fmpz_poly_clear(p);
    ac_bpoly_clear(f);
    return out;
}

#define AC_DOC_CURVE_ARG \
    "The curve c is an AlgebraicCurve[f, {x, y}] (affine) or AlgebraicCurve[F, {x, y, z}] (projective) " \
    "object; equivalently the curve may be given as the two arguments f, {x, y} (or F, {x, y, z}), where " \
    "f is a polynomial with rational coefficients, irreducible over the rationals and of positive degree " \
    "in y. "

static const char* DOC_SING =
    "AlgebraicCurveSingularities[c] gives the singular points of the projective closure of the plane curve c. "
    AC_DOC_CURVE_ARG
    "The result is a list with one Association per singular point (Galois-conjugate points are listed "
    "individually), with keys: \"Point\" -> {x0, y0, z0}, the projective coordinates with exact algebraic "
    "entries (Root objects or radicals), normalised to z0 = 1 for affine points and to {t, 1, 0} or "
    "{1, 0, 0} for points on the line at infinity; \"Multiplicity\" -> m, the order of the defining "
    "polynomial at the point; \"Delta\" -> d, the delta invariant (the number of double points the "
    "singularity absorbs, so that the genus is (deg - 1)(deg - 2)/2 minus the sum of the deltas); "
    "\"Branches\" -> r, the number of analytic branches through the point over the complex numbers. "
    "Affine candidates are the roots of the y-discriminant times the leading coefficient, analysed once per "
    "irreducible factor over Q; points at infinity are analysed in the charts y = 1 and x = 1. The local "
    "data come from Duval's rational Newton-Puiseux algorithm over exact number fields: delta = (S - R)/2, "
    "where S is the sum of the contact orders v(y_i - y_j) over ordered pairs of Puiseux roots through the "
    "point and R the sum of (e - 1) over its places. The same as c[\"Singularities\"]. Messages: ::fail "
    "when the exact analysis cannot complete.";

static const char* DOC_GENUS =
    "AlgebraicCurveGenus[c] gives the geometric genus of the absolutely irreducible plane curve c: the genus "
    "of its normalisation, the compact Riemann surface of the function field Q(x)[y]/(f). "
    AC_DOC_CURVE_ARG
    "The curve must be irreducible over the algebraic closure (c[\"AbsolutelyIrreducibleQ\"]); otherwise "
    "::absirr is issued and the call stays unevaluated. Option Method: Automatic (default) computes the "
    "genus by both independent methods below and returns it only if they agree (an internal inconsistency "
    "gives ::intern and no answer); \"RiemannHurwitz\" uses the ramification of the projection (x, y) -> x "
    "only, 2g - 2 = -2n + sum over all places over P^1 of (e - 1), n the degree in y; \"Plucker\" uses the "
    "singularities only, g = (d - 1)(d - 2)/2 - sum of delta invariants, d the total degree. Each method is "
    "also the head AlgebraicCurveGenus`RiemannHurwitz / AlgebraicCurveGenus`Plucker. A simple branch "
    "point (a factor dividing the discriminant exactly once) is recognised without any number-field "
    "computation. The same as c[\"Genus\"]; c[\"GenusCertificate\"] returns both values.";

static const char* DOC_GENUS_RH =
    "AlgebraicCurveGenus`RiemannHurwitz[c] gives the geometric genus of the absolutely irreducible curve c "
    "by the Riemann-Hurwitz formula for the projection (x, y) -> x of degree n = deg_y f: "
    "2g - 2 = -2n + sum of (e_P - 1) over all places P lying over every point of the projective x-line. "
    AC_DOC_CURVE_ARG
    "Ramification is found over each root of disc_y(f) lc_y(f) (one representative per Galois class, "
    "weighted by the degree of its factor), over x = Infinity, and in each fibre also at y = Infinity, by "
    "Duval's rational Newton-Puiseux algorithm: a rational branch reached through Newton-polygon edges of "
    "slopes m_k/q_k and characteristic factors of degrees d_k is a class of prod d_k places of ramification "
    "prod q_k. Factors dividing the discriminant once are simple branch points and need no field arithmetic. "
    "Equivalent to AlgebraicCurveGenus[c, Method -> \"RiemannHurwitz\"]; it never consults the singular "
    "points, so it is an independent check of AlgebraicCurveGenus`Plucker.";

static const char* DOC_GENUS_PL =
    "AlgebraicCurveGenus`Plucker[c] gives the geometric genus of the absolutely irreducible curve c by the "
    "Plucker (genus-degree) formula g = (d - 1)(d - 2)/2 - sum of delta_P over the singular points P of "
    "the projective closure, d the total degree. "
    AC_DOC_CURVE_ARG
    "Singular points and their delta invariants are those of AlgebraicCurveSingularities: affine points "
    "over the roots of disc_y(f) lc_y(f) where f_x also vanishes, and points at infinity in the charts "
    "y = 1 and x = 1, each analysed exactly by Duval's Newton-Puiseux algorithm (delta from the contact "
    "orders of the Puiseux roots). Equivalent to AlgebraicCurveGenus[c, Method -> \"Plucker\"]; it never "
    "consults the ramification at x = Infinity or y = Infinity, so it is an independent check of "
    "AlgebraicCurveGenus`RiemannHurwitz.";

static const char* DOC_NEWTON =
    "NewtonPolygon[c, {x, x0}] gives the Newton polygon of the curve c at the vertical line x = x0, the "
    "lower convex hull of the support of f(x0 + u, y) in the plane of exponents (j, i) of y^j u^i. "
    AC_DOC_CURVE_ARG
    "x must be the curve's first variable; x0 is an exact rational, an exact algebraic number (Sqrt[2], "
    "I, Root[...]: the polygon is the same at every Galois conjugate, so only its minimal polynomial is "
    "used) or Infinity (x^dx f(1/x, y) at 0). The result is an Association: \"Vertices\" -> the hull "
    "vertices {j, i} from left to right; \"Exponents\" -> for each edge the common leading exponent "
    "s = -(slope) of the Puiseux roots y ~ c (x - x0)^s it carries (s > 0: roots tending to 0, s = 0: "
    "roots tending to a nonzero value, s < 0: roots tending to Infinity); \"Multiplicities\" -> the "
    "number of roots on each edge (its horizontal length). The same as c[\"NewtonPolygon\", {x, x0}]. "
    "Messages: ::pt for a point that is not {x, x0} with an exact x0.";

void ac_singular_register(void) {
    ac_register_property("Singularities", SYM_AlgebraicCurveSingularities, prop_singularities, 0, 0, DOC_SING);
    ac_register_property("Genus", SYM_AlgebraicCurveGenus, prop_genus, 0, 0, DOC_GENUS);
    ac_register_method("Genus", SYM_AlgebraicCurveGenus, "RiemannHurwitz", prop_genus_rh, DOC_GENUS_RH);
    ac_register_method("Genus", SYM_AlgebraicCurveGenus, "Plucker", prop_genus_plucker, DOC_GENUS_PL);
    ac_register_property("GenusCertificate", NULL, prop_genus_routes, 0, 0, NULL);
    ac_register_property("NewtonPolygon", SYM_NewtonPolygon, prop_newton_polygon, 1, 1, DOC_NEWTON);
}

#else /* !USE_FLINT */

void ac_singular_register(void) {
    ac_register_property("Singularities", SYM_AlgebraicCurveSingularities, NULL, 0, 0,
        "AlgebraicCurveSingularities[c] gives the singular points of the projective closure of the curve c.");
    ac_register_property("Genus", SYM_AlgebraicCurveGenus, NULL, 0, 0,
        "AlgebraicCurveGenus[c] gives the geometric genus of the curve c.");
    ac_register_property("NewtonPolygon", SYM_NewtonPolygon, NULL, 1, 1,
        "NewtonPolygon[c, {x, x0}] gives the Newton polygon of the curve c at x = x0.");
    ac_register_method("Genus", SYM_AlgebraicCurveGenus, "RiemannHurwitz", NULL,
        "AlgebraicCurveGenus`RiemannHurwitz[c] gives the genus of c by the Riemann-Hurwitz formula.");
    ac_register_method("Genus", SYM_AlgebraicCurveGenus, "Plucker", NULL,
        "AlgebraicCurveGenus`Plucker[c] gives the genus of c by the genus-degree formula.");
}

#endif /* USE_FLINT */
