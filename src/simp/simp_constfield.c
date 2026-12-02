/* simp_constfield.c -- the number field of an expression's constant algebraic
 * numbers, built exactly as a tower (see simp_constfield.h).
 *
 * Representation.  The field after j generators is K_j = Q(theta_j), theta_j
 * an algebraic integer with monic integral minimal polynomial M_j; K_0 = Q is
 * written Q[t]/(t) (theta_0 = 0).  An element is an fmpq_poly of degree
 * < n_j = [K_j : Q], reduced modulo M_j.  Adding the generator a with
 * irreducible polynomial h over K_j (degree e) gives
 *
 *     theta_{j+1} = d (a + s theta_j),
 *
 * s a small integer for which the norm below is squarefree and d the least
 * integer making the minimal polynomial integral; every stored image is then
 * composed with theta_j's expression in theta_{j+1}.
 *
 * The algebra K[y]/(F) for F monic over K is held in the basis theta^i y^j
 * (i < n, j < deg F); multiplication by phi = y + s theta is an explicit
 * rational matrix.  Its characteristic polynomial is the norm
 * Res_t(M(t), F(z - s t, t)) of Trager's factorisation, and the powers of phi
 * give, by one inverse, the minimal polynomial of phi and the coordinates of
 * theta and y in powers of phi.
 *
 * Numerics only ever choose between finitely many exact candidates (which
 * irreducible factor vanishes at the atom), on arb balls: the candidates are
 * coprime polynomials, so at a high enough precision exactly one ball contains
 * zero; a candidate is accepted only then.  Values are taken from the atoms'
 * own expressions (principal branches), so a real expression is evaluated in
 * real arithmetic and a radicand on the negative axis keeps an exact zero
 * imaginary part. */

#include "simp_constfield.h"
#include "simp_internal.h"
#include "sym_names.h"
#include "eval.h"
#include "common.h"
#include "core.h"
#include "arithmetic.h"
#include "symtab.h"
#include "attr.h"
#include "radrat.h"          /* simp_constant_field (Internal`ConstantFieldDecide) */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* AlgebraicNumber[g, {c0..}] -> Sum c_k g^k (no FLINT needed). */
Expr* cf_expand_algebraic_numbers(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    if (head_is(e, SYM_AlgebraicNumber) && e->data.function.arg_count == 2 &&
        head_is(e->data.function.args[1], SYM_List)) {
        const Expr* g = e->data.function.args[0];
        const Expr* L = e->data.function.args[1];
        size_t k = L->data.function.arg_count;
        Expr** t = malloc((k ? k : 1) * sizeof(Expr*));
        for (size_t i = 0; i < k; i++)
            t[i] = expr_new_function(expr_new_symbol(SYM_Times),
                (Expr*[]){ expr_copy(L->data.function.args[i]),
                           expr_new_function(expr_new_symbol(SYM_Power),
                               (Expr*[]){ cf_expand_algebraic_numbers(g), expr_new_integer((int64_t)i) }, 2) }, 2);
        Expr* r = k == 0 ? expr_new_integer(0) : expr_new_function(expr_new_symbol(SYM_Plus), t, k);
        free(t);
        return r;
    }
    size_t n = e->data.function.arg_count;
    Expr** a = malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = cf_expand_algebraic_numbers(e->data.function.args[i]);
    Expr* r = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    return r;
}

static bool cf_has_symbol(const Expr* e) {
    if (e->type == EXPR_SYMBOL) return true;
    if (e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (cf_has_symbol(e->data.function.args[i])) return true;
    return false;
}

/* A constant algebraic subexpression of the kind the field reads: holds a
 * radical, a Root or an AlgebraicNumber somewhere. */
static bool cf_holds_algebraic(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return false;
    if (head_is(e, SYM_Root) || head_is(e, SYM_AlgebraicNumber)) return true;
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2 &&
        head_is(e->data.function.args[1], SYM_Rational)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (cf_holds_algebraic(e->data.function.args[i])) return true;
    return false;
}

static bool cf_nested_walk(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return false;
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2 &&
        head_is(e->data.function.args[1], SYM_Rational)) {
        const Expr* b = e->data.function.args[0];
        if (!cf_has_symbol(b) && cf_holds_algebraic(b)) return true;
        return cf_nested_walk(b);
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (cf_nested_walk(e->data.function.args[i])) return true;
    return false;
}

bool cf_has_nested_constant(const Expr* e) { return e && cf_nested_walk(e); }

static bool cf_root_walk(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return false;
    if (head_is(e, SYM_Root)) return !cf_has_symbol(e);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (cf_root_walk(e->data.function.args[i])) return true;
    return false;
}

bool cf_has_constant_root(const Expr* e) { return e && cf_root_walk(e); }

#ifdef USE_FLINT

#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/fmpz_factor.h>
#include <flint/fmpq.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_poly_factor.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpq_mat.h>
#include <flint/arb.h>
#include <flint/acb.h>
#include <flint/arb_poly.h>
#include <flint/acb_poly.h>
#include <flint/arb_fmpz_poly.h>
#include <flint/qqbar.h>
#include <flint/ulong_extras.h>

#include "flint_bridge_internal.h"   /* fb_expr_to_fmpq, fb_fmpq_to_expr */

/* Used only by the FLINT engines below (unused, hence an -Werror=unused-function
 * failure, in a build without FLINT). */
static bool cf_has_complex(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return false;
    if (head_is(e, SYM_Complex)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (cf_has_complex(e->data.function.args[i])) return true;
    return false;
}

static bool cf_is_ratnum(const Expr* e) {
    return e->type == EXPR_INTEGER || e->type == EXPR_BIGINT ||
           (e->type == EXPR_FUNCTION && head_is(e, SYM_Rational) && e->data.function.arg_count == 2);
}

/* The engines downstream (nfrat's render, product bases) stop at 64. */
#define CF_MAX_DEGREE 64
/* Ball precision ladder for the branch decisions (bits). */
#define CF_PREC_START 128
#define CF_PREC_MAX   16384

/* ------------------------------------------------------------------ */
/*  Data                                                               */
/* ------------------------------------------------------------------ */

typedef struct {
    fmpq_poly_t M;      /* minimal polynomial of theta (monic, integral) */
    slong n;
    Expr* key;          /* level >= 1: the atom whose value a_j enters */
    slong s;            /* theta_j = d (a_j + s theta_{j-1}) */
    fmpz_t d;
} CfLevel;

typedef enum { CA_RAD, CA_ROOT, CA_I } CaKind;

typedef struct {
    Expr* key;          /* Power[b, 1/q] (raw), the Root object, Complex[0, 1] */
    CaKind kind;
    ulong q;            /* CA_RAD */
    fmpq_poly_t img;    /* coordinates in the current theta */
} CfAtom;

typedef struct {
    Expr* expr;         /* the generator as written back */
    fmpq_poly_t img;
    slong e;            /* degree over the field before it */
} CfGen;

struct CfField {
    CfLevel* lv; slong nlv, clv;
    CfAtom* at; size_t nat, cat;
    CfGen* g; size_t ng, cg;
    /* the tower basis of the current field (cf_basis) */
    slong basis_lv;     /* nlv it was built for, 0 = none */
    Expr** basis; slong nb;
    fmpq_mat_t Pinv; int pinv_live;
    Expr* basis_coords;
    Expr* minpoly;
    NfratField nf;
    int refs;
};

static CfLevel* cf_top(CfField* F) { return F->lv + F->nlv - 1; }

/* ------------------------------------------------------------------ */
/*  Arithmetic in K = Q[t]/(M)                                         */
/* ------------------------------------------------------------------ */

static void k_reduce(fmpq_poly_t a, const CfLevel* L) {
    if (fmpq_poly_degree(a) >= L->n) fmpq_poly_rem(a, a, L->M);
}

static void k_mul(fmpq_poly_t r, const fmpq_poly_t a, const fmpq_poly_t b, const CfLevel* L) {
    fmpq_poly_mul(r, a, b);
    k_reduce(r, L);
}

/* r = 1/a; 0 when a = 0. */
static int k_inv(fmpq_poly_t r, const fmpq_poly_t a, const CfLevel* L) {
    if (fmpq_poly_is_zero(a)) return 0;
    if (fmpq_poly_degree(a) == 0) {
        fmpq_t c; fmpq_init(c);
        fmpq_poly_get_coeff_fmpq(c, a, 0);
        fmpq_inv(c, c);
        fmpq_poly_set_fmpq(r, c);
        fmpq_clear(c);
        return 1;
    }
    fmpq_poly_t G, S, T;
    fmpq_poly_init(G); fmpq_poly_init(S); fmpq_poly_init(T);
    fmpq_poly_xgcd(G, S, T, a, L->M);
    int ok = fmpq_poly_degree(G) == 0;
    if (ok) {
        fmpq_t c; fmpq_init(c);
        fmpq_poly_get_coeff_fmpq(c, G, 0);
        fmpq_poly_scalar_div_fmpq(r, S, c);
        fmpq_clear(c);
        k_reduce(r, L);
    }
    fmpq_poly_clear(G); fmpq_poly_clear(S); fmpq_poly_clear(T);
    return ok;
}

static int k_pow(fmpq_poly_t r, const fmpq_poly_t a, slong e, const CfLevel* L) {
    fmpq_poly_t b, acc; fmpq_poly_init(b); fmpq_poly_init(acc);
    int ok = 1;
    if (e < 0) { ok = k_inv(b, a, L); e = -e; }
    else fmpq_poly_set(b, a);
    fmpq_poly_one(acc);
    while (ok && e) {
        if (e & 1) k_mul(acc, acc, b, L);
        e >>= 1;
        if (e) k_mul(b, b, b, L);
    }
    if (ok) fmpq_poly_swap(r, acc);
    fmpq_poly_clear(b); fmpq_poly_clear(acc);
    return ok;
}

/* r := a(tau) mod M (Horner; r may alias a). */
static void k_compose(fmpq_poly_t r, const fmpq_poly_t a, const fmpq_poly_t tau, const CfLevel* L) {
    fmpq_poly_t acc, c; fmpq_poly_init(acc); fmpq_poly_init(c);
    fmpq_t q; fmpq_init(q);
    for (slong i = fmpq_poly_degree(a); i >= 0; i--) {
        k_mul(acc, acc, tau, L);
        fmpq_poly_get_coeff_fmpq(q, a, i);
        fmpq_poly_set_fmpq(c, q);
        fmpq_poly_add(acc, acc, c);
    }
    fmpq_poly_swap(r, acc);
    fmpq_clear(q);
    fmpq_poly_clear(acc); fmpq_poly_clear(c);
}

/* theta as an element (0 in Q). */
static void k_theta(fmpq_poly_t r, const CfLevel* L) {
    fmpq_poly_zero(r);
    if (L->n > 1) fmpq_poly_set_coeff_si(r, 1, 1);
}

/* ------------------------------------------------------------------ */
/*  Polynomials in z over K                                            */
/* ------------------------------------------------------------------ */

typedef struct { fmpq_poly_struct* c; slong len, alloc; } KPoly;   /* degree len - 1 */

static void kp_init(KPoly* p, slong len) {
    p->len = len;
    p->alloc = len > 0 ? len : 1;
    p->c = malloc((size_t)p->alloc * sizeof(fmpq_poly_struct));
    for (slong i = 0; i < p->alloc; i++) fmpq_poly_init(p->c + i);
}

static void kp_clear(KPoly* p) {
    if (!p->c) return;
    for (slong i = 0; i < p->alloc; i++) fmpq_poly_clear(p->c + i);
    free(p->c);
    p->c = NULL; p->len = p->alloc = 0;
}

static void kp_copy(KPoly* dst, const KPoly* src) {
    kp_init(dst, src->len);
    for (slong i = 0; i < src->len; i++) fmpq_poly_set(dst->c + i, src->c + i);
}

static void kp_trim(KPoly* p) {
    while (p->len > 0 && fmpq_poly_is_zero(p->c + p->len - 1)) p->len--;
}

/* p := p / lc(p).  0 when p = 0. */
static int kp_monic(KPoly* p, const CfLevel* L) {
    kp_trim(p);
    if (p->len == 0) return 0;
    fmpq_poly_t inv; fmpq_poly_init(inv);
    int ok = k_inv(inv, p->c + p->len - 1, L);
    for (slong i = 0; ok && i < p->len; i++) k_mul(p->c + i, p->c + i, inv, L);
    fmpq_poly_clear(inv);
    return ok;
}

/* a := a mod b, b monic. */
static void kp_rem_monic(KPoly* a, const KPoly* b, const CfLevel* L) {
    slong db = b->len - 1;
    fmpq_poly_t t, c; fmpq_poly_init(t); fmpq_poly_init(c);
    kp_trim(a);
    for (slong i = a->len - 1; i >= db; i--) {
        if (fmpq_poly_is_zero(a->c + i)) continue;
        fmpq_poly_set(c, a->c + i);
        for (slong k = 0; k <= db; k++) {
            k_mul(t, c, b->c + k, L);
            fmpq_poly_sub(a->c + i - db + k, a->c + i - db + k, t);
        }
    }
    if (a->len > db) a->len = db;      /* the cleared top entries stay allocated */
    kp_trim(a);
    fmpq_poly_clear(t); fmpq_poly_clear(c);
}

/* gcd over K, monic, into out (a, b are consumed: left in an unspecified
 * state, still owned by the caller). */
static int kp_gcd(KPoly* out, KPoly* a, KPoly* b, const CfLevel* L) {
    kp_trim(a); kp_trim(b);
    if (b->len == 0) { if (!kp_monic(a, L)) return 0; kp_copy(out, a); return 1; }
    if (!kp_monic(b, L)) return 0;
    while (1) {
        kp_rem_monic(a, b, L);
        if (a->len == 0) { kp_copy(out, b); return 1; }
        if (!kp_monic(a, L)) return 0;
        KPoly t = *a; *a = *b; *b = t;
    }
}

/* r := P(z + w) (r uninitialised on entry). */
static void kp_shift(KPoly* r, const KPoly* p, const fmpq_poly_t w, const CfLevel* L) {
    slong d = p->len - 1;
    KPoly acc; kp_init(&acc, p->len > 0 ? p->len : 1);
    acc.len = 0;
    fmpq_poly_t t; fmpq_poly_init(t);
    for (slong j = d; j >= 0; j--) {
        /* acc := acc (z + w) + p_j, from the top down so old entries are read
         * before they are overwritten */
        slong m = acc.len;
        if (m > 0) fmpq_poly_set(acc.c + m, acc.c + m - 1);
        else fmpq_poly_zero(acc.c + 0);
        for (slong k = m - 1; k >= 1; k--) {
            k_mul(t, acc.c + k, w, L);
            fmpq_poly_add(acc.c + k, acc.c + k - 1, t);
        }
        if (m > 0) k_mul(acc.c + 0, acc.c + 0, w, L);
        fmpq_poly_add(acc.c + 0, acc.c + 0, p->c + j);
        acc.len = m + 1;
    }
    fmpq_poly_clear(t);
    *r = acc;
}

/* ------------------------------------------------------------------ */
/*  The algebra K[y]/(F): multiplication by phi = y + s theta          */
/* ------------------------------------------------------------------ */

/* out := phi * in (both q-entry arrays), F monic of degree q. */
static void alg_mul_phi(fmpq_poly_struct* out, const fmpq_poly_struct* in, const KPoly* Fy,
                        slong s, const CfLevel* L) {
    slong q = Fy->len - 1;
    fmpq_poly_t t, th; fmpq_poly_init(t); fmpq_poly_init(th);
    k_theta(th, L);
    for (slong j = 0; j < q; j++) fmpq_poly_zero(out + j);
    for (slong j = 0; j + 1 < q; j++) fmpq_poly_set(out + j + 1, in + j);
    for (slong k = 0; k < q; k++) {                 /* y^q = -Sum F_k y^k */
        k_mul(t, in + q - 1, Fy->c + k, L);
        fmpq_poly_sub(out + k, out + k, t);
    }
    if (s != 0 && L->n > 1)
        for (slong j = 0; j < q; j++) {
            k_mul(t, in + j, th, L);
            fmpq_poly_scalar_mul_si(t, t, s);
            fmpq_poly_add(out + j, out + j, t);
        }
    fmpq_poly_clear(t); fmpq_poly_clear(th);
}

static void alg_coords(fmpq_mat_t col, slong c, const fmpq_poly_struct* v, slong q, slong n) {
    for (slong j = 0; j < q; j++)
        for (slong i = 0; i < n; i++)
            fmpq_poly_get_coeff_fmpq(fmpq_mat_entry(col, i + n * j, c), v + j, i);
}

/* The norm Res_t(M(t), F(z - s t, t)) = charpoly of phi on K[y]/(F). */
static void alg_charpoly(fmpq_poly_t G, const KPoly* Fy, slong s, const CfLevel* L) {
    slong q = Fy->len - 1, n = L->n, N = n * q;
    fmpq_mat_t T; fmpq_mat_init(T, N, N);
    fmpq_poly_struct* in = malloc((size_t)q * sizeof(fmpq_poly_struct));
    fmpq_poly_struct* out = malloc((size_t)q * sizeof(fmpq_poly_struct));
    for (slong j = 0; j < q; j++) { fmpq_poly_init(in + j); fmpq_poly_init(out + j); }
    for (slong j = 0; j < q; j++)
        for (slong i = 0; i < n; i++) {
            for (slong k = 0; k < q; k++) fmpq_poly_zero(in + k);
            fmpq_poly_set_coeff_si(in + j, i, 1);
            alg_mul_phi(out, in, Fy, s, L);
            alg_coords(T, i + n * j, out, q, n);
        }
    fmpq_mat_charpoly(G, T);
    for (slong j = 0; j < q; j++) { fmpq_poly_clear(in + j); fmpq_poly_clear(out + j); }
    free(in); free(out);
    fmpq_mat_clear(T);
}

/* ------------------------------------------------------------------ */
/*  Numerics: principal values on arb balls                             */
/* ------------------------------------------------------------------ */

/* The principal q-th root of v; 0 when the ball meets the branch cut and its
 * imaginary part is not exactly zero (undecided at this precision). */
static int cf_principal_root(acb_t r, const acb_t v, ulong q, slong prec) {
    if (arb_is_zero(acb_imagref(v))) {
        if (arb_is_nonnegative(acb_realref(v))) {
            arb_root_ui(acb_realref(r), acb_realref(v), q, prec);
            arb_zero(acb_imagref(r));
            return arb_is_finite(acb_realref(r));
        }
        if (arb_is_negative(acb_realref(v))) {
            arb_t m; arb_init(m);
            arb_neg(m, acb_realref(v));
            arb_root_ui(m, m, q, prec);
            acb_t z; acb_init(z);
            acb_set_ui(z, 1); acb_div_ui(z, z, q, prec);
            acb_exp_pi_i(z, z, prec);                    /* e^(i Pi/q) */
            acb_mul_arb(r, z, m, prec);
            acb_clear(z); arb_clear(m);
            return acb_is_finite(r);
        }
        return 0;
    }
    if (arb_is_positive(acb_realref(v)) || !arb_contains_zero(acb_imagref(v))) {
        acb_root_ui(r, v, q, prec);
        return acb_is_finite(r);
    }
    return 0;
}

/* Root[Function[body], k] -> its squarefree integer polynomial and index. */
static int cf_poly_from_body(const Expr* e, fmpq_poly_t out) {
    fmpq_poly_zero(out);
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT || head_is(e, SYM_Rational)) {
        fmpq_t c; fmpq_init(c);
        int ok = fb_expr_to_fmpq(e, c);
        if (ok) fmpq_poly_set_fmpq(out, c);
        fmpq_clear(c);
        return ok;
    }
    if (e->type != EXPR_FUNCTION) return 0;
    if (head_is(e, SYM_Slot)) {
        if (e->data.function.arg_count != 1 || e->data.function.args[0]->type != EXPR_INTEGER ||
            e->data.function.args[0]->data.integer != 1) return 0;
        fmpq_poly_set_coeff_si(out, 1, 1);
        return 1;
    }
    bool plus = head_is(e, SYM_Plus);
    if (plus || head_is(e, SYM_Times)) {
        fmpq_poly_t t; fmpq_poly_init(t);
        int ok = 1;
        if (!plus) fmpq_poly_one(out);
        for (size_t i = 0; i < e->data.function.arg_count && ok; i++) {
            ok = cf_poly_from_body(e->data.function.args[i], t);
            if (ok) { if (plus) fmpq_poly_add(out, out, t); else fmpq_poly_mul(out, out, t); }
        }
        fmpq_poly_clear(t);
        return ok;
    }
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2 &&
        e->data.function.args[1]->type == EXPR_INTEGER && e->data.function.args[1]->data.integer >= 0 &&
        e->data.function.args[1]->data.integer <= 4096) {
        fmpq_poly_t t; fmpq_poly_init(t);
        int ok = cf_poly_from_body(e->data.function.args[0], t);
        if (ok) fmpq_poly_pow(out, t, (ulong)e->data.function.args[1]->data.integer);
        fmpq_poly_clear(t);
        return ok;
    }
    return 0;
}

static int cf_root_poly(const Expr* r, fmpz_poly_t f, slong* k) {
    if (!head_is(r, SYM_Root) || r->data.function.arg_count != 2) return 0;
    const Expr* fn = r->data.function.args[0];
    const Expr* ke = r->data.function.args[1];
    if (ke->type != EXPR_INTEGER || !head_is(fn, SYM_Function) || fn->data.function.arg_count != 1) return 0;
    fmpq_poly_t p; fmpq_poly_init(p);
    int ok = cf_poly_from_body(fn->data.function.args[0], p) && fmpq_poly_degree(p) >= 1;
    if (ok) {
        fmpq_poly_get_numerator(f, p);
        fmpz_poly_primitive_part(f, f);
        fmpz_poly_t d, g; fmpz_poly_init(d); fmpz_poly_init(g);
        fmpz_poly_derivative(d, f);
        fmpz_poly_gcd(g, f, d);
        ok = fmpz_poly_degree(g) == 0;               /* squarefree */
        fmpz_poly_clear(d); fmpz_poly_clear(g);
        *k = (slong)ke->data.integer;
        ok = ok && *k >= 1 && *k <= fmpz_poly_degree(f);
    }
    fmpq_poly_clear(p);
    return ok;
}

/* The Root order on exact algebraic numbers: real before non-real, then real
 * part, |Im|, negative Im first. */
static int cf_qqbar_root_cmp(const qqbar_t a, const qqbar_t b) {
    int ra = qqbar_is_real(a), rb = qqbar_is_real(b);
    if (ra != rb) return ra ? -1 : 1;
    int c = qqbar_cmp_re(a, b);
    if (c || ra) return c;
    c = qqbar_cmpabs_im(a, b);
    if (c) return c;
    return qqbar_sgn_im(a) - qqbar_sgn_im(b);
}

/* cf_root_value where the balls tie: the roots as exact algebraic numbers,
 * ordered by exact comparisons.  The case is common -- the roots of an even
 * polynomial with only non-real roots (t^4 + 3145728 t^2 + 2^38, the Log
 * constants of a pseudo-elliptic antiderivative) all have real part exactly 0,
 * which no enclosure separates. */
static int cf_root_value_exact(acb_t out, const fmpz_poly_t f, slong k, slong prec) {
    slong d = fmpz_poly_degree(f);
    if (k < 1 || k > d) return 0;
    qqbar_ptr r = _qqbar_vec_init(d);
    qqbar_roots_fmpz_poly(r, f, 0);
    for (slong i = 1; i < d; i++)                    /* insertion sort, d <= 64 */
        for (slong j = i; j > 0 && cf_qqbar_root_cmp(r + j - 1, r + j) > 0; j--)
            qqbar_swap(r + j - 1, r + j);
    qqbar_get_acb(out, r + k - 1, prec);
    _qqbar_vec_clear(r, d);
    return 1;
}

/* The k-th root of f in the Root order (real roots ascending; then by real
 * part, |Im|, the negative-Im member of a conjugate pair first -- the order
 * of root_numeric.c / flint_qqbar.c).  Exact comparisons when the balls do
 * not decide it. */
static int cf_root_value_balls(acb_t out, const fmpz_poly_t f, slong k, slong prec);
static int cf_root_value(acb_t out, const fmpz_poly_t f, slong k, slong prec) {
    return cf_root_value_balls(out, f, k, prec) || cf_root_value_exact(out, f, k, prec);
}

static int cf_root_value_balls(acb_t out, const fmpz_poly_t f, slong k, slong prec) {
    slong d = fmpz_poly_degree(f);
    acb_ptr r = _acb_vec_init(d);
    arb_fmpz_poly_complex_roots(r, f, 0, prec);
    slong nreal = 0;
    while (nreal < d && arb_is_zero(acb_imagref(r + nreal))) nreal++;
    int ok = 1;
    if (k <= nreal) {
        acb_set(out, r + k - 1);
    } else {
        /* non-real roots come in conjugate pairs, upper member first */
        slong np = (d - nreal) / 2;
        slong* ord = malloc((size_t)(np ? np : 1) * sizeof(slong));
        for (slong i = 0; i < np; i++) ord[i] = i;
        for (slong i = 0; i < np && ok; i++)
            for (slong j = i + 1; j < np && ok; j++) {
                const acb_struct* a = r + nreal + 2 * ord[i];
                const acb_struct* b = r + nreal + 2 * ord[j];
                int c = 0;
                if (arb_lt(acb_realref(b), acb_realref(a))) c = 1;
                else if (arb_lt(acb_realref(a), acb_realref(b))) c = -1;
                else ok = 0;                       /* equal real parts: undecided */
                if (c > 0) { slong t = ord[i]; ord[i] = ord[j]; ord[j] = t; }
            }
        if (ok) {
            slong idx = k - nreal - 1;
            const acb_struct* up = r + nreal + 2 * ord[idx / 2];
            acb_set(out, up);
            if (idx % 2 == 0) acb_conj(out, out);  /* negative Im first */
        }
        free(ord);
    }
    _acb_vec_clear(r, d);
    return ok;
}

/* Symbols with a value (cf_certified_nonzero), else none. */
#define CF_MAX_PT 16
static const char* g_pt_name[CF_MAX_PT];
static acb_struct g_pt_val[CF_MAX_PT];
static int g_pt_n;

/* The value of a constant expression on its principal branches (a symbol of
 * the point table takes its point). */
static int cf_value(const Expr* e, acb_t out, slong prec) {
    if (e->type == EXPR_SYMBOL) {
        for (int i = 0; i < g_pt_n; i++)
            if (g_pt_name[i] == e->data.symbol.name) { acb_set_round(out, g_pt_val + i, prec); return 1; }
        return 0;
    }
    switch (e->type) {
        case EXPR_INTEGER: acb_set_si(out, (slong)e->data.integer); return 1;
        case EXPR_BIGINT: {
            fmpz_t z; fmpz_init(z); fmpz_set_mpz(z, e->data.bigint);
            acb_set_fmpz(out, z); fmpz_clear(z);
            return 1;
        }
        case EXPR_FUNCTION: break;
        default: return 0;
    }
    if (head_is(e, SYM_Rational)) {
        fmpq_t c; fmpq_init(c);
        int ok = fb_expr_to_fmpq(e, c);
        if (ok) { arb_set_fmpq(acb_realref(out), c, prec); arb_zero(acb_imagref(out)); }
        fmpq_clear(c);
        return ok;
    }
    if (head_is(e, SYM_Complex) && e->data.function.arg_count == 2) {
        acb_t b; acb_init(b);
        int ok = cf_value(e->data.function.args[0], out, prec) && cf_value(e->data.function.args[1], b, prec);
        if (ok) { arb_set(acb_imagref(out), acb_realref(b)); }
        acb_clear(b);
        return ok;
    }
    bool plus = head_is(e, SYM_Plus);
    if (plus || head_is(e, SYM_Times)) {
        acb_t t; acb_init(t);
        int ok = 1;
        acb_set_si(out, plus ? 0 : 1);
        for (size_t i = 0; i < e->data.function.arg_count && ok; i++) {
            ok = cf_value(e->data.function.args[i], t, prec);
            if (ok) { if (plus) acb_add(out, out, t, prec); else acb_mul(out, out, t, prec); }
        }
        acb_clear(t);
        return ok;
    }
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2) {
        const Expr* x = e->data.function.args[1];
        acb_t b; acb_init(b);
        int ok = cf_value(e->data.function.args[0], b, prec);
        if (ok && x->type == EXPR_INTEGER) {
            if (x->data.integer < 0 && acb_contains_zero(b)) ok = 0;
            else acb_pow_si(out, b, (slong)x->data.integer, prec);
        } else if (ok && head_is(x, SYM_Rational) && x->data.function.args[0]->type == EXPR_INTEGER &&
                   x->data.function.args[1]->type == EXPR_INTEGER) {
            int64_t p = x->data.function.args[0]->data.integer;
            ulong q = (ulong)x->data.function.args[1]->data.integer;
            acb_t r; acb_init(r);
            ok = cf_principal_root(r, b, q, prec);
            if (ok && p < 0 && acb_contains_zero(r)) ok = 0;
            if (ok) acb_pow_si(out, r, (slong)p, prec);
            acb_clear(r);
        } else ok = 0;
        acb_clear(b);
        return ok && acb_is_finite(out);
    }
    if (head_is(e, SYM_Root)) {
        fmpz_poly_t f; fmpz_poly_init(f);
        slong k = 0;
        int ok = cf_root_poly(e, f, &k) && cf_root_value(out, f, k, prec);
        fmpz_poly_clear(f);
        return ok;
    }
    if (head_is(e, SYM_AlgebraicNumber) && e->data.function.arg_count == 2 &&
        head_is(e->data.function.args[1], SYM_List)) {
        acb_t g, t, gp; acb_init(g); acb_init(t); acb_init(gp);
        int ok = cf_value(e->data.function.args[0], g, prec);
        const Expr* L = e->data.function.args[1];
        acb_zero(out); acb_one(gp);
        for (size_t i = 0; i < L->data.function.arg_count && ok; i++) {
            ok = cf_value(L->data.function.args[i], t, prec);
            if (ok) { acb_mul(t, t, gp, prec); acb_add(out, out, t, prec); acb_mul(gp, gp, g, prec); }
        }
        acb_clear(g); acb_clear(t); acb_clear(gp);
        return ok;
    }
    return 0;
}

static void cf_pt_names(const Expr* e, bool* over) {
    if (*over) return;
    if (e->type == EXPR_SYMBOL) {
        for (int i = 0; i < g_pt_n; i++) if (g_pt_name[i] == e->data.symbol.name) return;
        if (g_pt_n == CF_MAX_PT) { *over = true; return; }
        g_pt_name[g_pt_n++] = e->data.symbol.name;
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    for (size_t i = 0; i < e->data.function.arg_count; i++) cf_pt_names(e->data.function.args[i], over);
}

/* theta_j's value, along the levels. */
static int cf_theta_value(const CfField* F, slong j, acb_t out, slong prec) {
    if (j == 0) { acb_zero(out); return 1; }
    acb_t prev, a; acb_init(prev); acb_init(a);
    int ok = cf_theta_value(F, j - 1, prev, prec) && cf_value(F->lv[j].key, a, prec);
    if (ok) {
        acb_mul_si(prev, prev, F->lv[j].s, prec);
        acb_add(out, a, prev, prec);
        acb_mul_fmpz(out, out, F->lv[j].d, prec);
    }
    acb_clear(prev); acb_clear(a);
    return ok;
}

/* The index of the one factor (of nf) that vanishes at phi = a + s theta,
 * a = value of `key`; -1 when the enclosures never decide it. */
static slong cf_select_factor(const CfField* F, const fmpz_poly_factor_t fac, const Expr* key, slong s) {
    if (fac->num == 1) return 0;
    for (slong prec = CF_PREC_START; prec <= CF_PREC_MAX; prec *= 2) {
        acb_t th, phi, v; acb_init(th); acb_init(phi); acb_init(v);
        slong hit = -1, nhit = 0;
        if (cf_theta_value(F, F->nlv - 1, th, prec) && cf_value(key, phi, prec)) {
            acb_mul_si(th, th, s, prec);
            acb_add(phi, phi, th, prec);
            for (slong i = 0; i < fac->num; i++) {
                arb_fmpz_poly_evaluate_acb(v, fac->p + i, phi, prec);
                if (acb_contains_zero(v)) { hit = i; nhit++; }
            }
        }
        acb_clear(th); acb_clear(phi); acb_clear(v);
        if (nhit == 1) return hit;
    }
    return -1;
}

/* ------------------------------------------------------------------ */
/*  The tower basis                                                    */
/* ------------------------------------------------------------------ */

static void cf_basis_clear(CfField* F) {
    if (F->basis) { for (slong m = 0; m < F->nb; m++) expr_free(F->basis[m]); free(F->basis); }
    if (F->pinv_live) fmpq_mat_clear(F->Pinv);
    if (F->basis_coords) expr_free(F->basis_coords);
    if (F->minpoly) expr_free(F->minpoly);
    F->basis = NULL; F->nb = 0; F->pinv_live = 0; F->basis_coords = NULL; F->minpoly = NULL;
    F->basis_lv = 0;
}

static Expr* cf_poly_coord_list(const fmpq_poly_t p, slong n) {
    Expr** a = malloc((size_t)n * sizeof(Expr*));
    fmpq_t c; fmpq_init(c);
    for (slong i = 0; i < n; i++) { fmpq_poly_get_coeff_fmpq(c, p, i); a[i] = fb_fmpq_to_expr(c); }
    fmpq_clear(c);
    Expr* L = expr_new_function(expr_new_symbol(SYM_List), a, (size_t)n);
    free(a);
    return L;
}

/* The products g_1^e_1 .. g_k^e_k (e_i < deg g_i over the field before it) of
 * the current field, their coordinates, and the inverse change of basis. */
static int cf_basis(CfField* F) {
    if (F->basis_lv == F->nlv) return F->pinv_live;
    cf_basis_clear(F);
    CfLevel* L = cf_top(F);
    slong n = L->n;
    F->basis = calloc((size_t)n, sizeof(Expr*));
    F->nb = n;
    fmpq_poly_struct* img = malloc((size_t)n * sizeof(fmpq_poly_struct));
    for (slong m = 0; m < n; m++) fmpq_poly_init(img + m);
    fmpq_poly_one(img + 0);
    F->basis[0] = expr_new_integer(1);
    slong have = 1;
    for (size_t gi = 0; gi < F->ng; gi++) {
        slong e = F->g[gi].e;
        for (slong p = 1; p < e; p++)
            for (slong m = 0; m < have; m++) {
                slong at = p * have + m;
                if (at >= n) continue;
                k_mul(img + at, img + (p - 1) * have + m, F->g[gi].img, L);
                F->basis[at] = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ expr_copy(F->basis[m]),
                               expr_new_function(expr_new_symbol(SYM_Power),
                                   (Expr*[]){ expr_copy(F->g[gi].expr), expr_new_integer(p) }, 2) }, 2));
            }
        have *= e;
    }
    int ok = have == n;
    fmpq_mat_t B; fmpq_mat_init(B, n, n);
    for (slong m = 0; m < n && ok; m++)
        for (slong i = 0; i < n; i++) fmpq_poly_get_coeff_fmpq(fmpq_mat_entry(B, i, m), img + m, i);
    fmpq_mat_init(F->Pinv, n, n);
    F->pinv_live = 1;
    if (ok) ok = fmpq_mat_inv(F->Pinv, B) != 0;
    fmpq_mat_clear(B);
    if (ok) {
        Expr** cols = malloc((size_t)n * sizeof(Expr*));
        for (slong m = 0; m < n; m++) cols[m] = cf_poly_coord_list(img + m, n);
        F->basis_coords = expr_new_function(expr_new_symbol(SYM_List), cols, (size_t)n);
        free(cols);
        Expr** mc = malloc((size_t)(n + 1) * sizeof(Expr*));
        fmpq_t c; fmpq_init(c);
        for (slong i = 0; i <= n; i++) { fmpq_poly_get_coeff_fmpq(c, L->M, i); mc[i] = fb_fmpq_to_expr(c); }
        fmpq_clear(c);
        F->minpoly = expr_new_function(expr_new_symbol(SYM_List), mc, (size_t)(n + 1));
        free(mc);
    }
    for (slong m = 0; m < n; m++) {
        fmpq_poly_clear(img + m);
        if (!F->basis[m]) F->basis[m] = expr_new_integer(0);
    }
    free(img);
    F->basis_lv = F->nlv;
    if (!ok) { fmpq_mat_clear(F->Pinv); F->pinv_live = 0; }
    return ok;
}

/* An element written over the basis (unevaluated sum). */
static Expr* cf_render_poly(CfField* F, const fmpq_poly_t v) {
    if (!cf_basis(F)) return NULL;
    slong n = F->nb;
    fmpq_mat_t x, w; fmpq_mat_init(x, n, 1); fmpq_mat_init(w, n, 1);
    for (slong i = 0; i < n; i++) fmpq_poly_get_coeff_fmpq(fmpq_mat_entry(x, i, 0), v, i);
    fmpq_mat_mul(w, F->Pinv, x);
    Expr** t = malloc((size_t)n * sizeof(Expr*));
    size_t nt = 0;
    for (slong m = 0; m < n; m++) {
        if (fmpq_is_zero(fmpq_mat_entry(w, m, 0))) continue;
        t[nt++] = expr_new_function(expr_new_symbol(SYM_Times),
            (Expr*[]){ fb_fmpq_to_expr(fmpq_mat_entry(w, m, 0)), expr_copy(F->basis[m]) }, 2);
    }
    Expr* r = nt == 0 ? expr_new_integer(0) : expr_new_function(expr_new_symbol(SYM_Plus), t, nt);
    free(t);
    fmpq_mat_clear(x); fmpq_mat_clear(w);
    return r;
}

/* ------------------------------------------------------------------ */
/*  Atoms and evaluation into K                                        */
/* ------------------------------------------------------------------ */

static Expr* cf_radical_key(const Expr* b, ulong q) {
    return expr_new_function(expr_new_symbol(SYM_Power),
        (Expr*[]){ expr_copy((Expr*)b), make_rational(1, (int64_t)q) }, 2);
}

static Expr* cf_unit_i(void) { return make_complex(expr_new_integer(0), expr_new_integer(1)); }

static long cf_atom_find(const CfField* F, const Expr* key) {
    for (size_t i = 0; i < F->nat; i++) if (expr_eq(F->at[i].key, (Expr*)key)) return (long)i;
    return -1;
}

static int cf_eval(CfField* F, const Expr* e, fmpq_poly_t out);

/* The image of b^(1/q): the atom itself, or b^(1/q') with q | q' raised to
 * q'/q (the principal branches agree: (b^(1/q'))^m = b^(m/q')). */
static int cf_eval_radical(CfField* F, const Expr* b, ulong q, slong p, fmpq_poly_t out) {
    CfLevel* L = cf_top(F);
    for (size_t i = 0; i < F->nat; i++) {
        const CfAtom* A = F->at + i;
        if (A->kind != CA_RAD || A->q % q != 0) continue;
        if (!expr_eq(A->key->data.function.args[0], (Expr*)b)) continue;
        return k_pow(out, A->img, p * (slong)(A->q / q), L);
    }
    /* A generator as the field writes it back (cf_field_tidy, the canonical
     * radicands of cf_field_canon_radicands): Sqrt[3 + Sqrt[3]] for an input
     * that spelled it Sqrt[(-3 + Sqrt[3])/(-2 + Sqrt[3])].  Its image is
     * exact, and the rewritten radicand must be readable in the field that
     * wrote it -- a residual spelling that constant one way inside a radicand
     * and the same way outside was declined (benchmark 267, FriCAS's nested
     * ArcTan answers). */
    for (size_t i = 0; i < F->ng; i++) {
        const Expr* g = F->g[i].expr;
        if (!g || !head_is(g, SYM_Power) || g->data.function.arg_count != 2) continue;
        const Expr* gx = g->data.function.args[1];
        if (!head_is(gx, SYM_Rational) || gx->data.function.args[0]->type != EXPR_INTEGER ||
            gx->data.function.args[1]->type != EXPR_INTEGER ||
            gx->data.function.args[0]->data.integer != 1) continue;
        int64_t gq = gx->data.function.args[1]->data.integer;
        if (gq <= 0 || gq % (int64_t)q != 0) continue;
        if (!expr_eq(g->data.function.args[0], (Expr*)b)) continue;
        return k_pow(out, F->g[i].img, p * (slong)(gq / (int64_t)q), L);
    }
    return 0;
}

static int cf_eval(CfField* F, const Expr* e, fmpq_poly_t out) {
    CfLevel* L = cf_top(F);
    switch (e->type) {
        case EXPR_INTEGER: case EXPR_BIGINT: break;
        case EXPR_FUNCTION: break;
        default: return 0;
    }
    if (cf_is_ratnum(e)) {
        fmpq_t c; fmpq_init(c);
        int ok = fb_expr_to_fmpq(e, c);
        if (ok) fmpq_poly_set_fmpq(out, c);
        fmpq_clear(c);
        return ok;
    }
    if (head_is(e, SYM_Complex) && e->data.function.arg_count == 2) {
        fmpq_t a, b; fmpq_init(a); fmpq_init(b);
        int ok = fb_expr_to_fmpq(e->data.function.args[0], a) && fb_expr_to_fmpq(e->data.function.args[1], b);
        if (ok) {
            Expr* iu = cf_unit_i();
            long at = cf_atom_find(F, iu);
            expr_free(iu);
            ok = at >= 0;
            if (ok) {
                fmpq_poly_scalar_mul_fmpq(out, F->at[at].img, b);
                fmpq_poly_t c; fmpq_poly_init(c); fmpq_poly_set_fmpq(c, a);
                fmpq_poly_add(out, out, c);
                fmpq_poly_clear(c);
            }
        }
        fmpq_clear(a); fmpq_clear(b);
        return ok;
    }
    bool plus = head_is(e, SYM_Plus);
    if (plus || head_is(e, SYM_Times)) {
        fmpq_poly_t acc, t; fmpq_poly_init(acc); fmpq_poly_init(t);
        if (plus) fmpq_poly_zero(acc); else fmpq_poly_one(acc);
        int ok = 1;
        for (size_t i = 0; i < e->data.function.arg_count && ok; i++) {
            ok = cf_eval(F, e->data.function.args[i], t);
            if (ok) { if (plus) fmpq_poly_add(acc, acc, t); else k_mul(acc, acc, t, L); }
        }
        if (ok) fmpq_poly_swap(out, acc);
        fmpq_poly_clear(acc); fmpq_poly_clear(t);
        return ok;
    }
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2) {
        const Expr* b = e->data.function.args[0];
        const Expr* x = e->data.function.args[1];
        if (x->type == EXPR_INTEGER) {
            fmpq_poly_t t; fmpq_poly_init(t);
            int ok = cf_eval(F, b, t) && k_pow(out, t, (slong)x->data.integer, L);
            fmpq_poly_clear(t);
            return ok;
        }
        if (head_is(x, SYM_Rational) && x->data.function.args[0]->type == EXPR_INTEGER &&
            x->data.function.args[1]->type == EXPR_INTEGER && !cf_has_symbol(b))
            return cf_eval_radical(F, b, (ulong)x->data.function.args[1]->data.integer,
                                   (slong)x->data.function.args[0]->data.integer, out);
        return 0;
    }
    if (head_is(e, SYM_Root)) {
        long at = cf_atom_find(F, e);
        if (at < 0) return 0;
        fmpq_poly_set(out, F->at[at].img);
        return 1;
    }
    if (head_is(e, SYM_AlgebraicNumber) && e->data.function.arg_count == 2 &&
        head_is(e->data.function.args[1], SYM_List)) {
        const Expr* Lc = e->data.function.args[1];
        fmpq_poly_t g, gp, t, acc; fmpq_poly_init(g); fmpq_poly_init(gp); fmpq_poly_init(t); fmpq_poly_init(acc);
        int ok = cf_eval(F, e->data.function.args[0], g);
        fmpq_poly_one(gp);
        fmpq_t c; fmpq_init(c);
        for (size_t i = 0; i < Lc->data.function.arg_count && ok; i++) {
            ok = fb_expr_to_fmpq(Lc->data.function.args[i], c);
            if (ok) {
                fmpq_poly_scalar_mul_fmpq(t, gp, c);
                fmpq_poly_add(acc, acc, t);
                k_mul(gp, gp, g, L);
            }
        }
        if (ok) fmpq_poly_swap(out, acc);
        fmpq_clear(c);
        fmpq_poly_clear(g); fmpq_poly_clear(gp); fmpq_poly_clear(t); fmpq_poly_clear(acc);
        return ok;
    }
    return 0;
}

/* ------------------------------------------------------------------ */
/*  Adding an atom                                                     */
/* ------------------------------------------------------------------ */

static void cf_push_atom(CfField* F, Expr* key, CaKind kind, ulong q, const fmpq_poly_t img) {
    if (F->nat == F->cat) {
        F->cat = F->cat ? 2 * F->cat : 8;
        F->at = realloc(F->at, F->cat * sizeof(CfAtom));
    }
    CfAtom* A = F->at + F->nat++;
    A->key = key; A->kind = kind; A->q = q;
    fmpq_poly_init(A->img);
    fmpq_poly_set(A->img, img);
}

/* The least d > 0 with d^(N - i) g_i integral for every i (g monic). */
static void cf_integral_scale(fmpz_t d, const fmpq_poly_t g) {
    slong N = fmpq_poly_degree(g);
    fmpz_one(d);
    fmpz_t den; fmpz_init(den);
    fmpq_t c; fmpq_init(c);
    /* the primes of the denominators */
    fmpz_t all; fmpz_init(all); fmpz_one(all);
    for (slong i = 0; i < N; i++) {
        fmpq_poly_get_coeff_fmpq(c, g, i);
        fmpz_lcm(all, all, fmpq_denref(c));
    }
    if (!fmpz_is_one(all)) {
        fmpz_factor_t fa; fmpz_factor_init(fa);
        fmpz_factor(fa, all);
        for (slong k = 0; k < fa->num; k++) {
            const fmpz* p = fa->p + k;
            slong need = 0;
            for (slong i = 0; i < N; i++) {
                fmpq_poly_get_coeff_fmpq(c, g, i);
                slong v = (slong)fmpz_remove(den, fmpq_denref(c), p);
                slong ni = N - i;
                slong t = (v + ni - 1) / ni;
                if (t > need) need = t;
            }
            fmpz_t pk; fmpz_init(pk);
            fmpz_pow_ui(pk, p, (ulong)need);
            fmpz_mul(d, d, pk);
            fmpz_clear(pk);
        }
        fmpz_factor_clear(fa);
    }
    fmpz_clear(all); fmpz_clear(den); fmpq_clear(c);
}

/* Extend the field by the root a (value of `key`) of h (monic, degree e > 1,
 * over the current field), primitive element phi = a + s theta.  `img` gets
 * a's image in the new field.  0 to decline. */
static int cf_extend(CfField* F, const KPoly* h, slong s, const Expr* key, fmpq_poly_t img) {
    CfLevel* L = cf_top(F);
    slong e = h->len - 1, n = L->n, N = n * e;
    if (N > CF_MAX_DEGREE) return 0;
    fmpq_poly_struct* v = malloc((size_t)e * sizeof(fmpq_poly_struct));
    fmpq_poly_struct* w = malloc((size_t)e * sizeof(fmpq_poly_struct));
    for (slong j = 0; j < e; j++) { fmpq_poly_init(v + j); fmpq_poly_init(w + j); }
    fmpq_mat_t P, Pi, b, x; fmpq_mat_init(P, N, N); fmpq_mat_init(Pi, N, N);
    fmpq_mat_init(b, N, 1); fmpq_mat_init(x, N, 1);
    fmpq_poly_one(v + 0);
    for (slong k = 0; k < N; k++) {
        alg_coords(P, k, v, e, n);
        alg_mul_phi(w, v, h, s, L);
        for (slong j = 0; j < e; j++) fmpq_poly_swap(v + j, w + j);
    }
    int ok = fmpq_mat_inv(Pi, P) != 0;
    fmpq_poly_t g, tau, alpha;
    fmpq_poly_init(g); fmpq_poly_init(tau); fmpq_poly_init(alpha);
    if (ok) {
        /* phi^N = Sum c_k phi^k */
        alg_coords(b, 0, v, e, n);
        fmpq_mat_mul(x, Pi, b);
        fmpq_poly_set_coeff_si(g, N, 1);
        for (slong k = 0; k < N; k++) {
            fmpq_t c; fmpq_init(c);
            fmpq_neg(c, fmpq_mat_entry(x, k, 0));
            fmpq_poly_set_coeff_fmpq(g, k, c);
            fmpq_clear(c);
        }
        /* theta and y in powers of phi */
        for (slong j = 0; j < e; j++) fmpq_poly_zero(v + j);
        if (n > 1) {
            fmpq_poly_set_coeff_si(v + 0, 1, 1);
            alg_coords(b, 0, v, e, n);
            fmpq_mat_mul(x, Pi, b);
            for (slong k = 0; k < N; k++) fmpq_poly_set_coeff_fmpq(tau, k, fmpq_mat_entry(x, k, 0));
        }
        for (slong j = 0; j < e; j++) fmpq_poly_zero(v + j);
        fmpq_poly_one(v + 1);
        alg_coords(b, 0, v, e, n);
        fmpq_mat_mul(x, Pi, b);
        for (slong k = 0; k < N; k++) fmpq_poly_set_coeff_fmpq(alpha, k, fmpq_mat_entry(x, k, 0));
    }
    if (ok) {
        /* psi = d phi, an algebraic integer */
        fmpz_t d; fmpz_init(d);
        cf_integral_scale(d, g);
        fmpq_t r; fmpq_init(r);
        fmpq_set_fmpz(r, d);
        fmpq_poly_t Mn; fmpq_poly_init(Mn);
        fmpq_inv(r, r);
        fmpq_poly_rescale(Mn, g, r);                 /* g(z/d) */
        {
            fmpz_t dn; fmpz_init(dn);
            fmpz_pow_ui(dn, d, (ulong)N);
            fmpq_poly_scalar_mul_fmpz(Mn, Mn, dn);   /* d^N g(z/d) */
            fmpz_clear(dn);
        }
        ok = fmpz_is_one(fmpq_poly_denref(Mn)) && fmpz_is_one(Mn->coeffs + N);
        fmpq_poly_rescale(tau, tau, r);
        fmpq_poly_rescale(alpha, alpha, r);
        if (ok) {
            if (F->nlv == F->clv) {
                F->clv *= 2;
                F->lv = realloc(F->lv, (size_t)F->clv * sizeof(CfLevel));
            }
            CfLevel* Ln = F->lv + F->nlv;
            fmpq_poly_init(Ln->M); fmpq_poly_set(Ln->M, Mn);
            Ln->n = N; Ln->key = expr_copy((Expr*)key); Ln->s = s;
            fmpz_init(Ln->d); fmpz_set(Ln->d, d);
            F->nlv++;
            /* every image into the new field */
            for (size_t i = 0; i < F->nat; i++)
                if (n > 1) k_compose(F->at[i].img, F->at[i].img, tau, Ln);
            for (size_t i = 0; i < F->ng; i++)
                if (n > 1) k_compose(F->g[i].img, F->g[i].img, tau, Ln);
            fmpq_poly_set(img, alpha);
            k_reduce(img, Ln);
        }
        fmpq_poly_clear(Mn); fmpq_clear(r); fmpz_clear(d);
    }
    fmpq_poly_clear(g); fmpq_poly_clear(tau); fmpq_poly_clear(alpha);
    fmpq_mat_clear(P); fmpq_mat_clear(Pi); fmpq_mat_clear(b); fmpq_mat_clear(x);
    for (slong j = 0; j < e; j++) { fmpq_poly_clear(v + j); fmpq_poly_clear(w + j); }
    free(v); free(w);
    return ok;
}

static Expr* cf_render_poly(CfField* F, const fmpq_poly_t v);

/* When h = y^e - c (c in K), the atom `key` is one of the e-th roots of c; if
 * it is the principal one -- every other root's ball excludes the atom's
 * value -- the generator is written c^(1/e) with c over the basis:
 * (3 + 2 Sqrt[2])^(1/4) is Sqrt[1 + Sqrt[2]].  NULL otherwise. */
static Expr* cf_binomial_gen(CfField* F, const KPoly* h, const Expr* key) {
    slong e = h->len - 1;
    if (e < 2) return NULL;
    for (slong j = 1; j < e; j++) if (!fmpq_poly_is_zero(h->c + j)) return NULL;
    fmpq_poly_t c; fmpq_poly_init(c);
    fmpq_poly_neg(c, h->c + 0);
    Expr* cr = cf_render_poly(F, c);
    Expr* out = NULL;
    if (cr) {
        Expr* ce = eval_and_free(cr);
        Expr* g = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
                      (Expr*[]){ expr_copy(ce), make_rational(1, (int64_t)e) }, 2));
        int same = 0;
        for (slong prec = CF_PREC_START; prec <= CF_PREC_MAX && !same; prec *= 2) {
            acb_t a, p, w, z, d; acb_init(a); acb_init(p); acb_init(w); acb_init(z); acb_init(d);
            if (cf_value(key, a, prec) && cf_value(g, p, prec)) {
                acb_sub(d, a, p, prec);
                int ok = acb_contains_zero(d);
                for (slong k = 1; k < e && ok; k++) {
                    acb_set_si(z, 2 * k); acb_div_si(z, z, e, prec);
                    acb_exp_pi_i(w, z, prec);              /* e^(2 Pi i k/e) */
                    acb_mul(w, w, p, prec);
                    acb_sub(d, a, w, prec);
                    ok = !acb_contains_zero(d);
                }
                same = ok;
            }
            acb_clear(a); acb_clear(p); acb_clear(w); acb_clear(z); acb_clear(d);
        }
        if (same) out = g; else expr_free(g);
        expr_free(ce);
    }
    fmpq_poly_clear(c);
    return out;
}

/* The atom `key` (value: its own expression) is a root of Fy (monic over the
 * current field).  Its image, the field extended by it when it is not in K.
 * `gen` is how a new generator is written back.  0 to decline. */
static int cf_place(CfField* F, const KPoly* Fy, const Expr* key, const Expr* gen, fmpq_poly_t img) {
    CfLevel* L = cf_top(F);
    slong q = Fy->len - 1, n = L->n;
    slong maxs = 2 * n * q + 2;
    for (slong k = 0; k <= 2 * maxs; k++) {
        slong s = (k % 2 == 1) ? (k + 1) / 2 : -(k / 2);
        if (n == 1 && s != 0) break;
        fmpq_poly_t G, dG, gg; fmpq_poly_init(G); fmpq_poly_init(dG); fmpq_poly_init(gg);
        alg_charpoly(G, Fy, s, L);
        fmpq_poly_derivative(dG, G);
        fmpq_poly_gcd(gg, G, dG);
        int sqfree = fmpq_poly_degree(gg) == 0;
        fmpq_poly_clear(dG); fmpq_poly_clear(gg);
        if (!sqfree) { fmpq_poly_clear(G); continue; }
        fmpz_poly_t Gz; fmpz_poly_init(Gz);
        fmpq_poly_get_numerator(Gz, G);
        fmpq_poly_clear(G);
        fmpz_poly_factor_t fac; fmpz_poly_factor_init(fac);
        fmpz_poly_factor(fac, Gz);
        fmpz_poly_clear(Gz);
        slong pick = cf_select_factor(F, fac, key, s);
        int ok = pick >= 0;
        KPoly hs; hs.c = NULL; hs.len = hs.alloc = 0;
        if (ok && fmpz_poly_degree(fac->p + pick) == n * q) {
            kp_copy(&hs, Fy);                    /* F irreducible over K */
        } else if (ok) {
            /* h_s = gcd_K(F(z - s theta), g(z)) */
            fmpq_poly_t w; fmpq_poly_init(w);
            k_theta(w, L);
            fmpq_poly_scalar_mul_si(w, w, -s);
            KPoly Fs; kp_shift(&Fs, Fy, w, L);
            slong dg = fmpz_poly_degree(fac->p + pick);
            KPoly gk; kp_init(&gk, dg + 1);
            for (slong i = 0; i <= dg; i++) {
                fmpz_t c; fmpz_init(c);
                fmpz_poly_get_coeff_fmpz(c, fac->p + pick, i);
                fmpq_poly_set_fmpz(gk.c + i, c);
                fmpz_clear(c);
            }
            ok = kp_monic(&gk, L);
            if (ok) {
                kp_rem_monic(&gk, &Fs, L);
                KPoly Fs2; kp_copy(&Fs2, &Fs);
                KPoly gs;
                ok = kp_gcd(&gs, &Fs2, &gk, L);
                kp_clear(&Fs2);
                if (ok) {
                    /* back: h(y) = h_s(y + s theta) */
                    fmpq_poly_neg(w, w);
                    kp_shift(&hs, &gs, w, L);
                    kp_clear(&gs);
                }
            }
            kp_clear(&gk); kp_clear(&Fs);
            fmpq_poly_clear(w);
        }
        fmpz_poly_factor_clear(fac);
        if (!ok) { if (hs.c) kp_clear(&hs); return 0; }
        kp_trim(&hs);
        int res = 0;
        if (hs.len == 2) {
            /* a = -h_0 (h monic, linear) */
            fmpq_poly_neg(img, hs.c + 0);
            res = 1;
        } else if (hs.len > 2) {
            /* a new generator */
            if (F->ng == F->cg) {
                F->cg = F->cg ? 2 * F->cg : 4;
                F->g = realloc(F->g, F->cg * sizeof(CfGen));
            }
            fmpq_poly_t a; fmpq_poly_init(a);
            Expr* bin = cf_binomial_gen(F, &hs, key);    /* before the field changes */
            if (bin && leaf_count_internal(bin, true) >= leaf_count_internal((Expr*)gen, true)) {
                expr_free(bin); bin = NULL;
            }
            if (cf_extend(F, &hs, s, key, a)) {
                CfGen* Gn = F->g + F->ng++;
                Gn->expr = bin ? bin : expr_copy((Expr*)gen);
                bin = NULL;
                Gn->e = hs.len - 1;
                fmpq_poly_init(Gn->img);
                fmpq_poly_set(Gn->img, a);
                fmpq_poly_set(img, a);
                res = 1;
            }
            if (bin) expr_free(bin);
            fmpq_poly_clear(a);
        }
        kp_clear(&hs);
        return res;
    }
    return 0;
}

/* ------------------------------------------------------------------ */
/*  Collecting the atoms                                               */
/* ------------------------------------------------------------------ */

typedef struct { Expr* key; const Expr* base; ulong q; CaKind kind; int depth; int64_t leaves; } CfCand;
typedef struct { CfCand* c; size_t n, cap; int bad; } CfCands;

/* Can the field arithmetic read the constant e? */
static bool cf_readable(const Expr* e) {
    switch (e->type) {
        case EXPR_INTEGER: case EXPR_BIGINT: return true;
        case EXPR_FUNCTION: break;
        default: return false;
    }
    if (head_is(e, SYM_Rational)) return true;
    if (head_is(e, SYM_Complex) && e->data.function.arg_count == 2)
        return cf_is_ratnum(e->data.function.args[0]) && cf_is_ratnum(e->data.function.args[1]);
    if (head_is(e, SYM_Plus) || head_is(e, SYM_Times)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!cf_readable(e->data.function.args[i])) return false;
        return true;
    }
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2) {
        const Expr* x = e->data.function.args[1];
        if (x->type == EXPR_INTEGER) return cf_readable(e->data.function.args[0]);
        if (head_is(x, SYM_Rational) && x->data.function.args[0]->type == EXPR_INTEGER &&
            x->data.function.args[1]->type == EXPR_INTEGER &&
            x->data.function.args[1]->data.integer >= 2 && x->data.function.args[1]->data.integer <= 64)
            return cf_readable(e->data.function.args[0]);
        return false;
    }
    if (head_is(e, SYM_Root)) {
        fmpz_poly_t f; fmpz_poly_init(f);
        slong k;
        bool ok = !cf_has_symbol(e) && cf_root_poly(e, f, &k) && fmpz_poly_degree(f) <= CF_MAX_DEGREE;
        fmpz_poly_clear(f);
        return ok;
    }
    if (head_is(e, SYM_AlgebraicNumber) && e->data.function.arg_count == 2 &&
        head_is(e->data.function.args[1], SYM_List)) {
        const Expr* L = e->data.function.args[1];
        for (size_t i = 0; i < L->data.function.arg_count; i++)
            if (!cf_is_ratnum(L->data.function.args[i])) return false;
        return cf_readable(e->data.function.args[0]);
    }
    return false;
}

static int cf_cand_depth(const CfCands* C, const Expr* e);

/* Takes `key`; the base of a radical is its key's first argument. */
static void cf_cand_add(CfCands* C, Expr* key, ulong q, CaKind kind) {
    for (size_t i = 0; i < C->n; i++)
        if (expr_eq(C->c[i].key, key)) { expr_free(key); return; }
    const Expr* base = kind == CA_RAD ? key->data.function.args[0] : NULL;
    int depth = kind == CA_I ? 0 : 1 + (base ? cf_cand_depth(C, base) : 0);
    if (C->n == C->cap) {
        C->cap = C->cap ? 2 * C->cap : 16;
        C->c = realloc(C->c, C->cap * sizeof(CfCand));
    }
    CfCand* c = C->c + C->n++;
    c->key = key; c->base = base; c->q = q; c->kind = kind;
    c->depth = depth;
    c->leaves = leaf_count_internal(key, true);
}

/* The deepest atom below e (0 when none). */
static int cf_cand_depth(const CfCands* C, const Expr* e) {
    if (e->type != EXPR_FUNCTION) return 0;
    int best = 0;
    if (head_is(e, SYM_Complex)) best = 1;
    for (size_t i = 0; i < C->n; i++)
        if (expr_eq(C->c[i].key, (Expr*)e) && C->c[i].depth > best) best = C->c[i].depth;
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2 &&
        head_is(e->data.function.args[1], SYM_Rational)) {
        Expr* k = cf_radical_key(e->data.function.args[0],
                                 (ulong)e->data.function.args[1]->data.function.args[1]->data.integer);
        for (size_t i = 0; i < C->n; i++)
            if (expr_eq(C->c[i].key, k) && C->c[i].depth > best) best = C->c[i].depth;
        expr_free(k);
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        int d = cf_cand_depth(C, e->data.function.args[i]);
        if (d > best) best = d;
    }
    return best;
}

static void cf_collect(const Expr* e, CfCands* C) {
    if (e->type != EXPR_FUNCTION) return;
    if (head_is(e, SYM_Complex) && e->data.function.arg_count == 2) {
        const Expr* b = e->data.function.args[1];
        if (cf_is_ratnum(e->data.function.args[0]) && cf_is_ratnum(b) &&
            !(b->type == EXPR_INTEGER && b->data.integer == 0))
            cf_cand_add(C, cf_unit_i(), 2, CA_I);
        return;
    }
    if (head_is(e, SYM_Root)) {
        if (cf_readable(e)) cf_cand_add(C, expr_copy((Expr*)e), 0, CA_ROOT);
        return;
    }
    if (head_is(e, SYM_AlgebraicNumber) && e->data.function.arg_count == 2) {
        cf_collect(e->data.function.args[0], C);
        return;
    }
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2 &&
        head_is(e->data.function.args[1], SYM_Rational)) {
        const Expr* b = e->data.function.args[0];
        const Expr* x = e->data.function.args[1];
        cf_collect(b, C);                          /* inner atoms first */
        if (!cf_has_symbol(b) && cf_readable(e)) {
            ulong q = (ulong)x->data.function.args[1]->data.integer;
            cf_cand_add(C, cf_radical_key(b, q), q, CA_RAD);
        }
        return;
    }
    if (e->data.function.head->type == EXPR_FUNCTION) cf_collect(e->data.function.head, C);
    for (size_t i = 0; i < e->data.function.arg_count; i++) cf_collect(e->data.function.args[i], C);
}

static int cf_cand_cmp(const void* a, const void* b) {
    const CfCand* x = a; const CfCand* y = b;
    if (x->depth != y->depth) return x->depth < y->depth ? -1 : 1;
    if (x->leaves != y->leaves) return x->leaves < y->leaves ? -1 : 1;
    return expr_compare(x->key, y->key);
}

/* ------------------------------------------------------------------ */
/*  Building                                                           */
/* ------------------------------------------------------------------ */

static CfField* cf_new(void) {
    CfField* F = calloc(1, sizeof *F);
    F->clv = 4;
    F->lv = calloc((size_t)F->clv, sizeof(CfLevel));
    fmpq_poly_init(F->lv[0].M);
    fmpq_poly_set_coeff_si(F->lv[0].M, 1, 1);      /* t: K = Q, theta = 0 */
    F->lv[0].n = 1;
    fmpz_init(F->lv[0].d); fmpz_one(F->lv[0].d);
    F->nlv = 1;
    F->refs = 1;
    return F;
}

static void cf_destroy(CfField* F) {
    if (!F) return;
    cf_basis_clear(F);
    for (slong j = 0; j < F->nlv; j++) {
        fmpq_poly_clear(F->lv[j].M);
        fmpz_clear(F->lv[j].d);
        if (F->lv[j].key) expr_free(F->lv[j].key);
    }
    free(F->lv);
    for (size_t i = 0; i < F->nat; i++) { expr_free(F->at[i].key); fmpq_poly_clear(F->at[i].img); }
    free(F->at);
    for (size_t i = 0; i < F->ng; i++) { expr_free(F->g[i].expr); fmpq_poly_clear(F->g[i].img); }
    free(F->g);
    free(F);
}

/* How a radical generator b^(1/q) is written back: with its radicand over
 * the basis of the field before it when that is smaller. */
static Expr* cf_radical_gen_expr(CfField* F, const Expr* b, ulong q, const fmpq_poly_t rho) {
    Expr* br = NULL;
    if (cf_has_nested_constant(b) || leaf_count_internal((Expr*)b, true) > 8) {
        Expr* r = cf_render_poly(F, rho);
        if (r) br = eval_and_free(r);
        if (br && leaf_count_internal(br, true) >= leaf_count_internal((Expr*)b, true)) {
            expr_free(br); br = NULL;
        }
    }
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
        (Expr*[]){ br ? br : expr_copy((Expr*)b), make_rational(1, (int64_t)q) }, 2));
}

/* Is r a square in the current field?  1 with sigma^2 = r (either root),
 * 0 when it is not (proved: the norm of y^2 - r is irreducible), -1 when no
 * shift made the norm squarefree. */
static int cf_sqrt_in_field(CfField* F, const fmpq_poly_t r, fmpq_poly_t sigma) {
    CfLevel* L = cf_top(F);
    slong n = L->n;
    KPoly Fy; kp_init(&Fy, 3);
    fmpq_poly_neg(Fy.c + 0, r);
    fmpq_poly_one(Fy.c + 2);
    int res = -1;
    slong maxs = 4 * n + 2;
    for (slong k = 0; k <= 2 * maxs && res < 0; k++) {
        slong s = (k % 2 == 1) ? (k + 1) / 2 : -(k / 2);
        if (n == 1 && s != 0) break;
        fmpq_poly_t G, dG, gg; fmpq_poly_init(G); fmpq_poly_init(dG); fmpq_poly_init(gg);
        alg_charpoly(G, &Fy, s, L);
        fmpq_poly_derivative(dG, G);
        fmpq_poly_gcd(gg, G, dG);
        int sqfree = fmpq_poly_degree(gg) == 0;
        fmpq_poly_clear(dG); fmpq_poly_clear(gg);
        if (!sqfree) { fmpq_poly_clear(G); continue; }
        fmpz_poly_t Gz; fmpz_poly_init(Gz);
        fmpq_poly_get_numerator(Gz, G);
        fmpq_poly_clear(G);
        fmpz_poly_factor_t fac; fmpz_poly_factor_init(fac);
        fmpz_poly_factor(fac, Gz);
        fmpz_poly_clear(Gz);
        if (fac->num == 1) {
            res = 0;                       /* y^2 - r irreducible over K */
        } else {
            /* the root of gcd_K(F(z - s theta), g_0(z)), shifted back */
            fmpq_poly_t w; fmpq_poly_init(w);
            k_theta(w, L);
            fmpq_poly_scalar_mul_si(w, w, -s);
            KPoly Fs; kp_shift(&Fs, &Fy, w, L);
            slong dg = fmpz_poly_degree(fac->p + 0);
            KPoly gk; kp_init(&gk, dg + 1);
            for (slong i = 0; i <= dg; i++) {
                fmpz_t c; fmpz_init(c);
                fmpz_poly_get_coeff_fmpz(c, fac->p + 0, i);
                fmpq_poly_set_fmpz(gk.c + i, c);
                fmpz_clear(c);
            }
            KPoly gs; gs.c = NULL; gs.len = gs.alloc = 0;
            if (kp_monic(&gk, L)) {
                kp_rem_monic(&gk, &Fs, L);
                KPoly Fs2; kp_copy(&Fs2, &Fs);
                if (kp_gcd(&gs, &Fs2, &gk, L) && gs.len == 2) {
                    /* z0 = -g_0, sigma = z0 - s theta */
                    fmpq_poly_neg(sigma, gs.c + 0);
                    fmpq_poly_add(sigma, sigma, w);
                    res = 1;
                }
                kp_clear(&Fs2);
            }
            if (gs.c) kp_clear(&gs);
            kp_clear(&gk); kp_clear(&Fs);
            fmpq_poly_clear(w);
            if (res < 0) res = 0;          /* a degree-2 gcd: irreducible */
        }
        fmpz_poly_factor_clear(fac);
    }
    kp_clear(&Fy);
    return res;
}

/* The primes (below a bound) of numerator and denominator of N_{K/Q}(r),
 * ascending, at most `cap` of them: the candidates for the rational c of a
 * square root sqrt(r) = sqrt(c) sigma (a prime of c divides the norm unless
 * it ramifies in K; the search is presentation only, never a decision). */
static slong cf_norm_primes(const CfField* F, const fmpq_poly_t r, ulong* out, slong cap) {
    const CfLevel* L = F->lv + F->nlv - 1;
    fmpq_t N; fmpq_init(N);
    if (L->n == 1) fmpq_poly_get_coeff_fmpq(N, r, 0);
    else fmpq_poly_resultant(N, L->M, r);
    slong k = 0;
    fmpz_t t; fmpz_init(t);
    for (int side = 0; side < 2; side++) {
        fmpz_abs(t, side ? fmpq_denref(N) : fmpq_numref(N));
        for (ulong p = 2; p < 2000 && k < cap && !fmpz_is_one(t) && !fmpz_is_zero(t); p = n_nextprime(p, 1)) {
            if (!fmpz_divisible_si(t, (slong)p)) continue;
            while (fmpz_divisible_si(t, (slong)p)) fmpz_divexact_ui(t, t, p);
            bool seen = false;
            for (slong i = 0; i < k; i++) if (out[i] == p) seen = true;
            if (!seen) out[k++] = p;
        }
    }
    fmpz_clear(t); fmpq_clear(N);
    for (slong i = 1; i < k; i++)               /* ascending */
        for (slong j = i; j > 0 && out[j - 1] > out[j]; j--) { ulong x = out[j]; out[j] = out[j - 1]; out[j - 1] = x; }
    return k;
}

/* sigma's value at the current theta. */
static int cf_elem_value(const CfField* F, const fmpq_poly_t v, acb_t out, slong prec) {
    acb_t th; acb_init(th);
    int ok = cf_theta_value(F, F->nlv - 1, th, prec);
    if (ok) {
        acb_poly_t P; acb_poly_init(P);
        acb_poly_set_fmpq_poly(P, v, prec);
        acb_poly_evaluate(out, P, th, prec);
        acb_poly_clear(P);
    }
    acb_clear(th);
    return ok;
}

/* The sign eps with value(key) = eps * value(ckey) * sigma (ckey NULL: 1);
 * 0 when undecided. */
static int cf_sign_of(const CfField* F, const Expr* key, const Expr* ckey, const fmpq_poly_t sigma) {
    for (slong prec = CF_PREC_START; prec <= CF_PREC_MAX; prec *= 2) {
        acb_t a, c, v, dp, dm; acb_init(a); acb_init(c); acb_init(v); acb_init(dp); acb_init(dm);
        int ok = cf_value(key, a, prec) && cf_elem_value(F, sigma, v, prec);
        if (ok && ckey) { ok = cf_value(ckey, c, prec); if (ok) acb_mul(v, v, c, prec); }
        int eps = 0;
        if (ok) {
            acb_sub(dp, a, v, prec);
            acb_add(dm, a, v, prec);
            int zp = acb_contains_zero(dp), zm = acb_contains_zero(dm);
            if (zp && !zm) eps = 1;
            else if (zm && !zp) eps = -1;
        }
        acb_clear(a); acb_clear(c); acb_clear(v); acb_clear(dp); acb_clear(dm);
        if (eps) return eps;
    }
    return 0;
}

static int cf_add_candidate(CfField* F, const CfCand* c);

/* sqrt(rho) for the atom c (q = 2): in K (sign by the enclosures), or
 * sqrt(c0) sigma with c0 a rational from the primes of the norm (sqrt(c0)
 * the new generator: Sqrt[5 + 2 Sqrt[6]] = Sqrt[2] + Sqrt[3],
 * Sqrt[-3 - 2 Sqrt[2]] = I (1 + Sqrt[2])).  1 with img set, 0 when neither
 * applies (the caller adds sqrt(rho) itself), -1 to decline. */
static int cf_sqrt_atom(CfField* F, const CfCand* c, const fmpq_poly_t rho, fmpq_poly_t img) {
    fmpq_poly_t sigma; fmpq_poly_init(sigma);
    int st = cf_sqrt_in_field(F, rho, sigma);
    int res = 0;
    if (st == 1) {
        int eps = cf_sign_of(F, c->key, NULL, sigma);
        if (eps) { fmpq_poly_scalar_mul_si(img, sigma, eps); res = 1; }
        else res = -1;
    } else if (st == 0 && fmpq_poly_degree(rho) > 0) {
        /* (a rational radicand is already the simplest generator) */
        ulong pr[6];
        slong np = cf_norm_primes(F, rho, pr, 6);
        /* c0 = +-(a product of these primes), smallest |c0| first, + before - */
        slong nsub = (slong)1 << np;
        slong* ord = malloc((size_t)nsub * sizeof(slong));
        fmpz_t* val = malloc((size_t)nsub * sizeof(fmpz_t));
        for (slong m = 0; m < nsub; m++) {
            ord[m] = m;
            fmpz_init(val[m]); fmpz_one(val[m]);
            for (slong i = 0; i < np; i++) if (m & ((slong)1 << i)) fmpz_mul_ui(val[m], val[m], pr[i]);
        }
        for (slong i = 1; i < nsub; i++)
            for (slong j = i; j > 0 && fmpz_cmp(val[ord[j - 1]], val[ord[j]]) > 0; j--) {
                slong t = ord[j]; ord[j] = ord[j - 1]; ord[j - 1] = t;
            }
        for (slong t = 0; t < 2 * nsub && res == 0; t++) {
            slong m = ord[t / 2];
            int neg = t % 2;
            if (m == 0 && !neg) continue;                    /* c0 = 1: rho itself */
            fmpq_t c0; fmpq_init(c0);
            fmpq_set_fmpz(c0, val[m]);
            if (neg) fmpq_neg(c0, c0);
            fmpq_poly_t r2; fmpq_poly_init(r2);
            fmpq_poly_scalar_div_fmpq(r2, rho, c0);
            if (cf_sqrt_in_field(F, r2, sigma) == 1) {
                Expr* ce = fb_fmpq_to_expr(c0);
                CfCand cc;
                memset(&cc, 0, sizeof cc);
                cc.key = cf_radical_key(ce, 2);
                cc.base = cc.key->data.function.args[0];
                cc.q = 2; cc.kind = CA_RAD;
                int eps = cf_sign_of(F, c->key, cc.key, sigma);
                if (eps && cf_atom_find(F, cc.key) < 0) {
                    /* carry eps sigma across the extension as a scratch atom */
                    Expr* tk = expr_new_symbol("~MthCfScratch");
                    fmpq_poly_scalar_mul_si(sigma, sigma, eps);
                    cf_push_atom(F, tk, CA_RAD, 0, sigma);
                    int ok = cf_add_candidate(F, &cc);
                    long at = cf_atom_find(F, tk);
                    long ac = cf_atom_find(F, cc.key);
                    if (ok && at >= 0 && ac >= 0) {
                        k_mul(img, F->at[at].img, F->at[ac].img, cf_top(F));
                        res = 1;
                    } else res = -1;
                    if (at >= 0) {                           /* drop the scratch atom */
                        expr_free(F->at[at].key);
                        fmpq_poly_clear(F->at[at].img);
                        F->at[at] = F->at[--F->nat];
                    }
                } else if (!eps) res = -1;
                expr_free(cc.key);
                expr_free(ce);
            }
            fmpq_poly_clear(r2);
            fmpq_clear(c0);
        }
        for (slong m = 0; m < nsub; m++) fmpz_clear(val[m]);
        free(val); free(ord);
    }
    fmpq_poly_clear(sigma);
    return res;
}

static int cf_add_candidate(CfField* F, const CfCand* c) {
    fmpq_poly_t img; fmpq_poly_init(img);
    int ok = 0;
    CfLevel* L = cf_top(F);
    if (c->kind == CA_I) {
        KPoly Fy; kp_init(&Fy, 3);
        fmpq_poly_one(Fy.c + 0); fmpq_poly_one(Fy.c + 2);
        Expr* g = cf_unit_i();
        ok = cf_place(F, &Fy, c->key, g, img);
        expr_free(g);
        kp_clear(&Fy);
    } else if (c->kind == CA_ROOT) {
        fmpz_poly_t f; fmpz_poly_init(f);
        slong k;
        if (cf_root_poly(c->key, f, &k)) {
            slong d = fmpz_poly_degree(f);
            KPoly Fy; kp_init(&Fy, d + 1);
            for (slong i = 0; i <= d; i++) {
                fmpz_t z; fmpz_init(z);
                fmpz_poly_get_coeff_fmpz(z, f, i);
                fmpq_poly_set_fmpz(Fy.c + i, z);
                fmpz_clear(z);
            }
            ok = kp_monic(&Fy, L) && cf_place(F, &Fy, c->key, c->key, img);
            kp_clear(&Fy);
        }
        fmpz_poly_clear(f);
    } else {
        fmpq_poly_t rho; fmpq_poly_init(rho);
        if (cf_eval(F, c->base, rho)) {
            int sq = 0;
            if (fmpq_poly_is_zero(rho)) {
                ok = 1;                              /* 0^(1/q) = 0 */
            } else if (c->q == 2 && (sq = cf_sqrt_atom(F, c, rho, img)) != 0) {
                ok = sq > 0;
            } else {
                KPoly Fy; kp_init(&Fy, (slong)c->q + 1);
                fmpq_poly_neg(Fy.c + 0, rho);
                fmpq_poly_one(Fy.c + c->q);
                Expr* g = cf_radical_gen_expr(F, c->base, c->q, rho);
                ok = cf_place(F, &Fy, c->key, g, img);
                expr_free(g);
                kp_clear(&Fy);
            }
        }
        fmpq_poly_clear(rho);
    }
    if (ok) cf_push_atom(F, expr_copy(c->key), c->kind, c->q, img);
    fmpq_poly_clear(img);
    return ok;
}

/* The nfrat image map: an atom's theta-coordinates. */
static Expr* cf_nfrat_image(void* ctx, const Expr* atom) {
    CfField* F = ctx;
    fmpq_poly_t v; fmpq_poly_init(v);
    Expr* r = NULL;
    if (cf_eval(F, atom, v)) r = cf_poly_coord_list(v, cf_top(F)->n);
    fmpq_poly_clear(v);
    return r;
}

static CfField* cf_build_uncached(CfCands* C) {
    CfField* F = cf_new();
    qsort(C->c, C->n, sizeof(CfCand), cf_cand_cmp);
    int ok = 1;
    for (size_t i = 0; i < C->n && ok; i++) ok = cf_add_candidate(F, C->c + i);
    if (ok) ok = cf_basis(F) && cf_top(F)->n >= 1;
    if (!ok) { cf_destroy(F); return NULL; }
    F->nf.minpoly = F->minpoly;
    F->nf.image = cf_nfrat_image;
    F->nf.ctx = F;
    F->nf.basis = F->basis;
    F->nf.basis_coords = F->basis_coords;
    return F;
}

/* ---- memo by atom set ---- */
#define CF_CACHE 16
typedef struct { Expr* key; CfField* F; int used; } CfSlot;
static CfSlot g_cf_cache[CF_CACHE];
static unsigned g_cf_next;
static int g_cf_atexit;

/* The memo's fields at exit.  Registered at the first insert, after FLINT's
 * own cleanup handler, so that it runs first: a live big fmpz is a tagged
 * pointer that valgrind cannot follow, so a cached field would otherwise show
 * its FLINT page as lost. */
static void cf_cache_clear(void) {
    for (unsigned i = 0; i < CF_CACHE; i++) {
        if (!g_cf_cache[i].used) continue;
        expr_free(g_cf_cache[i].key);
        cf_field_free(g_cf_cache[i].F);
        g_cf_cache[i].used = 0;
    }
}

CfField* cf_field_build(const Expr* e) {
    if (!e) return NULL;
    CfCands C; memset(&C, 0, sizeof C);
    cf_collect(e, &C);
    if (C.n == 0) { free(C.c); return NULL; }
    qsort(C.c, C.n, sizeof(CfCand), cf_cand_cmp);
    Expr** ks = malloc(C.n * sizeof(Expr*));
    for (size_t i = 0; i < C.n; i++) ks[i] = expr_copy(C.c[i].key);
    Expr* key = expr_new_function(expr_new_symbol(SYM_List), ks, C.n);
    free(ks);
    CfField* F = NULL;
    int hit = 0;
    for (unsigned i = 0; i < CF_CACHE && !hit; i++)
        if (g_cf_cache[i].used && expr_eq(g_cf_cache[i].key, key)) { F = g_cf_cache[i].F; hit = 1; }
    if (!hit) {
        F = cf_build_uncached(&C);
        if (!g_cf_atexit) { g_cf_atexit = 1; atexit(cf_cache_clear); }
        CfSlot* s = g_cf_cache + (g_cf_next++ % CF_CACHE);
        if (s->used) { expr_free(s->key); cf_field_free(s->F); }
        s->key = key; key = NULL;
        s->F = F;                                     /* NULL: a remembered decline */
        s->used = 1;
    }
    if (key) expr_free(key);
    for (size_t i = 0; i < C.n; i++) expr_free(C.c[i].key);
    free(C.c);
    if (F) F->refs++;
    return F;
}

bool cf_certified_nonzero(const Expr* e) {
    if (!e) return false;
    bool over = false;
    g_pt_n = 0;
    cf_pt_names(e, &over);
    if (over) { g_pt_n = 0; return false; }
    /* a point of its own per symbol, off the real axis (no radicand of a
     * real polynomial meets the branch cut there identically) */
    for (int i = 0; i < g_pt_n; i++) {
        acb_init(g_pt_val + i);
        fmpq_t a; fmpq_init(a);
        fmpq_set_si(a, 13 + 7 * i, 11);
        arb_set_fmpq(acb_realref(g_pt_val + i), a, 256);
        fmpq_set_si(a, 5 + 3 * i, 13);
        arb_set_fmpq(acb_imagref(g_pt_val + i), a, 256);
        fmpq_clear(a);
    }
    bool nz = false;
    for (slong prec = 64; prec <= 256 && !nz; prec *= 2) {
        acb_t v; acb_init(v);
        if (cf_value(e, v, prec) && acb_is_finite(v) && !acb_contains_zero(v)) nz = true;
        acb_clear(v);
    }
    for (int i = 0; i < g_pt_n; i++) acb_clear(g_pt_val + i);
    g_pt_n = 0;
    return nz;
}

void cf_field_free(CfField* F) {
    if (F && --F->refs == 0) cf_destroy(F);
}

const NfratField* cf_field_nfrat(CfField* F) { return F ? &F->nf : NULL; }

long cf_field_degree(const CfField* F) { return F ? (long)F->lv[F->nlv - 1].n : 0; }

Expr* cf_field_render(CfField* F, const Expr* c) {
    if (!F || !c) return NULL;
    fmpq_poly_t v; fmpq_poly_init(v);
    Expr* r = NULL;
    if (!cf_has_symbol(c) && cf_readable(c) && cf_eval(F, c, v)) {
        Expr* t = cf_render_poly(F, v);
        if (t) r = eval_and_free(t);
    }
    fmpq_poly_clear(v);
    return r;
}

/* always: render every maximal constant regardless of size */
static Expr* cf_tidy_walk(CfField* F, const Expr* e, const Expr* complexity, bool always) {
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    if (!cf_has_symbol(e) && cf_holds_algebraic(e) && cf_readable(e)) {
        Expr* r = cf_field_render(F, e);
        if (r) {
            /* a constant written without I is not rewritten through I (a real
             * radical over a field that needed I for another atom) */
            bool keep = always || (score_with_func(r, complexity) < score_with_func(e, complexity) &&
                                   (cf_has_complex(e) || !cf_has_complex(r)));
            if (keep) return r;
            expr_free(r);
        }
        return expr_copy((Expr*)e);
    }
    size_t n = e->data.function.arg_count;
    Expr** a = malloc((n ? n : 1) * sizeof(Expr*));
    bool changed = false;
    for (size_t i = 0; i < n; i++) {
        a[i] = cf_tidy_walk(F, e->data.function.args[i], complexity, always);
        if (!expr_eq(a[i], e->data.function.args[i])) changed = true;
    }
    if (!changed) {
        for (size_t i = 0; i < n; i++) expr_free(a[i]);
        free(a);
        return expr_copy((Expr*)e);
    }
    Expr* r = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    return r;
}

Expr* cf_field_tidy(CfField* F, const Expr* e, const Expr* complexity) {
    if (!F) return expr_copy((Expr*)e);
    return eval_and_free(cf_tidy_walk(F, e, complexity, false));
}

/* Every radicand with a symbol, its constants written over the basis. */
static Expr* cf_canon_walk(CfField* F, const Expr* e) {
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2 &&
        head_is(e->data.function.args[1], SYM_Rational) && cf_has_symbol(e->data.function.args[0])) {
        Expr* b = cf_tidy_walk(F, e->data.function.args[0], NULL, true);
        Expr* bb = cf_canon_walk(F, b);
        expr_free(b);
        return expr_new_function(expr_new_symbol(SYM_Power),
            (Expr*[]){ bb, expr_copy(e->data.function.args[1]) }, 2);
    }
    size_t n = e->data.function.arg_count;
    Expr** a = malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = cf_canon_walk(F, e->data.function.args[i]);
    Expr* r = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    return r;
}

Expr* cf_field_canon_radicands(CfField* F, const Expr* e) {
    if (!F) return expr_copy((Expr*)e);
    return eval_and_free(cf_canon_walk(F, e));
}

/* Internal`ConstantField[e]: {[K : Q], {generators}} for the field of e's
 * constants, $Failed on a decline. */
static Expr* builtin_constant_field(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* in = eval_and_free(cf_expand_algebraic_numbers(res->data.function.args[0]));
    CfField* F = cf_field_build(in);
    expr_free(in);
    if (!F) return expr_new_symbol(SYM_DollarFailed);
    Expr** g = malloc((F->ng ? F->ng : 1) * sizeof(Expr*));
    for (size_t i = 0; i < F->ng; i++) g[i] = expr_copy(F->g[i].expr);
    Expr* gl = expr_new_function(expr_new_symbol(SYM_List), g, F->ng);
    free(g);
    Expr* out = expr_new_function(expr_new_symbol(SYM_List),
        (Expr*[]){ expr_new_integer((int64_t)cf_field_degree(F)), gl }, 2);
    cf_field_free(F);
    return out;
}

/* Internal`ConstantFieldReduce[e]: every maximal constant of e written over
 * the tower basis of the field, whatever its size; $Failed on a decline. */
static Expr* builtin_constant_field_reduce(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* in = eval_and_free(cf_expand_algebraic_numbers(res->data.function.args[0]));
    CfField* F = cf_field_build(in);
    Expr* out = F ? eval_and_free(cf_tidy_walk(F, in, NULL, true)) : expr_new_symbol(SYM_DollarFailed);
    cf_field_free(F);
    expr_free(in);
    return out;
}

/* Internal`ConstantFieldDecide[e]: Simplify's constant-field decision alone
 * (simp_constant_field, zero only): 0 when e vanishes over the radical function
 * field over the tower of its constants, else $Failed. */
static Expr* builtin_constant_field_decide(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* z = simp_constant_field(res->data.function.args[0], NULL, NULL, 1);
    return z ? z : expr_new_symbol(SYM_DollarFailed);
}

void cf_init(void) {
    symtab_add_builtin("Internal`ConstantFieldDecide", builtin_constant_field_decide);
    symtab_get_def("Internal`ConstantFieldDecide")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Internal`ConstantFieldDecide",
        "Internal`ConstantFieldDecide[e] is 0 when e is proven to vanish over the radical function "
        "field over the tower of its constants (Simplify's constant-field decision, transcendental "
        "atoms as indeterminates), else $Failed. A test hook: $Failed proves nothing.");
    symtab_add_builtin("Internal`ConstantField", builtin_constant_field);
    symtab_get_def("Internal`ConstantField")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Internal`ConstantField",
        "Internal`ConstantField[e] is {n, gens}: the number field K of every constant algebraic "
        "number of e (radicals of constants nested to any depth, I, Root objects, AlgebraicNumber), "
        "built exactly as a tower, n = [K : Q], gens its generators simplest first. A nested radical "
        "that lies in the field of the simpler ones is not a generator. $Failed on a decline.");
    symtab_add_builtin("Internal`ConstantFieldReduce", builtin_constant_field_reduce);
    symtab_get_def("Internal`ConstantFieldReduce")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Internal`ConstantFieldReduce",
        "Internal`ConstantFieldReduce[e] writes every maximal constant subexpression of e over the "
        "tower basis of Internal`ConstantField[e] (products of its generators): an exact rewrite, "
        "denested and with rationalised denominators, the principal branch kept. $Failed on a decline.");
}

#else  /* !USE_FLINT */

CfField* cf_field_build(const Expr* e) { (void)e; return NULL; }
void cf_field_free(CfField* F) { (void)F; }
const NfratField* cf_field_nfrat(CfField* F) { (void)F; return NULL; }
long cf_field_degree(const CfField* F) { (void)F; return 0; }
Expr* cf_field_render(CfField* F, const Expr* c) { (void)F; (void)c; return NULL; }
Expr* cf_field_tidy(CfField* F, const Expr* e, const Expr* complexity) { (void)F; (void)complexity; return expr_copy((Expr*)e); }
void cf_init(void) {}
Expr* cf_field_canon_radicands(CfField* F, const Expr* e) { (void)F; return expr_copy((Expr*)e); }
bool cf_certified_nonzero(const Expr* e) { (void)e; return false; }

#endif
