/*
 * ac_numeric.c
 * ------------
 * Numbers between Exprs and FLINT ball arithmetic for the numerical half of
 * the algebraic-curves package (Siegel theta, period matrices, Abel map).
 *
 * PRECISION.  An Expr number is "inexact" when it is a machine real (53 bits)
 * or an MPFR real (its own precision); exact integers and rationals have no
 * precision of their own.  A numeric head evaluates only when some argument is
 * inexact, at the least precision among the inexact ones (the convention of
 * the kernel's numeric functions), and returns machine numbers at 53 bits and
 * MPFR numbers above.
 */
#ifdef USE_MPFR
#include <mpfr.h>              /* before FLINT: enables arf_set_mpfr / arf_get_mpfr */
#endif
#include "ac_numeric.h"

#include "sym_names.h"   /* both branches register property symbols */
#ifdef USE_FLINT

#include <stdlib.h>
#include <string.h>

#include <flint/arf.h>

#include "eval.h"
#include "flint_bridge_internal.h"
#include "numeric.h"
#include "checked_alloc.h"   /* mth_x*alloc: internal buffers never NULL */

/* Precision of a real Expr: 0 exact, 53 machine, bits for MPFR, -1 not a number. */
static slong real_prec(const Expr* e) {
    switch (e->type) {
    case EXPR_INTEGER:
    case EXPR_BIGINT:
        return 0;
    case EXPR_REAL:
        return 53;
#ifdef USE_MPFR
    case EXPR_MPFR:
        return (slong)mpfr_get_prec(e->data.mpfr);
#endif
    case EXPR_FUNCTION:
        if (ac_is_head(e, SYM_Rational) && e->data.function.arg_count == 2) return 0;
        return -1;
    default:
        return -1;
    }
}

static int real_to_arb(arb_t r, const Expr* e, slong prec) {
    switch (e->type) {
    case EXPR_INTEGER:
        arb_set_si(r, (slong)e->data.integer);
        return 1;
    case EXPR_BIGINT: {
        fmpz_t z;
        fmpz_init(z);
        fmpz_set_mpz(z, e->data.bigint);
        arb_set_fmpz(r, z);
        fmpz_clear(z);
        return 1;
    }
    case EXPR_REAL:
        arb_set_d(r, e->data.real);
        return 1;
#ifdef USE_MPFR
    case EXPR_MPFR:
        arf_set_mpfr(arb_midref(r), e->data.mpfr);
        mag_zero(arb_radref(r));
        return 1;
#endif
    default: {
        fmpq_t q;
        fmpq_init(q);
        int ok = ac_expr_to_fmpq(e, q);
        if (ok) arb_set_fmpq(r, q, prec);
        fmpq_clear(q);
        return ok;
    }
    }
}

int ac_expr_to_acb(acb_t z, const Expr* e, slong prec, slong* inexact_prec) {
    const Expr* re = e;
    const Expr* im = NULL;
    if (ac_is_head(e, SYM_Complex) && e->data.function.arg_count == 2) {
        re = e->data.function.args[0];
        im = e->data.function.args[1];
    }
    slong p1 = real_prec(re), p2 = im ? real_prec(im) : 0;
    if (p1 < 0 || p2 < 0) return 0;
    if (!real_to_arb(acb_realref(z), re, prec)) return 0;
    if (im) {
        if (!real_to_arb(acb_imagref(z), im, prec)) return 0;
    } else {
        arb_zero(acb_imagref(z));
    }
    if (inexact_prec) {
        slong p = p1 > 0 ? p1 : 0;
        if (p2 > 0 && (p == 0 || p2 < p)) p = p2;
        if (p > 0 && (*inexact_prec == 0 || p < *inexact_prec)) *inexact_prec = p;
    }
    return 1;
}

static Expr* arb_to_expr(const arb_t x, slong out_prec) {
    if (out_prec <= 53) return expr_new_real(arf_get_d(arb_midref(x), ARF_RND_NEAR));
#ifdef USE_MPFR
    mpfr_t m;
    mpfr_init2(m, (mpfr_prec_t)out_prec);
    arf_get_mpfr(m, arb_midref(x), MPFR_RNDN);
    Expr* r = expr_new_mpfr_move(m);
    return r;
#else
    return expr_new_real(arf_get_d(arb_midref(x), ARF_RND_NEAR));
#endif
}

Expr* ac_acb_to_expr(const acb_t z, slong out_prec) {
    /* a real part below the output precision relative to the imaginary part is
     * numerical noise of a purely imaginary value (the tolerance leaves a
     * quarter of the bits for cancellation, as in A^-1 B) */
    if (!arb_contains_zero(acb_imagref(z)) && !arb_is_zero(acb_realref(z))) {
        arf_t t;
        arf_init(t);
        arf_abs(t, arb_midref(acb_imagref(z)));
        arf_mul_2exp_si(t, t, -(out_prec - FLINT_MAX(6, out_prec / 4)));
        int tiny = arf_cmpabs(arb_midref(acb_realref(z)), t) < 0;
        arf_clear(t);
        if (tiny) {
            acb_t w;
            acb_init(w);
            arb_set(acb_imagref(w), acb_imagref(z));
            Expr* r = ac_acb_to_expr(w, out_prec);
            acb_clear(w);
            return r;
        }
    }
    Expr* re = arb_is_zero(acb_realref(z)) && !arb_contains_zero(acb_imagref(z))
                   ? expr_new_integer(0) : arb_to_expr(acb_realref(z), out_prec);
    /* an imaginary part not distinguishable from 0 (its ball contains 0, or it
     * is below the output precision relative to the real part) is dropped */
    if (arb_contains_zero(acb_imagref(z))) return re;
    {
        arf_t t;
        arf_init(t);
        arf_abs(t, arb_midref(acb_realref(z)));
        arf_mul_2exp_si(t, t, -(out_prec - FLINT_MAX(6, out_prec / 4)));
        int tiny = arf_cmpabs(arb_midref(acb_imagref(z)), t) < 0;
        arf_clear(t);
        if (tiny) return re;
    }
    Expr* im = arb_to_expr(acb_imagref(z), out_prec);
    return ac_eval(ac_fn(SYM_Complex, 2, re, im));
}

int ac_expr_to_acb_mat(acb_mat_t M, const Expr* e, slong prec, slong* inexact_prec) {
    if (!ac_is_head(e, SYM_List)) return 0;
    slong r = (slong)e->data.function.arg_count;
    if (r != acb_mat_nrows(M)) return 0;
    for (slong i = 0; i < r; i++) {
        const Expr* row = e->data.function.args[i];
        if (!ac_is_head(row, SYM_List) || (slong)row->data.function.arg_count != acb_mat_ncols(M)) return 0;
        for (slong j = 0; j < acb_mat_ncols(M); j++)
            if (!ac_expr_to_acb(acb_mat_entry(M, i, j), row->data.function.args[j], prec, inexact_prec))
                return 0;
    }
    return 1;
}

Expr* ac_acb_mat_to_expr(const acb_mat_t M, slong out_prec) {
    slong r = acb_mat_nrows(M), c = acb_mat_ncols(M);
    Expr** rows = mth_xmalloc((size_t)(r > 0 ? r : 1) * sizeof(Expr*));
    for (slong i = 0; i < r; i++) {
        Expr** it = mth_xmalloc((size_t)(c > 0 ? c : 1) * sizeof(Expr*));
        for (slong j = 0; j < c; j++) it[j] = ac_acb_to_expr(acb_mat_entry(M, i, j), out_prec);
        rows[i] = ac_list(it, (size_t)c);
        free(it);
    }
    Expr* out = ac_list(rows, (size_t)r);
    free(rows);
    return out;
}

void ac_acb_mat_trim(acb_mat_t M, slong out_prec, int unit_floor) {
    /* the scale: the largest |component|, at least 1 when unit_floor */
    arf_t mx, t, a;
    arf_init(mx); arf_init(t); arf_init(a);
    if (unit_floor) arf_one(mx);
    for (slong i = 0; i < acb_mat_nrows(M); i++)
        for (slong j = 0; j < acb_mat_ncols(M); j++) {
            acb_srcptr z = acb_mat_entry(M, i, j);
            arf_abs(a, arb_midref(acb_realref(z)));
            if (arf_cmp(a, mx) > 0) arf_set(mx, a);
            arf_abs(a, arb_midref(acb_imagref(z)));
            if (arf_cmp(a, mx) > 0) arf_set(mx, a);
        }
    arf_mul_2exp_si(t, mx, -(out_prec - FLINT_MAX(6, out_prec / 4)));
    acb_t w;
    acb_init(w);
    for (slong i = 0; i < acb_mat_nrows(M); i++)
        for (slong j = 0; j < acb_mat_ncols(M); j++) {
            acb_set(w, acb_mat_entry(M, i, j));
            int re0 = arf_cmpabs(arb_midref(acb_realref(w)), t) < 0;
            int im0 = arf_cmpabs(arb_midref(acb_imagref(w)), t) < 0;
            if (re0) arb_zero(acb_realref(w));
            if (im0) arb_zero(acb_imagref(w));
            if (re0 || im0) acb_set(acb_mat_entry(M, i, j), w);
        }
    acb_clear(w);
    arf_clear(mx); arf_clear(t); arf_clear(a);
}

slong ac_working_precision(Expr* const* opts, size_t n, slong deflt) {
    for (size_t i = 0; i < n; i++) {
        const Expr* o = opts[i];
        if (ac_is_head(o, SYM_Rule) && o->data.function.arg_count == 2 &&
            o->data.function.args[0]->type == EXPR_SYMBOL &&
            o->data.function.args[0]->data.symbol.name == SYM_WorkingPrecision) {
            const Expr* v = o->data.function.args[1];
            /* the WIDTH that carries d digits (the kernel's guard bits included), so a
             * result computed and returned at this width reports Precision d, as
             * N[..., d] does (numeric.h); MachinePrecision is the 53-bit double */
            if (v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_MachinePrecision) return 53;
            if (v->type == EXPR_INTEGER && v->data.integer > 0 && v->data.integer < 100000)
                return v->data.integer <= 15 ? 53 : (slong)numeric_digits_to_bits((double)v->data.integer);
            if (v->type == EXPR_REAL && v->data.real > 0 && v->data.real < 100000)
                return v->data.real <= 15.0 ? 53 : (slong)numeric_digits_to_bits(v->data.real);
            return -1;
        }
    }
    return deflt;
}

#endif /* USE_FLINT */
