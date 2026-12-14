/*
 * ac_theta.c
 * ----------
 * SiegelTheta (Riemann theta functions with characteristics) and SiegelReduce
 * (reduction of a Riemann matrix to the Siegel fundamental domain), on FLINT's
 * acb_theta (Elkies-Kieffer quasi-linear algorithm, rigorous ball arithmetic).
 *
 *   SiegelTheta[W, s]          = sum_(n in Z^g) exp(pi i n.W.n + 2 pi i n.s)
 *   SiegelTheta[{a, b}, W, s]  = sum_n exp(pi i (n+a).W.(n+a) + 2 pi i (n+a).(s+b))
 *                              = exp(pi i a.W.a + 2 pi i a.(s+b)) SiegelTheta[W, s + W.a + b]
 * W symmetric with positive-definite imaginary part.
 */
#include "ac_internal.h"
#include "ac_numeric.h"
#include "alg_curves.h"

#include <stdlib.h>
#include <string.h>

#include "attr.h"
#include "common.h"
#include "eval.h"
#include "message.h"
#include "symtab.h"
#include "sym_names.h"

#ifdef USE_FLINT
#include <flint/flint.h>
#endif
/* acb_theta (and acb_siegel_reduce) arrived in FLINT 3.1; FLINT 3.0, which
 * Ubuntu 24.04 LTS ships, gets the "requires FLINT" stubs below. */
#if defined(USE_FLINT) && __FLINT_RELEASE >= 30100
#define MTH_HAVE_ACB_THETA 1
#endif

#ifdef MTH_HAVE_ACB_THETA

#include <flint/arb_mat.h>
#include <flint/fmpz_mat.h>
#include <flint/acb_theta.h>
#include "checked_alloc.h"   /* mth_x*alloc: internal buffers never NULL */

/* Validate W (g x g symmetric, Im W positive definite). */
static int siegel_ok(const acb_mat_t W, slong prec) {
    slong g = acb_mat_nrows(W);
    arb_mat_t Y;
    arb_mat_init(Y, g, g);
    int ok = 1;
    for (slong i = 0; i < g && ok; i++)
        for (slong j = 0; j < g; j++) {
            acb_t d;
            acb_init(d);
            acb_sub(d, acb_mat_entry(W, i, j), acb_mat_entry(W, j, i), prec);
            if (!acb_contains_zero(d)) ok = 0;
            acb_clear(d);
            arb_set(arb_mat_entry(Y, i, j), acb_imagref(acb_mat_entry(W, i, j)));
        }
    if (ok) {
        arb_mat_t L;
        arb_mat_init(L, g, g);
        ok = arb_mat_cho(L, Y, prec);
        arb_mat_clear(L);
    }
    arb_mat_clear(Y);
    return ok;
}

/* Make an inexact input W exactly symmetric. An entry and its transpose that
 * differ only by rounding at the input's precision ip (relative to the largest
 * entry, a margin of 2^8 ulps) are replaced by their average; a larger
 * difference is a genuinely asymmetric matrix and gives 0. Without this, a
 * Riemann matrix whose transposed entries differ in the last bits (as a
 * computed one may) was rejected with ::notsg. */
static int siegel_symmetrize(acb_mat_t W, slong ip, slong prec) {
    slong g = acb_mat_nrows(W);
    arb_t scale, a, tol;
    arb_init(scale); arb_init(a); arb_init(tol);
    arb_one(scale);
    for (slong i = 0; i < g; i++)
        for (slong j = 0; j < g; j++) {
            acb_abs(a, acb_mat_entry(W, i, j), prec);
            arb_max(scale, scale, a, prec);
        }
    arb_mul_2exp_si(tol, scale, -(ip - 8));
    int ok = 1;
    for (slong i = 0; i < g && ok; i++)
        for (slong j = i + 1; j < g && ok; j++) {
            acb_t d;
            acb_init(d);
            acb_sub(d, acb_mat_entry(W, i, j), acb_mat_entry(W, j, i), prec);
            acb_abs(a, d, prec);
            if (arb_le(a, tol)) {
                acb_add(d, acb_mat_entry(W, i, j), acb_mat_entry(W, j, i), prec);
                acb_mul_2exp_si(d, d, -1);
                acb_set(acb_mat_entry(W, i, j), d);
                acb_set(acb_mat_entry(W, j, i), d);
            } else ok = 0;
            acb_clear(d);
        }
    arb_clear(scale); arb_clear(a); arb_clear(tol);
    return ok;
}

static Expr* builtin_siegel_theta(Expr* res) {
    const char* H = SYM_SiegelTheta;
    size_t n = res->data.function.arg_count;
    if (n < 2 || n > 3) return builtin_arg_error(H, n, 2, 3);
    Expr* const* a = res->data.function.args;
    const Expr* chars = n == 3 ? a[0] : NULL;
    const Expr* We = a[n - 2];
    const Expr* se = a[n - 1];
    if (!ac_is_head(We, SYM_List) || !ac_is_head(se, SYM_List)) return NULL;
    slong g = (slong)se->data.function.arg_count;
    int shape = g >= 1 && (slong)We->data.function.arg_count == g;
    for (slong i = 0; shape && i < g; i++)
        shape = ac_is_head(We->data.function.args[i], SYM_List) &&
                (slong)We->data.function.args[i]->data.function.arg_count == g;
    if (shape && chars)
        shape = ac_is_head(chars, SYM_List) && chars->data.function.arg_count == 2 &&
                ac_is_head(chars->data.function.args[0], SYM_List) &&
                ac_is_head(chars->data.function.args[1], SYM_List) &&
                (slong)chars->data.function.args[0]->data.function.arg_count == g &&
                (slong)chars->data.function.args[1]->data.function.arg_count == g;
    if (!shape) {
        ac_msg(H, "dims", "%s", "Expected SiegelTheta[W, s] or SiegelTheta[{a, b}, W, s] with W a g x g matrix "
               "and s, a, b vectors of length g (g >= 1).");
        return NULL;
    }
    slong ip = 0, prec = 256;
    acb_mat_t W;
    acb_mat_init(W, g, g);
    acb_ptr s = _acb_vec_init(g), A = _acb_vec_init(g), B = _acb_vec_init(g);
    int ok = ac_expr_to_acb_mat(W, We, prec, &ip);
    for (slong i = 0; ok && i < g; i++) ok = ac_expr_to_acb(s + i, se->data.function.args[i], prec, &ip);
    if (ok && chars) {
        ok = ac_is_head(chars, SYM_List) && chars->data.function.arg_count == 2 &&
             ac_is_head(chars->data.function.args[0], SYM_List) &&
             ac_is_head(chars->data.function.args[1], SYM_List) &&
             (slong)chars->data.function.args[0]->data.function.arg_count == g &&
             (slong)chars->data.function.args[1]->data.function.arg_count == g;
        for (slong i = 0; ok && i < g; i++)
            ok = ac_expr_to_acb(A + i, chars->data.function.args[0]->data.function.args[i], prec, &ip) &&
                 ac_expr_to_acb(B + i, chars->data.function.args[1]->data.function.args[i], prec, &ip);
    }
    Expr* out = NULL;
    if (ok && ip > 0) {
        prec = ip + 30;
        /* re-read at the working precision */
        ip = 0;
        ac_expr_to_acb_mat(W, We, prec, &ip);
        for (slong i = 0; i < g; i++) ac_expr_to_acb(s + i, se->data.function.args[i], prec, NULL);
        if (chars)
            for (slong i = 0; i < g; i++) {
                ac_expr_to_acb(A + i, chars->data.function.args[0]->data.function.args[i], prec, NULL);
                ac_expr_to_acb(B + i, chars->data.function.args[1]->data.function.args[i], prec, NULL);
            }
        if (!siegel_symmetrize(W, ip, prec) || !siegel_ok(W, prec)) {
            ac_msg(H, "notsg", "%s", "The matrix must be symmetric with a positive-definite imaginary part.");
        } else {
            acb_ptr z = _acb_vec_init(g);
            acb_t pre, t, th;
            acb_init(pre); acb_init(t); acb_init(th);
            acb_one(pre);
            for (slong i = 0; i < g; i++) acb_set(z + i, s + i);
            if (chars) {
                /* z = s + W a + b;  pre = exp(pi i a.W.a + 2 pi i a.(s + b)) */
                acb_ptr Wa = _acb_vec_init(g);
                acb_mat_t Am, WA;
                acb_mat_init(Am, g, 1);
                acb_mat_init(WA, g, 1);
                for (slong i = 0; i < g; i++) acb_set(acb_mat_entry(Am, i, 0), A + i);
                acb_mat_mul(WA, W, Am, prec);
                acb_zero(t);
                for (slong i = 0; i < g; i++) {
                    acb_set(Wa + i, acb_mat_entry(WA, i, 0));
                    acb_add(z + i, z + i, Wa + i, prec);
                    acb_add(z + i, z + i, B + i, prec);
                    acb_t u;
                    acb_init(u);
                    acb_mul(u, A + i, Wa + i, prec);        /* a.W.a */
                    acb_add(t, t, u, prec);
                    acb_add(u, s + i, B + i, prec);
                    acb_mul(u, u, A + i, prec);
                    acb_mul_2exp_si(u, u, 1);
                    acb_add(t, t, u, prec);
                    acb_clear(u);
                }
                acb_exp_pi_i(pre, t, prec);
                _acb_vec_clear(Wa, g);
                acb_mat_clear(Am);
                acb_mat_clear(WA);
            }
            acb_theta_one(th, z, W, 0, prec);
            acb_mul(th, th, pre, prec);
            if (acb_is_finite(th)) out = ac_acb_to_expr(th, ip);
            else ac_msg(H, "prec", "%s", "The theta series could not be evaluated at this precision (Im W very "
                        "small or s very large); give the arguments with more digits.");
            acb_clear(pre); acb_clear(t); acb_clear(th);
            _acb_vec_clear(z, g);
        }
    }
    acb_mat_clear(W);
    _acb_vec_clear(s, g);
    _acb_vec_clear(A, g);
    _acb_vec_clear(B, g);
    return out;
}

/* SiegelReduce[W] -> {W', M}: M in Sp(2g, Z), W' = M.W reduced. */
static Expr* builtin_siegel_reduce(Expr* res) {
    const char* H = SYM_SiegelReduce;
    size_t n = res->data.function.arg_count;
    if (n != 1) return builtin_arg_error(H, n, 1, 1);
    const Expr* We = res->data.function.args[0];
    if (!ac_is_head(We, SYM_List)) return NULL;
    slong g = (slong)We->data.function.arg_count;
    int shape = g >= 1;
    for (slong i = 0; shape && i < g; i++)
        shape = ac_is_head(We->data.function.args[i], SYM_List) &&
                (slong)We->data.function.args[i]->data.function.arg_count == g;
    if (!shape) {
        ac_msg(H, "dims", "%s", "The argument must be a square g x g matrix (g >= 1).");
        return NULL;
    }
    acb_mat_t W, R;
    acb_mat_init(W, g, g);
    acb_mat_init(R, g, g);
    slong ip = 0;
    Expr* out = NULL;
    if (ac_expr_to_acb_mat(W, We, 128, &ip) && ip > 0) {
        slong prec = ip + 40;
        ac_expr_to_acb_mat(W, We, prec, NULL);
        if (!siegel_symmetrize(W, ip, prec) || !siegel_ok(W, prec)) {
            ac_msg(H, "notsg", "%s", "The matrix must be symmetric with a positive-definite imaginary part.");
        } else {
            fmpz_mat_t M;
            fmpz_mat_init(M, 2 * g, 2 * g);
            acb_siegel_reduce(M, W, prec);
            acb_siegel_transform(R, M, W, prec);
            /* the image must lie in Siegel space and be reduced (to 2^-10): when
             * the input's imaginary part is tiny against its precision the
             * reduction runs out of digits ({{0.3 + 10^-40 I}} gave 77824.) */
            if (!siegel_ok(R, prec) || !acb_siegel_is_reduced(R, -10, prec)) {
                ac_msg(H, "prec", "%s", "The reduction lost all precision (Im W is tiny against the "
                       "precision of W); give W with more digits.");
                fmpz_mat_clear(M);
                acb_mat_clear(W);
                acb_mat_clear(R);
                return NULL;
            }
            Expr** rows = mth_xmalloc((size_t)(2 * g) * sizeof(Expr*));
            for (slong i = 0; i < 2 * g; i++) {
                Expr** it = mth_xmalloc((size_t)(2 * g) * sizeof(Expr*));
                for (slong j = 0; j < 2 * g; j++) it[j] = ac_fmpz_to_expr(fmpz_mat_entry(M, i, j));
                rows[i] = ac_list(it, (size_t)(2 * g));
                free(it);
            }
            out = ac_list((Expr*[]){ ac_acb_mat_to_expr(R, ip), ac_list(rows, (size_t)(2 * g)) }, 2);
            free(rows);
            fmpz_mat_clear(M);
        }
    }
    acb_mat_clear(W);
    acb_mat_clear(R);
    return out;
}

#else

static Expr* builtin_siegel_theta(Expr* res) {
    (void)res;
    mth_message("SiegelTheta", "noflint", "%s", "SiegelTheta requires FLINT 3.1 or later (acb_theta).");
    return NULL;
}

static Expr* builtin_siegel_reduce(Expr* res) {
    (void)res;
    mth_message("SiegelReduce", "noflint", "%s", "SiegelReduce requires FLINT 3.1 or later (acb_siegel_reduce).");
    return NULL;
}

#endif /* MTH_HAVE_ACB_THETA */

static const char* DOC_THETA =
    "SiegelTheta[W, s] gives the Riemann (Siegel) theta function sum over n in Z^g of "
    "exp(Pi I n.W.n + 2 Pi I n.s) for a g x g complex symmetric matrix W with positive-definite imaginary "
    "part (a point of the Siegel upper half space) and a vector s of length g. SiegelTheta[{a, b}, W, s] "
    "gives the theta function with characteristics a, b (real vectors of length g): the sum of "
    "exp(Pi I (n + a).W.(n + a) + 2 Pi I (n + a).(s + b)), computed as exp(Pi I a.W.a + 2 Pi I a.(s + b)) "
    "SiegelTheta[W, s + W.a + b]. The function evaluates numerically when some argument is an inexact "
    "number, at the least precision among them (machine numbers give machine numbers), and stays "
    "unevaluated for exact arguments (use N). An invalid W gives ::notsg, mismatched shapes ::dims, and a "
    "series that cannot be evaluated at the input's precision (Im W tiny, s huge) ::prec. Algorithm: FLINT's acb_theta "
    "(quasi-linear evaluation by Elkies and Kieffer with rigorous error bounds), after reduction of W to "
    "the Siegel fundamental domain; 30 guard bits are carried. Period matrices from PeriodMatrix and "
    "points from AbelMap plug in directly.";

static const char* DOC_SREDUCE =
    "SiegelReduce[W] reduces a g x g Riemann matrix W (complex symmetric, positive-definite imaginary "
    "part, inexact entries) towards the Siegel fundamental domain, returning {W', M} with M an integer "
    "symplectic 2g x 2g matrix ({{A, B}, {C, D}} blocks) and W' = (A W + B)(C W + D)^-1 the transformed matrix, "
    "whose imaginary part is Minkowski-reduced and whose real part lies in [-1/2, 1/2]; the theta series "
    "converges fastest there. Algorithm: FLINT's acb_siegel_reduce (Siegel's algorithm with LLL); the image "
    "is checked to be in Siegel space and reduced. An invalid W gives ::notsg, a non-square argument ::dims, "
    "and an input whose imaginary part is too small for its precision ::prec (give W with more digits). "
    "Corresponds to Maple's algcurves[Siegel].";

void ac_theta_register(void) {
    symtab_add_builtin("SiegelTheta", builtin_siegel_theta);
    symtab_get_def("SiegelTheta")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("SiegelTheta", DOC_THETA);
    symtab_add_builtin("SiegelReduce", builtin_siegel_reduce);
    symtab_get_def("SiegelReduce")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("SiegelReduce", DOC_SREDUCE);
}
