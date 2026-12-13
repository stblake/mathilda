/*
 * ac_forms.c
 * ----------
 * Normal forms (wave W3): AlgebraicCurveParametrization (genus 0),
 * AlgebraicCurveImplicitization, WeierstrassForm and JInvariant (genus 1),
 * HyperellipticCurveQ and HyperellipticForm (genus >= 2).
 *
 * Everything is built on the Riemann-Roch spaces of ac_divisor.c and on exact
 * Laurent expansions at a rational place (ac_place_laurent):
 *  - genus 0 (van Hoeij 1997, rational-point case): L(P) = <1, h> for a
 *    rational place P, and h : C -> P^1 is birational; its inverse comes from
 *    the resultants Res_y(f, num(h) - t den(h)) (linear in x) and
 *    Res_x(...) (linear in y).
 *  - genus 1 (van Hoeij 1995): u in L(2P), v in L(3P) with poles exactly 2
 *    and 3 at P; the seven functions 1, u, v, u^2, uv, u^3, v^2 lie in the
 *    6-dimensional L(6P), and their one linear relation -- read off the Laurent
 *    coefficients at P of orders -6..0, which determine an element of L(6P) --
 *    is a Weierstrass equation, made monic and short by the usual
 *    substitutions.  The inverse map x = (a(u) + b(u) v)/c(u) is the unique
 *    solution of a linear system on Laurent coefficients at P.
 *  - hyperelliptic test (Noether / Petri): the products of the g holomorphic
 *    differentials span a space of dimension 3g - 3 on a non-hyperelliptic
 *    curve and 2g - 1 on a hyperelliptic one.
 * Every result is verified by substitution before it is returned.
 */
#include "ac_internal.h"
#include "ac_local.h"
#include "ac_linalg.h"
#include "alg_curves.h"

#include "sym_names.h"   /* both branches register property symbols */
#ifdef USE_FLINT

#include <stdarg.h>
#include <stdlib.h>
#include <string.h>

#include <flint/fmpq_mat.h>
#include <flint/fmpz_mpoly.h>

#include "attr.h"
#include "common.h"
#include "eval.h"
#include "parse.h"
#include "symtab.h"
#include "checked_alloc.h"   /* mth_x*alloc: internal buffers never NULL */

/* ------------------------------------------------------------------ */
/*  Helpers                                                            */
/* ------------------------------------------------------------------ */

/* Evaluate `code` (a slot function body, #1..#n) on owned arguments. */
static Expr* run(const char* code, size_t n, ...) {
    char buf[1024];
    snprintf(buf, sizeof buf, "(%s)&", code);
    Expr* fn = parse_expression(buf);
    if (!fn) return NULL;
    Expr* args[16];               /* n <= 16 */
    va_list ap;
    va_start(ap, n);
    for (size_t i = 0; i < n; i++) args[i] = va_arg(ap, Expr*);
    va_end(ap);
    Expr* call = expr_new_function(fn, args, n);
    return ac_eval(call);
}

static int is_true(const Expr* e) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_True;
}

static slong curve_genus(AcCurve* c) {
    Expr* ge = ac_apply_property(c, "Genus");
    slong g = (ge && ge->type == EXPR_INTEGER) ? (slong)ge->data.integer : -1;
    if (ge) expr_free(ge);
    return g;
}

/* The affine polynomial f as an Expr. */
static Expr* curve_poly(AcCurve* c) {
    return ac_bpoly_to_expr(c->f, c->x, c->y);
}

/* A rational place of c, as a point key {x, y, z}; NULL if none is found in
 * a small height search (points at infinity first). */
static Expr* find_rational_place(AcCurve* c) {
    /* points at infinity: [t : 1 : 0] with t a rational root of F_d(t, 1) */
    ac_bpoly_t Y1, X1;
    ac_bpoly_init(Y1);
    ac_bpoly_init(X1);
    ac_charts_at_infinity(Y1, X1, c->f);
    Expr* found = NULL;
    {
        fmpz_t z;
        fmpz_init(z);
        fmpz_poly_t q;
        fmpz_poly_init(q);
        ac_bpoly_eval_x(q, Y1, z);              /* F(t, 1, 0) */
        fmpz_clear(z);
        if (fmpz_poly_degree(q) >= 1) {
            Expr* t = expr_new_symbol("$ACT");
            Expr* qe = ac_fmpz_poly_to_expr(q, t);
            Expr* roots = run("Cases[Flatten[Solve[#1 == 0, #2]], (#2 -> r_Rational | r_Integer) :> r]", 2, qe, t);
            if (roots && ac_is_head(roots, SYM_List)) {
                for (size_t i = 0; i < roots->data.function.arg_count && !found; i++) {
                    Expr* key = ac_list((Expr*[]){ expr_copy(roots->data.function.args[i]),
                                                   expr_new_integer(1), expr_new_integer(0) }, 3);
                    if (ac_rational_place_ok(c, key)) found = key;
                    else expr_free(key);
                }
            }
            if (roots) expr_free(roots);
        }
        fmpz_poly_clear(q);
    }
    if (!found) {
        Expr* key = ac_list((Expr*[]){ expr_new_integer(1), expr_new_integer(0), expr_new_integer(0) }, 3);
        fmpz_t z;
        fmpz_init(z);
        fmpz_poly_t q;
        fmpz_poly_init(q);
        ac_bpoly_eval_x(q, X1, z);               /* F(1, y, 0) */
        if (fmpz_poly_degree(q) >= 0 && fmpz_is_zero(q->coeffs + 0) && ac_rational_place_ok(c, key))
            found = key;
        else expr_free(key);
        fmpz_clear(z);
        fmpz_poly_clear(q);
    }
    ac_bpoly_clear(Y1);
    ac_bpoly_clear(X1);
    /* affine points of small height */
    for (slong h = 0; h <= 12 && !found; h++) {
        for (slong den = 1; den <= h + 1 && !found; den++) {
            for (slong s = -1; s <= 1 && !found; s += 2) {
                slong num = s * (h + 1 - den);
                if (s < 0 && num == 0) continue;
                if (ac_slong_gcd(num, den) != 1) continue;
                Expr* x0 = ac_eval(ac_fn(SYM_Times, 2, expr_new_integer(num),
                                         ac_fn(SYM_Power, 2, expr_new_integer(den), expr_new_integer(-1))));
                Expr* fx = curve_poly(c);
                Expr* roots = run("Cases[Flatten[Solve[(#1 /. #2 -> #3) == 0, #4]], (#4 -> r_Rational | r_Integer) :> r]", 4,
                                  fx, expr_copy((Expr*)c->x), expr_copy(x0), expr_copy((Expr*)c->y));
                if (roots && ac_is_head(roots, SYM_List)) {
                    for (size_t i = 0; i < roots->data.function.arg_count && !found; i++) {
                        Expr* key = ac_list((Expr*[]){ expr_copy(x0), expr_copy(roots->data.function.args[i]) }, 2);
                        if (ac_rational_place_ok(c, key)) found = key;
                        else expr_free(key);
                    }
                }
                if (roots) expr_free(roots);
                expr_free(x0);
            }
        }
    }
    return found;
}

/* The "Point" -> P option among rest (removing nothing); NULL if absent. */
static const Expr* point_option(Expr* const* r, size_t n) {
    for (size_t i = 0; i < n; i++) {
        const Expr* e = r[i];
        if (ac_is_head(e, SYM_Rule) && e->data.function.arg_count == 2 &&
            e->data.function.args[0]->type == EXPR_STRING &&
            strcmp(e->data.function.args[0]->data.string, "Point") == 0)
            return e->data.function.args[1];
    }
    return NULL;
}

/* The place to work at: the option, validated, or a search. */
static Expr* chosen_place(AcCurve* c, Expr* const* r, size_t n, const char* H) {
    const Expr* p = point_option(r, n);
    if (p) {
        if (ac_rational_place_ok(c, p)) return expr_copy((Expr*)p);
        char* s = ac_str(p);
        ac_msg(H, "pt", "%s is not a rational point of the curve with a single branch.", s);
        free(s);
        return NULL;
    }
    Expr* k = find_rational_place(c);
    if (!k) ac_msg(H, "norat", "%s", "No rational point was found on the curve; give one with \"Point\" -> {x0, y0}.");
    return k;
}

/* L(n P) as a list, P a key. */
static Expr* rr_multiple(AcCurve* c, const Expr* key, slong n, const char* H) {
    Expr* rule = ac_rule(expr_copy((Expr*)key), expr_new_integer(n));
    Expr* assoc = expr_new_function(expr_new_symbol(SYM_Association), &rule, 1);
    slong dim = 0;
    Expr* b = ac_riemann_roch(c, assoc, &dim, H);
    expr_free(assoc);
    return b;
}

/* Order of the pole at P (0 if regular); -1 on failure. */
static slong pole_order(AcCurve* c, const Expr* key, Expr* h, slong maxpole) {
    fmpq_mat_t L;
    fmpq_mat_init(L, 1, maxpole + 1);
    Expr* const fs[1] = { h };
    slong po = -1;
    if (ac_place_laurent(c, key, fs, 1, -maxpole, 0, L)) {
        po = 0;
        for (slong j = 0; j <= maxpole; j++)
            if (!fmpq_is_zero(fmpq_mat_entry(L, 0, j))) { po = maxpole - j; break; }
    }
    fmpq_mat_clear(L);
    return po;
}

/* ------------------------------------------------------------------ */
/*  Parametrization (genus 0)                                          */
/* ------------------------------------------------------------------ */

/* x (or y) as a rational function of t from Res(num - t den, f): the factor
 * linear in `var`.  Consumes res. */
static Expr* solve_linear_factor(Expr* res, const Expr* var, const Expr* t) {
    return run("Module[{fl = FactorList[#1], c}, "
               "c = Select[fl[[All, 1]], Function[{z}, Exponent[z, #2] == 1 && !FreeQ[z, #3]]]; "
               "If[c === {}, c = Select[fl[[All, 1]], Function[{z}, Exponent[z, #2] == 1]]]; "
               "If[c === {}, $Failed, Together[-Coefficient[First[c], #2, 0]/Coefficient[First[c], #2, 1]]]]",
               3, res, expr_copy((Expr*)var), expr_copy((Expr*)t));
}

static Expr* prop_parametrization(AcCurve* c, Expr* const* r, size_t n) {
    const char* H = SYM_AlgebraicCurveParametrization;
    if (n < 1 || r[0]->type != EXPR_SYMBOL) {
        ac_msg(H, "par", "%s", "The second argument must be a symbol for the parameter.");
        return NULL;
    }
    /* the computation runs in a private parameter, renamed to the user's at the
     * end: a parameter named like a curve variable (t = x) would otherwise be
     * substituted away by the curve's own rules ({x -> 1, y -> 1} for y^2 = x^3) */
    const Expr* t_user = r[0];
    slong g = curve_genus(c);
    if (g < 0) return NULL;
    if (g != 0) {
        ac_msg(H, "genus", "The curve has genus %ld; only genus-0 curves have a rational parametrization.", (long)g);
        return NULL;
    }
    Expr* t_priv = expr_new_symbol("Internal`ACParameter");
    const Expr* t = t_priv;
    Expr* P = chosen_place(c, r + 1, n - 1, H);
    if (!P) return NULL;
    Expr* L = rr_multiple(c, P, 1, H);
    Expr* out = NULL;
    if (L && ac_is_head(L, SYM_List) && L->data.function.arg_count == 2) {
        /* the non-constant element */
        Expr* h = NULL;
        for (size_t i = 0; i < 2 && !h; i++) {
            Expr* e = L->data.function.args[i];
            Expr* fr = run("FreeQ[#1, #2] && FreeQ[#1, #3]", 3, expr_copy(e),
                           expr_copy((Expr*)c->x), expr_copy((Expr*)c->y));
            if (!is_true(fr)) h = expr_copy(e);
            if (fr) expr_free(fr);
        }
        if (h) {
            Expr* f = curve_poly(c);
            Expr* rx = run("Resultant[Numerator[Together[#1]] - #2 Denominator[Together[#1]], #3, #4]", 4,
                           expr_copy(h), expr_copy((Expr*)t), expr_copy(f), expr_copy((Expr*)c->y));
            Expr* ry = run("Resultant[Numerator[Together[#1]] - #2 Denominator[Together[#1]], #3, #4]", 4,
                           expr_copy(h), expr_copy((Expr*)t), expr_copy(f), expr_copy((Expr*)c->x));
            Expr* X = rx ? solve_linear_factor(expr_copy(rx), c->x, t) : NULL;
            Expr* Y = ry ? solve_linear_factor(expr_copy(ry), c->y, t) : NULL;
            if (X && Y && !(X->type == EXPR_SYMBOL && X->data.symbol.name == SYM_DollarFailed) &&
                !(Y->type == EXPR_SYMBOL && Y->data.symbol.name == SYM_DollarFailed)) {
                Expr* chk = run("PossibleZeroQ[Together[#1 /. {#2 -> #3, #4 -> #5}]]", 5, expr_copy(f),
                                expr_copy((Expr*)c->x), expr_copy(X), expr_copy((Expr*)c->y), expr_copy(Y));
                if (is_true(chk))
                    out = ac_list((Expr*[]){ ac_rule(expr_copy((Expr*)c->x), expr_copy(X)),
                                             ac_rule(expr_copy((Expr*)c->y), expr_copy(Y)) }, 2);
                if (chk) expr_free(chk);
            }
            if (X) expr_free(X);
            if (Y) expr_free(Y);
            if (rx) expr_free(rx);
            if (ry) expr_free(ry);
            expr_free(f);
            expr_free(h);
        }
    }
    if (L) expr_free(L);
    expr_free(P);
    if (out) out = run("#1 /. #2 -> #3", 3, out, expr_copy(t_priv), expr_copy((Expr*)t_user));
    expr_free(t_priv);
    if (!out) ac_msg(H, "fail", "%s", "The parametrization could not be completed.");
    return out;
}

/* ------------------------------------------------------------------ */
/*  Implicitization                                                    */
/* ------------------------------------------------------------------ */

static Expr* builtin_implicitization(Expr* res) {
    const char* H = SYM_AlgebraicCurveImplicitization;
    size_t n = res->data.function.arg_count;
    if (n != 3) return builtin_arg_error(H, n, 3, 3);
    Expr* const* a = res->data.function.args;
    if (!ac_is_head(a[0], SYM_List) || a[0]->data.function.arg_count != 2 || a[1]->type != EXPR_SYMBOL ||
        !ac_is_head(a[2], SYM_List) || a[2]->data.function.arg_count != 2) {
        ac_msg(H, "args", "%s", "Expected {X(t), Y(t)}, t, {x, y} with X, Y rational functions of t.");
        return NULL;
    }
    /* X and Y must be rational functions of t (a Resultant of Sin[t] stays
     * unevaluated and would otherwise become the "curve") */
    Expr* imp = run("Module[{p = Together[#1[[1]]], q = Together[#1[[2]]], r, fl},"
                    " If[!AllTrue[{Numerator[p], Denominator[p], Numerator[q], Denominator[q]},"
                    "    Function[{z}, PolynomialQ[z, #2]]], $Failed,"
                    "  r = Resultant[Denominator[p] #3[[1]] - Numerator[p], Denominator[q] #3[[2]] - Numerator[q], #2];"
                    "  fl = Select[FactorList[r][[All, 1]], Function[{z}, !FreeQ[z, #3[[1]]] || !FreeQ[z, #3[[2]]]]];"
                    "  If[Length[fl] == 1, First[fl], $Failed]]]",
                    3, expr_copy(a[0]), expr_copy(a[1]), expr_copy(a[2]));
    if (!imp || (imp->type == EXPR_SYMBOL && imp->data.symbol.name == SYM_DollarFailed)) {
        if (imp) expr_free(imp);
        ac_msg(H, "fail", "%s", "The implicit equation could not be determined (are X and Y rational functions of t, not both constant?).");
        return NULL;
    }
    /* validated here: an invalid curve (symbolic coefficients, ...) is a message
     * and an unevaluated call, not an inert AlgebraicCurve[...] that only looks
     * like an answer */
    Expr* cur = ac_canonicalize(H, imp, a[2]);
    expr_free(imp);
    return cur;
}

/* ------------------------------------------------------------------ */
/*  Weierstrass form (genus 1)                                         */
/* ------------------------------------------------------------------ */

/* Solve sum c_k F_k = 0 on Laurent coefficients at P (orders lo..hi). */
static slong laurent_relations(AcCurve* c, const Expr* P, Expr* const* F, slong nf, slong lo, slong hi,
                               fmpq_mat_t N) {
    fmpq_mat_t L;
    fmpq_mat_init(L, nf, hi - lo + 1);
    slong k = -1;
    if (ac_place_laurent(c, P, F, nf, lo, hi, L)) {
        AcQRows rows;
        acq_init(&rows, nf);
        /* equation per order: sum_k c_k L[k, j] = 0 */
        for (slong j = 0; j <= hi - lo; j++) {
            AcNF* Q = ac_nf_new_q();
            gr_ptr* co = flint_malloc((size_t)nf * sizeof(gr_ptr));
            for (slong i = 0; i < nf; i++) {
                co[i] = ac_nf_elem_new(Q);
                GR_IGNORE(gr_set_fmpq(co[i], fmpq_mat_entry(L, i, j), Q->K));
            }
            acq_add_field_equation(&rows, (gr_srcptr*)co, Q);
            for (slong i = 0; i < nf; i++) ac_nf_elem_free(co[i], Q);
            flint_free(co);
            ac_nf_free(Q);
        }
        k = acq_nullspace(N, &rows);
        acq_clear(&rows);
    }
    fmpq_mat_clear(L);
    return k;
}

/* w = (a(u) + b(u) v)/c(u) for a function w of degree <= dw on C. */
static Expr* express_in_uv(AcCurve* c, const Expr* P, Expr* w, Expr* u, Expr* v, slong dw,
                           const Expr* us, const Expr* vs) {
    for (slong N = dw; N <= dw + 6; N++) {
        slong nf = 3 * (N + 1);
        Expr** F = mth_xmalloc((size_t)nf * sizeof(Expr*));
        for (slong k = 0; k <= N; k++) {
            F[k] = run("#1 #2^#3", 3, expr_copy(w), expr_copy(u), expr_new_integer(k));
            F[N + 1 + k] = run("#1^#2", 2, expr_copy(u), expr_new_integer(k));
            F[2 * (N + 1) + k] = run("#1 #2^#3", 3, expr_copy(v), expr_copy(u), expr_new_integer(k));
        }
        slong span = 2 * N + 3 + 2 * dw + 2;
        fmpq_mat_t Nm;
        slong k = laurent_relations(c, P, F, nf, -span, span, Nm);
        Expr* out = NULL;
        for (slong col = 0; col < k && !out; col++) {
            int cz = 1;
            for (slong i = 0; i <= N; i++) if (!fmpq_is_zero(fmpq_mat_entry(Nm, i, col))) cz = 0;
            if (cz) continue;
            /* w c(u) + a'(u) + b'(u) v = 0  ->  w = -(a' + b' v)/c */
            Expr** cc = mth_xmalloc((size_t)(N + 1) * sizeof(Expr*));
            Expr** aa = mth_xmalloc((size_t)(N + 1) * sizeof(Expr*));
            Expr** bb = mth_xmalloc((size_t)(N + 1) * sizeof(Expr*));
            for (slong i = 0; i <= N; i++) {
                cc[i] = ac_fmpq_to_expr(fmpq_mat_entry(Nm, i, col));
                aa[i] = ac_fmpq_to_expr(fmpq_mat_entry(Nm, N + 1 + i, col));
                bb[i] = ac_fmpq_to_expr(fmpq_mat_entry(Nm, 2 * (N + 1) + i, col));
            }
            out = run("Together[-(FromDigits[Reverse[#2], #4] + FromDigits[Reverse[#3], #4] #5)/FromDigits[Reverse[#1], #4]]",
                      5, ac_list(cc, (size_t)(N + 1)), ac_list(aa, (size_t)(N + 1)), ac_list(bb, (size_t)(N + 1)),
                      expr_copy((Expr*)us), expr_copy((Expr*)vs));
            free(cc); free(aa); free(bb);
        }
        if (k >= 0) fmpq_mat_clear(Nm);
        for (slong i = 0; i < nf; i++) expr_free(F[i]);
        free(F);
        if (out) return out;
    }
    return NULL;
}

/* {short equation, {u -> U(x,y), v -> V(x,y)}, {x -> X(u,v), y -> Y(u,v)}}
 * and the coefficients A, B (owned) of v^2 = u^3 + A u + B. */
static Expr* weierstrass(AcCurve* c, Expr* const* r, size_t n, const Expr* us, const Expr* vs,
                         const char* H, Expr** Aout, Expr** Bout) {
    slong g = curve_genus(c);
    if (g < 0) return NULL;
    if (g != 1) {
        ac_msg(H, "genus", "The curve has genus %ld; a Weierstrass form needs genus 1.", (long)g);
        return NULL;
    }
    Expr* P = chosen_place(c, r, n, H);
    if (!P) return NULL;
    Expr* out = NULL;
    Expr* L2 = rr_multiple(c, P, 2, H);
    Expr* L3 = rr_multiple(c, P, 3, H);
    Expr *u = NULL, *v = NULL;
    if (L2 && L3) {
        for (size_t i = 0; i < L2->data.function.arg_count && !u; i++)
            if (pole_order(c, P, L2->data.function.args[i], 3) == 2) u = expr_copy(L2->data.function.args[i]);
        for (size_t i = 0; i < L3->data.function.arg_count && !v; i++)
            if (pole_order(c, P, L3->data.function.args[i], 3) == 3) v = expr_copy(L3->data.function.args[i]);
    }
    if (u && v) {
        Expr* F[7];
        F[0] = expr_new_integer(1);
        F[1] = expr_copy(u);
        F[2] = expr_copy(v);
        F[3] = run("#1^2", 1, expr_copy(u));
        F[4] = run("#1 #2", 2, expr_copy(u), expr_copy(v));
        F[5] = run("#1^3", 1, expr_copy(u));
        F[6] = run("#1^2", 1, expr_copy(v));
        fmpq_mat_t Nm;
        slong k = laurent_relations(c, P, F, 7, -6, 0, Nm);
        if (k == 1 && !fmpq_is_zero(fmpq_mat_entry(Nm, 6, 0)) && !fmpq_is_zero(fmpq_mat_entry(Nm, 5, 0))) {
            Expr* cs[7];
            for (int i = 0; i < 7; i++) cs[i] = ac_fmpq_to_expr(fmpq_mat_entry(Nm, i, 0));
            /* relation c0 + c1 u + c2 v + c3 u^2 + c4 u v + c5 u^3 + c6 v^2 = 0;
             * alpha = c6, delta = -c5; U = alpha delta u, V = alpha^2 delta v gives
             * V^2 + A1 U V + A3 V = U^3 + A2 U^2 + A4 U + A6; then complete. */
            Expr* coeffs = ac_list(cs, 7);
            Expr* res = run(
                "Module[{c = #1, u = #2, v = #3, al, de, U, V, e, A1, A3, A2, A4, A6, B2, B4, B6, Uf, Vf, eqn},"
                " al = c[[7]]; de = -c[[6]];"
                " e = Expand[al^3 de^2 (c[[1]] + c[[2]] U/(al de) + c[[3]] V/(al^2 de) + c[[4]] (U/(al de))^2"
                "   + c[[5]] (U/(al de)) (V/(al^2 de)) + c[[6]] (U/(al de))^3 + c[[7]] (V/(al^2 de))^2)];"
                " A1 = Coefficient[e, U V]; A3 = Coefficient[Coefficient[e, V, 1], U, 0];"
                " A2 = -Coefficient[e, U, 2] /. V -> 0; A4 = -Coefficient[Coefficient[e, U, 1], V, 0];"
                " A6 = -(e /. {U -> 0, V -> 0});"
                " B2 = A2 + A1^2/4; B4 = A4 + A1 A3/2; B6 = A6 + A3^2/4;"
                " Uf = Together[al de u + B2/3]; Vf = Together[al^2 de v + (A1 al de u + A3)/2];"
                " {B4 - B2^2/3, B6 - B2 B4/3 + 2 B2^3/27, Uf, Vf}]",
                3, coeffs, expr_copy(u), expr_copy(v));
            if (res && ac_is_head(res, SYM_List) && res->data.function.arg_count == 4) {
                Expr* A = res->data.function.args[0];
                Expr* B = res->data.function.args[1];
                Expr* Uf = res->data.function.args[2];
                Expr* Vf = res->data.function.args[3];
                slong dx = c->f->len - 1;                 /* degree of x on C */
                slong dy = ac_bpoly_deg_x(c->f);           /* degree of y on C */
                Expr* X = express_in_uv(c, P, (Expr*)c->x, Uf, Vf, dx, us, vs);
                Expr* Y = X ? express_in_uv(c, P, (Expr*)c->y, Uf, Vf, dy > 0 ? dy : 1, us, vs) : NULL;
                if (X && Y) {
                    Expr* eq = run("#2^2 == #3^3 + #4 #3 + #5", 5, expr_new_integer(0), expr_copy((Expr*)vs),
                                   expr_copy((Expr*)us), expr_copy(A), expr_copy(B));
                    /* verify: the forward images satisfy the equation on C (mod f) */
                    Expr* chk = run("PossibleZeroQ[PolynomialRemainder[Numerator[Together[#1^2 - #2^3 - #3 #2 - #4]], #5, #6]]",
                                    6, expr_copy(Vf), expr_copy(Uf), expr_copy(A), expr_copy(B), curve_poly(c),
                                    expr_copy((Expr*)c->y));
                    /* f(X(u, v), Y(u, v)) vanishes modulo the Weierstrass equation */
                    Expr* chk2 = run("PossibleZeroQ[PolynomialRemainder[Numerator[Together[#1 /. {#2 -> #3, #4 -> #5}]],"
                                     " #6^2 - #7^3 - #8 #7 - #9, #6]]", 9,
                                     curve_poly(c), expr_copy((Expr*)c->x), expr_copy(X),
                                     expr_copy((Expr*)c->y), expr_copy(Y), expr_copy((Expr*)vs),
                                     expr_copy((Expr*)us), expr_copy(A), expr_copy(B));
                    if (is_true(chk2) && (chk == NULL || !(chk->type == EXPR_SYMBOL && chk->data.symbol.name == SYM_False))) {
                        out = ac_list((Expr*[]){
                            eq,
                            ac_list((Expr*[]){ ac_rule(expr_copy((Expr*)us), expr_copy(Uf)),
                                               ac_rule(expr_copy((Expr*)vs), expr_copy(Vf)) }, 2),
                            ac_list((Expr*[]){ ac_rule(expr_copy((Expr*)c->x), expr_copy(X)),
                                               ac_rule(expr_copy((Expr*)c->y), expr_copy(Y)) }, 2) }, 3);
                        if (Aout) *Aout = expr_copy(A);
                        if (Bout) *Bout = expr_copy(B);
                    } else {
                        expr_free(eq);
                    }
                    if (chk) expr_free(chk);
                    if (chk2) expr_free(chk2);
                }
                if (X) expr_free(X);
                if (Y) expr_free(Y);
            }
            if (res) expr_free(res);
        }
        if (k >= 0) fmpq_mat_clear(Nm);
        for (int i = 0; i < 7; i++) expr_free(F[i]);
    }
    if (u) expr_free(u);
    if (v) expr_free(v);
    if (L2) expr_free(L2);
    if (L3) expr_free(L3);
    expr_free(P);
    if (!out) ac_msg(H, "fail", "%s", "The Weierstrass form could not be completed.");
    return out;
}

static Expr* prop_weierstrass(AcCurve* c, Expr* const* r, size_t n) {
    const char* H = SYM_WeierstrassForm;
    if (n < 1 || !ac_is_head(r[0], SYM_List) || r[0]->data.function.arg_count != 2 ||
        r[0]->data.function.args[0]->type != EXPR_SYMBOL || r[0]->data.function.args[1]->type != EXPR_SYMBOL) {
        ac_msg(H, "vars", "%s", "The second argument must be a pair of symbols {u, v}.");
        return NULL;
    }
    return weierstrass(c, r + 1, n - 1, r[0]->data.function.args[0], r[0]->data.function.args[1], H, NULL, NULL);
}

/* ------------------------------------------------------------------ */
/*  j-invariant                                                        */
/* ------------------------------------------------------------------ */

static int is_rational_expr(const Expr* e) {
    fmpq_t q;
    fmpq_init(q);
    int ok = ac_expr_to_fmpq(e, q);
    fmpq_clear(q);
    return ok;
}

static Expr* prop_jinvariant(AcCurve* c, Expr* const* r, size_t n) {
    const char* H = SYM_JInvariant;
    slong g = curve_genus(c);
    if (g < 0) return NULL;
    if (g != 1) {
        ac_msg(H, "genus", "The curve has genus %ld; the j-invariant is defined for genus 1.", (long)g);
        return NULL;
    }
    /* y^2 = quartic(x): the classical invariants, no rational point needed */
    if (c->f->len == 3 && fmpz_poly_is_zero(c->f->c + 1) && fmpz_poly_degree(c->f->c + 2) == 0 &&
        fmpz_poly_degree(c->f->c + 0) <= 4) {
        Expr* q = ac_fmpz_poly_to_expr(c->f->c + 0, c->x);
        Expr* lc = ac_fmpz_poly_to_expr(c->f->c + 2, c->x);
        return run("Module[{p = -#1/#2, a, b, cc, d, e, I1, J1}, {e, d, cc, b, a} = PadRight[CoefficientList[p, #3], 5];"
                   " I1 = 12 a e - 3 b d + cc^2; J1 = 72 a cc e + 9 b cc d - 27 a d^2 - 27 e b^2 - 2 cc^3;"
                   " Together[6912 I1^3/(4 I1^3 - J1^2)]]",
                   3, q, lc, expr_copy((Expr*)c->x));
    }
    /* No rational point is needed in two more cases (the curve need not have
     * one: 3 x^3 + 4 y^3 + 5 = 0, x^2 y^2 - x^2 - y^2 - 3 = 0 have none). */
    {
        Expr* f = curve_poly(c);
        Expr* j = NULL;
        /* (1) degree 2 in y (or in x): completing the square, w^2 = disc(f), and
         * the squarefree part of the discriminant is a cubic or quartic s(x)
         * with the same j (a twist by a constant changes nothing over C): the
         * classical invariants I, J of the binary quartic */
        for (int pass = 0; pass < 2 && !j; pass++) {
            const Expr* u = pass ? c->y : c->x;
            const Expr* w = pass ? c->x : c->y;
            Expr* jj = run("If[Exponent[#1, #3] != 2, $Failed,"
                           " Module[{a, b, cc, d, s, A, B, C, D0, E0, I1, J1},"
                           "  {cc, b, a} = PadRight[CoefficientList[#1, #3], 3];"
                           "  d = Expand[b^2 - 4 a cc];"
                           "  s = Times @@ (Function[{z}, z[[1]]^Mod[z[[2]], 2]] /@ FactorList[d]);"
                           "  If[!MemberQ[{3, 4}, Exponent[s, #2]], $Failed,"
                           "   {E0, D0, C, B, A} = PadRight[CoefficientList[s, #2], 5];"
                           "   I1 = 12 A E0 - 3 B D0 + C^2; J1 = 72 A C E0 + 9 B C D0 - 27 A D0^2 - 27 E0 B^2 - 2 C^3;"
                           "   Together[6912 I1^3/(4 I1^3 - J1^2)]]]]",
                           3, expr_copy(f), expr_copy((Expr*)u), expr_copy((Expr*)w));
            if (jj && !(jj->type == EXPR_SYMBOL && jj->data.symbol.name == SYM_DollarFailed) &&
                is_rational_expr(jj)) j = jj;
            else if (jj) expr_free(jj);
        }
        /* (2) a plane cubic: the Aronhold invariants S, T, from the Hessian
         * pencil.  With H = Hess(F), Hess(l F + m H) has l^2 m-coefficient s F
         * and l m^2-coefficient t F + (-s) H, s and t invariants of degrees 4 and
         * 6 (the space of degree-2 invariants is 0).  For y^2 z = x^3 + a x z^2 +
         * b z^3 they are s = -576 a, t = 41472 b, so a = -s/576, b = t/41472 in
         * j = 1728 4 a^3/(4 a^3 + 27 b^2), and the ratio is projectively
         * invariant (checked against PARI's ellfromeqn on general cubics). */
        if (!j && c->degree == 3) {
            Expr* zs = expr_new_symbol("Internal`ACZ");
            Expr* jj = run("Module[{F = Expand[#4^3 (#1 /. {#2 -> #2/#4, #3 -> #3/#4})], v = {#2, #3, #4},"
                           "  Hm, P, K1, K2, s, sol, ta, tb, l, m},"
                           " Hm = Det[D[F, {v, 2}]]; P = Expand[Det[D[l F + m Hm, {v, 2}]]];"
                           " K1 = Coefficient[Coefficient[P, l, 2], m, 1]; K2 = Coefficient[Coefficient[P, l, 1], m, 2];"
                           " s = Together[K1/F];"
                           " sol = SolveAlways[K2 == ta F + tb Hm, v];"
                           " If[!NumberQ[s] || sol === {}, $Failed,"
                           "  Module[{aa = -s/576, bb = (ta /. First[sol])/41472},"
                           "   If[4 aa^3 + 27 bb^2 == 0, $Failed, Together[1728 4 aa^3/(4 aa^3 + 27 bb^2)]]]]]",
                           4, expr_copy(f), expr_copy((Expr*)c->x), expr_copy((Expr*)c->y), zs);
            if (jj && !(jj->type == EXPR_SYMBOL && jj->data.symbol.name == SYM_DollarFailed) &&
                is_rational_expr(jj)) j = jj;
            else if (jj) expr_free(jj);
        }
        expr_free(f);
        if (j) return j;
    }
    Expr* us = expr_new_symbol("$ACU");
    Expr* vs = expr_new_symbol("$ACV");
    Expr *A = NULL, *B = NULL;
    Expr* w = weierstrass(c, r, n, us, vs, H, &A, &B);
    Expr* j = NULL;
    if (w && A && B) j = run("Together[1728 4 #1^3/(4 #1^3 + 27 #2^2)]", 2, A, B);
    else { if (A) expr_free(A); if (B) expr_free(B); }
    if (w) expr_free(w);
    expr_free(us);
    expr_free(vs);
    return j;
}

/* ------------------------------------------------------------------ */
/*  Hyperelliptic curves                                               */
/* ------------------------------------------------------------------ */

/* Rank of the span of {P_i P_j} on the curve (modulo multiples of f). */
static slong product_rank(AcCurve* c, Expr* adj) {
    slong g = (slong)adj->data.function.arg_count;
    slong d = c->degree;
    slong m = 2 * (d - 3);
    if (m < 0) return 0;
    slong nm = (m + 1) * (m + 2) / 2;
    const fmpz_mpoly_ctx_struct* ctx = ac_mctx2();
    fmpz_mpoly_struct* P = flint_malloc((size_t)g * sizeof(fmpz_mpoly_struct));
    ac_bpoly_t B;
    ac_bpoly_init(B);
    int ok = 1;
    for (slong i = 0; i < g; i++) {
        fmpz_mpoly_init(P + i, ctx);
        ok = ok && ac_bpoly_from_expr(B, adj->data.function.args[i], c->x, c->y);
        if (ok) ac_bpoly_to_mpoly(P + i, B);
    }
    slong nf = m >= d ? (m - d + 1) * (m - d + 2) / 2 : 0;
    slong nprod = g * (g + 1) / 2;
    fmpq_mat_t M;
    fmpq_mat_init(M, nf + nprod, nm);
    fmpz_mpoly_t t, fm;
    fmpz_mpoly_init(t, ctx);
    fmpz_mpoly_init(fm, ctx);
    ac_bpoly_to_mpoly(fm, c->f);
    slong row = 0;
    ulong e[2];
    fmpz_t cf;
    fmpz_init(cf);
    #define MONO_IDX(i, j) (((i) + (j)) * ((i) + (j) + 1) / 2 + (j))
    for (slong s = 0; s <= m - d; s++)
        for (slong b = 0; b <= s; b++) {
            fmpz_mpoly_t mono;
            fmpz_mpoly_init(mono, ctx);
            e[0] = (ulong)(s - b); e[1] = (ulong)b;
            fmpz_mpoly_set_coeff_ui_ui(mono, 1, e, ctx);
            fmpz_mpoly_mul(t, fm, mono, ctx);
            fmpz_mpoly_clear(mono, ctx);
            for (slong k = 0; k < fmpz_mpoly_length(t, ctx); k++) {
                fmpz_mpoly_get_term_coeff_fmpz(cf, t, k, ctx);
                fmpz_mpoly_get_term_exp_ui(e, t, k, ctx);
                fmpq_set_fmpz(fmpq_mat_entry(M, row, MONO_IDX((slong)e[0], (slong)e[1])), cf);
            }
            row++;
        }
    fmpq_mat_t W;
    slong rf = 0;
    if (row > 0) {
        fmpq_mat_init(W, row, nm);
        for (slong i = 0; i < row; i++)
            for (slong j = 0; j < nm; j++) fmpq_set(fmpq_mat_entry(W, i, j), fmpq_mat_entry(M, i, j));
        rf = fmpq_mat_rref(W, W);
        fmpq_mat_clear(W);
    }
    for (slong i = 0; ok && i < g; i++)
        for (slong j = i; j < g; j++) {
            fmpz_mpoly_mul(t, P + i, P + j, ctx);
            for (slong k = 0; k < fmpz_mpoly_length(t, ctx); k++) {
                fmpz_mpoly_get_term_coeff_fmpz(cf, t, k, ctx);
                fmpz_mpoly_get_term_exp_ui(e, t, k, ctx);
                fmpq_set_fmpz(fmpq_mat_entry(M, row, MONO_IDX((slong)e[0], (slong)e[1])), cf);
            }
            row++;
        }
    #undef MONO_IDX
    slong rall = fmpq_mat_rref(M, M);
    fmpz_clear(cf);
    fmpz_mpoly_clear(t, ctx);
    fmpz_mpoly_clear(fm, ctx);
    for (slong i = 0; i < g; i++) fmpz_mpoly_clear(P + i, ctx);
    flint_free(P);
    ac_bpoly_clear(B);
    fmpq_mat_clear(M);
    return ok ? rall - rf : -1;
}

static Expr* prop_hyperelliptic_q(AcCurve* c, Expr* const* r, size_t n) {
    (void)r; (void)n;
    slong g = curve_genus(c);
    if (g < 0) return NULL;
    if (g < 2) return expr_new_symbol(SYM_False);
    if (g == 2) return expr_new_symbol(SYM_True);
    /* the adjoint polynomials (numerators of the differentials P/f_y) */
    Expr* list = ac_apply_property(c, "HolomorphicDifferentials");
    Expr* polys = list ? run("Map[Function[{z}, Numerator[Together[z D[#2, #3]]]], #1]", 3, list, curve_poly(c),
                             expr_copy((Expr*)c->y)) : NULL;
    if (!polys) return NULL;
    slong rk = product_rank(c, polys);
    expr_free(polys);
    if (rk == 2 * g - 1) return expr_new_symbol(SYM_True);
    if (rk == 3 * g - 3) return expr_new_symbol(SYM_False);
    ac_msg(SYM_HyperellipticCurveQ, "intern", "Internal inconsistency: the quadrics span %ld dimensions (genus %ld).",
           (long)rk, (long)g);
    return NULL;
}

/* HyperellipticForm[c, {u, v}]: v^2 = P(u), with u of degree 2 on C. */
static Expr* prop_hyperelliptic_form(AcCurve* c, Expr* const* r, size_t n) {
    const char* H = SYM_HyperellipticForm;
    if (n < 1 || !ac_is_head(r[0], SYM_List) || r[0]->data.function.arg_count != 2 ||
        r[0]->data.function.args[0]->type != EXPR_SYMBOL || r[0]->data.function.args[1]->type != EXPR_SYMBOL) {
        ac_msg(H, "vars", "%s", "The second argument must be a pair of symbols {u, v}.");
        return NULL;
    }
    const Expr* us = r[0]->data.function.args[0];
    const Expr* vs = r[0]->data.function.args[1];
    Expr* q = prop_hyperelliptic_q(c, NULL, 0);
    if (!is_true(q)) {
        if (q) {
            ac_msg(H, "nhyp", "%s", "The curve is not hyperelliptic (genus >= 2 with a degree-2 map to the line).");
            expr_free(q);
        }
        return NULL;
    }
    expr_free(q);
    Expr* diffs = ac_apply_property(c, "HolomorphicDifferentials");
    if (!diffs || diffs->data.function.arg_count < 2) { if (diffs) expr_free(diffs); return NULL; }
    slong g = (slong)diffs->data.function.arg_count;
    /* a degree-2 function u: the ratio of two differentials sharing 2g - 4
     * zeros.  In the canonical image (a rational normal curve) such a pair
     * is found as the ratio w1/w0 of degree 2 among the ratios w_i/w_0 and
     * their differences; for g = 2 every ratio has degree 2. */
    Expr* f = curve_poly(c);
    Expr* out = NULL;
    for (slong i = 1; i < g && !out; i++) {
        Expr* u = run("Together[#1[[#2]]/#1[[1]]]", 2, expr_copy(diffs), expr_new_integer(i + 1));
        /* w = x (eliminating y) or w = y (eliminating x): whichever has degree 2
         * over Q(u); its minimal polynomial is the factor of the resultant of
         * num(u) - U den(u) and f that is quadratic in w */
        Expr* Us = expr_new_symbol("$ACHU");
        Expr* res = NULL;
        const Expr* wv = NULL;
        for (int which = 0; which < 2 && !out; which++) {
        const Expr* w = which == 0 ? c->x : c->y;
        const Expr* other = which == 0 ? c->y : c->x;
        wv = w;
        if (res) { expr_free(res); res = NULL; }
        res = run("Module[{r = Resultant[Numerator[#1] - #3 Denominator[#1], #2, #5], fl},"
                        " fl = Select[FactorList[r][[All, 1]], Function[{z}, Exponent[z, #4] == 2 && !FreeQ[z, #3]]];"
                        " If[fl === {}, $Failed, First[fl]]]",
                        5, expr_copy(u), expr_copy(f), expr_copy(Us), expr_copy((Expr*)w), expr_copy((Expr*)other));
        if (res && !(res->type == EXPR_SYMBOL && res->data.symbol.name == SYM_DollarFailed)) {
            /* a2 x^2 + a1 x + a0 = 0  ->  V = 2 a2 x + a1,  V^2 = a1^2 - 4 a0 a2;
             * then V -> V s(U) to clear denominators and squares */
            Expr* form = run(
                "Module[{a2 = Coefficient[#1, #2, 2], a1 = Coefficient[#1, #2, 1], a0 = Coefficient[#1, #2, 0], d, fl, sq = 1, sf = 1, lc},"
                " d = Factor[a1^2 - 4 a0 a2];"
                " fl = FactorList[d]; lc = Times @@ Power @@@ Select[fl, Function[{z}, FreeQ[z, #3]]];"
                " Do[If[!FreeQ[fl[[k, 1]], #3], sq = sq fl[[k, 1]]^Quotient[fl[[k, 2]], 2]; sf = sf fl[[k, 1]]^Mod[fl[[k, 2]], 2]],"
                "    {k, 1, Length[fl]}];"
                " Module[{s0 = (Times @@ (Function[{p}, p[[1]]^Quotient[p[[2]], 2]] /@ FactorInteger[Abs[Numerator[lc] Denominator[lc]]]))/Denominator[lc]},"
                "   sq = sq s0; sf = sf lc/s0^2];"
                " {Expand[sf], Together[(2 a2 #2 + a1)/sq]}]",
                3, expr_copy(res), expr_copy((Expr*)wv), expr_copy(Us));
            if (form && ac_is_head(form, SYM_List) && form->data.function.arg_count == 2) {
                Expr* Pu = run("#1 /. #2 -> #3", 3, expr_copy(form->data.function.args[0]), expr_copy(Us),
                               expr_copy((Expr*)us));
                Expr* Vx = run("Together[#1 /. #2 -> #3]", 3, expr_copy(form->data.function.args[1]), expr_copy(Us),
                               expr_copy(u));
                slong pdeg = 0;
                Expr* ex = run("Exponent[#1, #2]", 2, expr_copy(Pu), expr_copy((Expr*)us));
                if (ex && ex->type == EXPR_INTEGER) pdeg = (slong)ex->data.integer;
                if (ex) expr_free(ex);
                /* the hyperelliptic equation has degree 2g + 1 or 2g + 2 */
                if (pdeg == 2 * g + 1 || pdeg == 2 * g + 2) {
                    Expr* chk = run("PossibleZeroQ[PolynomialRemainder[Numerator[Together[#1^2 - (#2 /. #3 -> #4)]], #5, #6]]",
                                    6, expr_copy(Vx), expr_copy(Pu), expr_copy((Expr*)us), expr_copy(u), expr_copy(f),
                                    expr_copy((Expr*)c->y));
                    if (is_true(chk))
                        out = ac_list((Expr*[]){
                            run("#1^2 == #2", 2, expr_copy((Expr*)vs), expr_copy(Pu)),
                            ac_list((Expr*[]){ ac_rule(expr_copy((Expr*)us), expr_copy(u)),
                                               ac_rule(expr_copy((Expr*)vs), expr_copy(Vx)) }, 2) }, 2);
                    if (chk) expr_free(chk);
                }
                expr_free(Pu);
                expr_free(Vx);
            }
            if (form) expr_free(form);
        }
        }
        if (res) expr_free(res);
        expr_free(Us);
        expr_free(u);
    }
    expr_free(f);
    expr_free(diffs);
    if (!out) ac_msg(H, "fail", "%s", "A hyperelliptic model with x of degree 2 over the quotient was not found.");
    return out;
}

/* c["LaurentCoefficients", P, h, {lo, hi}]: the Laurent coefficients of the
 * rational function h at the rational place P, orders lo..hi (diagnostic). */
static Expr* prop_laurent(AcCurve* c, Expr* const* r, size_t n) {
    if (n != 3 || !ac_is_head(r[2], SYM_List) || r[2]->data.function.arg_count != 2 ||
        r[2]->data.function.args[0]->type != EXPR_INTEGER || r[2]->data.function.args[1]->type != EXPR_INTEGER)
        return NULL;
    slong lo = (slong)r[2]->data.function.args[0]->data.integer;
    slong hi = (slong)r[2]->data.function.args[1]->data.integer;
    if (hi < lo || hi - lo > 10000) return NULL;
    fmpq_mat_t L;
    fmpq_mat_init(L, 1, hi - lo + 1);
    Expr* const fs[1] = { r[1] };
    Expr* out = NULL;
    if (ac_place_laurent(c, r[0], fs, 1, lo, hi, L)) {
        Expr** it = mth_xmalloc((size_t)(hi - lo + 1) * sizeof(Expr*));
        for (slong j = 0; j <= hi - lo; j++) it[j] = ac_fmpq_to_expr(fmpq_mat_entry(L, 0, j));
        out = ac_list(it, (size_t)(hi - lo + 1));
        free(it);
    }
    fmpq_mat_clear(L);
    return out;
}

/* ------------------------------------------------------------------ */
/*  Registration                                                       */
/* ------------------------------------------------------------------ */

static const char* DOC_PARAM =
    "AlgebraicCurveParametrization[c, t] gives a rational parametrization {x -> X(t), y -> Y(t)} of the "
    "genus-0 plane curve c, birational onto the curve, with X, Y rational functions of t over the "
    "rationals. The curve c is an AlgebraicCurve object or the two arguments f, {x, y}; t must be a symbol. "
    "Option \"Point\" -> {x0, y0} (or projective {x0, y0, z0}) fixes the rational place used; without it "
    "the curve's points at infinity and then affine points of small height are searched (::norat when none "
    "is found -- a genus-0 curve without rational points needs a quadratic extension, not yet supported). "
    "Algorithm (van Hoeij 1997, rational-point case): L(P) for a rational place P is spanned by 1 and a "
    "function h of degree 1, which is a birational map to the line; its inverse is read off the factors "
    "linear in x of Res_y(num(h) - t den(h), f), and in y of Res_x(...). The result is verified by "
    "substitution. A curve of positive genus gives ::genus. Corresponds to Maple's algcurves[parametrization]. "
    "The same as c[\"Parametrization\", t].";

static const char* DOC_IMPL =
    "AlgebraicCurveImplicitization[{X(t), Y(t)}, t, {x, y}] gives the plane curve parametrized by the rational "
    "functions X(t), Y(t) with rational coefficients, as an AlgebraicCurve[f, {x, y}] object: the irreducible "
    "factor of Res_t(den(X) x - num(X), den(Y) y - num(Y)) involving x or y. A parametrization that is not "
    "proper (traces the curve k times) gives the same curve; a constant pair gives ::fail. Corresponds to "
    "Maple's algcurves[implicitize]; the inverse of AlgebraicCurveParametrization.";

static const char* DOC_WEIER =
    "WeierstrassForm[c, {u, v}] gives a short Weierstrass model of the genus-1 plane curve c: a list "
    "{v^2 == u^3 + A u + B, {u -> U(x, y), v -> V(x, y)}, {x -> X(u, v), y -> Y(u, v)}} with A, B rational, "
    "the forward birational map to the model and its inverse. The curve c is an AlgebraicCurve object or "
    "the two arguments f, {x, y}; u, v are symbols. Option \"Point\" -> {x0, y0} (or {x0, y0, z0}) fixes "
    "the rational place P sent to the point at infinity of the model; without it, points at infinity and "
    "affine points of small height are searched (::norat if none is found). Algorithm (van Hoeij 1995): u "
    "in L(2P) and v in L(3P) with poles of exact orders 2 and 3 at P; 1, u, v, u^2, uv, u^3, v^2 in the "
    "6-dimensional L(6P) satisfy one linear relation, read off their exact Laurent coefficients at P of "
    "orders -6..0, which is a long Weierstrass equation; scaling (u, v) -> (alpha delta u, alpha^2 delta v), "
    "completing the square and removing the u^2 term give the short form. The inverse x = (a(u) + b(u) v)/c(u) "
    "is the solution of a linear system on Laurent coefficients at P. Both maps are verified by substitution. "
    "Genus other than 1 gives ::genus. Corresponds to Maple's algcurves[Weierstrassform]. The same as "
    "c[\"WeierstrassForm\", {u, v}].";

static const char* DOC_J =
    "JInvariant[c] gives the j-invariant of the genus-1 plane curve c, a rational number. The curve c is an "
    "AlgebraicCurve object or the two arguments f, {x, y}. For a curve y^2 = q(x) with q of degree 3 or 4 the "
    "classical invariants are used, j = 6912 I^3/(4 I^3 - J^2) with I = 12ae - 3bd + c^2 and "
    "J = 72ace + 9bcd - 27ad^2 - 27eb^2 - 2c^3 for q = a x^4 + b x^3 + c x^2 + d x + e, so no rational point is "
    "needed. No rational point is needed either for (i) a curve of degree 2 in y (or in x), a y^2 + b y + c: "
    "completing the square gives w^2 = b^2 - 4 a c, whose squarefree part is a cubic or quartic with the same j "
    "(x^2 y^2 - x^2 - y^2 - 3 = 0 has no rational point and j = 2048/3); (ii) a plane cubic: the Aronhold "
    "invariants s, t of F = z^3 f(x/z, y/z) from the Hessian pencil -- with H = Hess(F), the l^2 m coefficient "
    "of Hess(l F + m H) is s F and the l m^2 coefficient is t F - s H -- and j = 1728 * 4 a^3/(4 a^3 + 27 b^2) "
    "with a = -s/576, b = t/41472 (Selmer's 3 x^3 + 4 y^3 + 5 = 0 has no rational point and j = 0). Otherwise "
    "the curve is brought to v^2 = u^3 + A u + B by WeierstrassForm (option \"Point\" as there) and "
    "j = 1728 * 4 A^3/(4 A^3 + 27 B^2); without a rational place this gives ::norat. Genus other than 1 gives "
    "::genus. Corresponds to Maple's algcurves[j_invariant]. The same as c[\"JInvariant\"].";

static const char* DOC_HQ =
    "HyperellipticCurveQ[c] gives True if the plane curve c is hyperelliptic -- of genus g >= 2 with a "
    "map of degree 2 to the projective line -- and False otherwise (in particular for genus 0 and 1). The "
    "curve c is an AlgebraicCurve object or the two arguments f, {x, y}, absolutely irreducible. Every genus-2 "
    "curve is hyperelliptic. For g >= 3 the test is Noether's theorem: the products w_i w_j of a basis of the "
    "holomorphic differentials span a space of dimension 3g - 3 on a non-hyperelliptic curve and 2g - 1 on a "
    "hyperelliptic one; the products of the adjoint polynomials are compared exactly, modulo multiples of f. "
    "Corresponds to Maple's algcurves[is_hyperelliptic]. The same as c[\"HyperellipticQ\"].";

static const char* DOC_HF =
    "HyperellipticForm[c, {u, v}] gives a hyperelliptic model of the hyperelliptic plane curve c: "
    "{v^2 == P(u), {u -> U(x, y), v -> V(x, y)}} with P a squarefree polynomial of degree 2g + 1 or 2g + 2 "
    "over the rationals and the birational map from c. The curve c is an AlgebraicCurve object or the two "
    "arguments f, {x, y}; u, v are symbols. Algorithm: u is a ratio of two holomorphic differentials of degree "
    "2 on the curve (the canonical map factors through the degree-2 quotient); x then has degree 2 over Q(u), "
    "with minimal polynomial a2 x^2 + a1 x + a0 taken from Res_y(f, num(u) - U den(u)), and v = (2 a2 x + a1)/s(u) "
    "with s(u)^2 the square part of the discriminant a1^2 - 4 a0 a2. The model is verified on the curve. A "
    "non-hyperelliptic curve gives ::nhyp. The same as c[\"HyperellipticForm\", {u, v}].";

void ac_forms_register(void) {
    ac_register_property("Parametrization", SYM_AlgebraicCurveParametrization, prop_parametrization, 1, 2, DOC_PARAM);
    symtab_add_builtin("AlgebraicCurveImplicitization", builtin_implicitization);
    symtab_get_def("AlgebraicCurveImplicitization")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("AlgebraicCurveImplicitization", DOC_IMPL);
    ac_register_property("WeierstrassForm", SYM_WeierstrassForm, prop_weierstrass, 1, 2, DOC_WEIER);
    ac_register_property("JInvariant", SYM_JInvariant, prop_jinvariant, 0, 1, DOC_J);
    ac_register_property("HyperellipticQ", SYM_HyperellipticCurveQ, prop_hyperelliptic_q, 0, 0, DOC_HQ);
    ac_register_property("HyperellipticForm", SYM_HyperellipticForm, prop_hyperelliptic_form, 1, 1, DOC_HF);
    ac_register_property("LaurentCoefficients", NULL, prop_laurent, 3, 3, NULL);
}

#else /* !USE_FLINT */

#include "attr.h"
#include "message.h"
#include "symtab.h"
#include "sym_names.h"

static Expr* builtin_implicitization(Expr* res) {
    (void)res;
    mth_message("AlgebraicCurveImplicitization", "noflint", "%s", "The algebraic-curves package requires FLINT.");
    return NULL;
}

void ac_forms_register(void) {
    ac_register_property("Parametrization", SYM_AlgebraicCurveParametrization, NULL, 1, 2,
        "AlgebraicCurveParametrization[c, t] gives a rational parametrization of a genus-0 curve.");
    symtab_add_builtin("AlgebraicCurveImplicitization", builtin_implicitization);
    symtab_get_def("AlgebraicCurveImplicitization")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("AlgebraicCurveImplicitization",
        "AlgebraicCurveImplicitization[{X(t), Y(t)}, t, {x, y}] gives the curve parametrized by X, Y.");
    ac_register_property("WeierstrassForm", SYM_WeierstrassForm, NULL, 1, 2,
        "WeierstrassForm[c, {u, v}] gives a Weierstrass model of a genus-1 curve.");
    ac_register_property("JInvariant", SYM_JInvariant, NULL, 0, 1,
        "JInvariant[c] gives the j-invariant of a genus-1 curve.");
    ac_register_property("HyperellipticQ", SYM_HyperellipticCurveQ, NULL, 0, 0,
        "HyperellipticCurveQ[c] tests whether c is hyperelliptic.");
    ac_register_property("HyperellipticForm", SYM_HyperellipticForm, NULL, 1, 1,
        "HyperellipticForm[c, {u, v}] gives a hyperelliptic model of c.");
}

#endif /* USE_FLINT */
