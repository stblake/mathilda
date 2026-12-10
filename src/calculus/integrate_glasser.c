/* integrate_glasser.c
 *
 * Glasser's Master Theorem as a whole-line definite-integration stage.  See
 * integrate_glasser.h for the theorem, the exact conditions accepted and why
 * they are the right ones.  Outline of integrate_glasser_try:
 *
 *   1. interval (-Infinity, Infinity), else decline;
 *   2. structural gate: walk f (preorder, outermost first) for a candidate u --
 *      a Plus or Times of x holding a pole term (a negative integer power of an
 *      x-polynomial, or Tan / Cot of x); no algebra runs for an integrand with
 *      no candidate, which is nearly every integrand;
 *   3. replace every occurrence of u by a placeholder; f must become free of x
 *      (f depends on x only through u), leaving F;
 *   4. decompose u: Tan / Cot terms read directly, the rest must be rational
 *      in x and is put through Apart -- a polynomial part k x - a of degree
 *      exactly 1 and simple real poles (linear, or a quadratic with two real
 *      roots); prove every parameter real and every residue of the sign
 *      opposite to k;
 *   5. prove F absolutely integrable on the line;
 *   6. integrate F over the line; a definite closed form V gives V/|k|.
 *
 * Every evaluation the stage makes is a probe: its messages are suppressed and
 * kept out of Check[] (mth_msg_suppress_push / mth_msg_fired_restore), so a
 * declined stage is invisible.
 */

#include "integrate_glasser.h"
#include "integrate_converge.h"
#include "expr.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "sym_names.h"
#include "message.h"
#include "core.h"     /* tc_register_unwind_counter */

#include <string.h>
#include <stdbool.h>
#include <stdlib.h>

/* ---- small helpers ------------------------------------------------------ */

static Expr* cp(const Expr* e) { return expr_copy((Expr*)e); }

static Expr* mk1(const char* h, Expr* a) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a }, 1);
}
static Expr* mk2(const char* h, Expr* a, Expr* b) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a, b }, 2);
}
static Expr* mk3(const char* h, Expr* a, Expr* b, Expr* c) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a, b, c }, 3);
}

/* Evaluate `call`, consuming it. */
static Expr* ev(Expr* call) {
    Expr* r = evaluate(call);
    expr_free(call);
    return r;
}

static bool is_head(const Expr* e, const char* sym) {
    return e && e->type == EXPR_FUNCTION &&
           e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == sym;
}
static bool is_sym(const Expr* e, const char* sym) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == sym;
}
static bool is_int(const Expr* e, int64_t v) {
    return e && e->type == EXPR_INTEGER && e->data.integer == v;
}

static bool has_x(const Expr* e, const Expr* x) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == x->data.symbol.name;
    if (e->type != EXPR_FUNCTION) return false;
    if (has_x(e->data.function.head, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_x(e->data.function.args[i], x)) return true;
    return false;
}

static bool is_pos_inf(const Expr* b) {
    if (is_sym(b, SYM_Infinity)) return true;
    return is_head(b, SYM_DirectedInfinity) && b->data.function.arg_count == 1 &&
           is_int(b->data.function.args[0], 1);
}
static bool is_neg_inf(const Expr* a) {
    if (is_head(a, SYM_DirectedInfinity) && a->data.function.arg_count == 1 &&
        is_int(a->data.function.args[0], -1))
        return true;
    return is_head(a, SYM_Times) && a->data.function.arg_count == 2 &&
           is_int(a->data.function.args[0], -1) && is_pos_inf(a->data.function.args[1]);
}

/* A rational function of x, structurally: x, x-free leaves, Plus, Times and
 * integer powers (poly_only: non-negative ones). */
static bool rational_in(const Expr* e, const Expr* x, bool poly_only) {
    if (!has_x(e, x)) return true;
    if (e->type == EXPR_SYMBOL) return true;          /* x itself */
    if (is_head(e, SYM_Plus) || is_head(e, SYM_Times)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!rational_in(e->data.function.args[i], x, poly_only)) return false;
        return true;
    }
    if (is_head(e, SYM_Power) && e->data.function.arg_count == 2) {
        const Expr* n = e->data.function.args[1];
        if (n->type != EXPR_INTEGER || (poly_only && n->data.integer < 0)) return false;
        return rational_in(e->data.function.args[0], x, poly_only);
    }
    return false;
}

/* Tan or Cot of an x-dependent argument. */
static bool is_trig_pole(const Expr* e, const Expr* x) {
    return (is_head(e, SYM_Tan) || is_head(e, SYM_Cot)) &&
           e->data.function.arg_count == 1 && has_x(e->data.function.args[0], x);
}

/* Does e hold a pole term: a negative integer power of an x-dependent base,
 * or Tan / Cot of x? */
static bool has_pole_term(const Expr* e, const Expr* x) {
    if (!e || e->type != EXPR_FUNCTION || !has_x(e, x)) return false;
    if (is_trig_pole(e, x)) return true;
    if (is_head(e, SYM_Power) && e->data.function.arg_count == 2 &&
        e->data.function.args[1]->type == EXPR_INTEGER &&
        e->data.function.args[1]->data.integer < 0 &&
        has_x(e->data.function.args[0], x))
        return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_pole_term(e->data.function.args[i], x)) return true;
    return false;
}

/* Copy of e with every subexpression equal to `from` replaced by `to`. */
static Expr* subst_eq(const Expr* e, const Expr* from, const Expr* to) {
    if (expr_eq((Expr*)e, (Expr*)from)) return cp(to);
    if (e->type != EXPR_FUNCTION) return cp(e);
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = subst_eq(e->data.function.args[i], from, to);
    Expr* r = expr_new_function(subst_eq(e->data.function.head, from, to), a, n);
    free(a);
    return r;
}

/* expr evaluated under Simplify with the assumptions, consuming expr. */
static Expr* simp(Expr* e, const Expr* assum) {
    if (assum)
        return ev(mk2(SYM_Simplify, e, mk2(SYM_Rule, expr_new_symbol(SYM_Assumptions), cp(assum))));
    return ev(mk1(SYM_Simplify, e));
}

static bool is_true(const Expr* e) { return is_sym(e, SYM_True); }

/* +1 / -1 when e > 0 / e < 0 is provable (exactly, or under the assumptions),
 * 0 otherwise.  A provable sign implies e is real.  Borrows e. */
static int sign_of(const Expr* e, const Expr* assum) {
    Expr* g = simp(mk2(SYM_Greater, cp(e), expr_new_integer(0)), assum);
    bool pos = is_true(g);
    expr_free(g);
    if (pos) return 1;
    Expr* l = simp(mk2(SYM_Less, cp(e), expr_new_integer(0)), assum);
    bool neg = is_true(l);
    expr_free(l);
    return neg ? -1 : 0;
}

/* Is the x-free e provably real?  Borrows e. */
static bool is_real(const Expr* e, const Expr* assum) {
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT || e->type == EXPR_REAL ||
        is_head(e, SYM_Rational))
        return true;
    Expr* im = simp(mk1(SYM_Im, cp(e)), assum);
    bool ok = im && ((im->type == EXPR_INTEGER && im->data.integer == 0) ||
                     (im->type == EXPR_REAL && im->data.real == 0.0));
    if (im) expr_free(im);
    if (ok) return true;
    Expr* el = simp(mk2(SYM_Element, cp(e), expr_new_symbol(SYM_Reals)), assum);
    ok = is_true(el);
    expr_free(el);
    return ok;
}

/* CoefficientList[p, x] of a polynomial p (borrowed); NULL unless a List. */
static Expr* coeff_list(const Expr* p, const Expr* x) {
    Expr* cl = ev(mk2(SYM_CoefficientList, cp(p), cp(x)));
    if (!is_head(cl, SYM_List)) { if (cl) expr_free(cl); return NULL; }
    return cl;
}

/* ---- decomposition of u -------------------------------------------------- */

typedef struct {
    Expr*  k;          /* coefficient of x (owned) */
    Expr*  a;          /* x-free part (owned) */
    Expr** rho;        /* pole residues (owned) */
    size_t nrho, caprho;
    Expr** reals;      /* x-free quantities that must be real (owned) */
    size_t nreal, capreal;
    Expr** disc;       /* discriminants that must be positive (owned) */
    size_t ndisc, capdisc;
} GlasserForm;

static void gf_free(GlasserForm* g) {
    if (g->k) expr_free(g->k);
    if (g->a) expr_free(g->a);
    for (size_t i = 0; i < g->nrho; i++) expr_free(g->rho[i]);
    for (size_t i = 0; i < g->nreal; i++) expr_free(g->reals[i]);
    for (size_t i = 0; i < g->ndisc; i++) expr_free(g->disc[i]);
    free(g->rho); free(g->reals); free(g->disc);
}
static void gf_push(Expr*** v, size_t* n, size_t* cap, Expr* e) {
    if (*n == *cap) {
        *cap = *cap ? 2 * *cap : 8;
        *v = realloc(*v, sizeof(Expr*) * *cap);
    }
    (*v)[(*n)++] = e;
}
static void gf_add_k(GlasserForm* g, Expr* c) { g->k = mk2(SYM_Plus, g->k, c); }
static void gf_add_a(GlasserForm* g, Expr* c) { g->a = mk2(SYM_Plus, g->a, c); }
static void gf_rho(GlasserForm* g, Expr* r)  { gf_push(&g->rho, &g->nrho, &g->caprho, r); }
static void gf_real(GlasserForm* g, Expr* r) { gf_push(&g->reals, &g->nreal, &g->capreal, r); }
static void gf_disc(GlasserForm* g, Expr* r) { gf_push(&g->disc, &g->ndisc, &g->capdisc, r); }

/* A Tan / Cot term c Tan[w x + d] (c Cot[...]): records w, d as reals and the
 * residue -c/w (Tan) or c/w (Cot).  False when t is not such a term. */
static bool parse_trig_term(GlasserForm* g, const Expr* t, const Expr* x) {
    const Expr* trig = NULL;
    Expr* coef = NULL;
    if (is_trig_pole(t, x)) {
        trig = t;
        coef = expr_new_integer(1);
    } else if (is_head(t, SYM_Times)) {
        size_t n = t->data.function.arg_count, nc = 0;
        Expr** c = malloc(sizeof(Expr*) * n);
        bool bad = false;
        for (size_t i = 0; i < n && !bad; i++) {
            const Expr* fi = t->data.function.args[i];
            if (is_trig_pole(fi, x) && !trig) trig = fi;
            else if (!has_x(fi, x)) c[nc++] = cp(fi);
            else bad = true;               /* a second x-dependent factor */
        }
        if (bad || !trig) {
            for (size_t j = 0; j < nc; j++) expr_free(c[j]);
            free(c);
            return false;
        }
        coef = expr_new_function(expr_new_symbol(SYM_Times), c, nc);
        free(c);
    } else {
        return false;
    }
    const Expr* arg = trig->data.function.args[0];
    if (!rational_in(arg, x, true)) { expr_free(coef); return false; }
    Expr* cl = coeff_list(arg, x);
    if (!cl || cl->data.function.arg_count != 2) {
        if (cl) expr_free(cl);
        expr_free(coef);
        return false;
    }
    Expr* d = cp(cl->data.function.args[0]);
    Expr* w = cp(cl->data.function.args[1]);
    expr_free(cl);
    bool tan = is_head(trig, SYM_Tan);
    /* residue of c Tan[w x + d] at each pole is -c/w; of c Cot[...] it is c/w */
    Expr* r = mk2(SYM_Times, coef, mk2(SYM_Power, cp(w), expr_new_integer(-1)));
    if (tan) r = mk2(SYM_Times, expr_new_integer(-1), r);
    gf_rho(g, ev(r));
    gf_real(g, w);
    gf_real(g, d);
    return true;
}

/* One term of Apart[R, x]: a polynomial of degree <= 1 or a simple-pole
 * fraction num/den with den of degree 1 or 2 (two real roots). */
static bool parse_rational_term(GlasserForm* g, const Expr* t, const Expr* x) {
    if (!has_x(t, x)) { gf_add_a(g, cp(t)); return true; }
    if (rational_in(t, x, true)) {
        Expr* cl = coeff_list(t, x);
        if (!cl || cl->data.function.arg_count > 2) { if (cl) expr_free(cl); return false; }
        gf_add_a(g, cp(cl->data.function.args[0]));
        if (cl->data.function.arg_count == 2) gf_add_k(g, cp(cl->data.function.args[1]));
        expr_free(cl);
        return true;
    }
    Expr* num = ev(mk1(SYM_Numerator, cp(t)));
    Expr* den = ev(mk1(SYM_Denominator, cp(t)));
    bool ok = false;
    Expr *cn = NULL, *cd = NULL;
    if (!num || !den || !rational_in(num, x, true) || !rational_in(den, x, true)) goto done;
    cn = coeff_list(num, x);
    cd = coeff_list(den, x);
    if (!cn || !cd) goto done;
    size_t dn = cn->data.function.arg_count, dd = cd->data.function.arg_count;
    if (dd == 2 && dn == 1) {
        /* n0/(q1 x + q0): pole at -q0/q1, residue n0/q1 */
        Expr* n0 = cn->data.function.args[0];
        Expr* q0 = cd->data.function.args[0];
        Expr* q1 = cd->data.function.args[1];
        Expr* iq1 = mk2(SYM_Power, cp(q1), expr_new_integer(-1));
        gf_rho(g, ev(mk2(SYM_Times, cp(n0), cp(iq1))));
        gf_real(g, ev(mk3(SYM_Times, expr_new_integer(-1), cp(q0), iq1)));
        ok = true;
    } else if (dd == 3 && dn <= 2) {
        /* (n1 x + n0)/(q2 x^2 + q1 x + q0): roots (-q1 +- Sqrt[D])/(2 q2) with
         * D = q1^2 - 4 q2 q0 > 0, residue (n1 b + n0)/(2 q2 b + q1) at each */
        Expr* n0 = cn->data.function.args[0];
        Expr* n1 = dn == 2 ? cn->data.function.args[1] : NULL;
        Expr* q0 = cd->data.function.args[0];
        Expr* q1 = cd->data.function.args[1];
        Expr* q2 = cd->data.function.args[2];
        Expr* D = ev(mk2(SYM_Plus, mk2(SYM_Power, cp(q1), expr_new_integer(2)),
                         mk3(SYM_Times, expr_new_integer(-4), cp(q2), cp(q0))));
        gf_real(g, cp(q0)); gf_real(g, cp(q1)); gf_real(g, cp(q2));
        for (int s = -1; s <= 1; s += 2) {
            Expr* sq = mk2(SYM_Times, expr_new_integer(s), mk2(SYM_Power, cp(D),
                           mk2(SYM_Rational, expr_new_integer(1), expr_new_integer(2))));
            Expr* beta = ev(mk2(SYM_Times, mk2(SYM_Plus, mk2(SYM_Times, expr_new_integer(-1), cp(q1)), sq),
                                mk2(SYM_Power, mk2(SYM_Times, expr_new_integer(2), cp(q2)),
                                    expr_new_integer(-1))));
            Expr* nb = n1 ? mk2(SYM_Plus, mk2(SYM_Times, cp(n1), cp(beta)), cp(n0)) : cp(n0);
            Expr* db = mk2(SYM_Plus, mk3(SYM_Times, expr_new_integer(2), cp(q2), cp(beta)), cp(q1));
            gf_rho(g, ev(mk2(SYM_Times, nb, mk2(SYM_Power, db, expr_new_integer(-1)))));
            gf_real(g, beta);
        }
        /* two distinct real roots: D > 0, checked with the other conditions */
        gf_disc(g, D);
        ok = true;
    }
done:
    if (num) expr_free(num);
    if (den) expr_free(den);
    if (cn) expr_free(cn);
    if (cd) expr_free(cd);
    return ok;
}

/* Decompose the candidate u (borrowed).  False when it is not of Glasser form
 * structurally; the sign / realness conditions are checked by the caller. */
static bool decompose(GlasserForm* g, const Expr* u, const Expr* x) {
    g->k = expr_new_integer(0);
    g->a = expr_new_integer(0);
    size_t n = is_head(u, SYM_Plus) ? u->data.function.arg_count : 1;
    Expr* const* terms = is_head(u, SYM_Plus) ? u->data.function.args : (Expr* const*)&u;
    Expr** rest = malloc(sizeof(Expr*) * n);
    size_t nrest = 0;
    bool ok = true;
    for (size_t i = 0; i < n && ok; i++) {
        const Expr* t = terms[i];
        if (parse_trig_term(g, t, x)) continue;
        if (!rational_in(t, x, false)) { ok = false; break; }
        rest[nrest++] = cp(t);
    }
    if (!ok) {
        for (size_t i = 0; i < nrest; i++) expr_free(rest[i]);
        free(rest);
        return false;
    }
    Expr* R = ev(expr_new_function(expr_new_symbol(SYM_Plus), rest, nrest));
    free(rest);
    Expr* A = ev(mk2(SYM_Apart, R, cp(x)));
    if (!A) return false;
    size_t m = is_head(A, SYM_Plus) ? A->data.function.arg_count : 1;
    Expr* const* at = is_head(A, SYM_Plus) ? A->data.function.args : (Expr* const*)&A;
    for (size_t i = 0; i < m && ok; i++)
        ok = parse_rational_term(g, at[i], x);
    expr_free(A);
    return ok;
}

/* The sign / realness conditions of the theorem.  Returns sign(k) (+1/-1)
 * when all hold, 0 otherwise. */
static int conditions_hold(GlasserForm* g, const Expr* assum) {
    if (g->nrho == 0) return 0;               /* no pole: not Glasser's form */
    Expr* k = ev(g->k); g->k = k;
    Expr* a = ev(g->a); g->a = a;
    int sk = sign_of(k, assum);
    if (sk == 0) return 0;
    if (!is_real(a, assum)) return 0;
    for (size_t i = 0; i < g->ndisc; i++)
        if (sign_of(g->disc[i], assum) != 1) return 0;
    for (size_t i = 0; i < g->nreal; i++)
        if (!is_real(g->reals[i], assum)) return 0;
    for (size_t i = 0; i < g->nrho; i++) {
        int sr = sign_of(g->rho[i], assum);
        if (sr == 0 || sr == sk) return 0;
    }
    return sk;
}

/* ---- integrability of F --------------------------------------------------- */

static bool is_zero(const Expr* e) {
    return e && ((e->type == EXPR_INTEGER && e->data.integer == 0) ||
                 (e->type == EXPR_REAL && e->data.real == 0.0));
}

static bool has_bad_value(const Expr* e) {
    if (!e) return true;
    if (e->type == EXPR_SYMBOL)
        return e->data.symbol.name == SYM_Infinity || e->data.symbol.name == SYM_ComplexInfinity ||
               e->data.symbol.name == SYM_Indeterminate || e->data.symbol.name == SYM_DollarFailed ||
               strcmp(e->data.symbol.name, "Undefined") == 0;
    if (e->type != EXPR_FUNCTION) return false;
    if (is_head(e, SYM_DirectedInfinity) || is_head(e, SYM_Integrate) ||
        is_head(e, SYM_ConditionalExpression) || is_head(e, SYM_Limit))
        return true;
    if (has_bad_value(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_bad_value(e->data.function.args[i])) return true;
    return false;
}

/* Is F (in x) absolutely integrable over the line?  Local integrability from
 * the shared convergence certificate (power-type local orders, so absolute);
 * the tails from Limit[(1 + x^2)^(3/4) F, x -> +-Infinity] == 0, which
 * excludes a conditionally convergent tail (Sin[x]/x). */
static bool abs_integrable(Expr* F, Expr* x, Expr* a, Expr* b, Expr* assum) {
    if (integrate_conv_certify(F, x, a, b, assum, NULL) != ICONV_PROVED) return false;
    for (int s = 0; s < 2; s++) {
        Expr* w = mk2(SYM_Times, mk2(SYM_Power,
                        mk2(SYM_Plus, expr_new_integer(1), mk2(SYM_Power, cp(x), expr_new_integer(2))),
                        mk2(SYM_Rational, expr_new_integer(3), expr_new_integer(4))),
                      cp(F));
        Expr* to = mk2(SYM_Rule, cp(x), cp(s == 0 ? b : a));
        Expr* call = assum ? mk3(SYM_Limit, w, to, mk2(SYM_Rule, expr_new_symbol(SYM_Assumptions), cp(assum)))
                           : mk2(SYM_Limit, w, to);
        Expr* lim = ev(call);
        bool z = is_zero(lim);
        if (lim) expr_free(lim);
        if (!z) return false;
    }
    return true;
}

/* ---- the stage -------------------------------------------------------------- */

/* Candidates in preorder (outermost first): a Plus or Times of x holding a
 * pole term.  Collected as borrowed pointers into f. */
static void collect(const Expr* e, const Expr* x, const Expr*** v, size_t* n, size_t* cap) {
    if (!e || e->type != EXPR_FUNCTION || !has_x(e, x)) return;
    if ((is_head(e, SYM_Plus) || is_head(e, SYM_Times)) && has_pole_term(e, x)) {
        if (*n == *cap) {
            *cap = *cap ? 2 * *cap : 8;
            *v = realloc((void*)*v, sizeof(Expr*) * *cap);
        }
        (*v)[(*n)++] = e;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        collect(e->data.function.args[i], x, v, n, cap);
}

static Expr* try_candidate(Expr* f, const Expr* u, Expr* x, Expr* a, Expr* b, Expr* assum) {
    Expr* ph = expr_new_symbol("Integrate`Glasser`u");
    Expr* Fu = subst_eq(f, u, ph);
    if (has_x(Fu, x)) { expr_free(Fu); expr_free(ph); return NULL; }
    GlasserForm g;
    memset(&g, 0, sizeof g);
    Expr* result = NULL;
    int sk = 0;
    if (!decompose(&g, u, x) || (sk = conditions_hold(&g, assum)) == 0) goto out;
    {
        Expr* F = ev(subst_eq(Fu, ph, x));
        if (!F || !has_x(F, x) || !abs_integrable(F, x, a, b, assum)) {
            if (F) expr_free(F);
            goto out;
        }
        Expr* spec = mk3(SYM_List, cp(x), cp(a), cp(b));
        Expr* call = assum ? mk3(SYM_Integrate, F, spec,
                                 mk2(SYM_Rule, expr_new_symbol(SYM_Assumptions), cp(assum)))
                           : mk2(SYM_Integrate, F, spec);
        Expr* V = ev(call);
        if (!V || has_x(V, x) || has_bad_value(V)) { if (V) expr_free(V); goto out; }
        /* V / |k| */
        Expr* scale = mk2(SYM_Power, cp(g.k), expr_new_integer(-1));
        if (sk < 0) scale = mk2(SYM_Times, expr_new_integer(-1), scale);
        result = ev(mk2(SYM_Times, V, scale));
    }
out:
    gf_free(&g);
    expr_free(Fu);
    expr_free(ph);
    return result;
}

/* Nesting guard: F's own whole-line integral may run this stage again (a
 * nested Glasser form); a pathological input cannot recurse without bound. */
static int g_glasser_depth = 0;

Expr* integrate_glasser_try(Expr* f, Expr* x, Expr* a, Expr* b, Expr* assumptions) {
    if (!f || !x || x->type != EXPR_SYMBOL) return NULL;
    if (!is_neg_inf(a) || !is_pos_inf(b)) return NULL;
    if (g_glasser_depth >= 4) return NULL;
    const Expr** cand = NULL;
    size_t nc = 0, cap = 0;
    collect(f, x, &cand, &nc, &cap);               /* the cheap structural gate */
    if (nc == 0) { free((void*)cand); return NULL; }
    g_glasser_depth++;
    unsigned long fired0 = mth_msg_fired_count();
    mth_msg_suppress_push();
    Expr* r = NULL;
    for (size_t i = 0; i < nc && !r; i++)
        r = try_candidate(f, cand[i], x, a, b, assumptions);
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired0);
    g_glasser_depth--;
    free((void*)cand);
    return r;
}

/* ---- builtin ------------------------------------------------------------- */

Expr* builtin_integrate_glasser(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 2) return NULL;
    Expr* f = res->data.function.args[0];
    Expr* spec = res->data.function.args[1];
    if (!is_head(spec, SYM_List) || spec->data.function.arg_count != 3) return NULL;
    Expr* assumptions = NULL;
    for (size_t t = 2; t < res->data.function.arg_count; t++) {
        Expr* opt = res->data.function.args[t];
        if ((is_head(opt, SYM_Rule) || is_head(opt, SYM_RuleDelayed)) &&
            opt->data.function.arg_count == 2 &&
            is_sym(opt->data.function.args[0], SYM_Assumptions)) {
            assumptions = opt->data.function.args[1];
            continue;
        }
        return NULL;
    }
    return integrate_glasser_try(f, spec->data.function.args[0], spec->data.function.args[1],
                                 spec->data.function.args[2], assumptions);
}

void integrate_glasser_init(void) {
    tc_register_unwind_counter(&g_glasser_depth);
    symtab_add_builtin("Integrate`Glasser", builtin_integrate_glasser);
    symtab_get_def("Integrate`Glasser")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Integrate`Glasser",
        "Integrate`Glasser[f, {x, -Infinity, Infinity}] evaluates a whole-line integral by "
        "Glasser's Master Theorem: when f depends on x only through u = k x - a + "
        "Sum r_j/(x - b_j) + Sum c Tan[w x + d] + Sum e Cot[v x + g] (real parameters, at "
        "least one pole term, every pole residue -- r_j, -c/w, e/v -- of the sign opposite "
        "to k), Integrate[F[u], {x, -Infinity, Infinity}] = Integrate[F[y], {y, -Infinity, "
        "Infinity}]/Abs[k] for F absolutely integrable (proved: a local convergence "
        "certificate and decay faster than |y|^(-3/2)).  So x + Tan[x], x - Cot[x] and "
        "x - 1/x qualify; x - Tan[x] and x + 1/x do not.  Returns unevaluated, silently, "
        "when a condition is not proved.  Also Method -> \"Glasser\" in Integrate.");
}
