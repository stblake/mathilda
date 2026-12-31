/* integrate_gaussian.c — polynomial-times-Gaussian integrands by completing
 * the square once per exponent (issue #270).
 *
 * The class.  After normalisation the integrand is
 *
 *     C * Sum_j  K_j x^(n_j) E^(Q_j(x)),      Q_j = c2 x^2 + c1 x + c0,
 *
 * with C and every K_j, c2, c1, c0 free of x (symbolic, transcendental or
 * complex) and c2 != 0.  Normalisation is structural and cheap:
 *   - the x-free factors of the integrand are pulled out into C, whatever
 *     they are (E^(-Pi (y - 3)^2), a sum, a symbol), so they never enter the
 *     algebra below;
 *   - Sin/Cos/Sinh/Cosh of a polynomial argument become exponentials
 *     (TrigToExp): a Gaussian times Cos[b x] is two Gaussians with complex
 *     linear coefficients, the Fourier transform;
 *   - an x-free base c^u is E^(u Log[c]) (its definition), so 2^(-x^2) is in;
 *   - the exponents of every exponential factor of a term are added, so a
 *     product of Gaussians is completed as one square.
 *
 * The method.  Terms with the same expanded exponent form one group, with
 * polynomial P(x).  With A = -c2, the vertex h = c1/(2A) and t = x - h,
 *     Q(x) = -A t^2 + k,       k = Q(h),
 * and k is computed by substituting h into the exponent AS WRITTEN (not the
 * expanded coefficients): for -Pi ((x - 6)^2 + (y - 3)^2), h = 6 and
 * k = -Pi (y - 3)^2 directly, instead of the
 * (36 Pi^3 - 24 Pi^3 y + 4 Pi^3 y^2)/(4 Pi^2) that the expanded route
 * produces and that every later stage then has to simplify back.  P(t + h) =
 * Sum p_m t^m and the moments  I_m = INT t^m E^(-A t^2) dt  satisfy
 *     I_0 = Sqrt[Pi]/(2 Sqrt[A]) Erf[Sqrt[A] t],   I_1 = -E^(-A t^2)/(2A),
 *     I_m = -t^(m-1) E^(-A t^2)/(2A) + (m-1)/(2A) I_(m-2),
 * so INT P E^Q = E^k (R(t) E^(-A t^2) + B Sqrt[Pi]/(2 Sqrt[A]) Erf[Sqrt[A] t])
 * with R a polynomial and B a constant, both read off the recurrence with
 * Together-normalised coefficients.  Erf[s t]/s is even in s, so the
 * antiderivative holds for every A != 0 and every branch of Sqrt[A]; a real
 * negative A (E^(+x^2)) is written with Erfi instead, the same function.
 *
 * Definite integrals evaluate the bracket at the endpoints.  At an infinite
 * endpoint E^(-A t^2) R(t) -> 0 and Erf[Sqrt[A] t] -> +-1 exactly when
 * Re[A] > 0 (the principal Sqrt[A] then lies in |arg| < Pi/4; a finite complex
 * shift h does not matter), which is also exactly the convergence condition of
 * the Gaussian.  It is reduced under the assumptions: proved -> dropped;
 * Re[A] < 0 proved -> a divergence report (Integrate::idiv from the cascade);
 * Re[A] == 0 (the Fresnel line, conditionally convergent) -> declined to the
 * stages that own it; undecided -> carried as a ConditionalExpression.
 *
 * Every step is closed form: one Expand of the integrand, one CoefficientList
 * per group, a linear recurrence of length deg P.  No search, no Simplify of
 * the result, no limits.  Correct by construction.
 */

#include "integrate_gaussian.h"

#include "integrate_converge.h"
#include "risch_special.h"   /* rt_even_root */
#include "arithmetic.h"
#include "common.h"
#include "eval.h"
#include "expr.h"
#include "sym_intern.h"
#include "sym_names.h"

#include <stdbool.h>
#include <stddef.h>
#include <stdlib.h>

/* ---- small builders (evaluate() borrows; these consume their arguments) -- */

static Expr* g_sym(const char* s) { return expr_new_symbol(s); }
static Expr* g_int(int64_t n)     { return expr_new_integer(n); }
static Expr* g_cp(const Expr* e)  { return expr_copy((Expr*)e); }
static Expr* g_f1(const char* h, Expr* a) {
    return expr_new_function(g_sym(h), (Expr*[]){ a }, 1);
}
static Expr* g_f2(const char* h, Expr* a, Expr* b) {
    return expr_new_function(g_sym(h), (Expr*[]){ a, b }, 2);
}
static Expr* g_f3(const char* h, Expr* a, Expr* b, Expr* c) {
    return expr_new_function(g_sym(h), (Expr*[]){ a, b, c }, 3);
}
static Expr* g_ev(Expr* e) { return eval_and_free(e); }
static Expr* g_ev1(const char* h, Expr* a) { return g_ev(g_f1(h, a)); }
static Expr* g_ev2(const char* h, Expr* a, Expr* b) { return g_ev(g_f2(h, a, b)); }
static Expr* g_times(Expr* a, Expr* b) { return g_f2("Times", a, b); }
static Expr* g_plus(Expr* a, Expr* b)  { return g_f2("Plus", a, b); }
static Expr* g_neg(Expr* a)            { return g_times(g_int(-1), a); }
static Expr* g_inv(Expr* a)            { return g_f2("Power", a, g_int(-1)); }
static Expr* g_exp(Expr* u)            { return g_f2("Power", g_sym("E"), u); }
static Expr* g_subst(const Expr* e, const Expr* x, const Expr* v) {
    return g_ev2("ReplaceAll", g_cp(e), g_f2("Rule", g_cp(x), g_cp(v)));
}

static bool g_is_sym(const Expr* e, const char* name) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == intern_symbol(name);
}
static bool g_is_true(const Expr* e) { return e && e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_True; }
static bool g_is_zero(const Expr* e) { return e && e->type == EXPR_INTEGER && e->data.integer == 0; }
static bool g_head(const Expr* e, const char* name) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == intern_symbol(name);
}

/* Structural x-dependence (no evaluation). */
static bool g_dep(const Expr* e, const Expr* x) {
    if (expr_eq((Expr*)e, (Expr*)x)) return true;
    if (e->type != EXPR_FUNCTION) return false;
    if (g_dep(e->data.function.head, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (g_dep(e->data.function.args[i], x)) return true;
    return false;
}

static bool g_pos_int(const Expr* e) {
    return e && e->type == EXPR_INTEGER && e->data.integer > 0;
}

/* +1 for Infinity / DirectedInfinity[1], -1 for -Infinity, 0 otherwise. */
static int g_inf_sign(const Expr* e) {
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == SYM_Infinity ? 1 : 0;
    if (g_head(e, "DirectedInfinity") && e->data.function.arg_count == 1 &&
        e->data.function.args[0]->type == EXPR_INTEGER) {
        int64_t d = e->data.function.args[0]->data.integer;
        return d == 1 ? 1 : d == -1 ? -1 : 0;
    }
    if (g_head(e, "Times") && e->data.function.arg_count == 2 &&
        e->data.function.args[0]->type == EXPR_INTEGER &&
        e->data.function.args[0]->data.integer == -1 &&
        g_inf_sign(e->data.function.args[1]) == 1) return -1;
    return 0;
}

/* ---- the structural gate ------------------------------------------------- */

/* A polynomial expression in x (structurally: x-free atoms, x, Plus, Times,
 * positive integer powers). */
static bool g_polyish(const Expr* e, const Expr* x) {
    if (!g_dep(e, x)) return true;
    if (expr_eq((Expr*)e, (Expr*)x)) return true;
    if (g_head(e, "Plus") || g_head(e, "Times")) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!g_polyish(e->data.function.args[i], x)) return false;
        return true;
    }
    if (g_head(e, "Power") && e->data.function.arg_count == 2)
        return g_pos_int(e->data.function.args[1]) && g_polyish(e->data.function.args[0], x);
    return false;
}

static bool g_is_trig_head(const Expr* e) {
    return g_head(e, "Sin") || g_head(e, "Cos") || g_head(e, "Sinh") || g_head(e, "Cosh");
}

/* Walk: every x-dependent node is Plus/Times, a positive integer power of an
 * admissible base, an exponential c^u with u polynomial in x, or a trig /
 * hyperbolic function of a polynomial.  Sets *has_exp for an exponential. */
static bool g_walk(const Expr* e, const Expr* x, bool* has_exp, bool* has_trig) {
    if (!g_dep(e, x) || expr_eq((Expr*)e, (Expr*)x)) return true;
    if (g_head(e, "Plus") || g_head(e, "Times")) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!g_walk(e->data.function.args[i], x, has_exp, has_trig)) return false;
        return true;
    }
    if (g_head(e, "Power") && e->data.function.arg_count == 2) {
        const Expr* b = e->data.function.args[0];
        const Expr* n = e->data.function.args[1];
        if (!g_dep(n, x)) return g_pos_int(n) && g_walk(b, x, has_exp, has_trig);
        if (g_dep(b, x)) return false;
        if (!g_polyish(n, x)) return false;
        *has_exp = true;
        return true;
    }
    if (g_is_trig_head(e) && e->data.function.arg_count == 1) {
        *has_trig = true;
        return g_polyish(e->data.function.args[0], x);
    }
    return false;
}

int integrate_gaussian_gate(const Expr* f, const Expr* x) {
    if (!f || !x || x->type != EXPR_SYMBOL) return 0;
    bool has_exp = false, has_trig = false;
    if (!g_walk(f, x, &has_exp, &has_trig)) return 0;
    return has_exp ? 1 : 0;
}

/* ---- decomposition into exponent groups ---------------------------------- */

#define G_MAX_GROUPS 32
#define G_MAX_TERMS  512

typedef struct {
    Expr* expo;    /* the exponent as written in the first term seen (owned) */
    Expr* key;     /* Expand[expo]: the grouping key (owned)                 */
    Expr* c2;      /* coefficient of x^2 (owned)                             */
    Expr* c1;      /* coefficient of x (owned)                               */
    Expr** poly;   /* the terms K x^n of the group's polynomial (owned)      */
    size_t np, cap;
} GGroup;

typedef struct {
    Expr* C;       /* x-free overall factor (owned)                          */
    GGroup g[G_MAX_GROUPS];
    size_t n;
} GDecomp;

static void g_decomp_free(GDecomp* D) {
    if (D->C) expr_free(D->C);
    for (size_t i = 0; i < D->n; i++) {
        GGroup* G = &D->g[i];
        expr_free(G->expo); expr_free(G->key); expr_free(G->c2); expr_free(G->c1);
        for (size_t j = 0; j < G->np; j++) expr_free(G->poly[j]);
        free(G->poly);
    }
    D->n = 0; D->C = NULL;
}

static bool g_group_add(GGroup* G, Expr* term) {
    if (G->np == G->cap) {
        size_t nc = G->cap ? 2 * G->cap : 4;
        Expr** p = realloc(G->poly, nc * sizeof(Expr*));
        if (!p) { expr_free(term); return false; }
        G->poly = p; G->cap = nc;
    }
    G->poly[G->np++] = term;
    return true;
}

/* One expanded term K x^n E^(u1) E^(u2) ... into its group.  false = out of
 * class (an x-dependent factor that is not x^n or an exponential, no
 * exponential at all, or an exponent that is not exactly quadratic). */
static bool g_add_term(GDecomp* D, const Expr* term, const Expr* x) {
    size_t nf = g_head(term, "Times") ? term->data.function.arg_count : 1;
    Expr* const* fa = g_head(term, "Times") ? term->data.function.args : (Expr* const*)&term;
    Expr** coef = malloc((nf + 1) * sizeof(Expr*));
    Expr** ex = malloc((nf + 1) * sizeof(Expr*));
    size_t nc = 0, ne = 0;
    bool ok = true;
    for (size_t i = 0; i < nf && ok; i++) {
        const Expr* t = fa[i];
        if (!g_dep(t, x) || expr_eq((Expr*)t, (Expr*)x)) { coef[nc++] = g_cp(t); continue; }
        if (g_head(t, "Power") && t->data.function.arg_count == 2) {
            const Expr* b = t->data.function.args[0];
            const Expr* u = t->data.function.args[1];
            if (expr_eq((Expr*)b, (Expr*)x) && g_pos_int(u)) { coef[nc++] = g_cp(t); continue; }
            if (!g_dep(b, x) && g_dep(u, x)) {
                ex[ne++] = g_is_sym(b, "E") ? g_cp(u) : g_times(g_cp(u), g_f1("Log", g_cp(b)));
                continue;
            }
        }
        ok = false;
    }
    if (ok && ne == 0) ok = false;          /* a bare polynomial term */
    Expr* expo = NULL;
    Expr* key = NULL;
    if (ok) {
        expo = g_ev(expr_new_function(g_sym("Plus"), ex, ne));
        ne = 0;
        key = g_ev1("Expand", g_cp(expo));
        Expr* pq = g_ev2("PolynomialQ", g_cp(key), g_cp(x));
        Expr* dg = g_is_true(pq) ? g_ev2("Exponent", g_cp(key), g_cp(x)) : NULL;
        ok = dg && dg->type == EXPR_INTEGER && dg->data.integer == 2;
        expr_free(pq);
        if (dg) expr_free(dg);
    }
    for (size_t i = 0; i < ne; i++) expr_free(ex[i]);
    free(ex);
    if (!ok) {
        for (size_t i = 0; i < nc; i++) expr_free(coef[i]);
        free(coef);
        if (expo) expr_free(expo);
        if (key) expr_free(key);
        return false;
    }
    Expr* mono = g_ev(expr_new_function(g_sym("Times"), coef, nc));
    free(coef);
    for (size_t i = 0; i < D->n; i++) {
        if (expr_eq(D->g[i].key, key)) {
            expr_free(expo); expr_free(key);
            return g_group_add(&D->g[i], mono);
        }
    }
    if (D->n == G_MAX_GROUPS) { expr_free(mono); expr_free(expo); expr_free(key); return false; }
    GGroup* G = &D->g[D->n];
    G->c2 = g_ev(g_f3("Coefficient", g_cp(key), g_cp(x), g_int(2)));
    G->c1 = g_ev(g_f3("Coefficient", g_cp(key), g_cp(x), g_int(1)));
    G->expo = expo; G->key = key;
    G->poly = NULL; G->np = G->cap = 0;
    D->n++;
    if (g_is_zero(G->c2)) { expr_free(mono); return false; }   /* G freed with D */
    return g_group_add(G, mono);
}

static bool g_decompose(Expr* f, const Expr* x, GDecomp* D) {
    D->C = NULL; D->n = 0;
    if (!integrate_gaussian_gate(f, x)) return false;
    /* x-free factors out first: they never reach Expand or the recurrence */
    Expr* rest;
    if (g_head(f, "Times")) {
        size_t n = f->data.function.arg_count, nc = 0, nr = 0;
        Expr** cs = malloc(n * sizeof(Expr*));
        Expr** rs = malloc(n * sizeof(Expr*));
        for (size_t i = 0; i < n; i++) {
            Expr* a = f->data.function.args[i];
            if (g_dep(a, x)) rs[nr++] = g_cp(a); else cs[nc++] = g_cp(a);
        }
        D->C = g_ev(expr_new_function(g_sym("Times"), cs, nc));
        rest = g_ev(expr_new_function(g_sym("Times"), rs, nr));
        free(cs); free(rs);
    } else {
        D->C = g_int(1);
        rest = g_cp(f);
    }
    bool has_exp = false, has_trig = false;
    (void)g_walk(rest, x, &has_exp, &has_trig);
    if (has_trig) rest = g_ev1("TrigToExp", rest);
    rest = g_ev1("Expand", rest);
    size_t nt = g_head(rest, "Plus") ? rest->data.function.arg_count : 1;
    Expr* const* ts = g_head(rest, "Plus") ? rest->data.function.args : (Expr* const*)&rest;
    bool ok = nt <= G_MAX_TERMS;
    for (size_t i = 0; i < nt && ok; i++) ok = g_add_term(D, ts[i], x);
    expr_free(rest);
    if (!ok || D->n == 0) { g_decomp_free(D); return false; }
    return true;
}

/* ---- per-group closed form ----------------------------------------------- */

static int64_t g_leaves(const Expr* e) {
    Expr* lc = g_ev1("LeafCount", g_cp(e));
    int64_t n = (lc && lc->type == EXPR_INTEGER) ? lc->data.integer : INT64_MAX;
    if (lc) expr_free(lc);
    return n;
}

/* The smallest of e, Together[e], Factor[e] (consumes e). */
static Expr* g_best(Expr* e) {
    if (e->type != EXPR_FUNCTION) return e;
    Expr* cands[2] = { g_ev1("Together", g_cp(e)), g_ev1("Factor", g_cp(e)) };
    int64_t best = g_leaves(e);
    for (int i = 0; i < 2; i++) {
        int64_t l = cands[i] ? g_leaves(cands[i]) : INT64_MAX;
        if (l < best) { best = l; expr_free(e); e = cands[i]; cands[i] = NULL; }
    }
    for (int i = 0; i < 2; i++) if (cands[i]) expr_free(cands[i]);
    return e;
}

/* The completed square of one group.  R is a polynomial in the private
 * symbol t; the antiderivative is E^k (R(t) E^(-A t^2) + B G kern(s t)),
 * t = x - h, with kern = Erf (or Erfi, s = Sqrt[-A], when erfi). */
typedef struct {
    Expr *A, *h, *k, *R, *B, *s, *G, *t;
    bool erfi;
} GSquare;

static void g_square_free(GSquare* S) {
    Expr** v[] = { &S->A, &S->h, &S->k, &S->R, &S->B, &S->s, &S->G, &S->t };
    for (size_t i = 0; i < sizeof v / sizeof v[0]; i++)
        if (*v[i]) { expr_free(*v[i]); *v[i] = NULL; }
}

static Expr* g_collect(Expr* p, const Expr* v);

/* allow_erfi: write a real negative A (a growing E^(+x^2)) with Erfi; false
 * at an infinite endpoint, where the Erf limit is what is wanted (and with it
 * the principal root of A). */
static bool g_square(const GGroup* G, const Expr* x, bool allow_erfi, GSquare* S) {
    S->A = S->h = S->k = S->R = S->B = S->s = S->G = NULL;
    S->t = g_sym("Integrate`GaussianT");
    S->erfi = false;
    S->A = g_ev(g_neg(g_cp(G->c2)));
    S->h = g_ev1("Together", g_times(g_cp(G->c1), g_inv(g_times(g_int(2), g_cp(S->A)))));
    S->k = g_best(g_subst(G->expo, x, S->h));
    Expr* P = g_ev(expr_new_function(g_sym("Plus"), G->poly, G->np));
    /* expr_new_function took the array's pointers: give them back as copies */
    for (size_t j = 0; j < G->np; j++) ((GGroup*)G)->poly[j] = NULL;
    ((GGroup*)G)->np = 0;
    Expr* sh = g_ev(g_plus(g_cp(S->t), g_cp(S->h)));
    Expr* Pt = g_ev1("Expand", g_subst(P, x, sh));
    expr_free(P); expr_free(sh);
    Expr* cl = g_ev2("CoefficientList", Pt, g_cp(S->t));
    if (!cl || !g_head(cl, "List") || cl->data.function.arg_count == 0) {
        if (cl) expr_free(cl);
        g_square_free(S);
        return false;
    }
    size_t M = cl->data.function.arg_count;
    Expr* inv2a = g_ev(g_inv(g_times(g_int(2), g_cp(S->A))));
    Expr** Am = malloc(M * sizeof(Expr*));
    Expr** Bm = malloc(M * sizeof(Expr*));
    Expr* Rsum = g_int(0);
    Expr* Bsum = g_int(0);
    for (size_t m = 0; m < M; m++) {
        if (m == 0)      { Am[0] = g_int(0); Bm[0] = g_int(1); }
        else if (m == 1) { Am[1] = g_ev(g_neg(g_cp(inv2a))); Bm[1] = g_int(0); }
        else {
            Expr* lead = g_neg(g_times(g_cp(inv2a), g_f2("Power", g_cp(S->t), g_int((int64_t)m - 1))));
            Expr* fac = g_times(g_int((int64_t)m - 1), g_cp(inv2a));
            Am[m] = g_ev1("Expand", g_plus(lead, g_times(g_cp(fac), g_cp(Am[m - 2]))));
            Bm[m] = g_ev(g_times(fac, g_cp(Bm[m - 2])));
        }
        Expr* pm = cl->data.function.args[m];
        if (g_is_zero(pm)) continue;
        Rsum = g_plus(Rsum, g_times(g_cp(pm), g_cp(Am[m])));
        Bsum = g_plus(Bsum, g_times(g_cp(pm), g_cp(Bm[m])));
    }
    for (size_t m = 0; m < M; m++) { expr_free(Am[m]); expr_free(Bm[m]); }
    free(Am); free(Bm);
    expr_free(inv2a);
    expr_free(cl);
    /* R with Together-normalised coefficients, B as its smallest form */
    S->R = g_collect(g_ev1("Expand", Rsum), S->t);
    S->B = g_best(g_ev1("Together", Bsum));
    /* the Erf kernel: Erfi for a real negative A where it reads better */
    if (allow_erfi) {
        Expr* nq = g_ev1("NumericQ", g_cp(S->A));
        if (g_is_true(nq)) {
            Expr* lt = g_ev2("Less", g_cp(S->A), g_int(0));
            S->erfi = g_is_true(lt);
            expr_free(lt);
        } else {
            /* symbolic: E^(a x^2) reads as Erfi[Sqrt[a] x] */
            S->erfi = !expr_is_superficially_negative(G->c2) && !g_head(G->c2, "Complex");
        }
        expr_free(nq);
    }
    /* Erf[s t]/s is even in s: at finite endpoints any root does, and a
     * radical-free one is taken when there is one (issue #293); the limit
     * +-1 at an infinite endpoint needs the principal root. */
    Expr* q = S->erfi ? g_ev(g_neg(g_cp(S->A))) : g_cp(S->A);
    if (allow_erfi) { S->s = rt_even_root(q); expr_free(q); }
    else {
        /* 1/Sqrt[1/A] is Sqrt[A] off the negative axis, so wherever the
         * integral converges (Re[A] > 0): the simpler of the two, so that
         * A = 1/(2 v) gives 1/(Sqrt[2] Sqrt[v]), not Sqrt[1/(2 v)]. */
        Expr* iq = g_ev1("Together", g_inv(g_cp(q)));
        if (iq && g_leaves(iq) < g_leaves(q)) { S->s = g_ev(g_inv(g_f1("Sqrt", iq))); expr_free(q); }
        else { expr_free(iq); S->s = g_ev1("Sqrt", q); }
    }
    S->G = g_ev(g_times(g_f1("Sqrt", g_sym("Pi")), g_inv(g_times(g_int(2), g_cp(S->s)))));
    return true;
}

/* kern(s z), z borrowed */
static Expr* g_kern(const GSquare* S, const Expr* z) {
    /* s Together[z]: Erf[(2 a x - b)/(2 Sqrt[a])] rather than
     * Erf[Sqrt[a] (x - b/(2 a))], and Erf[Sqrt[Pi] (x - 6)] kept */
    Expr* arg = g_ev(g_times(g_cp(S->s), g_f1("Together", g_cp(z))));
    return g_f1(S->erfi ? "Erfi" : "Erf", arg);
}

/* Sum_j best(c_j) v^j for the polynomial p in v (consumes p). */
static Expr* g_collect(Expr* p, const Expr* v) {
    Expr* cl = g_ev2("CoefficientList", g_cp(p), g_cp(v));
    if (!cl || !g_head(cl, "List")) { if (cl) expr_free(cl); return p; }
    Expr* acc = g_int(0);
    for (size_t j = 0; j < cl->data.function.arg_count; j++) {
        Expr* cj = g_best(g_ev1("Together", g_cp(cl->data.function.args[j])));
        acc = g_plus(acc, g_times(cj, g_f2("Power", g_cp(v), g_int((int64_t)j))));
    }
    expr_free(cl);
    expr_free(p);
    return g_ev(acc);
}

/* ---- indefinite ---------------------------------------------------------- */

Expr* integrate_gaussian_indefinite_try(Expr* f, Expr* x) {
    GDecomp D;
    if (!g_decompose(f, x, &D)) return NULL;
    Expr* total = g_int(0);
    for (size_t i = 0; i < D.n; i++) {
        GSquare S;
        if (!g_square(&D.g[i], x, true, &S)) { expr_free(total); g_decomp_free(&D); return NULL; }
        Expr* tx = g_ev(g_plus(g_cp(x), g_neg(g_cp(S.h))));
        /* R(x - h) E^Q with Q as written: E^k E^(-A t^2) recombined */
        Expr* rx = g_best(g_collect(g_ev1("Expand", g_subst(S.R, S.t, tx)), x));
        Expr* rpart = g_times(rx, g_exp(g_cp(D.g[i].expo)));
        Expr* epart = g_f3("Times", g_cp(S.B), g_exp(g_cp(S.k)),
                           g_times(g_cp(S.G), g_kern(&S, tx)));
        total = g_plus(total, g_plus(rpart, epart));
        expr_free(tx);
        g_square_free(&S);
    }
    Expr* r = g_ev(g_times(g_cp(D.C), total));
    g_decomp_free(&D);
    return r;
}

/* ---- definite ------------------------------------------------------------ */

/* Reduce `pred` (consumed) under the assumptions: 1 proved, -1 refuted,
 * 0 undecided (the reduced predicate in *rest, owned). */
static int g_decide(Expr* pred, Expr* assumptions, Expr** rest) {
    *rest = NULL;
    Expr* v = assumptions ? g_ev2("Simplify", pred, g_cp(assumptions)) : g_ev1("Simplify", pred);
    if (g_is_true(v)) { expr_free(v); return 1; }
    if (g_is_sym(v, "False")) { expr_free(v); return -1; }
    *rest = v;
    return 0;
}

/* The bracket R(t) E^(-A t^2) + B G kern(s t) at endpoint e (inf: +-1/0). */
static void g_endpoint(const GSquare* S, const Expr* e, int inf, Expr** rpart, Expr** kpart) {
    if (inf) { *rpart = g_int(0); *kpart = g_int(inf); return; }
    Expr* te = g_ev(g_plus(g_cp(e), g_neg(g_cp(S->h))));
    *rpart = g_times(g_best(g_subst(S->R, S->t, te)),
                     g_exp(g_neg(g_times(g_cp(S->A), g_f2("Power", g_cp(te), g_int(2))))));
    *kpart = g_kern(S, te);
    expr_free(te);
}

/* E^(u) with u = r + I q (q the coefficients of the explicit imaginary
 * numbers in u) as E^r (Cos[q] + I Sin[q]), everywhere in e: an identity for
 * every value of the symbols, which lets the conjugate exponentials that
 * TrigToExp made cancel structurally after Expand. */
static Expr* g_split_imag_exp(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return g_cp(e);
    size_t n = e->data.function.arg_count;
    Expr** a = malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = g_split_imag_exp(e->data.function.args[i]);
    Expr* r = expr_new_function(g_cp(e->data.function.head), a, n);
    free(a);
    if (!(g_head(r, "Power") && n == 2 && g_is_sym(r->data.function.args[0], "E"))) return r;
    Expr* ux = g_ev1("Expand", g_cp(r->data.function.args[1]));
    expr_free(r->data.function.args[1]);
    r->data.function.args[1] = ux;
    expr_invalidate_hash(r);
    const Expr* u = ux;
    size_t nt = g_head(u, "Plus") ? u->data.function.arg_count : 1;
    Expr* const* ts = g_head(u, "Plus") ? u->data.function.args : (Expr* const*)&u;
    Expr* re = g_int(0);
    Expr* im = g_int(0);
    bool any = false;
    for (size_t i = 0; i < nt; i++) {
        const Expr* t = ts[i];
        const Expr* c = NULL;
        Expr* rest = NULL;
        if (g_head(t, "Complex")) { c = t; rest = g_int(1); }
        else if (g_head(t, "Times") && t->data.function.arg_count >= 2 &&
                 g_head(t->data.function.args[0], "Complex")) {
            c = t->data.function.args[0];
            size_t m = t->data.function.arg_count - 1;
            Expr** ra = malloc(m * sizeof(Expr*));
            for (size_t j = 0; j < m; j++) ra[j] = g_cp(t->data.function.args[j + 1]);
            rest = expr_new_function(g_sym("Times"), ra, m);
            free(ra);
        }
        if (c && c->data.function.arg_count == 2) {
            any = true;
            re = g_plus(re, g_times(g_cp(c->data.function.args[0]), g_cp(rest)));
            im = g_plus(im, g_times(g_cp(c->data.function.args[1]), rest));
        } else {
            if (rest) expr_free(rest);
            re = g_plus(re, g_cp(t));
        }
    }
    if (!any) { expr_free(re); expr_free(im); return r; }
    expr_free(r);
    im = g_ev(im);
    return g_ev(g_times(g_exp(re), g_plus(g_f1("Cos", g_cp(im)),
                                          g_times(g_sym("I"), g_f1("Sin", im)))));
}

Expr* integrate_gaussian_definite_try(Expr* f, Expr* x, Expr* a, Expr* b,
                                      Expr* assumptions) {
    if (!x || x->type != EXPR_SYMBOL || g_dep(a, x) || g_dep(b, x)) return NULL;
    int ia = g_inf_sign(a), ib = g_inf_sign(b);
    if (ia == ib && ia != 0) return NULL;
    GDecomp D;
    if (!g_decompose(f, x, &D)) return NULL;
    bool infinite = ia != 0 || ib != 0;
    Expr* conds[G_MAX_GROUPS];
    size_t ncond = 0;
    /* brackets merged per factor E^k: the two halves of a Cosh share k */
    Expr* ks[G_MAX_GROUPS];
    Expr* brs[G_MAX_GROUPS];
    int nbr[G_MAX_GROUPS];
    size_t nk = 0;
    bool ok = true, diverges = false;
    for (size_t i = 0; i < D.n && ok; i++) {
        GSquare S;
        if (!g_square(&D.g[i], x, !infinite, &S)) { ok = false; break; }
        if (infinite) {
            Expr* rest = NULL;
            int v = g_decide(g_f2("Greater", g_f1("Re", g_cp(S.A)), g_int(0)), assumptions, &rest);
            if (v < 0) {
                Expr* r2 = NULL;
                int neg = g_decide(g_f2("Less", g_f1("Re", g_cp(S.A)), g_int(0)), assumptions, &r2);
                if (r2) expr_free(r2);
                if (neg > 0 && D.n == 1) diverges = true;
                ok = false;
            } else if (v == 0) {
                conds[ncond++] = rest;
            }
        }
        if (ok) {
            Expr *rhi, *khi, *rlo, *klo;
            g_endpoint(&S, b, ib, &rhi, &khi);
            g_endpoint(&S, a, ia, &rlo, &klo);
            Expr* br = g_plus(g_plus(rhi, g_neg(rlo)),
                              g_f3("Times", g_cp(S.B), g_cp(S.G), g_plus(khi, g_neg(klo))));
            size_t j = 0;
            while (j < nk && !expr_eq(ks[j], S.k)) j++;
            if (j == nk) { ks[nk] = g_cp(S.k); brs[nk] = br; nbr[nk] = 1; nk++; }
            else { brs[j] = g_plus(brs[j], br); nbr[j]++; }
        }
        g_square_free(&S);
    }
    if (!ok) {
        for (size_t j = 0; j < nk; j++) { expr_free(ks[j]); expr_free(brs[j]); }
        for (size_t i = 0; i < ncond; i++) expr_free(conds[i]);
        g_decomp_free(&D);
        if (diverges) integrate_conv_report_divergence(f, x, a, b, assumptions);
        return NULL;
    }
    Expr* total = g_int(0);
    for (size_t j = 0; j < nk; j++) {
        Expr* br = g_ev(brs[j]);
        if (nbr[j] > 1) {   /* several groups: let their Erf terms meet */
            Expr* ex = g_best(g_ev1("Expand", g_cp(br)));
            if (g_leaves(ex) < g_leaves(br)) { expr_free(br); br = ex; } else expr_free(ex);
        }
        total = g_plus(total, g_times(g_exp(ks[j]), br));
    }
    Expr* r = g_ev(g_times(g_cp(D.C), total));
    g_decomp_free(&D);
    /* a real integrand made complex only by TrigToExp: E^(r + I q) as
     * E^r (Cos[q] + I Sin[q]), expanded, so the conjugate halves cancel */
    if (r && r->type == EXPR_FUNCTION) {
        Expr* fi = g_ev2("FreeQ", g_cp(f), g_sym("Complex"));
        Expr* ri = g_ev2("FreeQ", g_cp(r), g_sym("Complex"));
        if (g_is_true(fi) && !g_is_true(ri)) {
            Expr* c = g_ev1("Expand", g_split_imag_exp(r));
            c = assumptions ? g_ev2("Simplify", c, g_cp(assumptions)) : g_ev1("Simplify", c);
            Expr* ci = c ? g_ev2("FreeQ", g_cp(c), g_sym("Complex")) : NULL;
            if (g_is_true(ci)) { expr_free(r); r = c; c = NULL; }
            if (c) expr_free(c);
            if (ci) expr_free(ci);
        }
        expr_free(fi); expr_free(ri);
    }
    if (ncond > 0) {
        Expr* cnd = ncond == 1 ? conds[0] : g_ev(expr_new_function(g_sym("And"), conds, ncond));
        r = integrate_conv_wrap(r, cnd);
    }
    return r;
}
