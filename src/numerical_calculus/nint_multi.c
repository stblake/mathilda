/*
 * nint_multi.c -- NIntegrate: multidimensional integration: Monte Carlo, cubature, nested rules, multivariate Levin.
 *
 * Part of the NIntegrate implementation (see nint.c and nint_internal.h).
 */

#include "nint_internal.h"

/* ------------------------------------------------------------------ *
 *  Monte-Carlo cubature (high dimension / region integrands)          *
 * ------------------------------------------------------------------ */

/* Does the (held) integrand contain a region head (Boole / UnitStep)? */
bool ni_body_has_region(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL) {
        const char* h = e->data.function.head->data.symbol.name;
        if (h == SYM_Boole || h == SYM_UnitStep) return true;
    }
    if (ni_body_has_region(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (ni_body_has_region(e->data.function.args[i])) return true;
    return false;
}

/* Boole[c] -> Piecewise[{{1, c}}, 0], UnitStep[g1, ...] -> Piecewise[{{1,
 * g1 >= 0 && ...}}, 0]: the region integrand as a piecewise function the
 * deterministic rules integrate (audit NIntegrate#2, #3). */
Expr* ni_region_to_piecewise(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    size_t n = e->data.function.arg_count;
    Expr** a = malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = ni_region_to_piecewise(e->data.function.args[i]);
    const Expr* h = e->data.function.head;
    Expr* cond = NULL;
    if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Boole && n == 1) {
        cond = a[0];
    } else if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_UnitStep && n >= 1) {
        Expr** c = malloc(n * sizeof(Expr*));
        for (size_t i = 0; i < n; i++)
            c[i] = expr_new_function(expr_new_symbol(SYM_GreaterEqual),
                                     (Expr*[]){ a[i], expr_new_integer(0) }, 2);
        cond = (n == 1) ? c[0] : expr_new_function(expr_new_symbol(SYM_And), c, n);
        free(c);
    }
    if (cond) {
        free(a);
        Expr* pair = expr_new_function(expr_new_symbol(SYM_List),
                                       (Expr*[]){ expr_new_integer(1), cond }, 2);
        Expr* pl = expr_new_function(expr_new_symbol(SYM_List), &pair, 1);
        return expr_new_function(expr_new_symbol(SYM_Piecewise),
                                 (Expr*[]){ pl, expr_new_integer(0) }, 2);
    }
    Expr* out = expr_new_function(ni_region_to_piecewise(h), a, n);
    free(a);
    return out;
}

/* Push l == r (both consumed) onto the boundary list. */
static void ni_rb_push(Expr*** out, size_t* n, size_t* cap, Expr* l, Expr* r) {
    if (*n == *cap) { *cap = *cap ? 2 * *cap : 8; *out = realloc(*out, *cap * sizeof(Expr*)); }
    (*out)[(*n)++] = expr_new_function(expr_new_symbol(SYM_Equal), (Expr*[]){ l, r }, 2);
}

/* u == p/q (u borrowed). */
static void ni_rb_push_rat(Expr*** out, size_t* n, size_t* cap, const Expr* u, int64_t p, int64_t q) {
    Expr* c = (q == 1) ? expr_new_integer(p)
            : eval_and_free(expr_new_function(expr_new_symbol(SYM_Rational),
                                              (Expr*[]){ expr_new_integer(p), expr_new_integer(q) }, 2));
    ni_rb_push(out, n, cap, expr_copy((Expr*)u), c);
}

static bool ni_rb_is_list(const Expr* e) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List;
}

/* The boundaries of a piecewise integrand: the manifolds l == r across which
 * it jumps or has a kink, read off its heads.
 *   - the ordering relations l < r (<=, >, >=, same-operator chains,
 *     Inequality) of a condition -- the argument of Boole, the first argument
 *     of If, the odd arguments of Which, the conditions of Piecewise (in_cond:
 *     inside one of them);
 *   - UnitStep / HeavisideTheta at each argument = 0; Abs, Sign and Ramp at
 *     their argument = 0; UnitBox / HeavisidePi at u = -+1/2, UnitTriangle /
 *     HeavisideLambda at u = 0, -+1; Clip at its bounds; Max / Min (2 to 4
 *     arguments) where two arguments cross.
 * The lattice heads (Floor, Round, Mod, ...) jump on a family of level sets
 * and are collected separately (ni_region_lattice).  The 1-D rule reads the
 * same set off a single variable (ni_sing_collect, nint_preproc.c). */
void ni_region_boundaries(const Expr* e, bool in_cond, Expr*** out,
                                 size_t* n, size_t* cap) {
    if (!e || e->type != EXPR_FUNCTION) return;
    const Expr* h = e->data.function.head;
    const char* hn = h->type == EXPR_SYMBOL ? h->data.symbol.name : NULL;
    size_t m = e->data.function.arg_count;
    Expr** A = e->data.function.args;
    /* a relation, binary or a same-operator chain (1/4 <= r <= 1 parses to
     * LessEqual[1/4, r, 1]): one boundary per adjacent pair, as for an
     * Inequality below.  Missing the chain sent such a region to the generic
     * Monte-Carlo path (61 s instead of 17 ms). */
    if (in_cond && m >= 2 && (hn == SYM_Less || hn == SYM_LessEqual ||
                              hn == SYM_Greater || hn == SYM_GreaterEqual)) {
        for (size_t i = 0; i + 1 < m; i++)
            ni_rb_push(out, n, cap, expr_copy(A[i]), expr_copy(A[i + 1]));
        return;
    }
    if (in_cond && hn == SYM_Inequality && m >= 3 && m % 2 == 1) {
        for (size_t i = 0; i + 2 < m; i += 2)
            ni_rb_push(out, n, cap, expr_copy(A[i]), expr_copy(A[i + 2]));
        return;
    }
    if (hn == SYM_UnitStep || hn == SYM_HeavisideTheta
        || ((hn == SYM_Abs || hn == SYM_Sign || hn == SYM_Ramp) && m == 1)) {
        for (size_t i = 0; i < m; i++) ni_rb_push_rat(out, n, cap, A[i], 0, 1);
    } else if (hn == SYM_UnitBox || hn == SYM_HeavisidePi) {
        for (size_t i = 0; i < m; i++) {
            ni_rb_push_rat(out, n, cap, A[i], -1, 2);
            ni_rb_push_rat(out, n, cap, A[i], 1, 2);
        }
    } else if (hn == SYM_UnitTriangle || hn == SYM_HeavisideLambda) {
        for (size_t i = 0; i < m; i++) {
            ni_rb_push_rat(out, n, cap, A[i], -1, 1);
            ni_rb_push_rat(out, n, cap, A[i], 0, 1);
            ni_rb_push_rat(out, n, cap, A[i], 1, 1);
        }
    } else if (hn == SYM_Clip && m == 1) {
        ni_rb_push_rat(out, n, cap, A[0], -1, 1);
        ni_rb_push_rat(out, n, cap, A[0], 1, 1);
    } else if (hn == SYM_Clip && m >= 2 && ni_rb_is_list(A[1]) && A[1]->data.function.arg_count == 2) {
        ni_rb_push(out, n, cap, expr_copy(A[0]), expr_copy(A[1]->data.function.args[0]));
        ni_rb_push(out, n, cap, expr_copy(A[0]), expr_copy(A[1]->data.function.args[1]));
    } else if ((hn == SYM_Max || hn == SYM_Min) && m >= 2 && m <= 4) {
        bool lists = false;
        for (size_t i = 0; i < m; i++) lists = lists || ni_rb_is_list(A[i]);
        if (!lists)
            for (size_t i = 0; i < m; i++)
                for (size_t j = i + 1; j < m; j++)
                    ni_rb_push(out, n, cap, expr_copy(A[i]), expr_copy(A[j]));
    }
    /* the arguments: a condition is walked with in_cond set, the rest as
     * they are (a value of If / Piecewise may itself be piecewise) */
    for (size_t i = 0; i < m; i++) {
        bool c = in_cond;
        if (hn == SYM_Boole) c = true;
        else if (hn == SYM_If && i == 0) c = true;
        else if (hn == SYM_Which && i % 2 == 0) c = true;
        if (hn == SYM_Piecewise && i == 0 && ni_rb_is_list(A[0])) {
            for (size_t k = 0; k < A[0]->data.function.arg_count; k++) {
                const Expr* pr = A[0]->data.function.args[k];
                if (ni_rb_is_list(pr) && pr->data.function.arg_count == 2) {
                    ni_region_boundaries(pr->data.function.args[0], in_cond, out, n, cap);
                    ni_region_boundaries(pr->data.function.args[1], true, out, n, cap);
                } else {
                    ni_region_boundaries(pr, in_cond, out, n, cap);
                }
            }
            continue;
        }
        ni_region_boundaries(A[i], c, out, n, cap);
    }
}

/* The lattice heads of e: Floor, Ceiling, IntegerPart, FractionalPart[u]
 * (and u/c with a second argument c) jump where u crosses a multiple of c,
 * Round[u, c] at the odd multiples of c/2, Mod / Quotient[u, c, d] at
 * d + k c.  Each is recorded as u with its period and offset (exact
 * expressions; u borrowed from e). */
void ni_region_lattice(const Expr* e, NiLattice** out, size_t* n, size_t* cap) {
    if (!e || e->type != EXPR_FUNCTION) return;
    const Expr* h = e->data.function.head;
    const char* hn = h->type == EXPR_SYMBOL ? h->data.symbol.name : NULL;
    size_t m = e->data.function.arg_count;
    Expr** A = e->data.function.args;
    bool fl = (hn == SYM_Floor || hn == SYM_Ceiling || hn == SYM_IntegerPart
               || hn == SYM_FractionalPart || hn == SYM_Round) && m >= 1 && m <= 2;
    bool md = (hn == SYM_Mod || hn == SYM_Quotient) && m >= 2 && m <= 3;
    if (fl || md) {
        if (*n == *cap) { *cap = *cap ? 2 * *cap : 4; *out = realloc(*out, *cap * sizeof(NiLattice)); }
        NiLattice* L = &(*out)[(*n)++];
        L->u = A[0];
        L->period = (m >= 2) ? expr_copy(A[1]) : expr_new_integer(1);
        if (hn == SYM_Round)
            L->off = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                         (Expr*[]){ eval_and_free(expr_new_function(expr_new_symbol(SYM_Rational),
                                        (Expr*[]){ expr_new_integer(1), expr_new_integer(2) }, 2)),
                                    expr_copy(L->period) }, 2));
        else L->off = (md && m == 3) ? expr_copy(A[2]) : expr_new_integer(0);
    }
    for (size_t i = 0; i < m; i++) ni_region_lattice(A[i], out, n, cap);
}

/* Is the integrand piecewise in the integration variables: does one of its
 * boundaries (ni_region_boundaries) or lattice arguments mention one?  Such
 * an integrand jumps or kinks on a manifold, which no cubature resolves by
 * subdivision (the hypercube rule's error estimate is scaled for an analytic
 * integrand, and the manifold is not aligned with any subregion): it is
 * integrated by the nested rule with the manifold as breakpoints. */
bool ni_body_piecewise(const Expr* body, Expr** specs, size_t d) {
    Expr** eqs = NULL; size_t ne = 0, cap = 0;
    ni_region_boundaries(body, false, &eqs, &ne, &cap);
    NiLattice* lat = NULL; size_t nl = 0, lcap = 0;
    ni_region_lattice(body, &lat, &nl, &lcap);
    bool hit = false;
    for (size_t j = 0; j < d && !hit; j++) {
        const Expr* sp = specs[j];
        if (sp->type != EXPR_FUNCTION || sp->data.function.arg_count < 1
            || sp->data.function.args[0]->type != EXPR_SYMBOL) continue;
        const char* v = sp->data.function.args[0]->data.symbol.name;
        for (size_t i = 0; i < ne && !hit; i++) hit = ni_mentions(eqs[i], v);
        for (size_t i = 0; i < nl && !hit; i++) hit = ni_mentions(lat[i].u, v);
    }
    for (size_t i = 0; i < ne; i++) expr_free(eqs[i]);
    free(eqs);
    for (size_t i = 0; i < nl; i++) { expr_free(lat[i].period); expr_free(lat[i].off); }
    free(lat);
    return hit;
}

/* ------------------------------------------------------------------ *
 *  Projection of the jump manifolds onto the outer axis               *
 * ------------------------------------------------------------------ *
 *
 * The iterated rule integrates the outer variable x_0 over the function
 * F(x_0) = Int f dx_1 .. dx_{d-1}.  A piecewise f jumps or kinks across the
 * manifolds g = 0 of its boundaries (ni_region_boundaries); F is smooth
 * except where the cell structure of those manifolds over the inner box
 * changes -- where a manifold enters or leaves the inner range (g on a range
 * end), turns back (its discriminant in the eliminated variable), escapes to
 * infinity (its leading coefficient), or meets another (their resultant).
 * That is the projection of the cylindrical algebraic decomposition, applied
 * one variable at a time from the innermost out; what is left is a set of
 * equations in x_0 whose real roots are the outer breakpoints.  Without them
 * the outer adaptive rule only bisects towards each kink, and the
 * Genz-Malik cubature at WorkingPrecision does not see the manifold at all:
 * x^2 y (3 - x - y) If[x + y <= 2, 1, 0] on [0, 2] x [0, 1] gave
 * 0.533692 for 0.5325 at AccuracyGoal -> 3, with no message (issue #307);
 * F kinks at x = 1, where x + y = 2 leaves the top of the y range.
 *
 * A boundary that is not polynomial in the variable being eliminated
 * contributes its values on the range ends only (the exact turning points of
 * a transcendental curve are not a resultant); a degree past
 * NI_PJ_MAX_DEG contributes no discriminant or resultant.  A missing point
 * only costs the outer rule its bisection towards it -- the inner integrals
 * split at their own jumps whatever this finds. */
#define NI_PJ_MAX_EQS 48   /* equations kept per elimination step  */
#define NI_PJ_MAX_DEG 8    /* discriminants and resultants up to this degree */

typedef struct {
    Expr**      g;
    size_t      n, cap;
    Expr**      vars;      /* the integration variables (borrowed symbols) */
    size_t      d;
} NiPj;

/* Evaluate call (consumed) with every integration variable detached from any
 * binding of an enclosing computation. */
static Expr* ni_pj_ev(const NiPj* P, Expr* call) {
    int tok[NI_MAX_VARS];
    for (size_t j = 0; j < P->d; j++) tok[j] = mth_bind_push_name(P->vars[j]->data.symbol.name, 0);
    eval_clock_bump();
    Expr* r = eval_and_free(call);
    for (size_t j = P->d; j-- > 0;) mth_bind_pop(tok[j]);
    eval_clock_bump();
    return r;
}

static Expr* ni_pj_call(const char* h, Expr** a, size_t n) {
    return expr_new_function(expr_new_symbol(h), a, n);
}

static bool ni_pj_mentions_var(const NiPj* P, const Expr* e) {
    for (size_t j = 0; j < P->d; j++)
        if (ni_mentions(e, P->vars[j]->data.symbol.name)) return true;
    return false;
}

/* Is e a finite expression (no Infinity, ComplexInfinity, Indeterminate)? */
static bool ni_pj_finite(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL)
        return e->data.symbol.name != SYM_Infinity && e->data.symbol.name != SYM_ComplexInfinity
            && e->data.symbol.name != SYM_Indeterminate;
    if (e->type != EXPR_FUNCTION) return true;
    if (e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_DirectedInfinity) return false;
    if (!ni_pj_finite(e->data.function.head)) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!ni_pj_finite(e->data.function.args[i])) return false;
    return true;
}

/* Add the irreducible factors of the numerator and denominator of g (consumed)
 * that mention a variable, each once. */
static void ni_pj_add(NiPj* P, Expr* g) {
    if (!g) return;
    Expr* t = ni_pj_ev(P, ni_pj_call(SYM_Together, (Expr*[]){ g }, 1));
    if (!ni_pj_finite(t) || !ni_pj_mentions_var(P, t)) { expr_free(t); return; }
    for (int part = 0; part < 2; part++) {
        Expr* nd = ni_pj_ev(P, ni_pj_call(part ? SYM_Denominator : SYM_Numerator,
                                          (Expr*[]){ expr_copy(t) }, 1));
        Expr* fl = (nd && ni_pj_mentions_var(P, nd))
                 ? ni_pj_ev(P, ni_pj_call(SYM_FactorList, (Expr*[]){ expr_copy(nd) }, 1)) : NULL;
        bool listed = fl && ni_rb_is_list(fl);
        size_t nf = listed ? fl->data.function.arg_count : (nd && ni_pj_mentions_var(P, nd) ? 1 : 0);
        for (size_t i = 0; i < nf && P->n < NI_PJ_MAX_EQS; i++) {
            const Expr* f = nd;
            if (listed) {
                const Expr* pr = fl->data.function.args[i];
                if (!ni_rb_is_list(pr) || pr->data.function.arg_count != 2) continue;
                f = pr->data.function.args[0];
            }
            if (!ni_pj_mentions_var(P, f)) continue;
            bool dup = false;
            for (size_t k = 0; k < P->n && !dup; k++) dup = expr_eq(P->g[k], f);
            if (dup) continue;
            if (P->n == P->cap) {
                P->cap = P->cap ? 2 * P->cap : 16;
                P->g = realloc(P->g, P->cap * sizeof(Expr*));
            }
            P->g[P->n++] = expr_copy((Expr*)f);
        }
        expr_free(fl);
        expr_free(nd);
    }
    expr_free(t);
}

/* The polynomial degree of p in v, or -1 when p is not a polynomial in v. */
static int ni_pj_degree(NiPj* P, const Expr* p, const Expr* v) {
    Expr* q = ni_pj_ev(P, ni_pj_call(SYM_PolynomialQ, (Expr*[]){ expr_copy((Expr*)p),
                                                                 expr_copy((Expr*)v) }, 2));
    bool poly = q && q->type == EXPR_SYMBOL && q->data.symbol.name == SYM_True;
    expr_free(q);
    if (!poly) return -1;
    Expr* e = ni_pj_ev(P, ni_pj_call(SYM_Exponent, (Expr*[]){ expr_copy((Expr*)p),
                                                              expr_copy((Expr*)v) }, 2));
    int deg = (e && e->type == EXPR_INTEGER && e->data.integer >= 0 && e->data.integer < 1000)
            ? (int)e->data.integer : -1;
    expr_free(e);
    return deg;
}

static Expr* ni_pj_subst(const Expr* p, const Expr* v, const Expr* val) {
    Expr* rule = ni_pj_call(SYM_Rule, (Expr*[]){ expr_copy((Expr*)v), expr_copy((Expr*)val) }, 2);
    return ni_pj_call(SYM_ReplaceAll, (Expr*[]){ expr_copy((Expr*)p), rule }, 2);
}

/* The real roots in (a, b) of the projection onto x_0 of the jump manifolds
 * of a piecewise integrand over the iterated range specs[0..d-1] (outermost
 * first): exact, sorted, owned in roots[] with their doubles.  0 when there
 * is none, or nothing could be projected. */
int ni_piecewise_outer_points(const Expr* body, Expr** specs, size_t d, double a, double b,
                              Expr** roots, double* vals, int maxn) {
    if (d < 2 || d > NI_MAX_VARS) return 0;
    NiPj P = { NULL, 0, 0, NULL, d };
    Expr* vars[NI_MAX_VARS];
    for (size_t j = 0; j < d; j++) {
        const Expr* sp = specs[j];
        if (sp->type != EXPR_FUNCTION || sp->data.function.arg_count != 3
            || sp->data.function.args[0]->type != EXPR_SYMBOL) return 0;
        vars[j] = sp->data.function.args[0];
    }
    P.vars = vars;

    Expr** eqs = NULL; size_t ne = 0, ecap = 0;
    ni_region_boundaries(body, false, &eqs, &ne, &ecap);
    for (size_t i = 0; i < ne; i++) {
        /* Equal[l, r] -> l - r */
        Expr* l = eqs[i]->data.function.args[0];
        Expr* r = eqs[i]->data.function.args[1];
        ni_pj_add(&P, ni_pj_call(SYM_Plus, (Expr*[]){ expr_copy(l),
                      ni_pj_call(SYM_Times, (Expr*[]){ expr_new_integer(-1), expr_copy(r) }, 2) }, 2));
        expr_free(eqs[i]);
    }
    free(eqs);

    /* eliminate x_{d-1}, ..., x_1 */
    for (size_t j = d; j-- > 1 && P.n > 0;) {
        const Expr* v = vars[j];
        const Expr* lo = specs[j]->data.function.args[1];
        const Expr* hi = specs[j]->data.function.args[2];
        Expr** in = NULL; int* deg = NULL; size_t nin = 0;
        NiPj Q = { NULL, 0, 0, vars, d };
        in = malloc(P.n * sizeof(Expr*));
        deg = malloc(P.n * sizeof(int));
        for (size_t i = 0; i < P.n; i++) {
            if (ni_mentions(P.g[i], v->data.symbol.name)) {
                in[nin] = P.g[i];
                deg[nin++] = ni_pj_degree(&P, P.g[i], v);
            } else {
                Q.cap = Q.cap ? Q.cap : 16;
                if (!Q.g) Q.g = malloc(Q.cap * sizeof(Expr*));
                if (Q.n == Q.cap) { Q.cap *= 2; Q.g = realloc(Q.g, Q.cap * sizeof(Expr*)); }
                Q.g[Q.n++] = P.g[i];
            }
        }
        for (size_t i = 0; i < nin; i++) {
            /* where the manifold crosses an end of the inner range */
            ni_pj_add(&Q, ni_pj_subst(in[i], v, lo));
            ni_pj_add(&Q, ni_pj_subst(in[i], v, hi));
            if (deg[i] >= 1) {
                /* where a root escapes to infinity */
                ni_pj_add(&Q, ni_pj_call(SYM_Coefficient, (Expr*[]){ expr_copy(in[i]),
                              expr_copy((Expr*)v), expr_new_integer(deg[i]) }, 3));
            }
            if (deg[i] >= 2 && deg[i] <= NI_PJ_MAX_DEG) {
                /* where two roots meet (the manifold turns back) */
                ni_pj_add(&Q, ni_pj_call(SYM_Discriminant, (Expr*[]){ expr_copy(in[i]),
                              expr_copy((Expr*)v) }, 2));
            }
            for (size_t k = i + 1; k < nin; k++) {
                /* where two manifolds cross */
                if (deg[i] >= 1 && deg[k] >= 1 && deg[i] <= NI_PJ_MAX_DEG && deg[k] <= NI_PJ_MAX_DEG)
                    ni_pj_add(&Q, ni_pj_call(SYM_Resultant, (Expr*[]){ expr_copy(in[i]),
                                  expr_copy(in[k]), expr_copy((Expr*)v) }, 3));
            }
        }
        for (size_t i = 0; i < nin; i++) expr_free(in[i]);
        free(in);
        free(deg);
        free(P.g);
        P = Q;
    }

    int nr = 0;
    if (P.n > 0)
        nr = ni_poly_real_roots_in(P.g, (int)P.n, vars[0]->data.symbol.name, a, b,
                                   roots, vals, maxn);
    for (size_t i = 0; i < P.n; i++) expr_free(P.g[i]);
    free(P.g);
    return nr;
}

/* Box vertex cancellation guard (see ni_mc_vertex_guard). */
#define NI_VG_MAX_DIM   3
#define NI_VG_MAX_VERTS 8                /* 2^NI_VG_MAX_DIM */
#define NI_VG_ZONE_MIN  0x1p-17          /* smallest vertex zone (relative)      */
#define NI_VG_ZONE_MAX  0x1p-4           /* largest vertex zone (relative)       */
#define NI_VG_PROBE     0x1p-26          /* relative depth of the cancellation probe */
#define NI_VG_TRIGGER   0x1p-8           /* a sample this close probes the vertex */
#define NI_VG_BITS      128
/* vg_tau, the pointwise relative accuracy the zone is sized for, as a
 * multiple of the run's relative tolerance: the cubature's regions average a
 * sample's error over their volume, and at the default goal its 2^-17 zone
 * (rounding error ~4e-7 at the edge) is what this gives; the nested rule asks
 * every inner integral for the goal, so its samples need it pointwise. */
#define NI_VG_TAU_CUB   1e4
#define NI_VG_TAU_NEST  10.0

typedef struct {
    Expr* body;
    NiBind* binds;
    size_t d;
    NumericSpec spec;
    AutoCompiled* ac;   /* compiled body f(v_1..v_d); NULL = interpreter */
    AutoCompiled* ac_prec;  /* MPFR-compiled body (spec.mode MPFR), or NULL */
    /* Vertex cancellation guard of the machine box rules (ni_mc_vertex_guard):
     * the box (borrowed), and per vertex whether it is unprobed (0), found
     * clean (1) or cancelling (2), with the zone of a cancelling one (its
     * relative size), and vg_tau, the pointwise relative accuracy the zone is
     * sized for.  vg_on is false for every other caller. */
    bool          vg_on;
    const double* vg_a;
    const double* vg_b;
    double        vg_tau;
    signed char   vg_state[NI_VG_MAX_VERTS];
    double        vg_zone[NI_VG_MAX_VERTS];
    AutoCompiled* vg_ac;    /* body compiled at NI_VG_BITS, or NULL */
    bool          vg_ac_tried;
    /* Infinite axes mapped onto finite ones (ni_box_setup): per axis 0 (none),
     * NI_AX_HALF_UP ([c, oo) by c + t/(1-t)), NI_AX_HALF_DN ((-oo, c] by
     * c - t/(1-t)) or NI_AX_LINE (the line by t/(1-t^2)); NULL when no axis is
     * mapped.  The sample is multiplied by the Jacobian. */
    const signed char* map;
    const double*      base;
} NiMcCtx;

#define NI_AX_HALF_UP 1
#define NI_AX_HALF_DN 2
#define NI_AX_LINE    3

/* A fresh sampling context over `binds` (machine spec, nothing compiled). */
static void ni_mc_ctx_init(NiMcCtx* c, Expr* body, NiBind* binds, size_t d) {
    memset(c, 0, sizeof *c);
    c->body = body; c->binds = binds; c->d = d;
    c->spec = numeric_machine_spec();
}

/* Compile `body` as a function of the d bound variables (machine reals).  NULL
 * if uncompilable.  Caller frees with autocompiled_free. */
static AutoCompiled* ni_mc_compile(Expr* body, NiBind* binds, size_t d,
                                   const NiOpts* o) {
    /* Compiled -> False / EvaluationMonitor: interpreter samples only */
    if (o && o->cx && o->cx->no_compile) return NULL;
    if (d == 0) return NULL;
    const Expr** syms = calloc(d, sizeof(*syms));
    Expr** owned = calloc(d, sizeof(*owned));
    if (!syms || !owned) { free(syms); free(owned); return NULL; }
    for (size_t j = 0; j < d; j++) { owned[j] = expr_new_symbol(binds[j].name); syms[j] = owned[j]; }
    AutoCompiled* ac = autocompile_new(body, syms, d);
    for (size_t j = 0; j < d; j++) expr_free(owned[j]);
    free(syms); free(owned);
    return ac;
}

#ifdef USE_MPFR
/* MPFR-sampled cubature point: the abscissae are doubles (the rule's nodes),
 * but the integrand is evaluated at the working precision and only its VALUE is
 * rounded to a double.  That is what an integrand which cancels near a
 * singular vertex needs: 3 - Cos[x] - Cos[y] - Cos[z] at r = 1e-8 is 1.5e-16,
 * all rounding error in doubles and exact to the working precision here. */
static bool ni_mc_sample_mpfr_at(NiMcCtx* c, const double* x, size_t d,
                                 NumericSpec spec, AutoCompiled* prog,
                                 double _Complex* out);

static bool ni_mc_sample_mpfr(NiMcCtx* c, const double* x, size_t d,
                              double _Complex* out) {
    return ni_mc_sample_mpfr_at(c, x, d, c->spec, c->ac_prec, out);
}

static bool ni_mc_sample_mpfr_at(NiMcCtx* c, const double* x, size_t d,
                                 NumericSpec spec, AutoCompiled* prog,
                                 double _Complex* out) {
    Expr* xs[NI_MC_MAX_DIM];
    if (d > NI_MC_MAX_DIM) return false;
    mpfr_t t;
    mpfr_init2(t, (mpfr_prec_t)spec.bits);
    for (size_t j = 0; j < d; j++) {
        mpfr_set_d(t, x[j], MPFR_RNDN);
        xs[j] = expr_new_mpfr_copy(t);
    }
    mpfr_clear(t);
    Expr* num = NULL;
    if (prog) num = autocompiled_eval_mpfr(prog, (const Expr* const*)xs);
    if (!num) {
        for (size_t j = 0; j < d; j++) ni_bind_set(&c->binds[j], xs[j]);
        eval_clock_bump();
        Expr* raw = ni_sample_eval(c->body);
        num = raw ? numericalize(raw, spec) : NULL;
        expr_free(raw);
    }
    for (size_t j = 0; j < d; j++) expr_free(xs[j]);
    if (!num) return false;
    bool ok = ni_to_complex(num, out) && isfinite(creal(*out)) && isfinite(cimag(*out));
    expr_free(num);
    return ok;
}
#endif

static bool ni_mc_sample_double(NiMcCtx* c, const double* x, size_t d,
                                double _Complex* out);

#ifdef USE_MPFR
/* The sample at NI_VG_BITS (the guard's re-evaluation). */
static bool ni_mc_sample_guard(NiMcCtx* c, const double* x, size_t d,
                               double _Complex* out) {
    NumericSpec sp; sp.mode = NUMERIC_MODE_MPFR; sp.bits = NI_VG_BITS;
    if (!c->vg_ac_tried) {
        c->vg_ac_tried = true;
        const Expr* syms[NI_VG_MAX_DIM] = { NULL, NULL, NULL };
        Expr* owned[NI_VG_MAX_DIM] = { NULL, NULL, NULL };
        if (d > NI_VG_MAX_DIM) return false;
        for (size_t j = 0; j < d; j++) {
            owned[j] = expr_new_symbol(c->binds[j].name); syms[j] = owned[j];
        }
        c->vg_ac = autocompile_new_prec(c->body, syms, d, NI_VG_BITS);
        for (size_t j = 0; j < d; j++) expr_free(owned[j]);
    }
    return ni_mc_sample_mpfr_at(c, x, d, sp, c->vg_ac, out);
}

/* Relative discrepancy of the double sample at p against the NI_VG_BITS one
 * (infinite when the double sample fails); false when the MPFR one fails. */
static bool ni_vg_discrepancy(NiMcCtx* c, const double* p, size_t d, double* rel) {
    double _Complex fd = 0.0, fm = 0.0;
    bool okd = ni_mc_sample_double(c, p, d, &fd);
    if (!ni_mc_sample_guard(c, p, d, &fm)) return false;
    double m = cabs(fm);
    *rel = !okd ? INFINITY : (m > 0.0 ? cabs(fd - fm) / m : (cabs(fd) > 0.0 ? INFINITY : 0.0));
    return true;
}

/* The point of the box at relative depth t from vertex v, along the
 * direction `dir` (each coordinate's share of t). */
static void ni_vg_point(const NiMcCtx* c, int v, size_t d, double t,
                        const double* dir, double* p) {
    for (size_t j = 0; j < d; j++) {
        double span = c->vg_b[j] - c->vg_a[j];
        p[j] = ((v >> j) & 1) ? c->vg_b[j] - t * dir[j] * span
                              : c->vg_a[j] + t * dir[j] * span;
    }
}

/* Box vertex cancellation guard.  An integrable singularity at a vertex of
 * the box is where an integrand formula cancels: the lattice Green's function
 * (1 - c)/((1 - c)^2 + s^2), c = (Cos[k1] + Cos[k2])/2, has 1 - c ~ k^2/4
 * against an absolute rounding error of 1e-16, so within 1e-8 of the corner
 * it is exactly 0 in doubles instead of ~4/k^2, and the integral the rules
 * converge to is 1e-8 off (8 digits whatever the goal).  A sample within the
 * vertex's zone in every coordinate is re-evaluated at NI_VG_BITS when that
 * vertex cancels.  Whether it does is probed once per vertex, at depth
 * NI_VG_PROBE on the diagonal, by comparing the double sample with the MPFR
 * one; a vertex where they agree is never checked again, so a smooth corner
 * costs two samples.
 *
 * The zone of a cancelling vertex is sized to the accuracy asked for
 * (vg_tau): the double sample's relative error grows toward the vertex
 * (as 1e-16/k^2 here), and the zone is where it exceeds vg_tau, found by
 * probing outward-in at depths 2^-4 .. 2^-17 (two directions each, for a
 * rounding error that happens to be small at one point), and never smaller
 * than NI_VG_ZONE_MIN.  A 12-digit nested rule needs it: its inner integrals
 * at outer nodes near the vertex are asked for 12 digits each, and rounding
 * noise of 1e-9 just outside a 2^-17 zone cost the 3-D Watson integral its
 * convergence and the 2-D Green's function its 13th digit.
 * Returns true when it produced *out. */
static bool ni_mc_vertex_guard(NiMcCtx* c, const double* x, size_t d,
                               double _Complex* out, bool* ok) {
    int v = 0;
    double dist = 0.0;      /* relative distance to vertex v (max over coordinates) */
    for (size_t j = 0; j < d; j++) {
        double span = c->vg_b[j] - c->vg_a[j];
        if (!(span > 0.0)) return false;
        double lo = (x[j] - c->vg_a[j]) / span, hi = (c->vg_b[j] - x[j]) / span;
        double r = lo;
        if (hi < lo) { v |= 1 << j; r = hi; }
        if (!(r < NI_VG_ZONE_MAX)) return false;
        if (r > dist) dist = r;
    }
    if (c->vg_state[v] == 0) {
        /* probe once the samples come close: a vertex the rule never
         * approaches costs nothing (not even the MPFR compilation) */
        if (!(dist < NI_VG_TRIGGER)) return false;
        const double diag[NI_VG_MAX_DIM] = { 1.0, 1.0, 1.0 };
        const double skew[NI_VG_MAX_DIM] = { 1.0, 0.71, 0.53 };
        double p[NI_VG_MAX_DIM], rel = 0.0;
        ni_vg_point(c, v, d, NI_VG_PROBE, diag, p);
        c->vg_state[v] = (ni_vg_discrepancy(c, p, d, &rel) && rel > 1e-8) ? 2 : 1;
        c->vg_zone[v] = NI_VG_ZONE_MIN;
        if (c->vg_state[v] == 2) {
            for (double t = NI_VG_ZONE_MAX * 0.5; t > NI_VG_ZONE_MIN; t *= 0.5) {
                double r1 = 0.0, r2 = 0.0;
                ni_vg_point(c, v, d, t, diag, p);
                bool o1 = ni_vg_discrepancy(c, p, d, &r1);
                ni_vg_point(c, v, d, t, skew, p);
                bool o2 = ni_vg_discrepancy(c, p, d, &r2);
                if ((o1 && r1 > c->vg_tau) || (o2 && r2 > c->vg_tau)) {
                    c->vg_zone[v] = fmin(2.0 * t, NI_VG_ZONE_MAX);
                    break;
                }
            }
        }
    }
    if (c->vg_state[v] != 2 || !(dist < c->vg_zone[v])) return false;
    *ok = ni_mc_sample_guard(c, x, d, out);
    return true;
}
#endif

static bool ni_mc_sample_unmapped(NiMcCtx* c, const double* x, size_t d, double _Complex* out) {
#ifdef USE_MPFR
    if (c->spec.mode == NUMERIC_MODE_MPFR) return ni_mc_sample_mpfr(c, x, d, out);
    if (c->vg_on && d <= NI_VG_MAX_DIM) {
        bool ok = false;
        if (ni_mc_vertex_guard(c, x, d, out, &ok)) return ok;
    }
#endif
    return ni_mc_sample_double(c, x, d, out);
}

static bool ni_mc_sample(void* vctx, const double* t, size_t d, double _Complex* out) {
    NiMcCtx* c = (NiMcCtx*)vctx;
    if (!c->map) return ni_mc_sample_unmapped(c, t, d, out);
    if (d == 0 || d > NI_MC_MAX_DIM) return false;
    double x[NI_MC_MAX_DIM], J = 1.0, far = 0.0;
    for (size_t j = 0; j < d; j++) {
        double tj = t[j];
        switch (c->map[j]) {
        case NI_AX_HALF_UP: { double s = 1.0 - tj; x[j] = c->base[j] + tj / s; J /= s * s; break; }
        case NI_AX_HALF_DN: { double s = 1.0 - tj; x[j] = c->base[j] - tj / s; J /= s * s; break; }
        case NI_AX_LINE: {
            double s = 1.0 - tj * tj;
            x[j] = tj / s; J *= (1.0 + tj * tj) / (s * s);
            break;
        }
        default: x[j] = tj; break;
        }
        if (c->map[j]) far = fmax(far, fabs(x[j]));
    }
    if (!isfinite(J) || !(far < INFINITY)) { *out = 0.0; return true; }
    if (!ni_mc_sample_unmapped(c, x, d, out)) {
        /* a sample that overflowed far out on a mapped axis: decayed */
        if (far > 1e100) { *out = 0.0; return true; }
        return false;
    }
    *out *= J;
    if (!isfinite(creal(*out)) || !isfinite(cimag(*out))) {
        if (far > 1e100) { *out = 0.0; return true; }
        return false;
    }
    return true;
}

static bool ni_mc_sample_double(NiMcCtx* c, const double* x, size_t d,
                                double _Complex* out) {
    /* Compiled fast path: evaluate over the d machine abscissae directly.  A
     * non-finite / non-real compiled result (e.g. the interpreter would return a
     * complex value here) falls through to the interpreter for this point. */
    if (c->ac) {
        double _Complex z;
        if (autocompiled_eval_complex(c->ac, x, &z)
            && isfinite(creal(z)) && isfinite(cimag(z))) {
            *out = z;
            return true;
        }
    }
    for (size_t j = 0; j < d; j++) {
        Expr* xe = expr_new_real(x[j]);
        ni_bind_set(&c->binds[j], xe);
        expr_free(xe);
    }
    eval_clock_bump();
    Expr* raw = ni_sample_eval(c->body);
    if (!raw) return false;
    Expr* num = numericalize(raw, c->spec);
    expr_free(raw);
    if (!num) return false;
    bool ok = ni_to_complex(num, out);
    expr_free(num);
    return ok;
}

/* The box of `specs` (each {v, lo, hi} with constant bounds): per axis the
 * finite range [a, b] of the rule's coordinate, and for an infinite range the
 * map onto it (NI_AX_*, with its finite end in base; the rule's range is then
 * [0, 1] or [-1, 1], reversed when the range is).  False when a bound is not a
 * constant real (a dependent, complex or symbolic one).  *any_map says whether
 * an axis was mapped. */
static bool ni_box_setup(Expr** specs, size_t d, double* a, double* b,
                         signed char* map, double* base, bool* any_map) {
    *any_map = false;
    for (size_t j = 0; j < d; j++) {
        Expr* s = specs[j];
        if (s->type != EXPR_FUNCTION || s->data.function.arg_count != 3
            || s->data.function.args[0]->type != EXPR_SYMBOL) return false;
        NiBound lo, hi;
        Expr* el = ni_num_endpoint(s->data.function.args[1]);
        Expr* eh = ni_num_endpoint(s->data.function.args[2]);
        ni_classify(el, &lo);
        ni_classify(eh, &hi);
        expr_free(el); expr_free(eh);
        map[j] = 0; base[j] = 0.0;
        bool lf = lo.kind == NI_B_FIN, hf = hi.kind == NI_B_FIN;
        bool lp = lo.kind == NI_B_PINF, ln = lo.kind == NI_B_NINF;
        bool hp = hi.kind == NI_B_PINF, hn = hi.kind == NI_B_NINF;
        if (lf && hf) { a[j] = creal(lo.z); b[j] = creal(hi.z); continue; }
        *any_map = true;
        if (lf && hp)      { map[j] = NI_AX_HALF_UP; base[j] = creal(lo.z); a[j] = 0.0; b[j] = 1.0; }
        else if (lp && hf) { map[j] = NI_AX_HALF_UP; base[j] = creal(hi.z); a[j] = 1.0; b[j] = 0.0; }
        else if (ln && hf) { map[j] = NI_AX_HALF_DN; base[j] = creal(hi.z); a[j] = 0.0; b[j] = 1.0; }
        else if (lf && hn) { map[j] = NI_AX_HALF_DN; base[j] = creal(lo.z); a[j] = 1.0; b[j] = 0.0; }
        else if (ln && hp) { map[j] = NI_AX_LINE; a[j] = -1.0; b[j] = 1.0; }
        else if (lp && hn) { map[j] = NI_AX_LINE; a[j] = 1.0; b[j] = -1.0; }
        else return false;
    }
    return true;
}

/* Seed of the randomised rules: fixed, so a result is reproducible. */
#define NI_RQMC_SEED UINT64_C(0x4E496E7465677261)

/* The Monte-Carlo family over the constant box of `specs` (infinite ranges
 * mapped onto finite ones): "MonteCarlo" (pseudo-random), "QuasiMonteCarlo"
 * (randomised Sobol' points, whose replicas give an honest error estimate),
 * "AdaptiveMonteCarlo" / "AdaptiveQuasiMonteCarlo" (globally adaptive
 * bisection by variance), "MultiPeriodic" (randomly shifted Korobov lattices,
 * for an integrand periodic on the box).  The Monte-Carlo rules default to a
 * 2-digit goal (their own resolution at the default budget); MultiPeriodic,
 * which converges like a quadrature on a smooth periodic integrand, takes the
 * usual goal.  A missed goal warns (maxp) with the error estimate.  The rules
 * sample in machine precision: under WorkingPrecision they say so (precw) and
 * return the machine result. */
Expr* ni_run_mc(Expr* body, Expr** specs, size_t d, const NiOpts* o, NiMethod method) {
    if (d == 0 || d > NI_MC_MAX_DIM) return NULL;
    double a[NI_MC_MAX_DIM], b[NI_MC_MAX_DIM], base[NI_MC_MAX_DIM];
    signed char map[NI_MC_MAX_DIM];
    bool any_map;
    if (!ni_box_setup(specs, d, a, b, map, base, &any_map)) {
        ni_warn("mc", "Monte-Carlo requires constant real bounds");
        return NULL;
    }
    NiBind binds[NI_MC_MAX_DIM];
    for (size_t j = 0; j < d; j++)
        ni_bind_snapshot(&binds[j], specs[j]->data.function.args[0]->data.symbol.name);
    NiMcCtx ctx;
    ni_mc_ctx_init(&ctx, body, binds, d);
    ctx.vg_ac_tried = o->cx->no_compile;   /* Compiled -> False / EvaluationMonitor */
    ctx.ac = ni_mc_compile(body, binds, d, o);
    if (any_map) { ctx.map = map; ctx.base = base; }

    double reltol, abstol;
    if (method == NI_MULTIPERIODIC) {
        ni_machine_tols(o, &reltol, &abstol);
    } else {
        reltol = (o->prec_goal > 0.0) ? pow(10.0, -o->prec_goal) : NI_MC_DEFAULT_RELTOL;
        abstol = (o->acc_goal > 0.0) ? pow(10.0, -o->acc_goal) : 0.0;
    }
    long maxp = (o->max_points > 0) ? o->max_points : NI_MC_DEFAULT_POINTS;

    double _Complex val = 0.0; double abserr = INFINITY;
    bool conv = false, nonnum = false;
    if (method == NI_MC) {
        conv = mc_integrate_machine(ni_mc_sample, &ctx, a, b, d, false,
                                    abstol, reltol, maxp, &val, &abserr);
    } else {
        McResult R;
        if (method == NI_AMC || method == NI_AQMC)
            R = mc_adaptive_machine(ni_mc_sample, &ctx, a, b, d, method == NI_AQMC,
                                    NI_RQMC_SEED, abstol, reltol, maxp);
        else
            R = mc_rqmc_machine(ni_mc_sample, &ctx, a, b, d,
                                method == NI_MULTIPERIODIC ? MC_RQMC_LATTICE : MC_RQMC_SOBOL,
                                0, NI_RQMC_SEED, abstol, reltol, maxp);
        val = R.value; abserr = R.abserr; conv = R.converged; nonnum = R.nonnumeric;
    }

    for (size_t j = d; j-- > 0;) ni_bind_restore(&binds[j]);
    autocompiled_free(ctx.ac);

    if (nonnum || !isfinite(creal(val)) || !isfinite(cimag(val))) return NULL;
    const char* rule = method == NI_MULTIPERIODIC ? "lattice" : "Monte-Carlo";
    if (!conv)
        ni_warn("maxp", "the %s rule did not reach the accuracy goal within %ld points "
                "(error estimate %.3g)", rule, maxp, abserr);
    if (o->prec_mpfr)
        ni_warn("precw", "the %s rule samples in machine precision; the result has "
                "machine precision, not the WorkingPrecision (%.3g digits).",
                rule, ni_wp_digits(o));
    return ni_from_complex_d(val);
}

/* Randomised QMC as the fallback of a deterministic rule over a constant box
 * (a region integrand in many dimensions, or a box the cubature could not
 * finish): the run's own goal, and an honest error estimate.  *err gets it;
 * *conv whether the goal was met.  False when the integrand was not
 * numeric. */
static bool ni_rqmc_box(NiMcCtx* ctx, const double* a, const double* b, size_t d,
                        const NiOpts* o, long maxp, double _Complex* val, double* err,
                        bool* conv) {
    double reltol, abstol;
    ni_machine_tols(o, &reltol, &abstol);
    McResult R = mc_rqmc_machine(ni_mc_sample, ctx, a, b, d, MC_RQMC_SOBOL, 0,
                                 NI_RQMC_SEED, abstol, reltol, maxp);
    if (R.nonnumeric || !isfinite(creal(R.value)) || !isfinite(cimag(R.value))) return false;
    *val = R.value; *err = R.abserr; *conv = R.converged;
    return true;
}

/* ------------------------------------------------------------------ *
 *  Adaptive Genz-Malik cubature (low-to-moderate dimension)           *
 * ------------------------------------------------------------------ */

/* Largest PrecisionGoal (digits) the MPFR-sampled cubature accepts: its rule
 * weights and running sums are doubles, and ~13 digits survive the summation
 * of up to 10^6 samples with room to spare. */
#define NI_CUB_MPFR_MAX_GOAL 12.0
bool ni_cub_mpfr_goal_ok(const NiOpts* o) {
#ifdef USE_MPFR
    double rt = ni_mpfr_reltol(o);
    return rt >= pow(10.0, -NI_CUB_MPFR_MAX_GOAL);
#else
    (void)o;
    return false;
#endif
}

/* Iterated adaptive quadrature over a constant 2-D or 3-D box (machine
 * precision): the fallback of the cubature for an integrable point or edge
 * singularity that Genz-Malik bisection cannot resolve to the goal.  A
 * lattice Green's function (1 - c)/((1 - c)^2 + s^2), c = (Cos[k1] +
 * Cos[k2])/2, s = 2 e Sin[k1], is singular at k = 0 inside a parabolic cusp
 * |k1| < k2^2/(8 e); the cubature's regions shrink onto the corner and its
 * error falls only algebraically (x8 per doubling of the samples in 2-D, x4
 * in 3-D), so 12 digits would take millions of samples.  Integrated one axis
 * at a time, each inner integral is a peak at (or near) its endpoint and the
 * outer integrand is algebraically singular there (~ k1^-1/2): QUADPACK's
 * QAGS (gk_qags_machine) settles both with its epsilon extrapolation in tens
 * of QK21 panels, and its bisection stops at the extrapolated level instead
 * of going onto the singular point -- which keeps the vertex guard's MPFR
 * re-evaluations few.  This is what nested QUADPACK (scipy's dblquad /
 * tplquad) does.  Every level runs in C on the same compiled sampler, so the
 * cost is that of the samples alone (the iterated path of the evaluator
 * re-enters NIntegrate per outer node).
 *
 * Tolerances: every level is asked for NI_NEST_HEADROOM of the goal (the
 * outer QAGS estimate does not see the inner errors, and its truncation error
 * at the goal left the 2-D Green's function at the edge of 12 digits; the
 * extrapolation makes the extra digit cheap); an inner level is also given an
 * absolute floor, that goal times the integral's scale (the cubature's
 * estimate) over the outer ranges, so an inner integral that cancels to ~0
 * does not chase relative digits the total cannot see.  An inner integral
 * that misses the requested goal (not the headroom) counts against the
 * result by its excess error times the outer volume it stands for (an upper
 * bound on its weight): inner integrals at outer nodes deep in the singular
 * corner need not resolve to their own relative goal.  The result converged
 * when that total error meets the requested goal. */
#define NI_NEST_LIMIT 100      /* QAGS subintervals per 1-D integral */
#define NI_NEST_HEADROOM 0.1   /* the 1-D rules' goal, relative to the box's */
#define NI_NEST_ADAPT_SUBDIV 200  /* bisections of the plain rule behind a QAGS miss */
#define NI_NEST_MAX_DIM NI_VG_MAX_DIM

typedef struct NiNest NiNest;
typedef struct { NiNest* n; size_t axis; } NiNestLevel;
struct NiNest {
    NiMcCtx*    mc;
    size_t      d;
    double      x[NI_NEST_MAX_DIM];
    const double* a;
    const double* b;
    double      abstol[NI_NEST_MAX_DIM], reltol;
    double      miss;            /* largest inner error x outer range over the tolerance */
    double      miss_cap;        /* the box's tolerance: a larger miss ends the run */
    bool        aborted;
    NiNestLevel lev[NI_NEST_MAX_DIM];
};

/* The integrand of level `axis`: the sample itself at the last axis, else the
 * integral over the next axis at the current coordinates. */
static bool ni_nest_level(void* v, double t, double _Complex* out) {
    NiNestLevel* L = (NiNestLevel*)v;
    NiNest* n = L->n;
    if (n->aborted) return false;
    n->x[L->axis] = t;
    if (L->axis + 1 == n->d) return ni_mc_sample(n->mc, n->x, n->d, out);
    size_t j = L->axis + 1;
    GkResult R = gk_qags_machine(ni_nest_level, &n->lev[j], n->a[j], n->b[j],
                                 n->abstol[j], n->reltol, NI_NEST_LIMIT);
    if (R.status == GK_NONNUMERIC) return false;
    if (R.status != GK_OK) {
        /* QAGS reads bisections that change neither value nor error as
         * roundoff and stops (ier = 2) -- which is also what an interior peak
         * narrower than its nodes looks like (the ridge s = 0 leaving the
         * singular point into the box: a Lorentzian of width ~k1^2 at
         * k2 = -k1/2).  The plain adaptive rule keeps bisecting until it
         * finds it; it is asked only for an integral QAGS missed. */
        GkResult R2 = gk_integrate_machine(ni_nest_level, &n->lev[j], n->a[j], n->b[j],
                                           n->abstol[j], n->reltol, NI_NEST_ADAPT_SUBDIV,
                                           0, true);
        if (R2.status == GK_OK || (R2.status == GK_NOCONV && R2.abs_err < R.abs_err)) R = R2;
    }
    if (R.status != GK_OK) {
        /* how much this miss could move the total: its excess error spread
         * over the outer box (the product of the outer ranges) */
        double tol = fmax(n->abstol[j], n->reltol * cabs(R.value)) / NI_NEST_HEADROOM;
        double w = 1.0;
        for (size_t q = 0; q < j; q++) w *= n->b[q] - n->a[q];
        double m = (R.abs_err - tol) * w;
        if (m > n->miss) n->miss = m;
        /* a miss the goal cannot absorb: this rule cannot meet it, so stop
         * paying for it */
        if (n->miss > n->miss_cap) { n->aborted = true; return false; }
    }
    *out = R.value;
    return isfinite(creal(R.value)) && isfinite(cimag(R.value));
}

static CubStatus ni_nest_machine(NiMcCtx* mc, const double* a, const double* b,
                                 size_t d, double abstol, double reltol, double scale,
                                 double _Complex* val, double* abserr) {
    if (d < 2 || d > NI_NEST_MAX_DIM) return CUB_NONNUMERIC;
    NiNest n;
    n.mc = mc; n.d = d; n.a = a; n.b = b;
    /* the 1-D rules are asked for NI_NEST_HEADROOM of the goal (see above) */
    double rq = NI_NEST_HEADROOM * reltol, aq = NI_NEST_HEADROOM * abstol;
    n.reltol = rq;
    n.miss = 0.0;
    n.miss_cap = fmax(abstol, reltol * scale);
    n.aborted = false;
    /* the guard re-probes this box, its zones sized for the inner goals */
    mc->vg_a = a; mc->vg_b = b;
    mc->vg_tau = NI_VG_TAU_NEST * reltol;
    memset(mc->vg_state, 0, sizeof mc->vg_state);
    double outer = 1.0;
    for (size_t j = 0; j < d; j++) {
        n.x[j] = a[j];
        n.lev[j].n = &n; n.lev[j].axis = j;
        /* the absolute floor of level j: the goal over the ranges outside it */
        n.abstol[j] = (j == 0) ? aq : 0.1 * fmax(aq, rq * scale) / outer;
        outer *= b[j] - a[j];
    }
    NiNestLevel top = { &n, 0 };
    GkResult R = gk_qags_machine(ni_nest_level, &top, a[0], b[0], aq, rq,
                                 NI_NEST_LIMIT);
    if (n.aborted) { *val = R.value; *abserr = INFINITY; return CUB_NOCONV; }
    if (R.status == GK_NONNUMERIC) return CUB_NONNUMERIC;
    *val = R.value;
    double tol = fmax(abstol, reltol * cabs(R.value));
    *abserr = R.abs_err + (n.miss > 0.0 ? n.miss : 0.0);
    return (*abserr <= tol) ? CUB_OK : CUB_NOCONV;
}


/* One box of the singular retry: the cubature (with the vertex guard on this
 * box), then for d <= 3 the iterated rule when it does not converge.  With
 * `forecast` the cubature may stop early for the iterated rule; when that
 * does not converge either (a ridge leaving the singular point into the box,
 * which the inner integrals of the iterated rule cannot see, where the
 * cubature's regions follow it) the cubature is run again to its budget. */
static CubStatus ni_cub_box(NiMcCtx* ctx, const double* a, const double* b, size_t d,
                            double abstol, double reltol, long max_eval, bool forecast,
                            double _Complex* val, double* abserr) {
    ctx->vg_a = a; ctx->vg_b = b;
    ctx->vg_tau = NI_VG_TAU_CUB * reltol;
    memset(ctx->vg_state, 0, sizeof ctx->vg_state);
    bool cut = forecast && d <= NI_NEST_MAX_DIM;
    CubStatus st = cub_integrate_machine_hot(ni_mc_sample, ctx, a, b, d, abstol, reltol,
                                             reltol, max_eval, val, abserr, NULL, NULL, NULL,
                                             &cut);
    if (st == CUB_NOCONV && d <= NI_NEST_MAX_DIM) {
        double _Complex v2; double e2;
        CubStatus s2 = ni_nest_machine(ctx, a, b, d, abstol, reltol, cabs(*val), &v2, &e2);
        if (s2 == CUB_OK || (s2 == CUB_NOCONV && e2 < *abserr)) {
            st = s2; *val = v2; *abserr = e2;
        }
    }
    if (st == CUB_NOCONV && cut) {
        double _Complex v3; double e3;
        ctx->vg_a = a; ctx->vg_b = b;
        ctx->vg_tau = NI_VG_TAU_CUB * reltol;
        memset(ctx->vg_state, 0, sizeof ctx->vg_state);
        CubStatus s3 = cub_integrate_machine(ni_mc_sample, ctx, a, b, d, abstol, reltol,
                                             max_eval, &v3, &e3);
        if (s3 == CUB_OK || (s3 == CUB_NOCONV && e3 < *abserr)) {
            st = s3; *val = v3; *abserr = e3;
        }
    }
    return st;
}

/* A machine-precision box the cubature did not resolve.  The refinement piles
 * up at an integrable point singularity; when that point lies inside the box
 * (on the k1 = 0 face of [0, Pi] x [-Pi, Pi], where the lattice Green's
 * function of a walk biased across both axes is singular) the box is split
 * there, so that it is a VERTEX of every piece: the vertex guard then
 * re-evaluates its cancelling samples, and the iterated rule's inner and
 * outer integrals see it at an endpoint, where their bisection goes.  A point
 * already at a vertex of the box needs no split (the guard has it).  Each
 * piece is asked for the relative goal and for its share of the absolute one
 * (a small piece must not chase digits the total does not need); the result
 * replaces the first run's when it converged or has the smaller error. */
static void ni_cub_singular_retry(NiMcCtx* ctx, const double* a, const double* b,
                                  size_t d, double abstol, double reltol,
                                  long max_eval, bool forecast,
                                  const double* hot, const double* hot_w,
                                  CubStatus* st, double _Complex* val, double* abserr) {
    int axes[NI_VG_MAX_DIM]; int k = 0;
    double sp[NI_VG_MAX_DIM];
    if (hot)
        for (size_t j = 0; j < d; j++) {
            double span = b[j] - a[j];
            /* The pile-up sits NEXT to the singular point, not on it (along
             * the ridge s = 0 that leaves it, in the walk biased on both
             * axes: 1e-5 off the 0 of [-Pi, Pi]), so the point is snapped to
             * the coarsest dyadic point of the range (the ends and the middle
             * first) near it -- where a singularity of a symmetric range sits.
             * "Near" is 1e-4, four widths of the smallest region when that is
             * wider, and 2^-(L+8) for a point of level L: a run the forecast
             * stopped early has piled up farther from the point (2.4e-4 off
             * the k1 = 0 face, next to the regions frozen at its cancelling
             * samples), and a coarse dyadic point is the likelier site. */
            double t = (hot[j] - a[j]) / span;
            double near = hot_w ? fmax(1e-4, 4.0 * hot_w[j] / span) : 1e-4;
            sp[j] = hot[j];
            for (int L = 1; L <= 30; L++) {
                double m = floor(t * ldexp(1.0, L) + 0.5);
                if (fabs(t - ldexp(m, -L)) <= fmax(near, ldexp(1.0, -(L + 8)))) {
                    sp[j] = a[j] + span * ldexp(m, -L);
                    break;
                }
            }
            if (sp[j] - a[j] > 1e-9 * span && b[j] - sp[j] > 1e-9 * span) axes[k++] = (int)j;
        }
    hot = sp;
    if (k == 0) {
        /* the point is a vertex (or unknown): the iterated rule on the box */
        if (d <= NI_NEST_MAX_DIM) {
            double _Complex v2; double e2;
            CubStatus s2 = ni_nest_machine(ctx, a, b, d, abstol, reltol, cabs(*val), &v2, &e2);
            if (s2 == CUB_OK || (s2 == CUB_NOCONV && e2 < *abserr)) {
                *st = s2; *val = v2; *abserr = e2;
            }
        }
        return;
    }
    int npieces = 1 << k;
    double share = fmax(abstol, reltol * cabs(*val)) / (double)npieces;
    double _Complex sum = 0.0; double err = 0.0;
    bool all_ok = true;
    for (int m = 0; m < npieces; m++) {
        double pa[NI_VG_MAX_DIM], pb[NI_VG_MAX_DIM];
        for (size_t j = 0; j < d; j++) { pa[j] = a[j]; pb[j] = b[j]; }
        for (int q = 0; q < k; q++) {
            int j = axes[q];
            if ((m >> q) & 1) pa[j] = hot[j]; else pb[j] = hot[j];
        }
        double _Complex v; double e;
        CubStatus sp = ni_cub_box(ctx, pa, pb, d, fmax(abstol, share), reltol,
                                  max_eval, forecast, &v, &e);
        if (sp == CUB_NONNUMERIC) { ctx->vg_a = a; ctx->vg_b = b; return; }
        if (sp != CUB_OK) all_ok = false;
        sum += v; err += e;
    }
    ctx->vg_a = a; ctx->vg_b = b;
    if (all_ok || err < *abserr) {
        *st = all_ok ? CUB_OK : CUB_NOCONV;
        *val = sum; *abserr = err;
    }
}

/* Try adaptive cubature over the box defined by `specs` (each {v, vmin, vmax}
 * with constant finite real bounds).  Returns NULL — so the caller falls back
 * to iterated 1-D quadrature — when the box is not a constant finite real
 * rectangle (e.g. a variable-dependent or infinite bound) or the integrand is
 * non-numeric there.  A single adaptive process over the whole box avoids the
 * multiplicative cost of nested 1-D adaptive quadrature, and the rule never
 * samples the box corners, so a singularity on a corner is handled cleanly. */
Expr* ni_try_cubature(Expr* body, Expr** specs, size_t d, const NiOpts* o, int mode) {
    bool plain = (mode == NI_CUB_PLAIN);
    /* above NI_CUB_MAX_DIM only the randomised QMC fallback runs */
    bool cub_ok = d <= NI_CUB_MAX_DIM && mode != NI_CUB_RQMC;
    if (d < 2 || d > NI_MC_MAX_DIM || (!cub_ok && (o->prec_mpfr || plain || mode == NI_CUB_TRY)))
        return NULL;
    double* a = malloc(d * sizeof(double));
    double* b = malloc(d * sizeof(double));
    double* base = malloc(d * sizeof(double));
    signed char* map = malloc(d);
    NiBind* binds = malloc(d * sizeof(NiBind));
    bool any_map = false;
    if (!a || !b || !base || !map || !binds
        || !ni_box_setup(specs, d, a, b, map, base, &any_map)
        || (any_map && o->prec_mpfr)) {
        free(a); free(b); free(base); free(map); free(binds);
        return NULL;
    }

    for (size_t j = 0; j < d; j++)
        ni_bind_snapshot(&binds[j], specs[j]->data.function.args[0]->data.symbol.name);

    NiMcCtx ctx;
    ni_mc_ctx_init(&ctx, body, binds, d);
    ctx.vg_ac_tried = o->cx->no_compile;   /* Compiled -> False / EvaluationMonitor */
    if (any_map) { ctx.map = map; ctx.base = base; }
    /* the vertex guard: machine samples of an unmapped box only (an MPFR run
     * computes at the working precision already) */
    ctx.vg_on = !o->prec_mpfr && d <= NI_VG_MAX_DIM && !any_map && !plain;
    ctx.vg_a = a; ctx.vg_b = b;
    double reltol, abstol;
    ni_machine_tols(o, &reltol, &abstol);
    double reltol_deep = -1.0;          /* set below; < 0: as reltol */
#ifdef USE_MPFR
    if (o->prec_mpfr) {
        ctx.spec.mode = NUMERIC_MODE_MPFR;
        ctx.spec.bits = o->bits;
        const Expr** syms = malloc(d * sizeof(*syms));
        Expr** owned = malloc(d * sizeof(*owned));
        if (syms && owned && !o->cx->no_compile) {
            for (size_t j = 0; j < d; j++) {
                owned[j] = expr_new_symbol(binds[j].name); syms[j] = owned[j];
            }
            ctx.ac_prec = o->cx->no_compile ? NULL
                        : autocompile_new_prec(body, syms, d, o->bits);
            for (size_t j = 0; j < d; j++) expr_free(owned[j]);
        }
        free(syms); free(owned);
        reltol = ni_mpfr_reltol(o);
        abstol = 0.0;
    } else
#endif
    {
        ctx.ac = ni_mc_compile(body, binds, d, o);
        /* The Automatic goal, 10^-8, is the goal of the RESULT.  The 1-D rules
         * overshoot it by far (Gauss-Kronrod converges geometrically), and so
         * does the cubature on a smooth integrand, but at a singularity the
         * Genz-Malik estimate tracks the true error closely: asked for 10^-8
         * it delivered 10^-8 and no more, 7-8 digits of a lattice Green's
         * function where nested QUADPACK gives 10-13.  Two digits of headroom
         * once the refinement goes deep (reltol_deep, see cubature.h), and
         * for the singular retries, which only run there. */
        if (!(o->prec_goal > 0.0)) reltol_deep = reltol * 1e-2;
    }
    long max_eval = (o->max_points > 0) ? o->max_points : 0;

    double _Complex val = 0.0; double abserr = INFINITY;
    CubStatus st = CUB_NOCONV;
    double hot[NI_VG_MAX_DIM] = { 0.0, 0.0, 0.0 };
    double hot_w[NI_VG_MAX_DIM] = { 0.0, 0.0, 0.0 };
    bool hot_ok = false;
    bool mach = !o->prec_mpfr && o->max_points <= 0 && d <= NI_VG_MAX_DIM && !any_map && !plain;
    if (!(reltol_deep >= 0.0)) reltol_deep = reltol;
    ctx.vg_tau = NI_VG_TAU_CUB * reltol_deep;
    if (plain) {
        /* MultidimensionalRule: the cubature alone, to its budget */
        st = cub_integrate_machine(ni_mc_sample, &ctx, a, b, d, abstol, reltol, max_eval,
                                   &val, &abserr);
    } else if (cub_ok && d >= NI_CUB_RQMC_DIM) {
        /* six or more dimensions: the error estimate scaled by the decay of
         * the embedded rules' differences (cubature.h), asked for a digit
         * more (that estimate is a heuristic: the digit keeps an
         * underestimate of up to 10x off the result), with a larger budget
         * (each region costs 2^d + O(d^2) samples) */
        st = cub_integrate_machine_smooth(ni_mc_sample, &ctx, a, b, d,
                                          NI_CUB_SMOOTH_HEADROOM * abstol,
                                          NI_CUB_SMOOTH_HEADROOM * reltol,
                                          max_eval > 0 ? max_eval : NI_CUB_HIGHDIM_EVALS,
                                          &val, &abserr);
    } else if (cub_ok) {
        /* mach: the singular retry (face split, iterated rule) follows a run
         * that does not converge, so the cubature may stop early when it
         * cannot finish (cubature.h); when the retry does not converge
         * either, the whole unhurried path -- the cubature to its budget,
         * whose pile-up then locates the singular point closely, and the
         * retry -- runs after it, and the better of the two results is
         * kept. */
        bool cut = mach;
        st = cub_integrate_machine_hot(ni_mc_sample, &ctx, a, b, d,
                                       abstol, reltol, reltol_deep, max_eval,
                                       &val, &abserr, mach ? hot : NULL, hot_w, &hot_ok,
                                       &cut);
        if (st == CUB_NOCONV && mach)
            ni_cub_singular_retry(&ctx, a, b, d, abstol, reltol_deep, max_eval, true,
                                  hot_ok ? hot : NULL, hot_w, &st, &val, &abserr);
        if (st == CUB_NOCONV && cut) {
            double _Complex v2; double e2;
            ctx.vg_a = a; ctx.vg_b = b;
            ctx.vg_tau = NI_VG_TAU_CUB * reltol_deep;
            memset(ctx.vg_state, 0, sizeof ctx.vg_state);
            CubStatus s2 = cub_integrate_machine_hot(ni_mc_sample, &ctx, a, b, d,
                                                     abstol, reltol, reltol_deep, max_eval,
                                                     &v2, &e2, hot, hot_w, &hot_ok, NULL);
            if (s2 == CUB_NOCONV)
                ni_cub_singular_retry(&ctx, a, b, d, abstol, reltol_deep, max_eval, false,
                                      hot_ok ? hot : NULL, hot_w, &s2, &v2, &e2);
            if (s2 == CUB_NONNUMERIC) st = s2;
            else if (s2 == CUB_OK || e2 < abserr) { st = s2; val = v2; abserr = e2; }
        }
    }
    /* In NI_CUB_RQMC_DIM dimensions and more, a box the cubature did not
     * finish (its 2^d-point regions leave few bisections in the budget) or
     * cannot take (above NI_CUB_MAX_DIM) goes to randomised QMC, whose error
     * estimate is honest; the smaller of the two error estimates wins. */
    if (!plain && !o->prec_mpfr && st != CUB_NONNUMERIC && st != CUB_OK
        && (d >= NI_CUB_RQMC_DIM || mode == NI_CUB_RQMC)) {
        double _Complex v2; double e2; bool c2;
        long maxp = (o->max_points > 0) ? o->max_points : NI_MC_DEFAULT_POINTS;
        if (ni_rqmc_box(&ctx, a, b, d, o, maxp, &v2, &e2, &c2) && (e2 < abserr || !cub_ok)) {
            val = v2; abserr = e2; st = c2 ? CUB_OK : CUB_NOCONV;
        } else if (!cub_ok) {
            st = CUB_NONNUMERIC;
        }
    }

    for (size_t j = d; j-- > 0;) ni_bind_restore(&binds[j]);
    autocompiled_free(ctx.ac);
    autocompiled_free(ctx.ac_prec);
    autocompiled_free(ctx.vg_ac);
    free(a); free(b); free(base); free(map); free(binds);

    if (st == CUB_NONNUMERIC) return NULL;   /* fall back to iterated quadrature */
    /* under an explicit MaxPoints the cubature stops only at that budget */
    if (st == CUB_NOCONV && o->max_points > 0)
        ni_note_fail(o->cx, NI_FAIL_MAXP, o->max_points, NAN, NULL);
    if (!isfinite(creal(val)) || !isfinite(cimag(val))) return NULL;
    /* a trial run (an infinite box the nested rule may finish) declines */
    if (st == CUB_NOCONV && mode == NI_CUB_TRY) return NULL;
#ifdef USE_MPFR
    if (o->prec_mpfr) {
        /* The sums were accumulated in doubles, which holds the goal (at most
         * NI_CUB_MPFR_MAX_GOAL digits, see the caller); the result carries the
         * requested precision as every WorkingPrecision result does. */
        double rmag = cabs(val);
        if (st == CUB_NOCONV) ni_warn_goal(o, abserr, rmag);
        mpfr_t re, im;
        mpfr_init2(re, (mpfr_prec_t)o->target_bits);
        mpfr_init2(im, (mpfr_prec_t)o->target_bits);
        mpfr_set_d(re, creal(val), MPFR_RNDN);
        mpfr_set_d(im, cimag(val), MPFR_RNDN);
        Expr* out = ni_mpfr_build(re, im, o->target_bits);
        mpfr_clears(re, im, (mpfr_ptr)0);
        return out;
    }
#endif
    if (st == CUB_NOCONV) ni_warn_goal(o, abserr, cabs(val));
    return ni_from_complex_d(val);
}

/* ------------------------------------------------------------------ *
 *  Multivariate Levin (dimension reduction over a rectangular box)    *
 * ------------------------------------------------------------------ */

/* Levin's multivariate method reduces a d-dimensional oscillatory integral one
 * axis at a time.  Reducing the oscillatory axis x_k by collocation turns the
 * inner integral into its boundary term  ∫ f e^{ig} dx_k = [p e^{ig}], so the
 * remaining (d-1)-dimensional integral has the *same* phase restricted to the
 * faces and a new amplitude p — crucially evaluated by a single small linear
 * solve, NOT a nested adaptive quadrature.  This avoids the combinatorial blow
 * up of iterated quadrature when an axis oscillates rapidly (every outer sample
 * would otherwise spawn a full inner integral).
 *
 * This implementation covers the 2-D case: one axis is reduced by 1-D Levin and
 * the remaining axis is integrated by the ordinary 1-D machine cascade, each of
 * whose samples costs one inner Levin solve.  Higher dimensions fall through to
 * the iterated path. */

/* Bind `b`'s variable to a real value.  ni_bind_set copies its argument but does
 * NOT take ownership, so the value Expr must be freed by the caller. */
static void nd_bind_real(NiBind* b, double v) {
    Expr* e = expr_new_real(v);
    ni_bind_set(b, e);
    expr_free(e);
}

/* Outer-axis sampler: bind the outer variable to xo and return the inner
 * integral over the reduction axis, evaluated by 1-D Levin collocation. */
typedef struct {
    NiBind* outer_bind;
    double  a_red, b_red;
    NiCtx*  camp; NiCtx* cg; NiCtx* cgp;   /* reduction-axis amp / g / g' */
    LevinKernel kind;
    double  reltol;
    LevinPrep* prep;   /* non-NULL: factored-once fast path (g' const in outer) */
} NdLevinCtx;

static bool nd_levin_outer_sample(void* vctx, double xo, double _Complex* out) {
    NdLevinCtx* c = (NdLevinCtx*)vctx;
    nd_bind_real(c->outer_bind, xo);
    if (c->prep) {
        /* Fast path: the collocation matrix is fixed; one back-substitution. */
        if (!levin_prepared_solve(c->prep, ni_sample_machine, c->camp,
                                  ni_sample_machine, c->cg, c->kind, out))
            return false;
        return isfinite(creal(*out)) && isfinite(cimag(*out));
    }
    LevinResult r = levin_collocation_machine(
        c->a_red, c->b_red,
        ni_sample_machine, c->camp,
        ni_sample_machine, c->cgp,
        ni_sample_machine, c->cg,
        c->kind, c->reltol, NI_LEVIN_MAX_ORDER);
    if (!r.have || !r.conv) return false;
    if (!isfinite(creal(r.val)) || !isfinite(cimag(r.val))) return false;
    *out = r.val;
    return true;
}

/* True if the phase derivative g' (sampled at the reduction endpoints/midpoint)
 * is independent of the outer variable — the condition under which the
 * collocation matrix can be factored once and re-used across outer samples. */
static bool nd_gprime_const_in_outer(NiCtx* cgp, NiBind* ob,
                                     double a_red, double b_red,
                                     double a_out, double b_out) {
    double rs[3] = { a_red, 0.5 * (a_red + b_red), b_red };
    double os[2] = { a_out + 0.25 * (b_out - a_out),
                     a_out + 0.75 * (b_out - a_out) };
    double _Complex v0[3];
    nd_bind_real(ob, os[0]);
    for (int i = 0; i < 3; i++)
        if (!ni_sample_machine(cgp, rs[i], &v0[i])) return false;
    nd_bind_real(ob, os[1]);
    for (int i = 0; i < 3; i++) {
        double _Complex v1;
        if (!ni_sample_machine(cgp, rs[i], &v1)) return false;
        if (cabs(v1 - v0[i]) > 1e-9 * (1.0 + cabs(v0[i]))) return false;
    }
    return true;
}

/* Test whether axis `var_red` of `body` is a good reduction axis: a single
 * oscillatory factor in var_red whose phase and derivative stay finite over the
 * reduction interval for a few interior values of the outer variable, and whose
 * inner Levin solve converges at the box centre.  On success returns the owned
 * kernel pieces. */
static bool nd_axis_reducible(Expr* body, const char* var_red, const char* var_out,
                              double a_red, double b_red, double a_out, double b_out,
                              const NiOpts* o, LevinKernel* kind,
                              Expr** g_out, Expr** amp_out, Expr** gp_out) {
    LevinKernel k; Expr* g = NULL; Expr* amp = NULL;
    if (!levin_detect_kernel(body, var_red, &k, &g, &amp)) return false;
    Expr* gp = levin_phase_derivative(g, var_red);
    if (!gp) { expr_free(g); expr_free(amp); return false; }

    NiBind ob; ni_bind_snapshot(&ob, var_out);
    NiBind rb; ni_bind_snapshot(&rb, var_red);
    NiCtx cg, cgp; ni_ctx_init(&cg, g, &rb, numeric_machine_spec(), o->cx);
    ni_ctx_init(&cgp, gp, &rb, numeric_machine_spec(), o->cx);

    /* Phase regularity: g and g' finite at the reduction endpoints/midpoint for
     * a few interior outer abscissae. */
    bool ok = true;
    double phase = 0.0;     /* largest phase change seen along the axis */
    for (int io = 1; io <= 3 && ok; io++) {
        double xo = a_out + (b_out - a_out) * io / 4.0;
        nd_bind_real(&ob, xo);
        double rs[3] = { a_red, 0.5 * (a_red + b_red), b_red };
        double _Complex gs[3];
        for (int ir = 0; ir < 3 && ok; ir++) {
            double _Complex gpv;
            if (!ni_sample_machine(&cg, rs[ir], &gs[ir])
                || !ni_sample_machine(&cgp, rs[ir], &gpv)) ok = false;
        }
        if (ok) {
            phase = fmax(phase, cabs(gs[2] - gs[0]));
            phase = fmax(phase, cabs(gs[1] - gs[0]));
            phase = fmax(phase, cabs(gs[2] - gs[1]));
        }
    }
    /* Automatic reduces an axis only when it oscillates: a phase that turns
     * through a fraction of a period (Sin[x y] on the unit box) is smooth, and
     * a Levin solve per outer sample cost 1000x the cubature (2.6 s against
     * 3 ms). */
    if (ok && o->method == NI_AUTO && phase < NI_LEVIN_ND_MIN_PHASE) ok = false;
    /* Inner Levin must actually converge at the box centre. */
    if (ok) {
        NiCtx camp; ni_ctx_init(&camp, amp, &rb, numeric_machine_spec(), o->cx);
        nd_bind_real(&ob, 0.5 * (a_out + b_out));
        LevinResult r = levin_collocation_machine(
            a_red, b_red, ni_sample_machine, &camp, ni_sample_machine, &cgp,
            ni_sample_machine, &cg, k, o->prec_goal > 0 ? 0.0 : 1e-9, NI_LEVIN_MAX_ORDER);
        if (!r.have || !r.conv) ok = false;
    }
    ni_bind_restore(&rb);
    ni_bind_restore(&ob);

    if (!ok) { expr_free(g); expr_free(amp); expr_free(gp); return false; }
    *kind = k; *g_out = g; *amp_out = amp; *gp_out = gp;
    return true;
}

/* Two-dimensional Levin: reduce one axis by collocation, integrate the other by
 * the 1-D machine cascade.  Returns the result, or NULL to fall back. */
Expr* ni_try_levin_nd(Expr* body, Expr** specs, size_t nspecs,
                             const NiOpts* o) {
    if (nspecs != 2 || o->prec_mpfr || o->exclusions) return NULL;

    /* Both specs must be a constant finite real interval {v, a, b}. */
    const char* var[2]; double lo[2], hi[2];
    for (int s = 0; s < 2; s++) {
        Expr* sp = specs[s];
        if (sp->data.function.arg_count != 3) return NULL;
        var[s] = sp->data.function.args[0]->data.symbol.name;
        Expr* amin = ni_num_endpoint(sp->data.function.args[1]);
        Expr* amax = ni_num_endpoint(sp->data.function.args[2]);
        bool okb = amin && amax && ni_to_double_real(amin, &lo[s])
                && ni_to_double_real(amax, &hi[s]);
        expr_free(amin); expr_free(amax);
        if (!okb || !(hi[s] > lo[s])) return NULL;
    }

    /* Choose the reduction axis: try each, prefer the first that qualifies. */
    for (int rsel = 0; rsel < 2; rsel++) {
        int osel = 1 - rsel;
        LevinKernel kind; Expr* g = NULL; Expr* amp = NULL; Expr* gp = NULL;
        if (!nd_axis_reducible(body, var[rsel], var[osel],
                               lo[rsel], hi[rsel], lo[osel], hi[osel],
                               o, &kind, &g, &amp, &gp))
            continue;

        /* Drive the outer (osel) axis with the reduction sampler. */
        NiBind ob; ni_bind_snapshot(&ob, var[osel]);
        NiBind rb; ni_bind_snapshot(&rb, var[rsel]);
        NiCtx camp, cg, cgp;
        ni_ctx_init(&camp, amp, &rb, numeric_machine_spec(), o->cx);
        ni_ctx_init(&cg,   g,   &rb, numeric_machine_spec(), o->cx);
        ni_ctx_init(&cgp,  gp,  &rb, numeric_machine_spec(), o->cx);
        double in_reltol = (o->prec_goal > 0) ? 0.0 : 1e-9;
        NdLevinCtx nd = { &ob, lo[rsel], hi[rsel], &camp, &cg, &cgp, kind,
                          in_reltol, NULL };

        /* If g' does not depend on the outer variable, factor the collocation
         * matrix once: every outer sample is then a cheap back-substitution
         * rather than a full O(n^3) solve, which is what makes a rapidly
         * oscillatory outer axis (many samples) tractable. */
        if (nd_gprime_const_in_outer(&cgp, &ob, lo[rsel], hi[rsel],
                                     lo[osel], hi[osel])) {
            double xc = 0.5 * (lo[osel] + hi[osel]);
            nd_bind_real(&ob, xc);
            LevinResult ref = levin_collocation_machine(
                lo[rsel], hi[rsel], ni_sample_machine, &camp, ni_sample_machine,
                &cgp, ni_sample_machine, &cg, kind, in_reltol, NI_LEVIN_MAX_ORDER);
            for (int n = 8; n <= 64 && ref.have; n *= 2) {
                LevinPrep* P = levin_prepare_machine(lo[rsel], hi[rsel], n,
                                                     ni_sample_machine, &cgp);
                if (!P) continue;
                double _Complex tv;
                if (levin_prepared_solve(P, ni_sample_machine, &camp,
                                         ni_sample_machine, &cg, kind, &tv)
                    && cabs(tv - ref.val) <= 1e-8 * (1.0 + cabs(ref.val))) {
                    nd.prep = P; break;
                }
                levin_prepare_free(P);
            }
        }

        double reltol, abstol; ni_machine_tols(o, &reltol, &abstol);
        int max_subdiv; long max_eval; ni_gk_budget(o, &max_subdiv, &max_eval);
        /* Bound the outer evaluation count so a hard outer axis (an oscillatory
         * endpoint singularity such as Sin[1/x], whose zeros cluster without
         * bound) returns a best estimate in finite time rather than grinding.
         * The cached path is far cheaper per sample, so it gets a higher cap. */
        long cap = nd.prep ? NI_LEVIN_ND_EVALS_PREP : NI_LEVIN_ND_EVALS;
        if (max_eval <= 0 || max_eval > cap) max_eval = cap;
        double _Complex val = 0.0; double err = INFINITY; bool conv = false, have = false;

        GkResult R = gk_integrate_machine(nd_levin_outer_sample, &nd,
                                          lo[osel], hi[osel], abstol, reltol,
                                          max_subdiv, max_eval, true);
        if (R.status != GK_NONNUMERIC) {
            val = R.value; err = R.abs_err; have = true; conv = (R.status == GK_OK);
        }
        if (!conv) {
            double _Complex v2; double e2;
            if (denint_tanhsinh_machine(nd_levin_outer_sample, &nd, lo[osel],
                                        hi[osel], reltol, ni_de_levels(o), &v2, &e2)
                && isfinite(creal(v2)) && isfinite(cimag(v2))) {
                val = v2; err = e2; have = true; conv = true;
            }
        }
        /* No between-the-zeros fallback here: each of its panels would trigger
         * an inner Levin solve, and for an outer axis whose phase is singular at
         * an endpoint (e.g. Sin[1/x] at 0) the zeros cluster without bound — a
         * combinatorial blow-up.  GK/tanh-sinh are budget-bounded; if they do
         * not converge we report the best estimate with a warning rather than
         * grinding indefinitely. */

        ni_bind_restore(&rb);
        ni_bind_restore(&ob);
        if (nd.prep) levin_prepare_free(nd.prep);
        expr_free(g); expr_free(amp); expr_free(gp);

        if (!have || !isfinite(creal(val)) || !isfinite(cimag(val))) return NULL;
        if (!conv) ni_warn_goal(o, err, cabs(val));
        return ni_from_complex_d(val);
    }
    return NULL;   /* no reducible axis — fall back to iterated quadrature */
}

/* ------------------------------------------------------------------ *
 *  Duffy coordinates (a point singularity at a vertex of the box)     *
 * ------------------------------------------------------------------ */

/* The box [a, b] seen from its vertex `corner` (bit j: the b_j end) is the
 * union of d pyramids, pyramid i the points whose i-th relative coordinate is
 * the largest.  Duffy's map takes the unit cube onto pyramid i: s_i = u_0, and
 * the others s_j = u_0 u_k, with Jacobian u_0^(d-1).  A singularity of order
 * r^-p at the vertex (p < d) becomes u_0^(d-1-p) times a smooth function, which
 * the cubature integrates to full accuracy where the box rule converges only
 * algebraically. */
typedef struct {
    NiMcCtx*      mc;
    const double* a;
    const double* b;
    int           corner;
    size_t        apex;      /* the pyramid's largest coordinate */
    double        vol;       /* prod (b_j - a_j) */
} NiDuffy;

#define NI_DUFFY_MAX_DIM 6

static bool ni_duffy_sample(void* v, const double* u, size_t d, double _Complex* out) {
    NiDuffy* D = (NiDuffy*)v;
    double x[NI_DUFFY_MAX_DIM];
    double J = D->vol;
    size_t k = 1;
    for (size_t j = 0; j < d; j++) {
        double s = (j == D->apex) ? u[0] : u[0] * u[k++];
        bool hi = (D->corner >> j) & 1;
        double c = hi ? D->b[j] : D->a[j], o = hi ? D->a[j] : D->b[j];
        x[j] = c + s * (o - c);
    }
    for (size_t j = 1; j < d; j++) J *= u[0];
    if (!ni_mc_sample(D->mc, x, d, out)) return false;
    *out *= J;
    return isfinite(creal(*out)) && isfinite(cimag(*out));
}

/* The vertex where the integrand grows fastest: |f| at relative depth 1e-7
 * against 1e-3 on the diagonal; none growing (a ratio under 4) gives the
 * lower vertex. */
static int ni_duffy_corner(NiMcCtx* mc, const double* a, const double* b, size_t d) {
    int best = 0; double best_g = 4.0;
    for (int v = 0; v < (1 << d); v++) {
        double p1[NI_DUFFY_MAX_DIM], p2[NI_DUFFY_MAX_DIM];
        for (size_t j = 0; j < d; j++) {
            bool hi = (v >> j) & 1;
            double c = hi ? b[j] : a[j], o = hi ? a[j] : b[j];
            p1[j] = c + 1e-3 * (o - c);
            p2[j] = c + 1e-7 * (o - c);
        }
        double _Complex f1, f2;
        if (!ni_mc_sample(mc, p1, d, &f1)) continue;
        double g = ni_mc_sample(mc, p2, d, &f2) ? cabs(f2) / fmax(cabs(f1), 1e-300) : INFINITY;
        if (g > best_g) { best_g = g; best = v; }
    }
    return best;
}

static Expr* ni_run_duffy(Expr* body, Expr** specs, size_t d, const NiOpts* o) {
    if (d < 2 || d > NI_DUFFY_MAX_DIM || o->prec_mpfr) return NULL;
    double a[NI_DUFFY_MAX_DIM], b[NI_DUFFY_MAX_DIM], base[NI_DUFFY_MAX_DIM];
    signed char map[NI_DUFFY_MAX_DIM];
    bool any_map;
    if (!ni_box_setup(specs, d, a, b, map, base, &any_map) || any_map) return NULL;
    NiBind binds[NI_DUFFY_MAX_DIM];
    for (size_t j = 0; j < d; j++)
        ni_bind_snapshot(&binds[j], specs[j]->data.function.args[0]->data.symbol.name);
    NiMcCtx ctx;
    ni_mc_ctx_init(&ctx, body, binds, d);
    ctx.vg_ac_tried = o->cx->no_compile;   /* Compiled -> False / EvaluationMonitor */
    ctx.ac = ni_mc_compile(body, binds, d, o);
    double reltol, abstol;
    ni_machine_tols(o, &reltol, &abstol);
    long max_eval = (o->max_points > 0) ? o->max_points : 0;
    NiDuffy D;
    D.mc = &ctx; D.a = a; D.b = b;
    D.vol = 1.0;
    for (size_t j = 0; j < d; j++) D.vol *= b[j] - a[j];
    D.corner = ni_duffy_corner(&ctx, a, b, d);
    double ua[NI_DUFFY_MAX_DIM], ub[NI_DUFFY_MAX_DIM];
    for (size_t j = 0; j < d; j++) { ua[j] = 0.0; ub[j] = 1.0; }
    double _Complex total = 0.0; double err = 0.0;
    bool conv = true, nonnum = false;
    for (size_t i = 0; i < d && !nonnum; i++) {
        D.apex = i;
        double _Complex v; double e;
        /* a digit of headroom: the pyramids' sum must meet the goal */
        CubStatus st = cub_integrate_machine(ni_duffy_sample, &D, ua, ub, d,
                                             0.1 * abstol / (double)d, 0.1 * reltol,
                                             max_eval, &v, &e);
        if (st == CUB_NONNUMERIC) { nonnum = true; break; }
        if (st != CUB_OK) conv = false;
        total += v; err += e;
    }
    for (size_t j = d; j-- > 0;) ni_bind_restore(&binds[j]);
    autocompiled_free(ctx.ac);
    if (nonnum || !isfinite(creal(total)) || !isfinite(cimag(total))) return NULL;
    if (!conv || err > fmax(abstol, reltol * cabs(total))) ni_warn_goal(o, err, cabs(total));
    return ni_from_complex_d(total);
}

/* ------------------------------------------------------------------ *
 *  The multidimensional dispatch                                      *
 * ------------------------------------------------------------------ */

/* Does a bound of one spec mention another spec's variable? */
static bool ni_specs_dependent(Expr** specs, size_t n) {
    for (size_t i = 0; i < n; i++) {
        const Expr* sp = specs[i];
        if (!sp || sp->type != EXPR_FUNCTION || sp->data.function.arg_count < 3) continue;
        for (size_t j = 0; j < n; j++) {
            const Expr* sj = specs[j];
            if (j == i || !sj || sj->type != EXPR_FUNCTION || sj->data.function.arg_count < 1) continue;
            const Expr* vj = sj->data.function.args[0];
            if (vj->type != EXPR_SYMBOL) continue;
            for (size_t k = 1; k < sp->data.function.arg_count; k++)
                if (ni_mentions(sp->data.function.args[k], vj->data.symbol.name)) return true;
        }
    }
    return false;
}

/* Is every spec {v, lo, hi} with constant real bounds, and is one of them
 * infinite? */
static bool ni_specs_constant_box(Expr** specs, size_t n, bool* any_inf) {
    *any_inf = false;
    if (ni_specs_dependent(specs, n)) return false;
    for (size_t i = 0; i < n; i++) {
        const Expr* sp = specs[i];
        if (sp->type != EXPR_FUNCTION || sp->data.function.arg_count != 3) return false;
        for (int s = 1; s <= 2; s++) {
            Expr* v = ni_num_endpoint(sp->data.function.args[s]);
            NiBound bd;
            ni_classify(v, &bd);
            expr_free(v);
            if (bd.kind == NI_B_PINF || bd.kind == NI_B_NINF) *any_inf = true;
            else if (bd.kind != NI_B_FIN) return false;
        }
    }
    return true;
}

/* The integrand as the piecewise function it is, integrated by the
 * evaluator's iterated path (each inner NIntegrate splits at its jumps); for
 * a one-dimensional region integrand the jumps are given as Exclusions.  The
 * route of a region integrand the nested rule did not take (a WorkingPrecision
 * run, a dependent bound). */
static Expr* ni_region_piecewise(Expr* res, size_t argc, size_t pos_end, const NiOpts* o) {
    Expr* body = res->data.function.args[0];
    size_t nspecs = pos_end - 1;
    Expr* pw = ni_region_to_piecewise(body);
    size_t extra = 0;
    Expr* excl = NULL;
    if (nspecs == 1 && !o->exclusions) {
        Expr** eqs = NULL; size_t ne = 0, ecap = 0;
        ni_region_boundaries(body, false, &eqs, &ne, &ecap);
        if (ne > 0) {
            Expr* l = expr_new_function(expr_new_symbol(SYM_List), eqs, ne);
            excl = expr_new_function(expr_new_symbol(SYM_Rule),
                       (Expr*[]){ expr_new_symbol(SYM_Exclusions), l }, 2);
            extra = 1;
        }
        free(eqs);
    }
    Expr** v = malloc((argc + extra) * sizeof(Expr*));
    v[0] = pw;
    for (size_t i = 1; i < argc; i++) v[i] = expr_copy(res->data.function.args[i]);
    if (excl) v[argc] = excl;
    /* the Exclusions solve is a probe: its Solve::ifun is not the user's */
    mth_msg_ifun_suppress_push();
    Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_NIntegrate), v, argc + extra));
    mth_msg_ifun_suppress_pop();
    free(v);
    if (r && (r->type == EXPR_REAL || numeric_expr_is_mpfr(r) ||
              (r->type == EXPR_FUNCTION && r->data.function.head->type == EXPR_SYMBOL &&
               r->data.function.head->data.symbol.name == SYM_Complex)))
        return r;
    if (r) expr_free(r);
    return NULL;
}

static Expr* ni_try_separable(Expr* res, size_t argc, size_t pos_end);

/* The multidimensional rules, and the region integrands of any dimension.
 * *done says the call is settled here (its value, or NULL to stay
 * unevaluated); otherwise the caller runs its iterated / one-dimensional
 * path.
 *
 * Method -> Automatic at machine precision:
 *   - a region integrand (Boole, UnitStep): the nested rule with the jumps as
 *     breakpoints (up to NI_NEST_REGION_MAX_DIM dimensions over a constant
 *     box, any dimension with dependent bounds); in more dimensions,
 *     randomised QMC with an honest error estimate; a 1-D one splits at its
 *     jumps;
 *   - a constant finite box: two-dimensional Levin for an oscillating axis,
 *     then the Genz-Malik cubature (randomised QMC behind it from
 *     NI_CUB_RQMC_DIM dimensions, and alone above NI_CUB_MAX_DIM);
 *   - an infinite constant box: the nested rule over the mapped ranges (up
 *     to three dimensions), else the cubature on the mapped box;
 *   - dependent bounds: the nested rule.
 * Each falls through to the evaluator's iterated path when it declines. */
Expr* ni_multidim(Expr* res, size_t argc, size_t pos_end, const NiOpts* o, bool* done) {
    *done = false;
    Expr* body = res->data.function.args[0];
    Expr** specs = &res->data.function.args[1];
    size_t nspecs = pos_end - 1;
    NiMethod m = o->method;

    if (m == NI_MC || m == NI_QMC || m == NI_AMC || m == NI_AQMC || m == NI_MULTIPERIODIC) {
        *done = true;
        return ni_run_mc(body, specs, nspecs, o, m);
    }

    bool region = ni_body_has_region(body);
    bool dependent = nspecs >= 2 && ni_specs_dependent(specs, nspecs);
    bool any_inf = false;
    bool cbox = nspecs >= 2 && ni_specs_constant_box(specs, nspecs, &any_inf);

    if (nspecs >= 2 && m == NI_DUFFY) {
        Expr* r = cbox && !any_inf ? ni_run_duffy(body, specs, nspecs, o) : NULL;
        if (r) { *done = true; return r; }
    }
    if (nspecs >= 2 && m == NI_MDRULE) {
        *done = true;
        return cbox ? ni_try_cubature(body, specs, nspecs, o, NI_CUB_PLAIN) : NULL;
    }
    if (nspecs >= 2 && m == NI_CARTESIAN) {
        Expr* r = ni_try_nested(body, specs, nspecs, o, region);
        if (r) { *done = true; return r; }
    }
    if (m != NI_AUTO && m != NI_DUFFY && m != NI_CARTESIAN && m != NI_LEVIN) return NULL;

    /* a product of factors in disjoint variable sets: the product of the
     * lower-dimensional integrals (not under an EvaluationMonitor, which
     * must see every sample with all the variables bound) */
    if (m == NI_AUTO && cbox && !o->exclusions && !o->monitor) {
        Expr* r = ni_try_separable(res, argc, pos_end);
        if (r) { *done = true; return r; }
    }

    /* Any other piecewise integrand (If, Piecewise, Which, Abs, Max, Sign,
     * Floor, ... of the variables): the nested rule with its jumps and kinks
     * as breakpoints, as for a Boole region -- the automatic piecewise
     * subdivision ("SymbolicPiecewiseSubdivision").  The Genz-Malik cubature
     * the smooth path takes cannot see a jump across a manifold that no
     * subregion boundary follows: If[z < x + y, 1, 0] on the unit cube came
     * back with 2 digits after 6 s (issue #159).  Above
     * NI_NEST_REGION_MAX_DIM dimensions over a box the smooth path keeps it
     * (a kink is integrable there; an indicator goes to randomised QMC
     * below). */
    if (!region && m == NI_AUTO && NI_AUTO_PW(o) && nspecs >= 2 && !o->prec_mpfr
        && !o->exclusions && (dependent || nspecs <= NI_NEST_REGION_MAX_DIM)
        && ni_body_piecewise(body, specs, nspecs)) {
        Expr* r = ni_try_nested(body, specs, nspecs, o, true);
        if (r) { *done = true; return r; }
    }

    if (region && m == NI_AUTO) {
        if (nspecs == 1) {
            Expr* r = ni_region_piecewise(res, argc, pos_end, o);
            if (r) *done = true;
            return r;
        }
        if (!o->prec_mpfr && !o->exclusions && (dependent || nspecs <= NI_NEST_REGION_MAX_DIM)) {
            Expr* r = ni_try_nested(body, specs, nspecs, o, true);
            if (r) { *done = true; return r; }
        }
        if (o->prec_mpfr && cbox && !any_inf && !o->exclusions
            && nspecs <= NI_NEST_REGION_MAX_DIM) {
            /* A region over a constant box at WorkingPrecision: the nested
             * rule at machine precision, said so (precw).  The piecewise
             * iterated MPFR rules re-solve every jump at every outer node
             * and did not finish the unit disk in five minutes. */
            NiOpts mo = *o;
            mo.prec_mpfr = false;
            Expr* r = ni_try_nested(body, specs, nspecs, &mo, true);
            if (r) {
                ni_warn("precw", "the region rule samples in machine precision; the result "
                        "has machine precision, not the WorkingPrecision (%.3g digits).",
                        ni_wp_digits(o));
                *done = true;
                return r;
            }
        }
        if (o->prec_mpfr || dependent) {
            Expr* r = (nspecs < 6) ? ni_region_piecewise(res, argc, pos_end, o) : NULL;
            if (r) { *done = true; return r; }
        }
        if (cbox && !o->prec_mpfr) {
            /* many dimensions: randomised QMC, honest about its error */
            Expr* r = ni_try_cubature(body, specs, nspecs, o, NI_CUB_RQMC);
            *done = true;
            return r;
        }
        return NULL;
    }
    if (nspecs < 2) return NULL;

    if (cbox && !any_inf) {
        /* Multivariate Levin: reduce an oscillatory axis by collocation so the
         * remaining integral costs one inner solve per outer sample instead of
         * a nested adaptive quadrature (self-gating: NULL unless an axis
         * carries a detectable, regular, genuinely oscillating kernel). */
        if ((m == NI_LEVIN || m == NI_AUTO) && nspecs == 2 && !o->prec_mpfr && !o->exclusions
            && !o->monitor) {   /* the monitor needs every sample with both variables bound */
            Expr* lv = ni_try_levin_nd(body, specs, nspecs, o);
            if (lv) { *done = true; return lv; }
        }
        /* At WorkingPrecision the cubature samples in MPFR but sums in
         * doubles, so it is taken only for a goal a double sum still holds; a
         * higher goal keeps the iterated MPFR rules. */
        /* A piecewise integrand at WorkingPrecision is not the cubature's
         * either (the machine-precision reason above, #159): its error
         * estimate does not see a jump across a manifold no subregion
         * follows, and at a low goal it reported 3 digits it did not have
         * (issue #307).  The iterated rules split every axis at the
         * manifold's projection instead (ni_piecewise_outer_points). */
        bool pw_mpfr = o->prec_mpfr && NI_AUTO_PW(o) && ni_body_piecewise(body, specs, nspecs);
        if (m == NI_AUTO && !o->exclusions && !pw_mpfr
            && (!o->prec_mpfr || ni_cub_mpfr_goal_ok(o))) {
            Expr* cub = ni_try_cubature(body, specs, nspecs, o, NI_CUB_AUTO);
            if (cub) { *done = true; return cub; }
        }
        return NULL;
    }
    if (m != NI_AUTO || o->prec_mpfr || o->exclusions) return NULL;
    if (cbox && any_inf) {
        /* the nested rule over the mapped ranges, then the cubature on the
         * mapped box */
        if (nspecs <= 3) {
            Expr* r = ni_try_nested(body, specs, nspecs, o, false);
            if (r) { *done = true; return r; }
        }
        Expr* cub = ni_try_cubature(body, specs, nspecs, o, NI_CUB_AUTO);
        if (cub) { *done = true; return cub; }
        return NULL;
    }
    if (dependent) {
        Expr* r = ni_try_nested(body, specs, nspecs, o, false);
        if (r) { *done = true; return r; }
    }
    return NULL;
}

/* ------------------------------------------------------------------ *
 *  Separable integrands over a constant box                           *
 * ------------------------------------------------------------------ */

/* The factors of a product integrand: Times flattened, and a power
 * c^(t1 + ... + tn) whose base is free of the variables split into
 * c^t1 ... c^tn (Exp[-x^2 - y^2] is Power[E, -x^2 - y^2]).  Borrowed
 * pointers, except the split powers, which are owned (*owned[i]). */
static void ni_sep_factors(const Expr* e, Expr** const vars, size_t nv,
                           const Expr*** out, bool** owned, size_t* n, size_t* cap) {
    if (*n == *cap) {
        *cap = *cap ? 2 * *cap : 16;
        *out = realloc(*out, *cap * sizeof(**out));
        *owned = realloc(*owned, *cap * sizeof(**owned));
    }
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL) {
        const char* h = e->data.function.head->data.symbol.name;
        if (h == SYM_Times) {
            for (size_t i = 0; i < e->data.function.arg_count; i++)
                ni_sep_factors(e->data.function.args[i], vars, nv, out, owned, n, cap);
            return;
        }
        if (h == SYM_Power && e->data.function.arg_count == 2) {
            const Expr* base = e->data.function.args[0];
            const Expr* ex = e->data.function.args[1];
            bool base_free = true;
            for (size_t j = 0; j < nv && base_free; j++)
                if (ni_mentions(base, vars[j]->data.symbol.name)) base_free = false;
            if (base_free && ex->type == EXPR_FUNCTION && ex->data.function.head->type == EXPR_SYMBOL
                && ex->data.function.head->data.symbol.name == SYM_Plus) {
                for (size_t i = 0; i < ex->data.function.arg_count; i++) {
                    if (*n == *cap) {
                        *cap = 2 * *cap;
                        *out = realloc(*out, *cap * sizeof(**out));
                        *owned = realloc(*owned, *cap * sizeof(**owned));
                    }
                    (*out)[*n] = expr_new_function(expr_new_symbol(SYM_Power),
                        (Expr*[]){ expr_copy((Expr*)base), expr_copy(ex->data.function.args[i]) }, 2);
                    (*owned)[(*n)++] = true;
                }
                return;
            }
        }
    }
    (*out)[*n] = e;
    (*owned)[(*n)++] = false;
}

static bool ni_is_number_result(const Expr* r) {
    return r && (r->type == EXPR_REAL || r->type == EXPR_INTEGER || numeric_expr_is_mpfr(r) ||
                 (r->type == EXPR_FUNCTION && r->data.function.head->type == EXPR_SYMBOL &&
                  r->data.function.head->data.symbol.name == SYM_Complex));
}

/* An integrand over a constant box that is a product of factors in disjoint
 * sets of variables integrates as the product of the lower-dimensional
 * integrals: the variables are grouped by the factors that couple them (the
 * connected components), and each group is a NIntegrate of its own, with
 * the call's options.  Exp[-(x1^2 + ... + x10^2)] on R^10 is ten 1-D
 * integrals, each to the 1-D rules' accuracy, where the cubature or a
 * quasi-Monte Carlo rule in ten dimensions reaches a few digits.  NULL when
 * the integrand does not separate (or a group does not integrate). */
static Expr* ni_try_separable(Expr* res, size_t argc, size_t pos_end) {
    Expr* body = res->data.function.args[0];
    Expr** specs = &res->data.function.args[1];
    size_t d = pos_end - 1;
    if (d < 2 || d > 32) return NULL;
    Expr* vars[32];
    for (size_t j = 0; j < d; j++) vars[j] = specs[j]->data.function.args[0];
    const Expr** fac = NULL; bool* owned = NULL;
    size_t nf = 0, cap = 0;
    ni_sep_factors(body, vars, d, &fac, &owned, &nf, &cap);
    /* union-find over the variables, joined by every factor */
    int parent[32];
    for (size_t j = 0; j < d; j++) parent[j] = (int)j;
    uint32_t* mask = calloc(nf ? nf : 1, sizeof(uint32_t));
    uint32_t seen = 0;
    for (size_t i = 0; i < nf; i++) {
        int first = -1;
        for (size_t j = 0; j < d; j++) {
            if (!ni_mentions(fac[i], vars[j]->data.symbol.name)) continue;
            mask[i] |= (uint32_t)1 << j;
            if (first < 0) { first = (int)j; continue; }
            int r1 = first, r2 = (int)j;
            while (parent[r1] != r1) r1 = parent[r1];
            while (parent[r2] != r2) r2 = parent[r2];
            if (r1 != r2) parent[r2] = r1;
        }
        seen |= mask[i];
    }
    int root0 = 0;
    while (parent[root0] != root0) root0 = parent[root0];
    bool split = false;
    for (size_t j = 1; j < d && !split; j++) {
        int r = (int)j;
        while (parent[r] != r) r = parent[r];
        if (r != root0) split = true;
    }
    Expr* out = NULL;
    /* every variable must occur (a variable absent from the integrand on an
     * infinite range is a divergent integral, the caller's to report) */
    if (split && seen == (((uint64_t)1 << d) - 1)) {
        Expr* terms[33]; size_t nt = 0;
        bool ok = true;
        bool used[32] = { false };
        for (size_t j = 0; j < d && ok; j++) {
            int r = (int)j;
            while (parent[r] != r) r = parent[r];
            if (used[r]) continue;
            used[r] = true;
            /* the group of root r: its factors (and, with the first group,
             * the constant factors) and its specs in their order */
            Expr** f = malloc((nf + 1) * sizeof(Expr*));
            size_t k = 0;
            for (size_t i = 0; i < nf; i++) {
                bool mine = false;
                if (mask[i] == 0) mine = (nt == 0);
                else {
                    int q = 0;
                    while (!((mask[i] >> q) & 1u)) q++;
                    while (parent[q] != q) q = parent[q];
                    mine = (q == r);
                }
                if (mine) f[k++] = expr_copy((Expr*)fac[i]);
            }
            Expr* integrand = (k == 0) ? expr_new_integer(1)
                            : (k == 1) ? f[0]
                            : expr_new_function(expr_new_symbol(SYM_Times), f, k);
            free(f);
            Expr** v = malloc(argc * sizeof(Expr*));
            size_t w = 0;
            v[w++] = integrand;
            for (size_t q = 0; q < d; q++) {
                int rq = (int)q;
                while (parent[rq] != rq) rq = parent[rq];
                if (rq == r) v[w++] = expr_copy(specs[q]);
            }
            for (size_t q = pos_end; q < argc; q++) v[w++] = expr_copy(res->data.function.args[q]);
            Expr* call = expr_new_function(expr_new_symbol(SYM_NIntegrate), v, w);
            free(v);
            Expr* rv = eval_and_free(call);
            if (!ni_is_number_result(rv)) { expr_free(rv); ok = false; break; }
            terms[nt++] = rv;
        }
        if (ok && nt >= 2) {
            out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), terms, nt));
            if (!ni_is_number_result(out)) { expr_free(out); out = NULL; }
        } else {
            for (size_t i = 0; i < nt; i++) expr_free(terms[i]);
        }
    }
    for (size_t i = 0; i < nf; i++) if (owned[i]) expr_free((Expr*)fac[i]);
    free(fac); free(owned); free(mask);
    return out;
}
