/* integrate_king.c
 *
 * Definite integration by the general King reflection.  See integrate_king.h.
 * Two cases: the reflected sum h = f(x)+f(a+b-x) collapses to a constant (the
 * Integrate[1/(1+Tan^s),{x,0,Pi/2}] = Pi/4 family; the constant is read at the
 * midpoint and screened for constancy numerically across the interval), or h
 * is merely SIMPLER than f and its integral closes (king_average).  Every
 * result is cross-checked against NIntegrate, so a mis-detection cannot
 * survive the check and the stage never returns a wrong answer.
 */

#include "integrate_king.h"
#include "expr.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "sym_names.h"
#include "arithmetic.h"      /* arith_warnings_mute_push/pop */
#include "core.h"            /* tc_register_unwind_counter */
#include "integrate_beta.h"  /* integrate_kingreflect_try */
#include "integrate_newton_leibniz.h"  /* integrate_nl_interior_poles */
#include "integrate_converge.h"         /* the shared convergence certificate */
#include "integrate_sample.h"   /* integrate_nintegrate_probe */

#include <string.h>
#include <stdbool.h>
#include <stdlib.h>
#include <math.h>

/* ---- construction / evaluation helpers (mirrors integrate_beta.c) -------- */

static Expr* cp(const Expr* e) { return expr_copy((Expr*)e); }
static Expr* mk_int(long v) { return expr_new_integer((int64_t)v); }

static Expr* mk_fn(const char* head, Expr** args, size_t n) {
    return expr_new_function(expr_new_symbol(head), args, n);
}
static Expr* mk_fn1(const char* h, Expr* a) { Expr* v[1]={a}; return mk_fn(h,v,1); }
static Expr* mk_fn2(const char* h, Expr* a, Expr* b) { Expr* v[2]={a,b}; return mk_fn(h,v,2); }
static Expr* mk_fn3b(const char* h, Expr* a, Expr* b, Expr* c) { Expr* v[3]={a,b,c}; return mk_fn(h,v,3); }
static Expr* Times_(Expr* a, Expr* b) { return mk_fn2("Times", a, b); }
static Expr* Plus_(Expr* a, Expr* b)  { return mk_fn2("Plus", a, b); }
static Expr* Rat_(long p, long q)     { return mk_fn2("Rational", mk_int(p), mk_int(q)); }

static Expr* eval_take(Expr* call) {
    Expr* r = evaluate(call);   /* evaluate does not free its input */
    expr_free(call);
    return r;
}
static Expr* ev1(const char* name, Expr* a) { return eval_take(mk_fn1(name, a)); }
static Expr* simp(Expr* e) { return ev1("Simplify", e); }
static Expr* simp2(Expr* e, Expr* as) {
    if (!as) return simp(e);
    return eval_take(mk_fn2("Simplify", e, cp(as)));
}

static bool head_name_is(const Expr* e, const char* name) {
    return e && e->type == EXPR_FUNCTION &&
           e->data.function.head->type == EXPR_SYMBOL &&
           strcmp(e->data.function.head->data.symbol.name, name) == 0;
}
static bool sym_is(const Expr* e, const char* name) {
    return e && e->type == EXPR_SYMBOL && strcmp(e->data.symbol.name, name) == 0;
}
static bool is_symbol(const Expr* e, const Expr* x) {
    return e->type == EXPR_SYMBOL && x->type == EXPR_SYMBOL &&
           e->data.symbol.name == x->data.symbol.name;
}
static bool contains_symbol(const Expr* e, const Expr* x) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return is_symbol(e, x);
    if (e->type != EXPR_FUNCTION) return false;
    if (contains_symbol(e->data.function.head, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (contains_symbol(e->data.function.args[i], x)) return true;
    return false;
}
static bool mentions_nonfinite(const Expr* e) {
    if (!e) return true;
    if (e->type == EXPR_SYMBOL)
        return sym_is(e, "Infinity") || sym_is(e, "ComplexInfinity") ||
               sym_is(e, "Indeterminate") || sym_is(e, "Undefined");
    if (head_name_is(e, "DirectedInfinity") || head_name_is(e, "Integrate"))
        return true;
    if (e->type != EXPR_FUNCTION) return false;
    if (mentions_nonfinite(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (mentions_nonfinite(e->data.function.args[i])) return true;
    return false;
}

/* Evaluate N[e]; extract a finite machine real.  Returns 1 on success. */
static int real_double(Expr* e, double* out) {
    Expr* n = ev1("N", cp(e));
    if (!n) return 0;
    int ok = 0;
    if (n->type == EXPR_REAL)         { *out = n->data.real;            ok = 1; }
    else if (n->type == EXPR_INTEGER) { *out = (double) n->data.integer; ok = 1; }
    expr_free(n);
    return ok;
}
/* N[e /. x->pt] into a finite machine real. */
static int real_double_at(Expr* e, Expr* x, Expr* pt, double* out) {
    /* an internal sample: a pole of e at pt is a 1/0, not the user's
     * message (Quiet for the terminal, the arithmetic mute for Check) */
    arith_warnings_mute_push();
    Expr* sub = eval_take(mk_fn1("Quiet", mk_fn2("ReplaceAll", cp(e), mk_fn2("Rule", cp(x), cp(pt)))));
    arith_warnings_mute_pop();
    int ok = real_double(sub, out);
    expr_free(sub);
    return ok;
}

/* Numeric backstop: the candidate value V must agree with NIntegrate[f] over
 * [a,b] to a loose relative tolerance (see integrate_series.c). */
static bool king_crosscheck_ok(Expr* f, Expr* x, Expr* a, Expr* b, Expr* V) {
    double vd, nd, ni;
    if (!real_double(V, &vd)) return false;
    if (!integrate_nintegrate_probe(f, x, a, b, &nd, &ni) || ni != 0.0) return false;
    return fabs(vd - nd) <= 1e-3 * (1.0 + fabs(vd));
}

/* ---- the general averaging step ---------------------------------------- */

/* ---- the simplicity measure -------------------------------------------- *
 *
 * "h is simpler than f" must not depend on how Simplify happens to write h.
 * Cos[x]^4/(1 + E^(3 x)) on [-Pi/2, Pi/2] has h = Cos[x]^4, which Simplify
 * writes (3 + 4 Cos[2 x] + Cos[4 x])/8: the kernels Cos[2 x], Cos[4 x] are not
 * f's, so a comparison of kernel EXPRESSIONS reads h as no simpler, though
 * the reflection cancelled the whole E^(3 x) dependence.  The measure is
 * therefore taken over the exponential field, where multiple angles are
 * powers of one generator:
 *   - TrigToExp writes every trig / hyperbolic kernel as exponentials;
 *   - an exponential E^(c x + d) with an exact complex-rational c is a
 *     point (Re c, Im c) of a Q-lattice, and the exponential kernels of e
 *     generate a field of transcendence degree rank(lattice) (E^(I x),
 *     E^(2 I x), E^(-I x) span rank 1; E^(I x), E^(3 x) rank 2);
 *   - every other x-dependent non-field node (Log[1 + x], 2^x, an exponent
 *     that is not linear) is an opaque kernel, compared by equality.
 * h is simpler iff its opaque kernels are f's, its lattice lies in f's span
 * (rank of the union = rank of f's), and opaque count + rank strictly drops.
 * A rearrangement of the same kernels (1/(5 - 4 Cos[x]) + 1/(5 + 4 Cos[x])
 * = 10/(17 - 8 Cos[2 x]), rank 1 both) does not count, so the averaging step
 * never takes over an integral the ordinary cascade closes directly, and the
 * measure strictly decreases along a recursion. */

#define KCAP 64
typedef struct {
    Expr*  opq[KCAP]; size_t no;    /* opaque kernels (owned)            */
    Expr*  vec[KCAP]; size_t nv;    /* {Re c, Im c} lattice points (owned) */
    bool   ok;
} KMeasure;

static void km_free(KMeasure* m) {
    for (size_t i = 0; i < m->no; i++) expr_free(m->opq[i]);
    for (size_t i = 0; i < m->nv; i++) expr_free(m->vec[i]);
    m->no = m->nv = 0;
}

static bool is_rational_number(const Expr* e) {
    return e && (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT ||
                 (head_name_is(e, "Rational") && e->data.function.arg_count == 2));
}

/* E^u with u = c x + d, c an exact complex rational: the lattice point of c
 * (owned List {Re c, Im c}), or NULL. */
static Expr* exp_lattice_point(const Expr* u, const Expr* x) {
    Expr* c = eval_take(mk_fn2("D", cp(u), cp(x)));
    if (!c || contains_symbol(c, x)) { if (c) expr_free(c); return NULL; }
    Expr* re = ev1("Re", cp(c));
    Expr* im = ev1("Im", c);
    if (!is_rational_number(re) || !is_rational_number(im) ||
        (re->type == EXPR_INTEGER && re->data.integer == 0 &&
         im->type == EXPR_INTEGER && im->data.integer == 0)) {
        if (re) expr_free(re);
        if (im) expr_free(im);
        return NULL;
    }
    return mk_fn2("List", re, im);
}

static void km_walk(const Expr* e, const Expr* x, KMeasure* m) {
    if (!m->ok || !e || e->type != EXPR_FUNCTION || !contains_symbol(e, x)) return;
    bool pow = head_name_is(e, "Power") && e->data.function.arg_count == 2;
    if (pow && sym_is(e->data.function.args[0], "E")) {
        Expr* v = exp_lattice_point(e->data.function.args[1], x);
        if (v) {
            if (m->nv >= KCAP) { expr_free(v); m->ok = false; return; }
            m->vec[m->nv++] = v;
            return;                            /* c x + d holds no kernel */
        }
    }
    bool field = head_name_is(e, "Plus") || head_name_is(e, "Times") ||
                 (pow && !contains_symbol(e->data.function.args[1], x) &&
                  !sym_is(e->data.function.args[0], "E"));
    if (!field) {
        bool seen = false;
        for (size_t i = 0; i < m->no && !seen; i++) seen = expr_eq(m->opq[i], (Expr*)e);
        if (!seen) {
            if (m->no >= KCAP) { m->ok = false; return; }
            m->opq[m->no++] = cp(e);
        }
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        km_walk(e->data.function.args[i], x, m);
}

static void km_of(const Expr* e, const Expr* x, KMeasure* m) {
    m->no = m->nv = 0; m->ok = true;
    Expr* t = ev1("TrigToExp", cp(e));
    if (!t) { m->ok = false; return; }
    km_walk(t, x, m);
    expr_free(t);
}

/* Rank over Q of the lattice points vec[0..n) (with `extra`, when given). */
static long lattice_rank(Expr* const* vec, size_t n, Expr* const* extra, size_t ne) {
    if (n + ne == 0) return 0;
    Expr** rows = malloc((n + ne) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) rows[i] = cp(vec[i]);
    for (size_t i = 0; i < ne; i++) rows[n + i] = cp(extra[i]);
    Expr* M = expr_new_function(expr_new_symbol(SYM_List), rows, n + ne);
    free(rows);
    Expr* r = ev1("MatrixRank", M);
    long k = (r && r->type == EXPR_INTEGER) ? (long)r->data.integer : -1;
    if (r) expr_free(r);
    return k;
}

static bool kernels_shrink(const Expr* h, const Expr* f, const Expr* x) {
    KMeasure mf, mh;
    km_of(f, x, &mf);
    km_of(h, x, &mh);
    bool shrink = mf.ok && mh.ok;
    for (size_t i = 0; i < mh.no && shrink; i++) {
        bool in = false;
        for (size_t j = 0; j < mf.no && !in; j++) in = expr_eq(mh.opq[i], mf.opq[j]);
        shrink = in;
    }
    if (shrink) {
        long rf = lattice_rank(mf.vec, mf.nv, NULL, 0);
        long rh = lattice_rank(mh.vec, mh.nv, NULL, 0);
        long ru = lattice_rank(mf.vec, mf.nv, mh.vec, mh.nv);
        shrink = rf >= 0 && rh >= 0 && ru == rf &&
                 (long)mh.no + rh < (long)mf.no + rf;
    }
    km_free(&mf); km_free(&mh);
    return shrink;
}

/* Nesting depth of king_average: the averaged integrand is integrated by the
 * full definite cascade, which reaches King again; one level is enough (the
 * reflected sum of an already-averaged h is 2 h, never simpler), and the cap
 * keeps a pathological Simplify from recursing. */
static int g_king_depth = 0;

/* The general King step.  The reflection x -> a+b-x maps [a, b] onto itself,
 * so for every integrable f
 *     Integrate[f, {x, a, b}] = (1/2) Integrate[h, {x, a, b}],
 *     h(x) = f(x) + f(a+b-x),
 * with no condition on h.  The constant-h case is the classical trick; in
 * general the identity pays whenever the reflected sum is SIMPLER than f, as
 * when f's non-elementary part cancels against its reflection:
 * Cos[x]/(1 + E^x) on [-Pi/2, Pi/2] has h = Cos[x], so the integral is 1
 * though Cos[x]/(1 + E^x) has no elementary antiderivative.  "Simpler" is
 * kernels_shrink: over the exponential field, h's kernels lie in the span of
 * f's and are strictly fewer (opaque kernels + lattice rank), whatever form
 * Simplify writes h in -- the measure that guarantees the recursion
 * terminates.  (The
 * x g(x) shape, where the reflection lowers a polynomial degree instead, is
 * integrate_kingreflect_try's.)  The half integral of h is taken by the
 * ordinary definite cascade; its value is cross-checked against NIntegrate.
 * Consumes h; f, x, a, b, assumptions are borrowed. */
/* The reflected sum is looked for in its exponential normal form,
 * Together[TrigToExp[h]], first: that is the field kernels_shrink measures in,
 * and over exponential kernels alone (no opaque kernel: Log, ArcTan, a special
 * function) the rational normal form is the simplest form -- if the kernels do
 * not shrink there, no rewriting makes them.  Only with an opaque kernel, whose
 * algebraic relations Together cannot see, is Simplify asked.  Simplify of a
 * reflected trig sum with a shifted argument (Cos[x]/(1 + Sin[x]^2) +
 * Cos[1 - x]/(1 + Sin[1 - x]^2)) expands Sin[1 - x] and Cos[1 - x] and ground
 * for minutes ahead of a Newton-Leibniz answer a twentieth of a second away:
 * Integrate[Cos[x]/(1 + Sin[x]^2), {x, 0, 1}] took 58 s. */
/* See integrate_king.h.  Over C(x) the exponentials E^p, E^q of polynomials
 * are algebraically dependent only when a rational combination of p and q is
 * constant; a kernel E^p, deg p >= 2, whose reflected exponent differs from
 * +-p by a non-constant polynomial adds a new transcendental to the reflected
 * expression.  Simplify of x Sin[Pi x^4/2] + (4 - x) Sin[Pi (4 - x)^4/2] (the
 * averaged sum) and of Sin[Pi (4 - x)^4/2] - Sin[Pi x^4/2] (the invariance
 * test of the x g(x) form) expanded the shifted quartic phase for 26 s ahead
 * of a Newton-Leibniz FresnelS a millisecond away.  Linear exponents are the
 * lattice kernels_shrink measures; other exponents are left to the stages. */
static bool king_kernel_poly_exponent(const Expr* u, const Expr* x) {
    Expr* q = eval_take(mk_fn2("PolynomialQ", cp(u), cp(x)));
    bool poly = sym_is(q, "True");
    if (q) expr_free(q);
    if (!poly) return false;
    Expr* d = eval_take(mk_fn2("Exponent", cp(u), cp(x)));
    bool hi = d && d->type == EXPR_INTEGER && d->data.integer >= 2;
    if (d) expr_free(d);
    return hi;
}

static bool king_reflection_independent_walk(const Expr* e, const Expr* x, const Expr* reflx) {
    if (!e || e->type != EXPR_FUNCTION || !contains_symbol(e, x)) return false;
    if (head_name_is(e, "Power") && e->data.function.arg_count == 2 &&
        sym_is(e->data.function.args[0], "E") &&
        king_kernel_poly_exponent(e->data.function.args[1], x)) {
        const Expr* u = e->data.function.args[1];
        Expr* ur = eval_take(mk_fn2("ReplaceAll", cp(u), mk_fn2("Rule", cp(x), cp(reflx))));
        bool dependent = false;
        for (int sgn = -1; sgn <= 1 && !dependent; sgn += 2) {
            Expr* diff = eval_take(mk_fn1("Expand", Plus_(cp(ur), Times_(mk_int(-sgn), cp(u)))));
            dependent = diff && !contains_symbol(diff, x);
            if (diff) expr_free(diff);
        }
        expr_free(ur);
        if (!dependent) return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (king_reflection_independent_walk(e->data.function.args[i], x, reflx)) return true;
    return false;
}

bool integrate_king_reflection_independent(Expr* f, Expr* x, Expr* a, Expr* b) {
    if (!f || !x || !a || !b) return false;
    Expr* t = ev1("TrigToExp", cp(f));
    if (!t) return false;
    Expr* reflx = eval_take(Plus_(cp(a), Plus_(cp(b), Times_(mk_int(-1), cp(x)))));
    bool ind = king_reflection_independent_walk(t, x, reflx);
    expr_free(reflx);
    expr_free(t);
    return ind;
}

static Expr* king_average(Expr* f, Expr* h, Expr* x, Expr* a, Expr* b,
                          Expr* assumptions) {
    if (g_king_depth > 0) { expr_free(h); return NULL; }
    if (integrate_king_reflection_independent(f, x, a, b)) { expr_free(h); return NULL; }
    /* an internal probe: a transient 1/0 inside Simplify must not surface */
    arith_warnings_mute_push();
    Expr* hs = ev1("Together", ev1("TrigToExp", cp(h)));
    if (hs && (!contains_symbol(hs, x) || mentions_nonfinite(hs) || !kernels_shrink(hs, f, x))) {
        expr_free(hs); hs = NULL;
        KMeasure mf;
        km_of(f, x, &mf);
        bool opaque = !mf.ok || mf.no > 0;
        km_free(&mf);
        if (opaque) hs = assumptions ? simp2(h, assumptions) : simp(h);   /* consumes h */
        else expr_free(h);
    } else {
        expr_free(h);
    }
    arith_warnings_mute_pop();
    if (!hs) return NULL;
    if (!contains_symbol(hs, x) || mentions_nonfinite(hs) ||
        !kernels_shrink(hs, f, x)) {
        expr_free(hs);
        return NULL;
    }
    Expr* spec = mk_fn3b("List", cp(x), cp(a), cp(b));
    Expr* call = assumptions
        ? mk_fn3b("Integrate", hs, spec, mk_fn2("Rule", expr_new_symbol(SYM_Assumptions),
                                                 cp(assumptions)))
        : mk_fn2("Integrate", hs, spec);
    g_king_depth++;
    Expr* V = eval_take(call);
    g_king_depth--;
    if (!V || contains_symbol(V, x) || mentions_nonfinite(V)) {
        if (V) expr_free(V);
        return NULL;
    }
    Expr* val = Times_(V, Rat_(1, 2));
    val = assumptions ? simp2(val, assumptions) : simp(val);
    if (!val || contains_symbol(val, x) || mentions_nonfinite(val)) {
        if (val) expr_free(val);
        return NULL;
    }
    if (!king_crosscheck_ok(f, x, a, b, val)) { expr_free(val); return NULL; }
    return val;
}

/* ---- the method --------------------------------------------------------- */

/* A pole of the integrand strictly inside the finite interval (a,b): King's
 * identity ∫f = c(b-a)/2 assumes the integral CONVERGES, but a non-integrable
 * interior pole makes it diverge even when f+f̃ collapses to a constant (1/x on
 * [-1,1]: f+f̃ = 0 -> c = 0, and the symmetric NIntegrate backstop also averages to
 * ~0, so neither catches it).  Decline on any interior zero of the denominator of
 * Together[f] -- within King's parameter-free numeric scope such a zero is a genuine
 * pole.  Samples the open interval (a zero on a sample, or a sign change). */
static bool king_interior_pole(Expr* f, Expr* x, Expr* a, Expr* b) {
    Expr* T = eval_take(mk_fn1("Together", cp(f)));
    if (!T) return false;
    Expr* den = eval_take(mk_fn1("Denominator", T));          /* T consumed */
    if (!den) return false;
    if (!contains_symbol(den, x)) { expr_free(den); return false; }
    const int N = 256;
    bool pole = false, have = false; double prev = 0.0;
    for (int i = 1; i < N && !pole; i++) {
        Expr* pt = Plus_(cp(a), Times_(Plus_(cp(b), Times_(mk_int(-1), cp(a))),
                                       Rat_((long)i, (long)N)));
        double v;
        int ok = real_double_at(den, x, pt, &v);
        expr_free(pt);
        if (!ok) { have = false; continue; }                 /* non-numeric sample */
        if (v == 0.0) pole = true;
        else if (have && ((prev < 0.0) != (v < 0.0))) pole = true;   /* odd-order pole */
        prev = v; have = true;
    }
    expr_free(den);
    return pole;
}

Expr* integrate_king_try(Expr* f, Expr* x, Expr* a, Expr* b, Expr* assumptions) {
    if (!f || !x || !a || !b || x->type != EXPR_SYMBOL) return NULL;
    if (!contains_symbol(f, x)) return NULL;
    if (contains_symbol(a, x) || contains_symbol(b, x)) return NULL;

    /* Finite, numeric endpoints (needed for the midpoint, the constancy screen,
     * and the NIntegrate backstop).  Symbolic-limit King is out of scope in v1. */
    double av, bv;
    if (!real_double(a, &av) || !real_double(b, &bv)) return NULL;
    if (!(fabs(bv - av) > 1e-12)) return NULL;

    /* Decline a non-integrable interior pole (the ordinary integral diverges). */
    if (king_interior_pole(f, x, a, b)) return NULL;
    /* ...and one the denominator scan cannot see: a pole inside an atomic head
     * (Tan[x] -- whose reflected sum on [-2, 2] is 0, which made the divergent
     * Integrate[Tan[x], {x, -2, 2}] "0", the symmetric NIntegrate agreeing) or
     * inside an argument (E^(1/x)).  When the pole detector places any pole in
     * (a, b), the integral must be certified convergent. */
    {
        Expr* pl = NULL;
        bool decided = integrate_nl_interior_poles(f, x, a, b, assumptions, &pl);
        bool poles = decided && pl->data.function.arg_count > 0;
        if (pl) expr_free(pl);
        /* A proved divergence is recorded (the cascade then stops with
         * idiv); anything short of a proof of convergence declines. */
        if (poles && integrate_conv_require(f, x, a, b, assumptions, NULL) != ICONV_PROVED)
            return NULL;
    }

    /* Numeric-domain precondition.  King is an inherently NUMERIC method (it
     * screens constancy and cross-checks against NIntegrate), so it can only
     * ever succeed on a parameter-free integrand -- one that evaluates to a
     * number at a numeric x.  A parametric integrand (e.g. (x^a-1)/Log[x]) is
     * out of scope: it is screened out here CHEAPLY, before any reflection /
     * Simplify work, so King does no heavy re-entrant evaluation on an integrand
     * it cannot handle.  Require a finite real at one of a few interior samples;
     * none finite -> decline.
     *
     * The samples avoid the reflection's fixed point (a+b)/2: there f(x) and
     * f(a+b-x) coincide, so an integrand built from the reflection cancels to
     * a number whatever it contains (f[x] - f[1-x] is f[1/2] - f[1/2] = 0 at
     * x = 1/2), and the screen would pass a non-numeric integrand.  An
     * arbitrary function of x is not numeric at any point, so it is declined
     * structurally, before any sample. */
    if (integrate_has_undefined_function(f, x)) return NULL;
    {
        bool numeric = false;
        const long gn[3] = {1, 2, 2}, gd[3] = {3, 3, 5};
        for (int i = 0; i < 3 && !numeric; i++) {
            Expr* pt = Plus_(cp(a), Times_(Plus_(cp(b), Times_(mk_int(-1), cp(a))),
                                           Rat_(gn[i], gd[i])));
            double tmp;
            if (real_double_at(f, x, pt, &tmp)) numeric = true;
            expr_free(pt);
        }
        if (!numeric) return NULL;
    }

    /* h(x) = f(x) + f(a+b-x). */
    Expr* reflx = Plus_(cp(a), Plus_(cp(b), Times_(mk_int(-1), cp(x))));
    Expr* g = eval_take(mk_fn2("ReplaceAll", cp(f), mk_fn2("Rule", cp(x), reflx)));
    if (!g) return NULL;
    Expr* h = Plus_(cp(f), g);                  /* owns f-copy and g */

    /* Candidate constant c = Simplify[h /. x -> (a+b)/2]. */
    Expr* mid = Times_(Plus_(cp(a), cp(b)), Rat_(1, 2));
    /* the midpoint can be a pole of f (x = 0 for Sqrt[1 + 1/x]/(x + 2) on
     * [-1, 1]): its Power::infy / Infinity::indet leaked past Quiet and Check
     * (R4-B04); a probe, muted like the samples below */
    arith_warnings_mute_push();
    Expr* c_at_mid = eval_take(mk_fn1("Quiet", mk_fn2("ReplaceAll", cp(h), mk_fn2("Rule", cp(x), mid))));
    arith_warnings_mute_pop();
    Expr* c = assumptions ? simp2(c_at_mid, assumptions) : simp(c_at_mid);
    if (!c || contains_symbol(c, x) || mentions_nonfinite(c)) {
        if (c) expr_free(c);
        return king_average(f, h, x, a, b, assumptions);   /* consumes h */
    }

    /* Numeric constancy screen: h must agree with c across several interior
     * points.  (This is a cheap pre-filter; the NIntegrate backstop below is the
     * authoritative correctness gate.)  Non-finite samples -- interior
     * singularities of h -- are skipped; require at least 3 finite agreeing
     * points, counting the midpoint value c. */
    double cd;
    if (!real_double(c, &cd)) { expr_free(h); expr_free(c); return NULL; }
    static const long num[6] = {1, 1, 2, 3, 3, 4};
    static const long den[6] = {5, 3, 5, 5, 4, 5};
    int agree = 1;                               /* c (midpoint) counts as one */
    bool mismatch = false;
    for (int i = 0; i < 6 && !mismatch; i++) {
        Expr* pt = Plus_(cp(a), Times_(Plus_(cp(b), Times_(mk_int(-1), cp(a))),
                                       Rat_(num[i], den[i])));
        double hv;
        int ok = real_double_at(h, x, pt, &hv);
        expr_free(pt);
        if (!ok) continue;                        /* skip a singular sample */
        if (fabs(hv - cd) > 1e-6 * (1.0 + fabs(cd))) mismatch = true;
        else agree++;
    }
    if (mismatch || agree < 3) {
        expr_free(c);
        /* Not constant: the general averaging step may still close it. */
        return mismatch ? king_average(f, h, x, a, b, assumptions) : (expr_free(h), (Expr*)NULL);
    }
    expr_free(h);

    /* I = c (b-a)/2. */
    Expr* half_len = Times_(Plus_(cp(b), Times_(mk_int(-1), cp(a))), Rat_(1, 2));
    Expr* val = Times_(c, half_len);
    val = assumptions ? simp2(val, assumptions) : simp(val);
    if (!val || contains_symbol(val, x) || mentions_nonfinite(val)) {
        if (val) expr_free(val);
        return NULL;
    }

    if (!king_crosscheck_ok(f, x, a, b, val)) { expr_free(val); return NULL; }
    return val;
}

Expr* builtin_integrate_king(Expr* res) {
    if (!res || res->type != EXPR_FUNCTION || res->data.function.arg_count < 2) return NULL;
    Expr* f = res->data.function.args[0];
    Expr* spec = res->data.function.args[1];
    if (!head_name_is(spec, "List") || spec->data.function.arg_count != 3) return NULL;
    Expr* x = spec->data.function.args[0];
    Expr* a = spec->data.function.args[1];
    Expr* b = spec->data.function.args[2];
    if (x->type != EXPR_SYMBOL) return NULL;
    Expr* as = NULL;
    for (size_t t = 2; t < res->data.function.arg_count; t++) {
        Expr* opt = res->data.function.args[t];
        if (opt->type == EXPR_FUNCTION && opt->data.function.arg_count == 2 &&
            opt->data.function.head->type == EXPR_SYMBOL &&
            (opt->data.function.head->data.symbol.name == SYM_Rule ||
             opt->data.function.head->data.symbol.name == SYM_RuleDelayed)) {
            Expr* lhs = opt->data.function.args[0];
            if (lhs->type == EXPR_SYMBOL && lhs->data.symbol.name == SYM_Assumptions) {
                as = opt->data.function.args[1];
                continue;
            }
        }
        return NULL;
    }
    Expr* r = integrate_king_try(f, x, a, b, as);
    /* the x g(x) reflection form belongs to the same method */
    if (!r) r = integrate_kingreflect_try(f, x, a, b, as);
    return r;
}

void integrate_king_init(void) {
    /* a TimeConstrained unwind out of the averaged sub-integral must not leave
     * the method disabled for the session */
    tc_register_unwind_counter(&g_king_depth);
    symtab_add_builtin("Integrate`King", builtin_integrate_king);
    symtab_get_def("Integrate`King")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Integrate`King",
        "Integrate`King[f, {x, a, b}] evaluates a definite integral by the King "
        "reflection x -> a+b-x: Integrate[f,{x,a,b}] = "
        "(1/2) Integrate[f(x)+f(a+b-x),{x,a,b}].  When the reflected sum "
        "h = f(x)+f(a+b-x) is constant c (e.g. 1/(1+Tan[x]^s) over [0,Pi/2], c=1) the "
        "value is c (b-a)/2; otherwise, when Simplify[h] is simpler than f (it has "
        "fewer transcendental kernels, all of them f's: Cos[x]/(1+E^x) over "
        "[-Pi/2,Pi/2] has h = Cos[x]), the value is half the integral of h.  The x g(x) form with g invariant under the "
        "reflection is included.  Results are cross-checked against NIntegrate.  "
        "Returns unevaluated when the reflected sum is neither constant nor simpler, "
        "the interval is not finite/numeric, or the check fails.");
}
