/* integrate_piecewise.c
 *
 * Definite integration of piecewise integrands.  See integrate_piecewise.h for
 * the contract.  The integrand is a combination of the branch-defining heads
 * Abs / Sign / HeavisideTheta / UnitStep / Min / Max / Piecewise whose
 * arguments depend on the integration variable.  We find the breakpoints where
 * a branch switches, split [a, b] at the interior ones, reduce each sub-interval
 * to a single smooth branch (chosen by a *proved* sign of each governing
 * argument at an interior test point), integrate that with the ordinary
 * cascade, and sum.  Anything undecidable yields NULL (left unevaluated).
 */

#include "integrate_piecewise.h"
#include "expr.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "sym_names.h"
#include "parse.h"
#include "arithmetic.h"   /* make_rational */
#include "core.h"         /* tc_register_unwind_counter */

#include <string.h>
#include <stdbool.h>
#include <stdlib.h>
#include <math.h>

/* ---- small construction / evaluation helpers ---------------------------- */

static Expr* cp(const Expr* e) { return expr_copy((Expr*)e); }

static Expr* mk_fn(const char* head, Expr** args, size_t n) {
    return expr_new_function(expr_new_symbol(head), args, n);
}
static Expr* mk_fn1(const char* head, Expr* a) {
    Expr* args[1] = { a }; return mk_fn(head, args, 1);
}
static Expr* mk_fn2(const char* head, Expr* a, Expr* b) {
    Expr* args[2] = { a, b }; return mk_fn(head, args, 2);
}
static Expr* mk_fn3(const char* head, Expr* a, Expr* b, Expr* c) {
    Expr* args[3] = { a, b, c }; return mk_fn(head, args, 3);
}
static Expr* mk_sym(const char* s) { return expr_new_symbol(s); }
static Expr* neg_of(Expr* g) { return mk_fn2("Times", expr_new_integer(-1), g); }

/* Evaluate `call` (taking ownership) and return the result. */
static Expr* eval_take(Expr* call) {
    Expr* r = evaluate(call);   /* evaluate does not free its input */
    expr_free(call);
    return r;
}

static bool head_name_is(const Expr* e, const char* name) {
    return e && e->type == EXPR_FUNCTION &&
           e->data.function.head->type == EXPR_SYMBOL &&
           strcmp(e->data.function.head->data.symbol.name, name) == 0;
}
static bool sym_is(const Expr* e, const char* name) {
    return e && e->type == EXPR_SYMBOL && strcmp(e->data.symbol.name, name) == 0;
}

static bool contains_symbol(const Expr* e, const Expr* x) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL)
        return x->type == EXPR_SYMBOL && e->data.symbol.name == x->data.symbol.name;
    if (e->type != EXPR_FUNCTION) return false;
    if (contains_symbol(e->data.function.head, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (contains_symbol(e->data.function.args[i], x)) return true;
    return false;
}
static bool contains_symbol_name(const Expr* e, const char* name) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return strcmp(e->data.symbol.name, name) == 0;
    if (e->type != EXPR_FUNCTION) return false;
    if (contains_symbol_name(e->data.function.head, name)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (contains_symbol_name(e->data.function.args[i], name)) return true;
    return false;
}
static bool contains_head(const Expr* e, const char* name) {
    if (!e) return false;
    if (head_name_is(e, name)) return true;
    if (e->type != EXPR_FUNCTION) return false;
    if (contains_head(e->data.function.head, name)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (contains_head(e->data.function.args[i], name)) return true;
    return false;
}

/* ---- infinities (bounds may be +/-Infinity) ----------------------------- */

static bool is_pos_infinity(const Expr* b) {
    if (sym_is(b, "Infinity")) return true;
    return head_name_is(b, "DirectedInfinity") && b->data.function.arg_count == 1 &&
           b->data.function.args[0]->type == EXPR_INTEGER &&
           b->data.function.args[0]->data.integer == 1;
}
static bool is_neg_infinity(const Expr* a) {
    if (head_name_is(a, "DirectedInfinity") && a->data.function.arg_count == 1 &&
        a->data.function.args[0]->type == EXPR_INTEGER &&
        a->data.function.args[0]->data.integer == -1)
        return true;
    if (head_name_is(a, "Times") && a->data.function.arg_count == 2) {
        Expr* p = a->data.function.args[0];
        Expr* q = a->data.function.args[1];
        if (p->type == EXPR_INTEGER && p->data.integer == -1 && is_pos_infinity(q))
            return true;
    }
    return false;
}

/* ---- assumption-aware predicate proving --------------------------------- */

/* N[e] as a finite machine real; false if not a concrete real. */
static bool num_double(const Expr* e, double* out);

/* Numeric decision of `l < r` (want_less) / `l > r` for a constant comparison
 * whose sides are real numbers once N'd.  Refine cannot order transcendental
 * constants such as a ProductLog root against an endpoint; here the sign of the
 * difference is accepted only when it clears a 1e-9 relative margin, far above
 * machine round-off, so a near-tie stays undecided (and the caller declines). */
static bool numeric_order_true(const Expr* pred) {
    if (!pred || pred->type != EXPR_FUNCTION || pred->data.function.arg_count != 2) return false;
    bool less = head_name_is(pred, "Less"), greater = head_name_is(pred, "Greater");
    if (!less && !greater) return false;
    double l, r;
    if (!num_double(pred->data.function.args[0], &l) ||
        !num_double(pred->data.function.args[1], &r)) return false;
    double d = l - r;
    if (!(fabs(d) > 1e-9 * (fabs(l) + fabs(r) + 1e-3))) return false;
    return less ? d < 0.0 : d > 0.0;
}

/* True iff Refine[pred, as] proves `pred` to the symbol True, or (for a
 * constant Less / Greater) the difference of its sides has a margin-certified
 * numeric sign.  Consumes pred. */
static bool refine_true(Expr* pred, const Expr* as) {
    Expr* call = as ? mk_fn2("Refine", cp(pred), cp(as)) : mk_fn1("Refine", cp(pred));
    Expr* r = eval_take(call);
    bool t = sym_is(r, "True");
    if (r) expr_free(r);
    if (!t) t = numeric_order_true(pred);
    expr_free(pred);
    return t;
}

/* ReplaceAll[e, x -> val], evaluated. */
static Expr* subst(const Expr* e, const Expr* x, const Expr* val) {
    Expr* rule = mk_fn2("Rule", cp(x), cp(val));
    return eval_take(mk_fn2("ReplaceAll", cp(e), rule));
}

/* Is `lo` < `c` provable (lo, c may be +/-Infinity)? */
static bool lt_bound(const Expr* lo, const Expr* c, const Expr* as) {
    if (is_neg_infinity(lo)) return true;
    if (is_pos_infinity(lo)) return false;
    if (is_pos_infinity(c))  return true;
    if (is_neg_infinity(c))  return false;
    return refine_true(mk_fn2("Less", cp(lo), cp(c)), as);
}

/* ---- breakpoint set ----------------------------------------------------- */

/* `incomplete`: some breakpoint could not be placed -- a periodic root family
 * on an infinite (or non-numeric) range, a Solve that did not answer, a root
 * that still mentions x.  The pieces between the known breakpoints are then
 * not branch-constant, and resolving one at its test point would silently pick
 * one branch for the whole piece: Integrate[Abs[Sin[x]] E^-x, {x, 0, Infinity}]
 * was 1/2, the integral of Sin[x] E^-x (G&R 17.13.34-35). */
typedef struct { Expr** pts; int n, cap; bool incomplete;
                 /* a periodic family's numeric period, when one was seen */
                 double period; bool has_period; Expr* period_exact; } BPSet;

static void bp_init(BPSet* s) { s->pts = NULL; s->n = 0; s->cap = 0; s->incomplete = false;
                                 s->period = 0.0; s->has_period = false;
                                 s->period_exact = NULL; }
static void bp_free(BPSet* s) {
    if (s->period_exact) { expr_free(s->period_exact); s->period_exact = NULL; }
    for (int i = 0; i < s->n; i++) expr_free(s->pts[i]);
    free(s->pts);
    s->pts = NULL; s->n = 0; s->cap = 0;
}
/* Add `p` (takes ownership); drop an exact structural duplicate. */
static void bp_add(BPSet* s, Expr* p) {
    for (int i = 0; i < s->n; i++)
        if (expr_eq(s->pts[i], p)) { expr_free(p); return; }
    if (s->n == s->cap) {
        s->cap = s->cap ? s->cap * 2 : 4;
        s->pts = realloc(s->pts, (size_t)s->cap * sizeof(Expr*));
    }
    s->pts[s->n++] = p;
}

/* A concrete non-integer exponent: a Rational p/q with |q| != 1, or a
 * non-integer real.  This is the fingerprint of a radical Power[g, p].  A
 * SYMBOLIC exponent (a, -b, ...) is deliberately NOT fractional here, so
 * Abs[x]^a / Abs[x]^(-b) stay on the branch-head path and are never treated as
 * radicals. */
static bool is_frac_exponent(const Expr* e) {
    if (head_name_is(e, "Rational") && e->data.function.arg_count == 2) {
        Expr* d = e->data.function.args[1];
        if (d->type == EXPR_INTEGER) return d->data.integer != 1 && d->data.integer != -1;
    }
    if (e->type == EXPR_REAL) {
        double v = e->data.real;
        return v != floor(v);
    }
    return false;
}

/* N[e] as a finite machine real; false if not a concrete real. */
static bool num_double(const Expr* e, double* out) {
    Expr* nv = eval_take(mk_fn1("N", cp(e)));
    bool ok = false;
    if (nv) {
        if (nv->type == EXPR_REAL) { *out = nv->data.real; ok = true; }
        else if (nv->type == EXPR_INTEGER) { *out = (double)nv->data.integer; ok = true; }
        expr_free(nv);
    }
    return ok;
}

/* The integer-constrained parameter of a Solve condition, e.g. C[1] in
 * Element[C[1], Integers] (recursing through And/Or wrappers).  NULL if none. */
static const Expr* integer_param_of(const Expr* cond) {
    if (!cond || cond->type != EXPR_FUNCTION) return NULL;
    if (head_name_is(cond, "Element") && cond->data.function.arg_count == 2 &&
        sym_is(cond->data.function.args[1], "Integers"))
        return cond->data.function.args[0];
    for (size_t i = 0; i < cond->data.function.arg_count; i++) {
        const Expr* p = integer_param_of(cond->data.function.args[i]);
        if (p) return p;
    }
    return NULL;
}

/* Enumerate the concrete roots of a periodic family body(param), param an
 * integer, that fall strictly inside (a, b), appending each as an exact Expr.
 * Needs numeric a, b and a numeric period; a no-op otherwise.  This is what
 * turns Solve[Sin[x] == 0] -> {Pi + 2 C[1] Pi, 2 C[1] Pi} into the actual
 * breakpoints {Pi} on (0, 2 Pi) -- the periodic family Solve cannot localize by
 * itself. */
static void enum_periodic_root(const Expr* body, const Expr* param,
                               const Expr* a, const Expr* b, BPSet* s) {
    double av, bv;
    bool afin = num_double(a, &av), bfin = num_double(b, &bv);
    Expr* z = expr_new_integer(0);
    Expr* one = expr_new_integer(1);
    Expr* base = subst(body, param, z);
    Expr* b1   = subst(body, param, one);
    expr_free(z); expr_free(one);
    double basev, b1v;
    bool okb = base && num_double(base, &basev);
    bool ok1 = b1 && num_double(b1, &b1v);
    if (!okb || !ok1) {
        /* A symbolic family (x = Pi/a + 2 Pi k/a).  The period is recorded for
         * the half-line rule, which proves its sign under the assumptions.  On a
         * finite range the members are still placeable by RATIO: base + k P lies
         * strictly inside (a, b) iff k lies strictly between (a - base)/P and
         * (b - base)/P, and those ratios are numbers whenever the range is
         * measured in periods ([0, 2 Pi/a] for Sin[a x]). */
        Expr* P = (base && b1) ? eval_take(mk_fn2("Plus", cp(b1), neg_of(cp(base)))) : NULL;
        if (P && !s->period_exact) s->period_exact = cp(P);
        bool placed = false;
        if (P && !is_pos_infinity(a) && !is_neg_infinity(a) &&
            !is_pos_infinity(b) && !is_neg_infinity(b)) {
            Expr* r0 = eval_take(mk_fn1("Simplify", mk_fn2("Times", mk_fn2("Plus", cp(a), neg_of(cp(base))),
                                          mk_fn2("Power", cp(P), expr_new_integer(-1)))));
            Expr* r1 = eval_take(mk_fn1("Simplify", mk_fn2("Times", mk_fn2("Plus", cp(b), neg_of(cp(base))),
                                          mk_fn2("Power", cp(P), expr_new_integer(-1)))));
            double k0, k1;
            if (r0 && r1 && num_double(r0, &k0) && num_double(r1, &k1) &&
                fabs(k1 - k0) < 100000.0) {
                double lo = fmin(k0, k1), hi = fmax(k0, k1);
                for (long k = (long)floor(lo) - 1; k <= (long)ceil(hi) + 1; k++) {
                    if ((double)k <= lo + 1e-9 || (double)k >= hi - 1e-9) continue;
                    Expr* kk = expr_new_integer((int64_t)k);
                    Expr* root = subst(body, param, kk);
                    expr_free(kk);
                    if (root) bp_add(s, root);
                }
                placed = true;
            }
            if (r0) expr_free(r0);
            if (r1) expr_free(r1);
        }
        if (P) expr_free(P);
        if (base) expr_free(base);
        if (b1) expr_free(b1);
        if (!placed) s->incomplete = true;
        return;
    }
    if (base) expr_free(base);
    if (b1) expr_free(b1);

    double period = b1v - basev;
    if (fabs(period) < 1e-12) { s->incomplete = true; return; }
    if (!s->has_period || fabs(fabs(period) - s->period) > 1e-12) {
        /* exact period |body(1) - body(0)|; two families of different
         * periods leave the one seen last (the caller checks periodicity) */
        Expr* z0 = expr_new_integer(0), *o1 = expr_new_integer(1);
        Expr* e0 = subst(body, param, z0), *e1 = subst(body, param, o1);
        expr_free(z0); expr_free(o1);
        if (e0 && e1) {
            if (s->period_exact) expr_free(s->period_exact);
            s->period_exact = eval_take(mk_fn1("Abs", mk_fn2("Plus", e1, neg_of(e0))));
        } else { if (e0) expr_free(e0); if (e1) expr_free(e1); }
    }
    s->period = fabs(period); s->has_period = true;
    if (!afin || !bfin) { s->incomplete = true; return; }   /* infinitely many */
    if (bv < av) { double t = av; av = bv; bv = t; }
    double k0 = (av - basev) / period, k1 = (bv - basev) / period;
    double klo = floor(fmin(k0, k1)) - 1.0, khi = ceil(fmax(k0, k1)) + 1.0;
    if (khi - klo > 100000.0) { s->incomplete = true; return; }   /* absurd range */
    for (long k = (long)klo; k <= (long)khi; k++) {
        double pt = basev + period * (double)k;
        if (pt <= av + 1e-9 || pt >= bv - 1e-9) continue;   /* strict interior */
        Expr* kk = expr_new_integer((int64_t)k);
        Expr* root = subst(body, param, kk);                /* exact symbolic root */
        expr_free(kk);
        if (root) bp_add(s, root);
    }
}

static void collect_breakpoints(const Expr* e, const Expr* x, const Expr* a,
                                const Expr* b, BPSet* s);
static bool has_branch_head(const Expr* e, const Expr* x);

/* Does `e` mention I (a Complex number or the symbol I)? */
static bool mentions_i(const Expr* e) {
    return contains_head(e, "Complex") || contains_symbol_name(e, "I");
}

/* Is the root r of a breakpoint equation real?  1: real, with *real_form set to
 * an I-free spelling of it (owned by the caller); 0: provably non-real;
 * -1: undecided.  A root spelled with I is not necessarily complex -- a
 * casus-irreducibilis cubic root, or the C[1] = 0 member Log[3] of the family
 * Log[3] + 2 I Pi C[1] -- so "has a Complex in it" is no proof of "not real",
 * and skipping such a root silently dropped a breakpoint (Integrate[Abs[E^x -
 * 3], {x, 0, 2}] was -0.389, the integral of 3 - E^x over the whole range). */
static int root_real_status(const Expr* r, Expr** real_form) {
    *real_form = NULL;
    if (!mentions_i(r)) { *real_form = cp(r); return 1; }
    /* numeric: a clearly nonzero imaginary part is a proof (to 30 digits) */
    Expr* im = eval_take(mk_fn2("N", mk_fn1("Im", cp(r)), expr_new_integer(30)));
    Expr* mag = eval_take(mk_fn2("N", mk_fn1("Abs", cp(r)), expr_new_integer(30)));
    double dim = 0.0, dmag = 0.0;
    bool num = im && mag && num_double(im, &dim) && num_double(mag, &dmag);
    if (im) expr_free(im);
    if (mag) expr_free(mag);
    if (num && fabs(dim) > 1e-12 * (dmag > 1.0 ? dmag : 1.0)) return 0;
    /* numerically real (or symbolic): an exact real form is the proof */
    Expr* rf = eval_take(mk_fn1("Simplify", mk_fn1("ComplexExpand", cp(r))));
    if (rf && !mentions_i(rf)) { *real_form = rf; return 1; }
    if (rf) expr_free(rf);
    return -1;
}

/* The real members, inside (a, b), of a root family body(param) (param an
 * integer) whose spelling holds I: Solve[E^x == 3, x] is Log[3] + 2 I Pi C[1],
 * whose only real member is C[1] = 0.  body is linear in param over the
 * family Solve returns, so with A = body(0), B = body(1) - A, a member is real
 * iff Im[A] + k Im[B] = 0: one k when Im[B] != 0, every k (a real periodic
 * family) or none when Im[B] = 0.  Anything undecided marks s incomplete. */
static void enum_complex_family(const Expr* body, const Expr* param,
                                const Expr* a, const Expr* b, BPSet* s) {
    Expr* z = expr_new_integer(0);
    Expr* one = expr_new_integer(1);
    Expr* A = subst(body, param, z);
    Expr* A1 = subst(body, param, one);
    expr_free(z); expr_free(one);
    Expr* B = eval_take(mk_fn2("Plus", A1, neg_of(cp(A))));
    Expr* imA = eval_take(mk_fn1("Simplify", mk_fn1("ComplexExpand", mk_fn1("Im", cp(A)))));
    Expr* imB = eval_take(mk_fn1("Simplify", mk_fn1("ComplexExpand", mk_fn1("Im", cp(B)))));
    /* linear in param: body(2) == A + 2 B */
    Expr* two = expr_new_integer(2);
    Expr* lin = eval_take(mk_fn1("Simplify", mk_fn2("Plus", subst(body, param, two),
                    neg_of(mk_fn2("Plus", cp(A), mk_fn2("Times", expr_new_integer(2), cp(B)))))));
    expr_free(two);
    bool linear = lin && lin->type == EXPR_INTEGER && lin->data.integer == 0;
    if (lin) expr_free(lin);
    double vA = 0.0, vB = 0.0;
    bool nA = imA && num_double(imA, &vA), nB = imB && num_double(imB, &vB);
    bool zA = imA && imA->type == EXPR_INTEGER && imA->data.integer == 0;
    bool zB = imB && imB->type == EXPR_INTEGER && imB->data.integer == 0;
    if (!linear || !nA || !nB) {
        s->incomplete = true;
    } else if (zB) {
        if (zA) {
            /* every member real: the real part is the periodic family */
            Expr* rb = eval_take(mk_fn1("Simplify", mk_fn1("ComplexExpand", cp(body))));
            if (rb && !mentions_i(rb)) enum_periodic_root(rb, param, a, b, s);
            else s->incomplete = true;
            if (rb) expr_free(rb);
        } else if (vA == 0.0) {
            s->incomplete = true;          /* Im[A] not proved nonzero */
        }
        /* else Im[A] != 0 = Im[B]: no real member */
    } else if (vB != 0.0) {
        Expr* k = eval_take(mk_fn1("Simplify", mk_fn2("Times", expr_new_integer(-1),
                     mk_fn2("Times", cp(imA), mk_fn2("Power", cp(imB), expr_new_integer(-1))))));
        if (k && (k->type == EXPR_INTEGER || k->type == EXPR_BIGINT)) {
            Expr* root = subst(body, param, k);
            Expr* rf = NULL;
            int st = root ? root_real_status(root, &rf) : -1;
            if (st == 1) bp_add(s, rf);
            else { if (rf) expr_free(rf); if (st != 0) s->incomplete = true; }
            if (root) expr_free(root);
        } else if (!(k && (head_name_is(k, "Rational") || k->type == EXPR_REAL))) {
            s->incomplete = true;          /* k not decided to be a non-integer */
        }
        if (k) expr_free(k);
    } else {
        s->incomplete = true;
    }
    expr_free(A); expr_free(B);
    if (imA) expr_free(imA);
    if (imB) expr_free(imB);
}
static Expr* resolve_at(const Expr* e, const Expr* x, const Expr* m,
                        const Expr* as, bool* ok);
static void solve_roots_piecewise(const Expr* g, const Expr* x, const Expr* a,
                                  const Expr* b, BPSet* s);


static void solve_roots_closed(const Expr* g, const Expr* x, const Expr* a,
                               const Expr* b, BPSet* s);

/* ---- Lambert-W branches and numeric root audit -------------------------- */

/* Replace every one-argument ProductLog[z] in `e` by ProductLog[-1, z]
 * (returns a fresh copy; NULL when `e` holds none). */
static Expr* lambert_other_branch(const Expr* e, bool* found) {
    if (!e || e->type != EXPR_FUNCTION) return cp(e);
    size_t n = e->data.function.arg_count;
    if (head_name_is(e, "ProductLog") && n == 1) {
        *found = true;
        return mk_fn2("ProductLog", expr_new_integer(-1),
                      lambert_other_branch(e->data.function.args[0], found));
    }
    Expr** args = malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) args[i] = lambert_other_branch(e->data.function.args[i], found);
    Expr* out = expr_new_function(lambert_other_branch(e->data.function.head, found), args, n);
    free(args);
    return out;
}

/* g(t) as a machine real at x = t (false when not a finite real there). */
static bool eval_real_at(const Expr* g, const Expr* x, double t, double* out) {
    Expr* tv = expr_new_real(t);
    Expr* v = subst(g, x, tv);
    expr_free(tv);
    bool ok = false;
    if (v) {
        Expr* nv = eval_take(mk_fn1("N", v));
        if (nv) {
            if (nv->type == EXPR_REAL) { *out = nv->data.real; ok = isfinite(*out); }
            else if (nv->type == EXPR_INTEGER) { *out = (double)nv->data.integer; ok = true; }
            expr_free(nv);
        }
    }
    return ok;
}

/* Solve returns only the principal Lambert branch of an equation such as
 * E^x == x + 2 (x -> -2 - ProductLog[-1/E^2]) and warns that other solutions
 * may exist.  The real equation a^x == p x + q has a second real root on the
 * W[-1] branch.  When `root` holds ProductLog, add the W[-1] spelling to `s`
 * provided it is numerically a real root of g (|g| tiny), so a spurious
 * (complex or non-root) branch is never taken. */
static void add_lambert_branch(const Expr* root, const Expr* g, const Expr* x, BPSet* s) {
    bool found = false;
    Expr* alt = lambert_other_branch(root, &found);
    if (!found) { if (alt) expr_free(alt); return; }
    Expr* altv = eval_take(alt);
    double r, gv;
    if (altv && num_double(altv, &r) && eval_real_at(g, x, r, &gv) &&
        fabs(gv) <= 1e-8 * (1.0 + fabs(r)))
        bp_add(s, altv);
    else if (altv) expr_free(altv);
}

/* Is g built only from operations whose real roots Solve reports completely --
 * rational functions and radicals of x (a Power whose exponent is free of x)?
 * Anything else (x inside Exp, Log, trigonometric, a symbolic exponent...) has
 * roots Solve may only partly return. */
static bool root_set_trusted(const Expr* g, const Expr* x) {
    if (!g || g->type != EXPR_FUNCTION) return true;
    const char* h = g->data.function.head->type == EXPR_SYMBOL
                      ? g->data.function.head->data.symbol.name : "";
    size_t n = g->data.function.arg_count;
    if (h == SYM_Plus || h == SYM_Times || head_name_is(g, "Rational") ||
        head_name_is(g, "Complex")) {
        for (size_t i = 0; i < n; i++)
            if (!root_set_trusted(g->data.function.args[i], x)) return false;
        return true;
    }
    if (h == SYM_Power && n == 2) {
        if (contains_symbol(g->data.function.args[1], x)) return false;
        return root_set_trusted(g->data.function.args[0], x);
    }
    return !contains_symbol(g, x);
}

#define ROOT_AUDIT_GRID 400

/* Audit the real roots `loc` found for g == 0 on [a, b]: scan g on a fine grid
 * and require every sign change to bracket a known root.  A sign change that
 * brackets none, and bisects to a genuine zero of g (not a pole or jump), is a
 * real root Solve missed -- the branches on its two sides would otherwise be
 * decided by one test point and the integral silently take the wrong sign
 * (Integrate[Abs[Exp[x] - x - 2], {x, 0, 3}] was 8.59; its roots are the two
 * Lambert branches, 1.146 only on W[-1]).  Marks s incomplete in that case.
 * Applies only to a finite numeric [a, b] and a transcendental g; a root pair
 * closer than (b - a)/400 can still slip through the grid. */
static void audit_roots(const Expr* g, const Expr* x, const Expr* a, const Expr* b,
                        const BPSet* loc, BPSet* s) {
    double da, db;
    if (root_set_trusted(g, x) || !num_double(a, &da) || !num_double(b, &db) || !(da < db))
        return;
    double* rv = malloc(((size_t)loc->n + 1) * sizeof(double));
    int nr = 0;
    for (int i = 0; i < loc->n; i++) {
        double r;
        if (num_double(loc->pts[i], &r)) rv[nr++] = r;
    }
    double tprev = 0.0, vprev = 0.0;
    bool have_prev = false;
    for (int i = 0; i <= ROOT_AUDIT_GRID && !s->incomplete; i++) {
        double t = da + (db - da) * ((double)i / ROOT_AUDIT_GRID);
        double v;
        if (!eval_real_at(g, x, t, &v)) { have_prev = false; continue; }
        if (v == 0.0) { have_prev = false; continue; }  /* a root at a grid point */
        if (have_prev && ((v < 0.0) != (vprev < 0.0))) {
            double lo = tprev, hi = t, flo = vprev;
            double tol = 1e-8 * (1.0 + fabs(lo) + fabs(hi));
            bool matched = false;
            for (int k = 0; k < nr; k++)
                if (rv[k] >= lo - tol && rv[k] <= hi + tol) { matched = true; break; }
            if (!matched) {
                double mid = 0.5 * (lo + hi), fm = 0.0;
                bool ok = true;
                for (int it = 0; it < 80 && ok; it++) {
                    mid = 0.5 * (lo + hi);
                    if (!eval_real_at(g, x, mid, &fm)) { ok = false; break; }
                    if (fm == 0.0) break;
                    if ((fm < 0.0) == (flo < 0.0)) { lo = mid; flo = fm; } else hi = mid;
                }
                /* a genuine root, not a pole / jump: |g| collapses at the cut */
                if (ok && fabs(fm) <= 1e-6 * (1.0 + fabs(v) + fabs(vprev)))
                    s->incomplete = true;
            }
        }
        tprev = t; vprev = v; have_prev = true;
    }
    free(rv);
}

/* Real roots of g == 0 in x inside [a, b], appended to s: the closed-form
 * solutions (solve_roots_closed), the second Lambert branch of a ProductLog
 * root, and a numeric audit that flags a root Solve did not return. */
static void solve_roots(const Expr* g, const Expr* x, const Expr* a,
                        const Expr* b, BPSet* s) {
    if (has_branch_head(g, x)) { solve_roots_piecewise(g, x, a, b, s); return; }
    BPSet loc; bp_init(&loc);
    /* carry the periodic-family state through the local set: the period of a
     * family seen here (and earlier) is what the half-line geometric-series
     * path (periodic_exponential_halfline) needs from the caller's set */
    loc.has_period = s->has_period; loc.period = s->period;
    loc.period_exact = s->period_exact ? cp(s->period_exact) : NULL;
    solve_roots_closed(g, x, a, b, &loc);
    s->has_period = loc.has_period; s->period = loc.period;
    if (s->period_exact) expr_free(s->period_exact);
    s->period_exact = loc.period_exact; loc.period_exact = NULL;
    if (loc.incomplete) s->incomplete = true;
    if (!loc.incomplete) audit_roots(g, x, a, b, &loc, s);
    for (int i = 0; i < loc.n; i++) { bp_add(s, loc.pts[i]); loc.pts[i] = NULL; }
    loc.n = 0;
    bp_free(&loc);
}

/* Real roots of g == 0 in x, appended to s.  Complex roots and roots that still
 * mention x are skipped; a periodic ConditionalExpression family is expanded to
 * its concrete members inside (a, b) via enum_periodic_root.  A g that itself
 * holds a branch head (the Abs[x] - 1 of Abs[Abs[x] - 1]) is solved piece by
 * piece (solve_roots_piecewise): Solve has no rule for an equation in Abs. */
static void solve_roots_closed(const Expr* g, const Expr* x, const Expr* a,
                               const Expr* b, BPSet* s) {
    if (has_branch_head(g, x)) { solve_roots_piecewise(g, x, a, b, s); return; }
    Expr* eq  = mk_fn2("Equal", cp(g), expr_new_integer(0));
    /* Quiet: Solve is an internal probe here; its Solve::ifun note on a
     * transcendental breakpoint argument must not surface from Integrate. */
    Expr* sol = eval_take(mk_fn1("Quiet", mk_fn2("Solve", eq, cp(x))));
    if (head_name_is(sol, "List")) {
        for (size_t i = 0; i < sol->data.function.arg_count; i++) {
            Expr* si = sol->data.function.args[i];
            if (!head_name_is(si, "List")) continue;
            for (size_t j = 0; j < si->data.function.arg_count; j++) {
                Expr* rule = si->data.function.args[j];
                if (!head_name_is(rule, "Rule") ||
                    rule->data.function.arg_count != 2) continue;
                if (!expr_eq(rule->data.function.args[0], (Expr*)x)) continue;
                Expr* root = rule->data.function.args[1];
                if (head_name_is(root, "ConditionalExpression") &&
                    root->data.function.arg_count == 2) {
                    Expr* body = root->data.function.args[0];
                    const Expr* param = integer_param_of(root->data.function.args[1]);
                    if (param && !contains_symbol(body, x) && !mentions_i(body))
                        enum_periodic_root(body, param, a, b, s);
                    else if (param && !contains_symbol(body, x))
                        enum_complex_family(body, param, a, b, s);
                    else
                        s->incomplete = true;
                    continue;
                }
                if (contains_symbol(root, x)) { s->incomplete = true; continue; }
                Expr* rf = NULL;
                int st = root_real_status(root, &rf);
                if (st == 1) {
                    add_lambert_branch(rf, g, x, s);
                    bp_add(s, rf);
                } else if (st < 0) s->incomplete = true;   /* realness undecided */
                /* st == 0: provably not real, no breakpoint */
            }
        }
    } else {
        s->incomplete = true;                       /* Solve did not answer */
    }
    if (sol) expr_free(sol);
}

/* The roots of g == 0 for a g that holds branch heads itself, inside (a, b).
 * g's own breakpoints split (a, b) into pieces on which every branch head of g
 * is resolved to one smooth branch (resolve_at at an interior test point, as
 * the integrator does with the integrand); each branch is solved by Solve and
 * only its roots strictly inside its own piece are kept -- a root of the
 * x - 1 branch of Abs[x] - 1 that lies at x = -1 belongs to the other piece,
 * whose branch is -x - 1.  g's breakpoints themselves are collected by the
 * caller's recursion into g.  Nested heads recurse (resolve_at resolves every
 * level), so Abs[Abs[Abs[x] - 1] - 1/2] solves the same way.  Any undecided
 * order, branch or root marks s incomplete. */
static void solve_roots_piecewise(const Expr* g, const Expr* x, const Expr* a,
                                  const Expr* b, BPSet* s) {
    BPSet inner; bp_init(&inner);
    collect_breakpoints(g, x, a, b, &inner);
    if (inner.incomplete) { bp_free(&inner); s->incomplete = true; return; }
    /* interior breakpoints of g, in proved increasing order */
    int n = 0;
    Expr** pts = malloc(sizeof(Expr*) * (size_t)(inner.n + 2));
    pts[n++] = cp(a);
    for (int i = 0; i < inner.n; i++) {
        Expr* c = inner.pts[i];
        if (!(lt_bound(a, c, NULL) && lt_bound(c, b, NULL))) continue;
        int j = n;
        bool ok = true;
        while (j > 1) {
            if (lt_bound(c, pts[j - 1], NULL)) j--;
            else if (lt_bound(pts[j - 1], c, NULL)) break;
            else { ok = false; break; }          /* equal or undecided */
        }
        if (!ok) {
            if (!refine_true(mk_fn2("Equal", cp(c), cp(pts[j - 1])), NULL))
                s->incomplete = true;
            continue;
        }
        for (int k = n; k > j; k--) pts[k] = pts[k - 1];
        pts[j] = cp(c);
        n++;
    }
    pts[n++] = cp(b);
    bp_free(&inner);
    for (int i = 0; i + 1 < n && !s->incomplete; i++) {
        Expr* p = pts[i];
        Expr* q = pts[i + 1];
        bool pinf = is_pos_infinity(p) || is_neg_infinity(p);
        bool qinf = is_pos_infinity(q) || is_neg_infinity(q);
        Expr* m = (!pinf && !qinf)
            ? eval_take(mk_fn2("Divide", mk_fn2("Plus", cp(p), cp(q)), expr_new_integer(2)))
            : (!pinf) ? eval_take(mk_fn2("Plus", cp(p), expr_new_integer(1)))
            : (!qinf) ? eval_take(mk_fn2("Plus", cp(q), expr_new_integer(-1)))
            : expr_new_integer(0);
        bool ok = true;
        Expr* gi = resolve_at(g, x, m, NULL, &ok);
        expr_free(m);
        if (!ok || !gi) { if (gi) expr_free(gi); s->incomplete = true; break; }
        Expr* gs = eval_take(gi);
        BPSet r; bp_init(&r);
        if (contains_symbol(gs, x)) solve_roots(gs, x, p, q, &r);
        expr_free(gs);
        if (r.incomplete) s->incomplete = true;
        for (int k = 0; k < r.n; k++)
            if (lt_bound(p, r.pts[k], NULL) && lt_bound(r.pts[k], q, NULL))
                bp_add(s, cp(r.pts[k]));
        bp_free(&r);
    }
    for (int i = 0; i < n; i++) expr_free(pts[i]);
    free(pts);
}

/* Breakpoints contributed by a condition `cond` (relational boundaries). */
static void collect_condition_boundaries(const Expr* cond, const Expr* x,
                                         const Expr* a, const Expr* b, BPSet* s) {
    if (!cond || cond->type != EXPR_FUNCTION) return;
    const char* h = cond->data.function.head->type == EXPR_SYMBOL
                      ? cond->data.function.head->data.symbol.name : "";
    if ((h == SYM_Less || h == SYM_LessEqual ||
         h == SYM_Greater || h == SYM_GreaterEqual ||
         h == SYM_Equal || h == SYM_Unequal) &&
        cond->data.function.arg_count >= 2) {
        /* A chained relation Less[e0, e1, e2] (1/2 < x < 1, as WaveletPsi
         * builds it) bounds at every consecutive pair; only the two-argument
         * form used to count, so the chain contributed no breakpoint. */
        for (size_t i = 0; i + 1 < cond->data.function.arg_count; i++) {
            Expr* diff = mk_fn2("Plus", cp(cond->data.function.args[i]),
                                neg_of(cp(cond->data.function.args[i + 1])));
            if (contains_symbol(diff, x)) solve_roots(diff, x, a, b, s);
            expr_free(diff);
        }
        return;
    }
    /* Inequality[e0, op1, e1, op2, e2, ...] (0 <= x < 1): the boundaries are
     * the consecutive pairs e_i == e_(i+1). Its arguments are bare expressions
     * and operator SYMBOLS, so the generic recursion below finds none, and the
     * whole interval was integrated on a single branch (Integrate[Piecewise[
     * {{1, 0 <= x < 1}}], {x, -1, 2}] was 3). */
    if (h == SYM_Inequality) {
        size_t n = cond->data.function.arg_count;
        for (size_t i = 0; i + 2 < n; i += 2) {
            Expr* diff = mk_fn2("Plus", cp(cond->data.function.args[i]),
                                neg_of(cp(cond->data.function.args[i + 2])));
            if (contains_symbol(diff, x)) solve_roots(diff, x, a, b, s);
            expr_free(diff);
        }
        return;
    }
    /* And / Or / Not: recurse into the pieces. */
    for (size_t i = 0; i < cond->data.function.arg_count; i++)
        collect_condition_boundaries(cond->data.function.args[i], x, a, b, s);
}

/* Integer-step heads (Integrate#6): Floor, Ceiling, IntegerPart,
 * FractionalPart and Round of an argument linear in x jump where the argument
 * crosses an integer (a half-integer for Round). */
static bool is_step_head(const char* h) {
    return h == SYM_Floor || h == SYM_Ceiling || h == SYM_IntegerPart ||
           h == SYM_FractionalPart || h == SYM_Round;
}

#define STEP_MAX_JUMPS 2048

/* The jumps of a step head h of a non-linear g on a finite numeric [a, b]
 * (audit B06 Floor[x^2], B33 Floor[1/x]): g is continuous there (no zero of
 * its denominator in [a, b]), so its values fill [lo, hi], the extremes of g
 * at the ends and at the zeros of g' inside; the jumps are the solutions in
 * (a, b) of g == k for every integer k in [lo, hi] (k + 1/2 for Round).  Any
 * step that solve_roots cannot report completely, a pole, or too many jumps
 * marks the set incomplete. */
#define STEP_MAX_NONLINEAR_JUMPS 64
static void step_breakpoints_nonlinear(const char* h, const Expr* g, const Expr* x,
                                       const Expr* a, const Expr* b, BPSet* s) {
    double da, db;
    if (!num_double(a, &da) || !num_double(b, &db) || da == db) { s->incomplete = true; return; }
    if (da > db) { double t = da; da = db; db = t; }
    /* continuity: no zero of the denominator on the closed range */
    Expr* den = eval_take(mk_fn1("Denominator", mk_fn1("Together", cp((Expr*)g))));
    if (!den) { s->incomplete = true; return; }
    if (contains_symbol(den, x)) {
        BPSet poles; bp_init(&poles);
        Expr* lo_e = expr_new_real(da - 1e-9 * (1.0 + fabs(da)));
        Expr* hi_e = expr_new_real(db + 1e-9 * (1.0 + fabs(db)));
        solve_roots(den, x, lo_e, hi_e, &poles);
        bool bad = poles.incomplete;
        double eps = 1e-12 * (1.0 + fabs(da) + fabs(db));
        for (int i = 0; !bad && i < poles.n; i++) {
            double t;
            if (!num_double(poles.pts[i], &t)) bad = true;       /* undecided: refuse */
            else if (t >= da - eps && t <= db + eps) bad = true;  /* a pole on the range */
        }
        bp_free(&poles);
        expr_free(lo_e); expr_free(hi_e);
        if (bad) { expr_free(den); s->incomplete = true; return; }
    }
    expr_free(den);
    /* the range of g: its values at the ends and at its critical points */
    double lo, hi, v;
    if (!eval_real_at(g, x, da, &lo) || !eval_real_at(g, x, db, &hi)) { s->incomplete = true; return; }
    if (lo > hi) { double t = lo; lo = hi; hi = t; }
    /* the zeros of g' on the range are those of its numerator (g has no
     * pole there); a numerator free of x has none (Floor[1/x]) */
    Expr* dg = eval_take(mk_fn1("Numerator", mk_fn1("Together",
                   mk_fn2("D", cp((Expr*)g), cp((Expr*)x)))));
    BPSet crit; bp_init(&crit);
    if (dg && contains_symbol(dg, x)) solve_roots(dg, x, a, b, &crit);
    if (dg) expr_free(dg);
    bool ok = !crit.incomplete;
    for (int i = 0; ok && i < crit.n; i++) {
        double t;
        if (!num_double(crit.pts[i], &t) || !eval_real_at(g, x, t, &v)) { ok = false; break; }
        if (t <= da || t >= db) continue;
        if (v < lo) lo = v;
        if (v > hi) hi = v;
    }
    bp_free(&crit);
    if (!ok) { s->incomplete = true; return; }
    double off = (h == SYM_Round) ? 0.5 : 0.0;
    double k0 = ceil(lo - off), k1 = floor(hi - off);
    if (k1 - k0 + 1.0 > STEP_MAX_NONLINEAR_JUMPS) { s->incomplete = true; return; }
    for (double k = k0; k <= k1; k += 1.0) {
        Expr* kk = h == SYM_Round
            ? mk_fn2("Plus", expr_new_integer((int64_t)k),
                     mk_fn2("Rational", expr_new_integer(1), expr_new_integer(2)))
            : expr_new_integer((int64_t)k);
        Expr* d = eval_take(mk_fn2("Plus", cp((Expr*)g), neg_of(kk)));
        if (d) { solve_roots(d, x, a, b, s); expr_free(d); }
        else s->incomplete = true;
    }
}

/* The jumps of a step head h of g = c1 x + c0 on a finite numeric [a, b]:
 * x = (k - c0)/c1 for every integer k (k + 1/2 for Round) between g(a) and
 * g(b).  A non-linear argument, a non-numeric range or too many jumps marks
 * the set incomplete. */
static void step_breakpoints(const char* h, const Expr* g, const Expr* x,
                             const Expr* a, const Expr* b, BPSet* s) {
    double da, db;
    Expr* zero = expr_new_integer(0);
    Expr* one = expr_new_integer(1);
    /* a probe: g(0) of a non-linear g may be 1/0 (Floor[1/x]), which must
     * not surface as Power::infy */
    arith_warnings_mute_push();
    Expr* c0 = subst(g, x, zero);
    Expr* g1 = subst(g, x, one);
    Expr* c1 = eval_take(mk_fn2("Plus", g1, neg_of(cp(c0))));
    /* linear: g == c1 x + c0 identically */
    Expr* lin = eval_take(mk_fn1("Expand", mk_fn2("Plus", cp((Expr*)g),
                    neg_of(mk_fn2("Plus", mk_fn2("Times", cp(c1), cp((Expr*)x)), cp(c0))))));
    arith_warnings_mute_pop();
    bool linear = lin && lin->type == EXPR_INTEGER && lin->data.integer == 0;
    if (lin) expr_free(lin);
    double dc0, dc1;
    if (!linear) {
        expr_free(zero); expr_free(one); expr_free(c0); expr_free(c1);
        step_breakpoints_nonlinear(h, g, x, a, b, s);
        return;
    }
    if (!num_double(a, &da) || !num_double(b, &db) ||
        !num_double(c0, &dc0) || !num_double(c1, &dc1) || dc1 == 0.0 ||
        contains_symbol(c1, x) || contains_symbol(c0, x)) {
        s->incomplete = true;
    } else {
        double ga = dc1 * da + dc0, gb = dc1 * db + dc0;
        double lo = ga < gb ? ga : gb, hi = ga < gb ? gb : ga;
        double off = (h == SYM_Round) ? 0.5 : 0.0;
        double k0 = ceil(lo - off), k1 = floor(hi - off);
        if (k1 - k0 > STEP_MAX_JUMPS) {
            s->incomplete = true;
        } else {
            for (double k = k0; k <= k1; k += 1.0) {
                /* x = (k + off - c0)/c1, exactly */
                Expr* kk = h == SYM_Round
                    ? mk_fn2("Plus", expr_new_integer((int64_t)k), mk_fn2("Rational", expr_new_integer(1), expr_new_integer(2)))
                    : expr_new_integer((int64_t)k);
                Expr* xk = eval_take(mk_fn2("Times", mk_fn2("Plus", kk, neg_of(cp(c0))),
                                            mk_fn2("Power", cp(c1), expr_new_integer(-1))));
                if (xk) bp_add(s, xk);
            }
        }
    }
    expr_free(zero); expr_free(one); expr_free(c0); expr_free(c1);
}

/* Walk the integrand, collecting every branch-switch breakpoint in x.  A
 * fractional-power radical Power[g, p] contributes the real zeros of its
 * radicand g: the radical is smooth except where g vanishes, so those zeros are
 * kink points exactly like an Abs argument's zeros. */
static void collect_breakpoints(const Expr* e, const Expr* x, const Expr* a,
                                const Expr* b, BPSet* s) {
    if (!e || e->type != EXPR_FUNCTION) return;
    const char* h = e->data.function.head->type == EXPR_SYMBOL
                      ? e->data.function.head->data.symbol.name : "";
    size_t n = e->data.function.arg_count;
    if ((h == SYM_Abs || h == SYM_Sign || h == SYM_Ramp ||
         h == SYM_HeavisideTheta || h == SYM_UnitStep) &&
        n == 1 && contains_symbol(e->data.function.args[0], x)) {
        solve_roots(e->data.function.args[0], x, a, b, s);
    } else if (is_step_head(h) && n == 1 && contains_symbol(e->data.function.args[0], x)) {
        step_breakpoints(h, e->data.function.args[0], x, a, b, s);
    } else if ((h == SYM_Min || h == SYM_Max) && n >= 2) {
        for (size_t i = 0; i < n; i++)
            for (size_t j = i + 1; j < n; j++) {
                Expr* d = mk_fn2("Plus", cp(e->data.function.args[i]),
                                 neg_of(cp(e->data.function.args[j])));
                if (contains_symbol(d, x)) solve_roots(d, x, a, b, s);
                expr_free(d);
            }
    } else if (h == SYM_Piecewise && n >= 1 &&
               head_name_is(e->data.function.args[0], "List")) {
        Expr* clauses = e->data.function.args[0];
        for (size_t i = 0; i < clauses->data.function.arg_count; i++) {
            Expr* cl = clauses->data.function.args[i];
            if (head_name_is(cl, "List") && cl->data.function.arg_count == 2)
                collect_condition_boundaries(cl->data.function.args[1], x, a, b, s);
        }
    }
    /* Recurse into head + args to catch nested / product forms. */
    collect_breakpoints(e->data.function.head, x, a, b, s);
    for (size_t i = 0; i < n; i++)
        collect_breakpoints(e->data.function.args[i], x, a, b, s);
}

/* Does `e` contain a genuine branch-defining head (Abs/Sign/step/Min/Max/
 * Piecewise) with an x-dependent argument? */
static bool has_branch_head(const Expr* e, const Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const char* h = e->data.function.head->type == EXPR_SYMBOL
                      ? e->data.function.head->data.symbol.name : "";
    size_t n = e->data.function.arg_count;
    if ((h == SYM_Abs || h == SYM_Sign || h == SYM_Ramp ||
         h == SYM_HeavisideTheta || h == SYM_UnitStep ||
         h == SYM_Min || h == SYM_Max ||
         h == SYM_Piecewise || is_step_head(h)) && contains_symbol(e, x))
        return true;
    if (has_branch_head(e->data.function.head, x)) return true;
    for (size_t i = 0; i < n; i++)
        if (has_branch_head(e->data.function.args[i], x)) return true;
    return false;
}

/* Does `e` contain a fractional-power radical Power[g, p] of an x-dependent
 * radicand?  Cheap structural gate for whether radical normalization is worth
 * attempting. */
static bool has_sqrt_of_x(const Expr* e, const Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_name_is(e, "Power") && e->data.function.arg_count == 2 &&
        is_frac_exponent(e->data.function.args[1]) &&
        contains_symbol(e->data.function.args[0], x))
        return true;
    if (has_sqrt_of_x(e->data.function.head, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_sqrt_of_x(e->data.function.args[i], x)) return true;
    return false;
}

/* Rewrite each fractional-power radical Power[g, p] of an x-dependent radicand
 * to its Abs normal form when g is a perfect square: a real integration
 * variable makes Simplify turn Sqrt[1 - Cos[2x]] into Sqrt[2] Abs[Sin x], which
 * the Abs branch machinery below integrates exactly.  A non-square radical
 * (Sqrt[a^2 - x^2], ...) gains no Abs and is left untouched, so it falls
 * through to the ordinary cascade.  Only a result that actually introduces Abs
 * replaces the node, keeping this sound (Sqrt[g] = Abs[u] holds only for a real
 * u with u^2 = g). */
static Expr* normalize_radicals(const Expr* e, const Expr* x, const Expr* as) {
    if (!e) return NULL;
    if (e->type != EXPR_FUNCTION) return cp(e);
    if (head_name_is(e, "Power") && e->data.function.arg_count == 2 &&
        is_frac_exponent(e->data.function.args[1]) &&
        contains_symbol(e->data.function.args[0], x)) {
        Expr* real_x = mk_fn2("Element", cp(x), expr_new_symbol(SYM_Reals));
        Expr* real_as = as ? mk_fn2("And", real_x, cp(as)) : real_x;
        Expr* s = eval_take(mk_fn2("Simplify", cp(e), real_as));
        if (s && contains_head(s, "Abs")) return s;
        if (s) expr_free(s);
        /* fall through: keep the node, still normalize its children */
    }
    Expr* rh = normalize_radicals(e->data.function.head, x, as);
    size_t n = e->data.function.arg_count;
    Expr** ra = malloc(n * sizeof(Expr*));
    for (size_t i = 0; i < n; i++)
        ra[i] = normalize_radicals(e->data.function.args[i], x, as);
    Expr* out = expr_new_function(rh, ra, n);
    free(ra);
    return out;
}

/* Does `e` contain any branch-defining head with an x-dependent argument? */
static bool has_target(const Expr* e, const Expr* x) {
    return has_branch_head(e, x);
}

/* ---- branch resolution at an interior test point ------------------------ */

/* Compare ei vs ej at x = m under `as`: -1 (<), 0 (==), 1 (>), 2 undecidable. */
static int cmp_at(const Expr* ei, const Expr* ej, const Expr* x,
                  const Expr* m, const Expr* as) {
    Expr* im = subst(ei, x, m);
    Expr* jm = subst(ej, x, m);
    int r;
    if (refine_true(mk_fn2("Less", cp(im), cp(jm)), as)) r = -1;
    else if (refine_true(mk_fn2("Greater", cp(im), cp(jm)), as)) r = 1;
    else if (refine_true(mk_fn2("Equal", cp(im), cp(jm)), as)) r = 0;
    else r = 2;
    expr_free(im); expr_free(jm);
    return r;
}

static Expr* resolve_at(const Expr* e, const Expr* x, const Expr* m,
                        const Expr* as, bool* ok);

/* Abs/Sign/HeavisideTheta/UnitStep of `g` (already resolved; consumed). */
static Expr* resolve_unary(const char* h, Expr* g, const Expr* x,
                           const Expr* m, const Expr* as, bool* ok) {
    Expr* gm = subst(g, x, m);
    bool pos = refine_true(mk_fn2("Greater", cp(gm), expr_new_integer(0)), as);
    bool neg = pos ? false
                   : refine_true(mk_fn2("Less", cp(gm), expr_new_integer(0)), as);
    expr_free(gm);
    if (!pos && !neg) { expr_free(g); *ok = false; return NULL; }
    if (h == SYM_Abs) return pos ? g : neg_of(g);
    /* Ramp[g] = g UnitStep[g] (Ramp#2 of the 2026-11 audit) */
    if (h == SYM_Ramp) { if (pos) return g; expr_free(g); return expr_new_integer(0); }
    expr_free(g);
    if (h == SYM_Sign) return expr_new_integer(pos ? 1 : -1);
    /* HeavisideTheta / UnitStep */
    return expr_new_integer(pos ? 1 : 0);
}

/* Piecewise[clauses, default?] active branch at x = m. */
static Expr* resolve_piecewise(const Expr* e, const Expr* x, const Expr* m,
                               const Expr* as, bool* ok) {
    Expr* clauses = e->data.function.args[0];
    for (size_t i = 0; i < clauses->data.function.arg_count; i++) {
        Expr* cl = clauses->data.function.args[i];
        if (!head_name_is(cl, "List") || cl->data.function.arg_count != 2) {
            *ok = false; return NULL;
        }
        Expr* cond_m = subst(cl->data.function.args[1], x, m);
        bool t = refine_true(cp(cond_m), as);
        bool f = t ? false : refine_true(mk_fn1("Not", cp(cond_m)), as);
        expr_free(cond_m);
        if (t) return resolve_at(cl->data.function.args[0], x, m, as, ok);
        if (!f) { *ok = false; return NULL; }   /* condition undecidable here */
    }
    if (e->data.function.arg_count >= 2)
        return resolve_at(e->data.function.args[1], x, m, as, ok);
    return expr_new_integer(0);   /* Mathematica's Piecewise default */
}

/* Rewrite `e` to the single smooth branch active on the sub-interval whose
 * interior test point is `m`.  *ok is cleared when a branch cannot be proved. */
static Expr* resolve_at(const Expr* e, const Expr* x, const Expr* m,
                        const Expr* as, bool* ok) {
    if (!*ok) return NULL;
    if (!e || e->type != EXPR_FUNCTION) return cp(e);
    const char* h = e->data.function.head->type == EXPR_SYMBOL
                      ? e->data.function.head->data.symbol.name : "";
    size_t n = e->data.function.arg_count;

    if ((h == SYM_Abs || h == SYM_Sign || h == SYM_Ramp ||
         h == SYM_HeavisideTheta || h == SYM_UnitStep) &&
        n == 1 && contains_symbol(e->data.function.args[0], x)) {
        Expr* g = resolve_at(e->data.function.args[0], x, m, as, ok);
        if (!*ok) { if (g) expr_free(g); return NULL; }
        return resolve_unary(h, g, x, m, as, ok);
    }
    /* A step head is constant between its jumps: its value at the test point
     * (FractionalPart[g] = g - IntegerPart[g(m)]). */
    if (is_step_head(h) && n == 1 && contains_symbol(e->data.function.args[0], x)) {
        Expr* g = resolve_at(e->data.function.args[0], x, m, as, ok);
        if (!*ok) { if (g) expr_free(g); return NULL; }
        Expr* gm = subst(g, x, m);
        const char* vh = (h == SYM_FractionalPart) ? SYM_IntegerPart : h;
        Expr* v = eval_take(mk_fn1(vh, gm));
        if (!v || !expr_is_integer_like(v)) {
            if (v) expr_free(v);
            expr_free(g);
            *ok = false;
            return NULL;
        }
        if (h == SYM_FractionalPart) return mk_fn2("Plus", g, neg_of(v));
        expr_free(g);
        return v;
    }
    if ((h == SYM_Min || h == SYM_Max) && n >= 1 &&
        contains_symbol(e, x)) {
        bool want_max = (h == SYM_Max);
        size_t best = 0;
        for (size_t j = 1; j < n; j++) {
            int c = cmp_at(e->data.function.args[j], e->data.function.args[best],
                           x, m, as);
            if (c == 2) { *ok = false; return NULL; }
            if (( want_max && c > 0) || (!want_max && c < 0)) best = j;
        }
        return resolve_at(e->data.function.args[best], x, m, as, ok);
    }
    if (h == SYM_Piecewise && n >= 1 &&
        head_name_is(e->data.function.args[0], "List")) {
        return resolve_piecewise(e, x, m, as, ok);
    }

    /* Generic node: resolve head + args and rebuild. */
    Expr* rhead = resolve_at(e->data.function.head, x, m, as, ok);
    Expr** rargs = malloc(n * sizeof(Expr*));
    size_t built = 0;
    for (size_t i = 0; i < n && *ok; i++)
        rargs[built++] = resolve_at(e->data.function.args[i], x, m, as, ok);
    if (!*ok) {
        if (rhead) expr_free(rhead);
        for (size_t i = 0; i < built; i++) if (rargs[i]) expr_free(rargs[i]);
        free(rargs);
        return NULL;
    }
    Expr* out = expr_new_function(rhead, rargs, n);
    free(rargs);
    return out;
}

/* ---- the integrator ----------------------------------------------------- */

/* Integrate[piece, {x, p, q}, Assumptions -> as] -> value, or NULL if it does
 * not close to an x-free, Integrate-free result. */
static Expr* integrate_piece(const Expr* piece, const Expr* x,
                             const Expr* p, const Expr* q, const Expr* as) {
    /* On a sub-interval provably in x <= 0, a resolved Abs branch leaves a
     * (-x)^a factor that the indefinite power rule rewrites to the principal
     * branch (-1)^a x^a = E^(I Pi a) x^a -- complex for x < 0, which corrupts a
     * real integral (e.g. Integrate[Sign[x] Abs[x]^a, {x,-1,1}] should be 0).
     * Reflect x -> -x so the radicand stays positive and the branch stays real:
     * Integrate[f, {x,p,q}] == Integrate[f /. x->-x, {x,-q,-p}].  The reflected
     * interval is in x >= 0. */
    const Expr* ip = piece; const Expr* ix = x; const Expr* ip_lo = p; const Expr* ip_hi = q;
    Expr* rpiece = NULL; Expr* rlo = NULL; Expr* rhi = NULL;
    if (refine_true(mk_fn2("LessEqual", cp(q), expr_new_integer(0)), as)) {
        Expr* negx = neg_of(cp(x));            /* subst borrows its value */
        rpiece = subst(piece, x, negx);
        expr_free(negx);
        rlo = eval_take(neg_of(cp(q)));
        rhi = eval_take(neg_of(cp(p)));
        ip = rpiece; ip_lo = rlo; ip_hi = rhi;
    }

    Expr* spec = mk_fn("List", (Expr*[]){ cp(ix), cp(ip_lo), cp(ip_hi) }, 3);
    Expr* call;
    if (as) {
        Expr* opt = mk_fn2("Rule", expr_new_symbol(SYM_Assumptions), cp(as));
        call = mk_fn("Integrate", (Expr*[]){ cp(ip), spec, opt }, 3);
    } else {
        call = mk_fn("Integrate", (Expr*[]){ cp(ip), spec }, 2);
    }
    if (rpiece) expr_free(rpiece);
    if (rlo) expr_free(rlo);
    if (rhi) expr_free(rhi);
    Expr* v = eval_take(call);
    if (!v) return NULL;
    if (contains_head(v, "Integrate") || contains_symbol(v, x)) {
        expr_free(v); return NULL;
    }
    return v;
}

/* Integrate[f, {x, a, Infinity}] for f = E^(lam x) P(x) with P periodic of
 * period T and Re[lam] < 0:
 *     Integral_a^Infinity f = Integral_a^(a+T) f / (1 - E^(lam T)),
 * the sum over periods of a geometric series (each period is the first one
 * times E^(lam k T)).  P may carry Abs/Sign/step heads whose breakpoints form
 * an infinite periodic family (Abs[Sin[a x]]), which the piece-by-piece path
 * cannot enumerate; the single period [a, a + T] it can.  NULL unless the
 * shape is certified: lam from the exponential factors (x-linear exponents),
 * P(x + T) - P(x) == 0 by PossibleZeroQ, Re[lam] < 0 under the assumptions,
 * and the one-period integral closes. */
static void collect_exp_rate(const Expr* e, const Expr* x, Expr** acc, bool* ok) {
    if (!e || e->type != EXPR_FUNCTION) return;
    if (head_name_is(e, "Times")) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            collect_exp_rate(e->data.function.args[i], x, acc, ok);
        return;
    }
    if (head_name_is(e, "Power") && e->data.function.arg_count == 2 &&
        sym_is(e->data.function.args[0], "E") &&
        contains_symbol(e->data.function.args[1], x)) {
        Expr* c = eval_take(mk_fn2("Coefficient", cp(e->data.function.args[1]), cp((Expr*)x)));
        Expr* rest = eval_take(mk_fn1("Expand", mk_fn2("Plus", cp(e->data.function.args[1]),
                                     neg_of(mk_fn2("Times", cp(c), cp((Expr*)x))))));
        if (!c || !rest || contains_symbol(c, x) || contains_symbol(rest, x)) *ok = false;
        else *acc = eval_take(mk_fn2("Plus", *acc, cp(c)));
        if (c) expr_free(c);
        if (rest) expr_free(rest);
    }
}

static bool has_free_param(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL)
        return !(sym_is(e, "Pi") || sym_is(e, "E") || sym_is(e, "I"));
    if (e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_free_param(e->data.function.args[i])) return true;
    return false;
}
static size_t leaf_count(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return 1;
    size_t n = 1;
    for (size_t i = 0; i < e->data.function.arg_count; i++) n += leaf_count(e->data.function.args[i]);
    return n;
}

static Expr* periodic_exponential_halfline(const Expr* f, const Expr* x, const Expr* a,
                                           const Expr* b, const Expr* T_in,
                                           const Expr* assumptions) {
    if (!is_pos_infinity((Expr*)b) || is_neg_infinity((Expr*)a) || contains_symbol(a, x))
        return NULL;
    /* T > 0 (a symbolic period |2 Pi/a| is refined under the assumptions) */
    Expr* Tp = eval_take(assumptions ? mk_fn2("Refine", mk_fn1("Abs", cp(T_in)), cp((Expr*)assumptions))
                                     : mk_fn1("Abs", cp(T_in)));
    if (!Tp || !refine_true(mk_fn2("Greater", cp(Tp), expr_new_integer(0)), assumptions)) {
        if (Tp) expr_free(Tp);
        return NULL;
    }
    Expr* T = Tp;   /* owned from here: freed on every exit below */
    Expr* lam = expr_new_integer(0);
    bool ok = true;
    collect_exp_rate(f, x, &lam, &ok);
    if (!ok || (lam->type == EXPR_INTEGER && lam->data.integer == 0)) {
        expr_free(lam); expr_free(T); return NULL;
    }
    /* Re[lam] < 0 over the whole region */
    Expr* neg = mk_fn2("Less", mk_fn1("Re", cp(lam)), expr_new_integer(0));
    if (!refine_true(neg, assumptions)) { expr_free(lam); expr_free(T); return NULL; }
    Expr* P = eval_take(mk_fn2("Times", cp((Expr*)f),
                  mk_fn2("Power", mk_sym("E"), neg_of(mk_fn2("Times", cp(lam), cp((Expr*)x))))));
    Expr* xT = eval_take(mk_fn2("Plus", cp((Expr*)x), cp(T)));
    Expr* shifted = subst(P, x, xT);
    expr_free(xT);
    Expr* diff = eval_take(mk_fn1("PossibleZeroQ", mk_fn2("Plus", shifted, neg_of(cp(P)))));
    bool periodic = diff && sym_is(diff, "True");
    if (diff) expr_free(diff);
    expr_free(P);
    if (!periodic) { expr_free(lam); expr_free(T); return NULL; }
    Expr* top = eval_take(mk_fn2("Plus", cp((Expr*)a), cp(T)));
    /* the one-period integral through the full Integrate: its breakpoints on
     * the finite [a, a + T] enumerate, so the branch machinery closes it */
    Expr* spec = mk_fn3("List", cp((Expr*)x), cp((Expr*)a), top);
    Expr* call = assumptions
        ? expr_new_function(mk_sym("Integrate"), (Expr*[]){ cp((Expr*)f), spec,
              mk_fn2("Rule", mk_sym("Assumptions"), cp((Expr*)assumptions)) }, 3)
        : mk_fn2("Integrate", cp((Expr*)f), spec);
    Expr* one = eval_take(mk_fn1("Quiet", call));
    if (!one || contains_head(one, "Integrate") || contains_symbol(one, x)) {
        if (one) expr_free(one);
        expr_free(lam); expr_free(T); return NULL;
    }
    Expr* den = mk_fn2("Plus", expr_new_integer(1),
                       neg_of(mk_fn2("Power", mk_sym("E"), mk_fn2("Times", lam, cp(T)))));
    Expr* v = eval_take(mk_fn2("Times", one, mk_fn2("Power", den, expr_new_integer(-1))));
    Expr* sv = v ? eval_take(mk_fn1("Quiet", assumptions
                       ? mk_fn2("Simplify", v, cp((Expr*)assumptions))
                       : mk_fn1("Simplify", v))) : NULL;
    /* A parameter-free value carries E^((c - I) Pi)-type factors from the
     * period boundary; ComplexExpand collapses them.  Kept only if it is the
     * same number and no larger. */
    if (sv && contains_head(sv, "Complex") && !has_free_param(sv)) {
        Expr* ce = eval_take(mk_fn1("Quiet", mk_fn1("Simplify", mk_fn1("ComplexExpand", cp(sv)))));
        Expr* dz = ce ? eval_take(mk_fn1("PossibleZeroQ", mk_fn2("Plus", cp(ce), neg_of(cp(sv))))) : NULL;
        if (ce && dz && sym_is(dz, "True") && leaf_count(ce) <= leaf_count(sv)) {
            expr_free(sv); sv = ce; ce = NULL;
        }
        if (ce) expr_free(ce);
        if (dz) expr_free(dz);
    }
    expr_free(T);
    return sv;
}

/* Does `e` hold a Boole[c] whose condition depends on x? */
/* Is e Mod[g, m] with g depending on x and m a nonzero real number? */
static bool is_mod_of_x(const Expr* e, const Expr* x) {
    double m;
    return head_name_is(e, "Mod") && e->data.function.arg_count == 2 &&
           contains_symbol(e->data.function.args[0], x) &&
           num_double(e->data.function.args[1], &m) && m != 0.0;
}

/* Does `e` hold Boole[c], If[c, t, f] or Mod[g, m] in x (the heads
 * boole_to_piecewise rewrites)? */
static bool has_boole_of_x(const Expr* e, const Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    size_t n = e->data.function.arg_count;
    if (((head_name_is(e, "Boole") && n == 1) || (head_name_is(e, "If") && n == 3)) &&
        contains_symbol(e->data.function.args[0], x))
        return true;
    if (is_mod_of_x(e, x)) return true;
    if (has_boole_of_x(e->data.function.head, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_boole_of_x(e->data.function.args[i], x)) return true;
    return false;
}

/* Boole[c] -> Piecewise[{{1, c}}, 0], If[c, t, f] -> Piecewise[{{t, c}}, f]
 * (audit B12, B40) and Mod[g, m] -> g - m Floor[g/m] (B36), everywhere: the
 * same function, in the form whose breakpoints this method already reads off
 * a condition or a step head.  If is HoldRest, so its branches arrive
 * unevaluated and are evaluated as Piecewise values. */
static Expr* boole_to_piecewise(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return cp(e);
    if (head_name_is(e, "Boole") && e->data.function.arg_count == 1) {
        Expr* clause = mk_fn2("List", expr_new_integer(1), cp(e->data.function.args[0]));
        return mk_fn2("Piecewise", mk_fn1("List", clause), expr_new_integer(0));
    }
    if (head_name_is(e, "If") && e->data.function.arg_count == 3) {
        Expr* clause = mk_fn2("List", boole_to_piecewise(e->data.function.args[1]),
                              boole_to_piecewise(e->data.function.args[0]));
        return mk_fn2("Piecewise", mk_fn1("List", clause),
                      boole_to_piecewise(e->data.function.args[2]));
    }
    if (head_name_is(e, "Mod") && e->data.function.arg_count == 2) {
        double m;
        if (num_double(e->data.function.args[1], &m) && m != 0.0) {
            Expr* g = boole_to_piecewise(e->data.function.args[0]);
            Expr* md = cp(e->data.function.args[1]);
            Expr* fl = mk_fn1("Floor", mk_fn2("Times", cp(g),
                                              mk_fn2("Power", cp(md), expr_new_integer(-1))));
            return mk_fn2("Plus", g, neg_of(mk_fn2("Times", md, fl)));
        }
    }
    size_t n = e->data.function.arg_count;
    Expr* out = expr_new_function(boole_to_piecewise(e->data.function.head), NULL, n);
    for (size_t i = 0; i < n; i++) out->data.function.args[i] = boole_to_piecewise(e->data.function.args[i]);
    return out;
}

/* Does `e` hold a head of the box / triangle / clip family (pw_family_rules)
 * with an x-dependent argument? */
static bool has_family_head(const Expr* e, const Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if ((head_name_is(e, "UnitBox") || head_name_is(e, "HeavisidePi") ||
         head_name_is(e, "UnitTriangle") || head_name_is(e, "HeavisideLambda") ||
         head_name_is(e, "Clip")) && contains_symbol(e, x))
        return true;
    if (has_family_head(e->data.function.head, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_family_head(e->data.function.args[i], x)) return true;
    return false;
}

/* The box / triangle / clip family in the branch heads this method reads,
 * each equal to the original except on a finite set (which no integral sees):
 *   UnitBox[u], HeavisidePi[u]           -> UnitStep[u + 1/2] - UnitStep[u - 1/2]
 *   UnitTriangle[u], HeavisideLambda[u]  -> Ramp[1 - Abs[u]]
 *   Clip[u], Clip[u, {lo, hi}]           -> Max[-1, Min[u, 1]], Max[lo, Min[u, hi]]
 * and the multi-argument UnitBox / UnitTriangle / HeavisidePi /
 * HeavisideLambda as the product over their arguments.  The nested Abs of the
 * triangle is what solve_roots_piecewise solves. */
static Expr* pw_family_rules(void) {
    static Expr* rules = NULL;
    if (!rules)
        rules = parse_expression(
            "{(UnitBox | HeavisidePi)[Integrate`PW`u_] :> "
            "   UnitStep[Integrate`PW`u + 1/2] - UnitStep[Integrate`PW`u - 1/2], "
            " (UnitTriangle | HeavisideLambda)[Integrate`PW`u_] :> Ramp[1 - Abs[Integrate`PW`u]], "
            " (Integrate`PW`h : UnitBox | HeavisidePi | UnitTriangle | HeavisideLambda)"
            "   [Integrate`PW`u_, Integrate`PW`v__] :> "
            "   Integrate`PW`h[Integrate`PW`u] Integrate`PW`h[Integrate`PW`v], "
            " Clip[Integrate`PW`u_] :> Max[-1, Min[Integrate`PW`u, 1]], "
            " Clip[Integrate`PW`u_, {Integrate`PW`lo_, Integrate`PW`hi_}] :> "
            "   Max[Integrate`PW`lo, Min[Integrate`PW`u, Integrate`PW`hi]]}");
    return rules;
}

/* ---- case split on an undecided breakpoint (issue #260) ----------------
 *
 * Integrate[UnitStep[1 - x], {x, 0, t}, Assumptions -> t > 0]: where the
 * breakpoint 1 lies against t is not decided, so neither the split nor the
 * branch of a single piece can be chosen.  The breakpoint c lies in exactly one
 * of four configurations, each a conjunction of order relations:
 *     a < c < b          (interior)
 *     b < c < a          (interior of a reversed range)
 *     c <= a && c <= b   (below both bounds)
 *     c >= a && c >= b   (above both bounds)
 * Each configuration not refuted by the assumptions is integrated with it
 * added to them -- c is then decided -- and the values are combined into a
 * Piecewise over the configurations (the last one its default: together they
 * cover every real placement).  Any configuration that does not close leaves
 * the integral unevaluated.  The breakpoints already split on are kept on a
 * stack: one still undecided under its own configuration declines instead of
 * splitting again, so the recursion is bounded by the number of breakpoints. */

#define PW_SPLIT_MAX 64
static int g_pw_split_n = 0;                 /* a TimeConstrained unwind counter */
static const Expr* g_pw_split_pts[PW_SPLIT_MAX];

/* True when Refine[cond, as] is False: the configuration cannot occur. */
static bool pw_refuted(const Expr* cond, const Expr* as) {
    Expr* call = as ? mk_fn2("Refine", cp(cond), cp(as)) : mk_fn1("Refine", cp(cond));
    Expr* r = eval_take(call);
    bool f = sym_is(r, "False");
    if (r) expr_free(r);
    return f;
}

/* A configuration condition in its simplest form: Simplify merges the order
 * relations (c <= 0 && c <= 3 is c <= 0), then Refine drops what the
 * assumptions already imply.  Consumes cond. */
static Expr* pw_tidy_condition(Expr* cond, const Expr* as) {
    Expr* s = eval_take(mk_fn1("Simplify", cond));
    if (!as) return s;
    return eval_take(mk_fn2("Refine", s, cp(as)));
}

/* -v, with the sign taken into each value of a Piecewise (Simplify leaves
 * -Piecewise[...] as it is). */
static Expr* pw_negate(Expr* v) {
    if (head_name_is(v, "Piecewise") && v->data.function.arg_count >= 1 &&
        head_name_is(v->data.function.args[0], "List")) {
        Expr* rl = v->data.function.args[0];
        size_t n = rl->data.function.arg_count;
        Expr** rows = malloc((n ? n : 1) * sizeof(Expr*));
        for (size_t j = 0; j < n; j++) {
            Expr* r = rl->data.function.args[j];
            rows[j] = (head_name_is(r, "List") && r->data.function.arg_count == 2)
                ? mk_fn2("List", eval_take(neg_of(cp(r->data.function.args[0]))),
                         cp(r->data.function.args[1]))
                : cp(r);
        }
        Expr* d = v->data.function.arg_count >= 2
                ? eval_take(neg_of(cp(v->data.function.args[1]))) : expr_new_integer(0);
        Expr* out = mk_fn2("Piecewise", expr_new_function(expr_new_symbol(SYM_List), rows, n), d);
        free(rows);
        expr_free(v);
        return eval_take(out);
    }
    return eval_take(neg_of(v));
}

/* The integral as a Piecewise over the configurations conds[0..n) -- order
 * relations that together cover every real placement -- each integrated with
 * it added to the assumptions.  `key` names the decision being split (a
 * breakpoint, or the pair of bounds for the orientation) for the stack that
 * bounds the recursion.  Consumes conds[]. */
static Expr* pw_split_cases(const Expr* f, const Expr* x, const Expr* a, const Expr* b,
                            Expr** conds, int n, const Expr* key, const Expr* as) {
    bool stacked = false;
    for (int i = 0; i < g_pw_split_n; i++)
        if (expr_eq(g_pw_split_pts[i], key)) stacked = true;
    if (stacked || g_pw_split_n >= PW_SPLIT_MAX) {
        for (int k = 0; k < n; k++) expr_free(conds[k]);
        return NULL;
    }
    Expr** vals = calloc((size_t)n, sizeof(Expr*));
    Expr** shown = calloc((size_t)n, sizeof(Expr*));
    bool ok = true;
    int live = 0;
    g_pw_split_pts[g_pw_split_n++] = key;
    for (int k = 0; k < n && ok; k++) {
        if (!conds[k] || pw_refuted(conds[k], as)) continue;
        Expr* as2 = as ? mk_fn2("And", cp(as), cp(conds[k])) : cp(conds[k]);
        vals[k] = integrate_piecewise_try((Expr*)f, (Expr*)x, (Expr*)a, (Expr*)b, as2);
        if (!vals[k]) ok = false;
        else {
            /* the configuration as the user's assumptions state it (1 < t) */
            shown[k] = pw_tidy_condition(cp(conds[k]), as);
            live++;
        }
        expr_free(as2);
    }
    g_pw_split_n--;
    Expr* out = NULL;
    if (ok && live > 0) {
        /* Rows in first-match order.  A configuration whose value is itself a
         * Piecewise (a further undecided breakpoint) contributes its rows with
         * the configuration conjoined, then its default under the
         * configuration alone; the last configuration's rows need no
         * conjunct, since every earlier configuration has been matched. */
        int last = -1;
        size_t cap = 0;
        for (int k = 0; k < n; k++) if (vals[k]) {
            last = k;
            cap += 1 + (head_name_is(vals[k], "Piecewise") && vals[k]->data.function.arg_count >= 1
                        ? vals[k]->data.function.args[0]->data.function.arg_count : 0);
        }
        Expr** rows = malloc((cap ? cap : 1) * sizeof(Expr*));
        size_t nrows = 0;
        Expr* deflt = NULL;
        for (int k = 0; k < n; k++) {
            if (!vals[k]) continue;
            Expr* v = vals[k];
            bool inner = head_name_is(v, "Piecewise") && v->data.function.arg_count >= 1 &&
                         head_name_is(v->data.function.args[0], "List");
            if (inner) {
                Expr* rl = v->data.function.args[0];
                for (size_t j = 0; j < rl->data.function.arg_count; j++) {
                    Expr* r = rl->data.function.args[j];
                    if (!head_name_is(r, "List") || r->data.function.arg_count != 2) continue;
                    Expr* cnd = k == last ? cp(r->data.function.args[1])
                              : pw_tidy_condition(mk_fn2("And", cp(shown[k]),
                                                         cp(r->data.function.args[1])), as);
                    rows[nrows++] = mk_fn2("List", cp(r->data.function.args[0]), cnd);
                }
                Expr* d = v->data.function.arg_count >= 2 ? cp(v->data.function.args[1])
                                                          : expr_new_integer(0);
                if (k == last) deflt = d;
                else rows[nrows++] = mk_fn2("List", d, cp(shown[k]));
            } else if (k == last) {
                deflt = cp(v);
            } else {
                rows[nrows++] = mk_fn2("List", cp(v), cp(shown[k]));
            }
        }
        /* A trailing row with the default's value is the default (first
         * match): drop it, so the orientation split of a range whose two sides
         * agree leaves no trace. */
        while (nrows > 0) {
            Expr* r = rows[nrows - 1];
            Expr* vd = eval_take(mk_fn1("Simplify", mk_fn2("Subtract",
                                         cp(r->data.function.args[0]), cp(deflt))));
            bool same = vd->type == EXPR_INTEGER && vd->data.integer == 0;
            expr_free(vd);
            if (!same) break;
            expr_free(r);
            nrows--;
        }
        Expr* pw = nrows == 0 ? deflt
                 : mk_fn2("Piecewise", expr_new_function(expr_new_symbol(SYM_List), rows, nrows),
                          deflt);
        free(rows);
        out = eval_take(mk_fn1("Quiet", as ? mk_fn2("Simplify", pw, cp(as))
                                            : mk_fn1("Simplify", pw)));
    }
    for (int k = 0; k < n; k++) {
        if (conds[k]) expr_free(conds[k]);
        if (vals[k]) expr_free(vals[k]);
        if (shown[k]) expr_free(shown[k]);
    }
    free(vals); free(shown);
    return out;
}

/* The four placements of the breakpoint c against [a, b] (see above). */
static Expr* pw_split_on_breakpoint(const Expr* f, const Expr* x, const Expr* a,
                                    const Expr* b, const Expr* c, const Expr* as) {
    /* The interior configurations need the orientation they name. */
    bool fwd_refuted = refine_true(mk_fn2("LessEqual", cp(b), cp(a)), as);
    bool rev_refuted = refine_true(mk_fn2("LessEqual", cp(a), cp(b)), as);
    Expr* conds[4] = {
        fwd_refuted ? NULL :
        mk_fn2("And", mk_fn2("Less", cp(a), cp(c)), mk_fn2("Less", cp(c), cp(b))),
        rev_refuted ? NULL :
        mk_fn2("And", mk_fn2("Less", cp(b), cp(c)), mk_fn2("Less", cp(c), cp(a))),
        mk_fn2("And", mk_fn2("LessEqual", cp(c), cp(a)), mk_fn2("LessEqual", cp(c), cp(b))),
        mk_fn2("And", mk_fn2("GreaterEqual", cp(c), cp(a)), mk_fn2("GreaterEqual", cp(c), cp(b))),
    };
    return pw_split_cases(f, x, a, b, conds, 4, c, as);
}

Expr* integrate_piecewise_try(Expr* f, Expr* x, Expr* a, Expr* b,
                              Expr* assumptions) {
    if (!f || !x || !a || !b || x->type != EXPR_SYMBOL) return NULL;

    /* The box / triangle / clip family: integrate the equivalent expression in
     * UnitStep / Ramp / Abs / Min / Max (pw_family_rules). */
    if (has_family_head(f, x)) {
        Expr* rules = pw_family_rules();
        if (!rules) return NULL;
        Expr* g = eval_take(mk_fn2("ReplaceRepeated", cp(f), cp(rules)));
        Expr* r = g && !has_family_head(g, x)
                ? integrate_piecewise_try(g, x, a, b, assumptions) : NULL;
        if (g) expr_free(g);
        return r;
    }

    /* Boole of an x-dependent condition is a two-valued step: integrate the
     * equivalent Piecewise. */
    if (has_boole_of_x(f, x)) {
        Expr* pw = eval_take(boole_to_piecewise(f));
        Expr* r = pw && !has_boole_of_x(pw, x)
                ? integrate_piecewise_try(pw, x, a, b, assumptions) : NULL;
        if (pw) expr_free(pw);
        return r;
    }

    /* Expose any perfect-square radical as its Abs normal form (Sqrt[1-Cos[2x]]
     * -> Sqrt[2] Abs[Sin x]) so the Abs branch machinery can integrate it
     * exactly; a non-square radical is left untouched.  fn owns the rewrite. */
    Expr* fn = has_sqrt_of_x(f, x) ? normalize_radicals(f, x, assumptions) : NULL;
    const Expr* ff = fn ? fn : f;

    if (!has_target(ff, x)) { if (fn) expr_free(fn); return NULL; }

    /* 1. Collect breakpoints, keep the strictly-interior ones. */
    BPSet all; bp_init(&all);
    collect_breakpoints(ff, x, a, b, &all);
    if (all.incomplete) {
        /* The pieces are not branch-constant.  The one closed case: a periodic
         * branch structure on a half-line, damped by an exponential. */
        Expr* v = all.period_exact
                ? periodic_exponential_halfline(ff, x, a, b, all.period_exact, assumptions)
                : NULL;
        bp_free(&all);
        if (fn) expr_free(fn);
        return v;
    }
    /* A reversed interval: the integral is minus the one over [b, a].  The
     * interior test below reads a < c < b, so a breakpoint of a reversed range
     * was never interior and one branch was integrated over the whole of it
     * (Integrate[UnitStep[1 - x], {x, 3, 0}] was 0). */
    if (refine_true(mk_fn2("Less", cp(b), cp(a)), assumptions)) {
        bp_free(&all);
        Expr* v = integrate_piecewise_try((Expr*)ff, x, b, a, assumptions);
        if (fn) expr_free(fn);
        return v ? pw_negate(v) : NULL;
    }
    /* Finite bounds of undecided order (Integrate[Min[x^2, 1], {x, 0, t}]):
     * which side of a is b?  Split, so that every piece below is a forward
     * range and its test point lies between its ends.  b == a is the value 0,
     * which both sides reach continuously. */
    if (all.n > 0 && !is_pos_infinity(a) && !is_neg_infinity(a) &&
        !is_pos_infinity(b) && !is_neg_infinity(b) &&
        !refine_true(mk_fn2("Less", cp(a), cp(b)), assumptions)) {
        bp_free(&all);
        Expr* conds[2] = { mk_fn2("Less", cp(a), cp(b)), mk_fn2("Less", cp(b), cp(a)) };
        Expr* key = mk_fn2("List", cp(a), cp(b));
        Expr* v = pw_split_cases(ff, x, a, b, conds, 2, key, assumptions);
        expr_free(key);
        if (fn) expr_free(fn);
        return v;
    }
    BPSet inside; bp_init(&inside);
    const Expr* undecided = NULL;
    for (int i = 0; i < all.n; i++) {
        const Expr* c = all.pts[i];
        if (lt_bound(a, c, assumptions) && lt_bound(c, b, assumptions)) {
            bp_add(&inside, cp(c));
            continue;
        }
        /* Outside is proved when c <= a or c >= b (either bound may be
         * infinite, when lt_bound already decides). */
        bool outside = (!is_pos_infinity(a) && !is_neg_infinity(a) &&
                        refine_true(mk_fn2("LessEqual", cp(c), cp(a)), assumptions)) ||
                       (!is_pos_infinity(b) && !is_neg_infinity(b) &&
                        refine_true(mk_fn2("GreaterEqual", cp(c), cp(b)), assumptions)) ||
                       is_neg_infinity(b) || is_pos_infinity(a);
        if (!outside && !undecided) undecided = c;
    }
    /* A breakpoint whose position against a symbolic bound (or a symbolic
     * breakpoint against the bounds) is not decided: split on where it lies. */
    if (undecided) {
        bp_free(&inside);
        Expr* v = pw_split_on_breakpoint(ff, x, a, b, undecided, assumptions);
        bp_free(&all);
        if (fn) expr_free(fn);
        return v;
    }
    bp_free(&all);

    /* 2. Sort interior breakpoints (insertion sort, proved order). */
    for (int i = 1; i < inside.n; i++) {
        Expr* key = inside.pts[i];
        int j = i - 1;
        while (j >= 0) {
            if (refine_true(mk_fn2("Less", cp(key), cp(inside.pts[j])),
                            assumptions)) {
                inside.pts[j + 1] = inside.pts[j]; j--;
            } else if (refine_true(mk_fn2("Less", cp(inside.pts[j]), cp(key)),
                                   assumptions) ||
                       refine_true(mk_fn2("Equal", cp(inside.pts[j]), cp(key)),
                                   assumptions)) {
                break;
            } else {
                bp_free(&inside); if (fn) expr_free(fn);
                return NULL;   /* order undecidable */
            }
        }
        inside.pts[j + 1] = key;
    }

    /* 3. Endpoints [a, c1, ..., cn, b]; sum the resolved pieces. */
    int npts = inside.n + 2;
    Expr** ep = malloc((size_t)npts * sizeof(Expr*));
    ep[0] = cp(a);
    for (int i = 0; i < inside.n; i++) ep[i + 1] = cp(inside.pts[i]);
    ep[npts - 1] = cp(b);
    bp_free(&inside);

    Expr** terms = malloc((size_t)(npts - 1) * sizeof(Expr*));
    int nterms = 0;
    bool ok = true;
    for (int i = 0; i < npts - 1 && ok; i++) {
        Expr* p = ep[i];
        Expr* q = ep[i + 1];
        /* interior test point m of [p, q] (p, q may be +/-Infinity) */
        Expr* m;
        bool pinf = is_pos_infinity(p) || is_neg_infinity(p);
        bool qinf = is_pos_infinity(q) || is_neg_infinity(q);
        if (!pinf && !qinf)
            m = eval_take(mk_fn2("Divide", mk_fn2("Plus", cp(p), cp(q)),
                                 expr_new_integer(2)));           /* (p+q)/2 */
        else if (!pinf && qinf)
            m = eval_take(mk_fn2("Plus", cp(p), expr_new_integer(1)));   /* p+1 */
        else if (pinf && !qinf)
            m = eval_take(mk_fn2("Plus", cp(q), expr_new_integer(-1)));  /* q-1 */
        else
            m = expr_new_integer(0);   /* whole line: test at 0 */
        Expr* piece = resolve_at(ff, x, m, assumptions, &ok);
        expr_free(m);
        if (!ok || !piece) { if (piece) expr_free(piece); ok = false; break; }
        Expr* val = integrate_piece(piece, x, p, q, assumptions);
        expr_free(piece);
        if (!val) { ok = false; break; }
        terms[nterms++] = val;
    }
    for (int i = 0; i < npts; i++) expr_free(ep[i]);
    free(ep);

    if (!ok) {
        for (int i = 0; i < nterms; i++) expr_free(terms[i]);
        free(terms);
        if (fn) expr_free(fn);
        return NULL;
    }

    Expr* sum;
    if (nterms == 1) { sum = terms[0]; free(terms); }
    else {
        sum = expr_new_function(expr_new_symbol(SYM_Plus), terms, (size_t)nterms);
        free(terms);
    }
    if (fn) expr_free(fn);
    /* Clean up under the assumptions (a>0 etc. tidy the closed form).  Quiet: a
     * piece boundary can carry a transient 0^(1-b)-style term (an endpoint value
     * the Limit engine cannot resolve for a symbolic exponent) that raises
     * Power::infy as Simplify folds it away; that is internal, not user-facing. */
    Expr* simp;
    if (assumptions)
        simp = eval_take(mk_fn1("Quiet", mk_fn2("Simplify", sum, cp(assumptions))));
    else
        simp = eval_take(mk_fn1("Quiet", mk_fn1("Simplify", sum)));
    return simp;
}

/* ---- indefinite: one step factor with a linear argument ----------------- */

/* Is `e` an explicit real number (Integer / Rational / Real)? */
static bool is_real_literal(const Expr* e) {
    return e && (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT ||
                 e->type == EXPR_REAL || head_name_is(e, "Rational"));
}

/* Does `e` mention a divergent / undefined value (the antiderivative is
 * singular at the breakpoint, so no continuous antiderivative exists)? */
static bool has_singular_value(const Expr* e) {
    return contains_head(e, "DirectedInfinity") ||
           contains_symbol_name(e, "Infinity") ||
           contains_symbol_name(e, "ComplexInfinity") ||
           contains_symbol_name(e, "Indeterminate");
}

/* Is `e` a one-argument jump/impulse head of `x`: UnitStep / HeavisideTheta
 * (want_delta false) or DiracDelta (want_delta true)? */
static bool is_x_jump(const Expr* e, const Expr* x, bool want_delta) {
    bool head_ok = want_delta
        ? head_name_is(e, "DiracDelta")
        : (head_name_is(e, "UnitStep") || head_name_is(e, "HeavisideTheta"));
    return head_ok && e->data.function.arg_count == 1 && contains_symbol(e, x);
}

/* The x-free coefficient f / f[[idx]] (or 1 when f is the factor itself),
 * evaluated.  f borrowed. */
static Expr* cofactor_without(const Expr* f, bool is_times, size_t idx) {
    if (!is_times) return expr_new_integer(1);
    size_t n = f->data.function.arg_count;
    Expr** rest = (Expr**)malloc((n > 1 ? n - 1 : 1) * sizeof(Expr*));
    size_t k = 0;
    for (size_t i = 0; i < n; i++)
        if (i != idx) rest[k++] = cp(f->data.function.args[i]);
    Expr* g = eval_take(mk_fn("Times", rest, k));
    free(rest);
    return g;
}

/* Does `e` carry a jump / impulse head whose argument mentions x? */
static bool has_x_jump(const Expr* e, const Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if ((head_name_is(e, "UnitStep") || head_name_is(e, "HeavisideTheta") ||
         head_name_is(e, "DiracDelta")) && contains_symbol(e, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_x_jump(e->data.function.args[i], x)) return true;
    return false;
}

/* A product with a SUM factor carrying jumps -- g(x) (UnitStep[x - a] -
 * UnitStep[x - b]), the variation-of-parameters integrand of a step-pulse
 * forcing -- has no top-level jump factor.  Expand it and integrate term by
 * term: each term then carries its jump as a factor and closes through the
 * rule below.  (The general Linearity stage does not get there for a trig
 * cofactor: it TrigReduces first and declines when that is not a sum.)  NULL
 * unless every term closes. */
static Expr* integrate_jump_sum_try(Expr* f, Expr* x, bool is_times) {
    if (!is_times) return NULL;
    bool sum_factor = false;
    for (size_t i = 0; i < f->data.function.arg_count && !sum_factor; i++) {
        const Expr* fi = f->data.function.args[i];
        if (head_name_is(fi, "Plus") && has_x_jump(fi, x)) sum_factor = true;
    }
    if (!sum_factor) return NULL;
    Expr* ex = eval_take(mk_fn1("Expand", cp(f)));
    if (!head_name_is(ex, "Plus") || expr_eq(ex, f)) { expr_free(ex); return NULL; }
    size_t n = ex->data.function.arg_count;
    Expr** parts = (Expr**)malloc(n * sizeof(Expr*));
    size_t got = 0;
    for (size_t i = 0; i < n; i++) {
        Expr* gi = eval_take(mk_fn2("Integrate", cp(ex->data.function.args[i]), cp(x)));
        if (!gi || contains_head(gi, "Integrate")) {
            if (gi) expr_free(gi);
            for (size_t j = 0; j < got; j++) expr_free(parts[j]);
            free(parts); expr_free(ex);
            return NULL;
        }
        parts[got++] = gi;
    }
    expr_free(ex);
    Expr* sum = eval_take(mk_fn("Plus", parts, got));
    free(parts);
    return sum;
}

/* Does `e` carry a one-argument UnitBox depending on x? */
static bool has_x_box(const Expr* e, const Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_name_is(e, "UnitBox") &&
        e->data.function.arg_count == 1 && contains_symbol(e, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_x_box(e->data.function.args[i], x)) return true;
    return false;
}

/* UnitBox as a difference of steps, equal to it almost everywhere (which is
 * all an integral sees): UnitBox[u] = UnitStep[u + 1/2] - UnitStep[u - 1/2],
 * so the step rules below integrate it (Integrate[UnitBox[x], {x, -1, 1}]
 * = 1, UnitBox#1). */
static Expr* integrate_box_try(Expr* f, Expr* x) {
    if (!has_x_box(f, x)) return NULL;
    static Expr* rules = NULL;
    if (!rules) {
        rules = parse_expression(
            "{UnitBox[Integrate`Box`u_] :> UnitStep[Integrate`Box`u + 1/2] - UnitStep[Integrate`Box`u - 1/2]}");
        if (!rules) return NULL;
    }
    Expr* g = eval_take(mk_fn2("ReplaceAll", cp(f), cp(rules)));
    if (!g || has_x_box(g, x)) { if (g) expr_free(g); return NULL; }
    Expr* r = eval_take(mk_fn2("Integrate", g, cp(x)));
    if (!r || contains_head(r, "Integrate")) { if (r) expr_free(r); return NULL; }
    return r;
}

/* The real root Surd[u, n] (odd n: defined on the whole line, so neither
 * Power nor the radical stages may take it as u^(1/n)):
 *   Integrate[Surd[a x + b, n], x] = n/((n + 1) a) (a x + b) Surd[a x + b, n]
 *   Integrate[x^m Surd[x, n], x]   = n/(n (m + 1) + 1) x^(m + 1) Surd[x, n]
 * (m free of x, n (m + 1) + 1 != 0), each differentiating back exactly
 * (Integrate[CubeRoot[x], x] = 3/4 x Surd[x, 3], CubeRoot#3).  NULL for any
 * other shape. */
static Expr* integrate_surd_core(const Expr* surd, const Expr* other, Expr* x);

static Expr* integrate_surd_try(Expr* f, Expr* x) {
    if (!contains_head(f, "Surd")) return NULL;
    bool is_times = head_name_is(f, "Times");
    size_t nf = is_times ? f->data.function.arg_count : 1;
    const Expr* surd = NULL;
    const Expr* other = NULL;
    for (size_t i = 0; i < nf; i++) {
        const Expr* fi = is_times ? f->data.function.args[i] : f;
        if (!contains_symbol(fi, x)) continue;          /* a constant factor */
        if (head_name_is(fi, "Surd") && fi->data.function.arg_count == 2) {
            if (surd) return NULL;
            surd = fi;
        } else {
            if (other) return NULL;
            other = fi;
        }
    }
    if (!surd) return NULL;
    Expr* cst = is_times ? NULL : expr_new_integer(1);
    if (is_times) {
        Expr** cs = malloc(nf * sizeof(Expr*));
        size_t k = 0;
        for (size_t i = 0; i < nf; i++)
            if (!contains_symbol(f->data.function.args[i], x)) cs[k++] = cp(f->data.function.args[i]);
        cst = eval_take(mk_fn("Times", cs, k));
        free(cs);
    }
    Expr* r = integrate_surd_core(surd, other, x);
    if (!r) { expr_free(cst); return NULL; }
    return eval_take(mk_fn2("Times", cst, r));
}

static Expr* integrate_surd_core(const Expr* surd, const Expr* other, Expr* x) {
    const Expr* u = surd->data.function.args[0];
    const Expr* n = surd->data.function.args[1];
    if (n->type != EXPR_INTEGER || n->data.integer < 2) return NULL;
    if (!other) {
        Expr* a = eval_take(mk_fn2("D", cp(u), cp(x)));
        bool lin = a && !contains_symbol(a, x) && !(a->type == EXPR_INTEGER && a->data.integer == 0);
        if (!lin) { if (a) expr_free(a); return NULL; }
        /* n/((n + 1) a) u Surd[u, n] */
        Expr* coef = eval_take(mk_fn2("Times", make_rational(n->data.integer, n->data.integer + 1),
                                      mk_fn2("Power", a, expr_new_integer(-1))));
        return eval_take(mk_fn2("Times", coef, mk_fn2("Times", cp(u), cp(surd))));
    }
    /* x^m Surd[x, n] */
    if (!expr_eq((Expr*)u, x)) return NULL;
    Expr* m = NULL;
    if (expr_eq((Expr*)other, x)) m = expr_new_integer(1);
    else if (head_name_is(other, "Power") && other->data.function.arg_count == 2 &&
             expr_eq(other->data.function.args[0], x) && !contains_symbol(other->data.function.args[1], x))
        m = cp(other->data.function.args[1]);
    if (!m) return NULL;
    /* d = n (m + 1) + 1 */
    Expr* d = eval_take(mk_fn2("Plus", mk_fn2("Times", expr_new_integer(n->data.integer),
                                              mk_fn2("Plus", cp(m), expr_new_integer(1))),
                               expr_new_integer(1)));
    if (!d || (d->type == EXPR_INTEGER && d->data.integer == 0)) { if (d) expr_free(d); expr_free(m); return NULL; }
    Expr* r = eval_take(mk_fn2("Times",
        mk_fn2("Times", expr_new_integer(n->data.integer), mk_fn2("Power", d, expr_new_integer(-1))),
        mk_fn2("Times", mk_fn2("Power", cp(x), mk_fn2("Plus", m, expr_new_integer(1))), cp(surd))));
    return r;
}

/* A head that is by definition the derivative of another in one argument,
 * that argument linear in x and the others free of it:
 *   Integrate[c H[.., a x + b, ..], x] = c/a G[.., a x + b, ..]
 * (Integrate[WeierstrassPPrime[u, {g2, g3}], u] = WeierstrassP[u, {g2, g3}],
 * WeierstrassPPrime#2).  NULL for any other shape. */
static const struct { const char* prime; int pos; const char* base; } PRIME_PAIRS[] = {
    { "WeierstrassPPrime",  0, "WeierstrassP"  },
    { "MathieuCPrime",      2, "MathieuC"      },
    { "MathieuSPrime",      2, "MathieuS"      },
    { "EllipticThetaPrime", 1, "EllipticTheta" },
};

static Expr* integrate_prime_try(Expr* f, Expr* x) {
    bool is_times = head_name_is(f, "Times");
    size_t nf = is_times ? f->data.function.arg_count : 1;
    const Expr* h = NULL;
    for (size_t i = 0; i < nf; i++) {
        const Expr* fi = is_times ? f->data.function.args[i] : f;
        if (!contains_symbol(fi, x)) continue;
        if (h) return NULL;
        h = fi;
    }
    if (!h || h->type != EXPR_FUNCTION) return NULL;
    for (size_t k = 0; k < sizeof PRIME_PAIRS / sizeof PRIME_PAIRS[0]; k++) {
        if (!head_name_is(h, PRIME_PAIRS[k].prime)) continue;
        size_t pos = (size_t)PRIME_PAIRS[k].pos;
        if (h->data.function.arg_count <= pos) return NULL;
        for (size_t j = 0; j < h->data.function.arg_count; j++)
            if (j != pos && contains_symbol(h->data.function.args[j], x)) return NULL;
        Expr* a = eval_take(mk_fn2("D", cp(h->data.function.args[pos]), cp(x)));
        if (!a || contains_symbol(a, x) || (a->type == EXPR_INTEGER && a->data.integer == 0)) {
            if (a) expr_free(a);
            return NULL;
        }
        size_t n = h->data.function.arg_count;
        Expr** g = malloc(n * sizeof(Expr*));
        for (size_t j = 0; j < n; j++) g[j] = cp(h->data.function.args[j]);
        Expr* G = mk_fn(PRIME_PAIRS[k].base, g, n);
        free(g);
        /* c = f / h, the constant cofactor */
        Expr* c = eval_take(mk_fn2("Times", cp(f), mk_fn2("Power", cp(h), expr_new_integer(-1))));
        return eval_take(mk_fn2("Times", mk_fn2("Times", c, mk_fn2("Power", a, expr_new_integer(-1))), G));
    }
    return NULL;
}

Expr* integrate_step_indefinite_try(Expr* f, Expr* x) {
    if (!f || !x || x->type != EXPR_SYMBOL || f->type != EXPR_FUNCTION) return NULL;
    { Expr* b = integrate_box_try(f, x); if (b) return b; }
    { Expr* b = integrate_prime_try(f, x); if (b) return b; }
    { Expr* b = integrate_surd_try(f, x); if (b) return b; }

    /* Locate the jump factor J: f itself, or one factor of a Times.  An impulse
     * DiracDelta[u] takes precedence (a step cofactor is then just part of the
     * sifted value); otherwise a step UnitStep[u] / HeavisideTheta[u]. */
    bool is_times = head_name_is(f, "Times");
    const Expr* jump = NULL;
    size_t jump_idx = 0;
    bool delta = false;
    for (int pass = 0; pass < 2 && !jump; pass++) {
        bool want_delta = (pass == 0);
        if (is_times) {
            for (size_t i = 0; i < f->data.function.arg_count; i++)
                if (is_x_jump(f->data.function.args[i], x, want_delta)) {
                    jump = f->data.function.args[i]; jump_idx = i; break;
                }
        } else if (is_x_jump(f, x, want_delta)) {
            jump = f;
        }
        if (jump) delta = want_delta;
    }
    if (!jump) return integrate_jump_sum_try(f, x, is_times);

    /* u must be linear in x with a nonzero real-literal slope c: then the jump
     * sits at exactly one point, x0 = -(u - c x)/c. */
    const Expr* u = jump->data.function.args[0];
    Expr* c = eval_take(mk_fn2("D", cp(u), cp(x)));
    if (!is_real_literal(c) || contains_symbol(c, x)) { expr_free(c); return NULL; }
    Expr* czero = eval_take(mk_fn2("Equal", cp(c), expr_new_integer(0)));
    bool c_is_zero = sym_is(czero, "True");
    expr_free(czero);
    if (c_is_zero) { expr_free(c); return NULL; }
    Expr* d = eval_take(mk_fn2("Plus", cp(u),
                  neg_of(mk_fn2("Times", cp(c), cp(x)))));
    if (contains_symbol(d, x)) { expr_free(c); expr_free(d); return NULL; }
    Expr* x0 = eval_take(mk_fn2("Times", neg_of(d),
                   mk_fn2("Power", cp(c), expr_new_integer(-1))));   /* consumes d */

    Expr* g = cofactor_without(f, is_times, jump_idx);

    if (delta) {
        /* Sifting: g(x) DiracDelta[c (x - x0)] = g(x0)/|c| DiracDelta[x - x0],
         * whose antiderivative is g(x0)/|c| HeavisideTheta[x - x0].  A second
         * impulse in g is a product of distributions -- not this rule's. */
        if (contains_head(g, "DiracDelta")) {
            expr_free(g); expr_free(c); expr_free(x0); return NULL;
        }
        Expr* gx0 = subst(g, x, x0);
        expr_free(g);
        if (!gx0 || contains_symbol(gx0, x) || has_singular_value(gx0)) {
            if (gx0) expr_free(gx0);
            expr_free(c); expr_free(x0);
            return NULL;
        }
        Expr* xm = mk_fn2("Plus", cp(x), neg_of(x0));          /* consumes x0 */
        Expr* theta = mk_fn1("HeavisideTheta", xm);
        Expr* scale = mk_fn2("Power", mk_fn1("Abs", c), expr_new_integer(-1));
        Expr* args[3] = { gx0, scale, theta };
        return eval_take(mk_fn("Times", args, 3));
    }
    expr_free(c);

    /* Step.  The derivative of a step is an impulse; a DiracDelta cofactor was
     * claimed by the sifting arm above, so none is left here. */
    Expr* G = eval_take(mk_fn2("Integrate", g, cp(x)));      /* consumes g */
    if (!G || contains_head(G, "Integrate") || has_singular_value(G)) {
        if (G) expr_free(G);
        expr_free(x0);
        return NULL;
    }
    /* G(x0): must be finite, else G has a singularity at the breakpoint and the
     * glued antiderivative below would not be continuous. */
    Expr* Gx0 = subst(G, x, x0);
    expr_free(x0);
    if (!Gx0 || contains_symbol(Gx0, x) || has_singular_value(Gx0)) {
        if (Gx0) expr_free(Gx0);
        expr_free(G);
        return NULL;
    }

    /* The CONTINUOUS antiderivative (G - G(x0)) S.  For an increasing step
     * (c > 0) it is 0 left of x0 and G - G(x0) right of it; for a decreasing
     * one (c < 0) it is G - G(x0) left of x0 and 0 right of it, which is the
     * same expression.  Either way it tends to 0 at the breakpoint from both
     * sides, so it is a valid antiderivative ACROSS x0 -- the property the
     * definite integral (Newton-Leibniz) and a DSolve IC-fit rely on. */
    Expr* diff = mk_fn2("Plus", G, neg_of(Gx0));
    return eval_take(mk_fn2("Times", diff, cp(jump)));
}

/* ---- builtin ------------------------------------------------------------ */

Expr* builtin_integrate_piecewise(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 2) return NULL;
    Expr* f    = res->data.function.args[0];
    Expr* spec = res->data.function.args[1];
    if (!head_name_is(spec, "List") || spec->data.function.arg_count != 3)
        return NULL;
    Expr* x = spec->data.function.args[0];
    Expr* a = spec->data.function.args[1];
    Expr* b = spec->data.function.args[2];
    if (x->type != EXPR_SYMBOL) return NULL;

    Expr* assumptions = NULL;
    for (size_t t = 2; t < argc; t++) {
        Expr* opt = res->data.function.args[t];
        if (opt->type == EXPR_FUNCTION && opt->data.function.arg_count == 2 &&
            opt->data.function.head->type == EXPR_SYMBOL &&
            (opt->data.function.head->data.symbol.name == SYM_Rule ||
             opt->data.function.head->data.symbol.name == SYM_RuleDelayed)) {
            Expr* lhs = opt->data.function.args[0];
            if (lhs->type == EXPR_SYMBOL &&
                lhs->data.symbol.name == SYM_Assumptions) {
                assumptions = opt->data.function.args[1];
                continue;
            }
        }
        return NULL;
    }
    return integrate_piecewise_try(f, x, a, b, assumptions);
}

void integrate_piecewise_init(void) {
    tc_register_unwind_counter(&g_pw_split_n);
    symtab_add_builtin("Integrate`Piecewise", builtin_integrate_piecewise);
    symtab_get_def("Integrate`Piecewise")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Integrate`Piecewise",
        "Integrate`Piecewise[f, {x, a, b}] evaluates a definite integral whose "
        "integrand is built from Abs, Sign, HeavisideTheta, UnitStep, Min, Max, "
        "or Piecewise.  It splits [a, b] at the interior breakpoints where a "
        "branch switches (decided assumption-aware with Refine), reduces each "
        "sub-interval to its single active branch, integrates that, and sums.  "
        "Returns unevaluated when a breakpoint position or branch sign cannot be "
        "proved, or a piece does not close.");
}
