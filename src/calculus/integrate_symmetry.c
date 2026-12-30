/* integrate_symmetry.c
 *
 * Definite integration by symmetry reduction.  See integrate_symmetry.h for
 * the contract.  The reductions are:
 *
 *   odd  f(-x) == -f(x):  Int_{-c}^{c} f = 0             (the integral converges)
 *   even f(-x) ==  f(x):  Int_{-c}^{c} f = 2 Int_0^c f   (c finite or Infinity)
 *   periodic f(x + T) == f(x), T = b - a:
 *                         Int_a^b f = Int_{-T/2}^{T/2} f, then parity
 *
 * Correctness hinges on two things: (1) the parity and period tests are
 * *proofs* (Simplify[...] === 0, not the heuristic PossibleZeroQ, which mistakes
 * a decaying trend for a zero -- see project_possiblezeroq_decay_false_positive),
 * and (2) the odd value 0 is only claimed once the integral is known to
 * converge -- by the shared convergence certificate (integrate_converge.h:
 * every endpoint, interior singular point and infinite end checked) or, failing
 * that, by the half integral closing to a finite value -- so a divergent
 * principal value (e.g. Int x/(1+x^2) over the whole line) is never reported
 * as 0 but instead left for another mechanism.
 */

#include "integrate_symmetry.h"
#include "expr.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "sym_names.h"
#include "integrate_newton_leibniz.h"   /* integrate_idiv_defer_begin */
#include "integrate_converge.h"         /* the shared convergence certificate */
#include "core.h"                       /* tc_register_unwind_counter */
#include "arithmetic.h"                 /* arith_warnings_mute_push/pop */

#include <string.h>
#include <stdlib.h>
#include <stdbool.h>

/* ---- small construction / evaluation helpers ---------------------------- */

static Expr* cp(const Expr* e) { return expr_copy((Expr*)e); }

static Expr* mk_fn(const char* head, Expr** args, size_t n) {
    return expr_new_function(expr_new_symbol(head), args, n);
}
static Expr* mk_fn1(const char* head, Expr* a) {
    Expr* args[1] = { a };
    return mk_fn(head, args, 1);
}
static Expr* mk_fn2(const char* head, Expr* a, Expr* b) {
    Expr* args[2] = { a, b };
    return mk_fn(head, args, 2);
}

/* Evaluate `call` (taking ownership) and return the result. */
static Expr* eval_take(Expr* call) {
    Expr* r = evaluate(call);   /* evaluate does not free its input */
    expr_free(call);
    return r;
}
/* Simplify[e], consuming e. */
static Expr* simplify_take(Expr* e) { return eval_take(mk_fn1("Simplify", e)); }

static bool head_name_is(const Expr* e, const char* name) {
    return e && e->type == EXPR_FUNCTION &&
           e->data.function.head->type == EXPR_SYMBOL &&
           strcmp(e->data.function.head->data.symbol.name, name) == 0;
}

static bool sym_is(const Expr* e, const char* name) {
    return e && e->type == EXPR_SYMBOL && strcmp(e->data.symbol.name, name) == 0;
}

/* Does `e` contain the variable `x` (a symbol) anywhere? */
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

/* True iff `e` mentions any divergence / indeterminacy symbol. */
static bool mentions_nonfinite(const Expr* e) {
    if (!e) return false;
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

/* A value counts as a finite definite result when it is non-NULL, free of the
 * integration variable, and free of any divergence / unevaluated-Integrate
 * marker.  (A ConditionalExpression is accepted: its convergence strip is the
 * caller's concern, and doubling / zeroing it stays correct.) */
static bool is_finite_value(const Expr* v, const Expr* x) {
    return v && !contains_symbol(v, x) && !mentions_nonfinite(v);
}

/* f with x -> -x, evaluated: ReplaceAll[f, x -> -x]. */
static Expr* reflect(const Expr* f, const Expr* x) {
    Expr* negx = mk_fn2("Times", expr_new_integer(-1), cp(x));
    Expr* rule = mk_fn2("Rule", cp(x), negx);
    return eval_take(mk_fn2("ReplaceAll", cp(f), rule));
}

/* Proof that Simplify[e] === 0. */
static bool proves_zero(Expr* e) {
    Expr* s = simplify_take(e);
    bool z = s && ((s->type == EXPR_INTEGER && s->data.integer == 0) ||
                   (s->type == EXPR_REAL && s->data.real == 0.0));
    if (s) expr_free(s);
    return z;
}

/* Is [a, b] symmetric about the origin?  Either b == -a as a proven algebraic
 * identity (a + b simplifies to 0), or the two-sided infinite line
 * (a = -Infinity, b = +Infinity). */
static bool is_pos_infinity(const Expr* b) {
    if (sym_is(b, "Infinity")) return true;
    /* DirectedInfinity[1] */
    return head_name_is(b, "DirectedInfinity") &&
           b->data.function.arg_count == 1 &&
           b->data.function.args[0]->type == EXPR_INTEGER &&
           b->data.function.args[0]->data.integer == 1;
}
static bool is_neg_infinity(const Expr* a) {
    /* DirectedInfinity[-1] */
    if (head_name_is(a, "DirectedInfinity") && a->data.function.arg_count == 1 &&
        a->data.function.args[0]->type == EXPR_INTEGER &&
        a->data.function.args[0]->data.integer == -1)
        return true;
    /* -Infinity is stored as Times[-1, Infinity]. */
    if (head_name_is(a, "Times") && a->data.function.arg_count == 2) {
        Expr* p = a->data.function.args[0];
        Expr* q = a->data.function.args[1];
        if (p->type == EXPR_INTEGER && p->data.integer == -1 && is_pos_infinity(q))
            return true;
    }
    return false;
}
static bool interval_is_symmetric(const Expr* a, const Expr* b, bool* infinite) {
    *infinite = false;
    if (is_neg_infinity(a) && is_pos_infinity(b)) { *infinite = true; return true; }
    if (is_pos_infinity(a) || is_pos_infinity(b) ||
        is_neg_infinity(a) || is_neg_infinity(b)) return false;
    Expr* sum = mk_fn2("Plus", cp(a), cp(b));
    return proves_zero(sum);
}

/* Evaluate the half integral Integrate[f, {x, 0, c}] (carrying assumptions if
 * present), returning the evaluated value (possibly unevaluated).  When
 * principal_value is set the half carries PrincipalValue -> True: the reduction of
 * a PV whole-line integral must take its half as a principal value too, e.g.
 * Integrate[Cos[x]/(x^2-a^2), {x,-Inf,Inf}, PV] = 2 PV Integrate[..., {x,0,Inf}]
 * (the interior pole at x=a would otherwise make the ordinary half diverge). */
/* Nesting depth of half_integral.  Each level re-enters the whole Integrate
 * cascade, whose symmetry stage may reduce the half again: a periodic even f
 * of period T goes [0, T] -> [-T/2, T/2] -> [0, T/2] -> ..., and an integrand
 * with every period (a Sin^2 + Cos^2 in disguise) never stops -- the descent
 * ran until $RecursionLimit and aborted.  A genuine reduction needs two or
 * three levels (full period -> half period -> quarter period of the
 * Fourier-type integrands); deeper than that declines.  Registered as an
 * unwind counter so an abort cannot leave it raised. */
#define SYM_MAX_HALF_DEPTH 3
static int g_sym_half_depth = 0;

static Expr* half_integral(const Expr* f, const Expr* x, const Expr* c,
                           const Expr* assumptions, bool principal_value) {
    if (g_sym_half_depth >= SYM_MAX_HALF_DEPTH) return NULL;
    Expr* spec = expr_new_function(
        expr_new_symbol(SYM_List),
        (Expr*[]){ cp(x), expr_new_integer(0), cp(c) }, 3);
    Expr* opts[4];
    size_t no = 0;
    opts[no++] = cp((Expr*)f);
    opts[no++] = spec;
    if (principal_value)
        opts[no++] = mk_fn2("Rule", expr_new_symbol("PrincipalValue"),
                            expr_new_symbol(SYM_True));
    if (assumptions)
        opts[no++] = mk_fn2("Rule", expr_new_symbol(SYM_Assumptions), cp(assumptions));
    Expr* call = expr_new_function(expr_new_symbol(SYM_Integrate), opts, no);
    /* Integrate#7: a divergent half is reported by the whole-interval stage
     * that follows (Newton-Leibniz names the user's {-Infinity, Infinity}), so
     * the half's own idiv -- naming {0, Infinity} -- is held and dropped. */
    bool saved = integrate_idiv_defer_begin();
    g_sym_half_depth++;
    Expr* r = eval_take(call);
    g_sym_half_depth--;
    (void)integrate_idiv_defer_end(saved);
    return r;
}

/* Power[b, p] with a non-integer rational p (a radical). */
static bool is_radical(const Expr* e) {
    return head_name_is(e, "Power") && e->data.function.arg_count == 2 &&
           head_name_is(e->data.function.args[1], "Rational");
}

/* Does e hold a radical inside the base of another (Sqrt[2 + 2 Sqrt[2]])? */
static bool has_nested_radical(const Expr* e, bool inside) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    bool rad = is_radical(e);
    if (rad && inside) return true;
    if (rad) return has_nested_radical(e->data.function.args[0], true);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_nested_radical(e->data.function.args[i], inside)) return true;
    return false;
}

/* 2 v for the even reduction, consuming v.  Simplify tidies the doubled
 * half (Sqrt[2] ArcTan[1/Sqrt[2]] + Sqrt[2] ArcTan[Sqrt[2]] -> Pi/Sqrt[2]),
 * except over nested radicals: there Simplify builds an algebraic extension
 * tower (Sqrt[2], Sqrt[2 + 2 Sqrt[2]], Sqrt[1/16 + 1/(8 Sqrt[2])], ...) whose
 * GCDs swell without bound and barely poll the clock -- the half of
 * 1/(x^4 - 2 x^2 + 2) over [0, 5] took a fifth of a second and the doubling
 * over a minute (review 2026-12-30, C215).  Such a value is doubled by
 * distributing the 2 over a sum and into a ConditionalExpression's value, and
 * nothing more. */
static Expr* sym_double(Expr* v) {
    Expr* out;
    if (head_name_is(v, "ConditionalExpression") && v->data.function.arg_count == 2) {
        out = eval_take(mk_fn2("ConditionalExpression",
                               sym_double(cp(v->data.function.args[0])),
                               cp(v->data.function.args[1])));
    } else if (head_name_is(v, "Plus")) {
        size_t n = v->data.function.arg_count;
        Expr** t = malloc(n * sizeof(Expr*));
        for (size_t i = 0; i < n; i++)
            t[i] = mk_fn2("Times", expr_new_integer(2), cp(v->data.function.args[i]));
        out = eval_take(mk_fn("Plus", t, n));
        free(t);
    } else {
        out = eval_take(mk_fn2("Times", expr_new_integer(2), cp(v)));
    }
    expr_free(v);
    return out;
}

/* ---- core --------------------------------------------------------------- */

/* True if f has a non-integrable singularity at the symmetry center x = 0:
 * Limit[x f, x -> 0] is nonzero or infinite (a pole of order >= 1).  Both the
 * odd -> 0 and the even -> 2*half reductions require integrability at the center;
 * with a genuine pole there the ordinary integral over [-c, c] DIVERGES and only a
 * Cauchy principal value exists, so symmetry must decline (e.g. 1/x, 1/x^3).  An
 * integrable / removable center (Limit 0) or an undecided limit is not a pole. */
static bool pole_at_center(const Expr* f, const Expr* x) {
    Expr* g = mk_fn2("Times", cp((Expr*)x), cp((Expr*)f));
    Expr* lim = eval_take(mk_fn2("Limit", g,
                     mk_fn2("Rule", cp((Expr*)x), expr_new_integer(0))));
    if (!lim) return false;
    bool pole = false;
    if (mentions_nonfinite(lim)) {
        pole = true;                                       /* order > 1 pole */
    } else if (!contains_symbol(lim, x)) {                 /* a decided finite value */
        pole = !((lim->type == EXPR_INTEGER && lim->data.integer == 0) ||
                 (lim->type == EXPR_REAL && lim->data.real == 0.0));
    }
    expr_free(lim);
    return pole;
}

/* ---- periodic shift ------------------------------------------------------ */

static bool contains_head_named(const Expr* e, const char* const* heads) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    for (int i = 0; heads[i]; i++) if (head_name_is(e, heads[i])) return true;
    if (contains_head_named(e->data.function.head, heads)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (contains_head_named(e->data.function.args[i], heads)) return true;
    return false;
}

/* For f with period T = b - a (f(x + T) == f(x), proved by Simplify):
 * Integrate[f, {x, a, a + T}] = Integrate[f, {x, -T/2, T/2}], since the
 * integral of a periodic function over any full period is the same -- and on
 * the centred period the parity reductions apply.  Gated to a trigonometric f
 * (Sin/Cos/Tan/... -- the periodic heads) and a T that is a rational multiple
 * of Pi, so the proof is attempted only where a period can exist.  Returns the
 * centred bounds through lo and hi (owned) or false. */
static bool sym_period_shift(const Expr* f, const Expr* x, const Expr* a, const Expr* b,
                             Expr** lo, Expr** hi) {
    static const char* const trig[] = { "Sin", "Cos", "Tan", "Cot", "Sec", "Csc", NULL };
    if (!contains_head_named(f, trig)) return false;
    Expr* T = eval_take(mk_fn2("Plus", cp(b), mk_fn2("Times", expr_new_integer(-1), cp(a))));
    if (!T || contains_symbol(T, x)) { if (T) expr_free(T); return false; }
    /* T / Pi a nonzero rational */
    Expr* r = eval_take(mk_fn2("Times", cp(T), mk_fn2("Power", expr_new_symbol(SYM_Pi),
                                                       expr_new_integer(-1))));
    bool rat = r && (r->type == EXPR_INTEGER || head_name_is(r, "Rational")) &&
               !(r->type == EXPR_INTEGER && r->data.integer == 0);
    if (r) expr_free(r);
    if (!rat) { expr_free(T); return false; }
    Expr* shifted = eval_take(mk_fn2("ReplaceAll", cp(f),
                        mk_fn2("Rule", cp(x), mk_fn2("Plus", cp(x), cp(T)))));
    /* an internal probe: a transient 1/0 inside Simplify must not surface */
    arith_warnings_mute_push();
    bool periodic = shifted &&
        proves_zero(mk_fn2("Plus", shifted, mk_fn2("Times", expr_new_integer(-1), cp(f))));
    arith_warnings_mute_pop();
    if (!periodic) { expr_free(T); return false; }
    *hi = eval_take(mk_fn2("Times", mk_fn2("Rational", expr_new_integer(1), expr_new_integer(2)),
                           cp(T)));
    *lo = eval_take(mk_fn2("Times", mk_fn2("Rational", expr_new_integer(-1), expr_new_integer(2)),
                           T));
    return true;
}

Expr* integrate_symmetry_try(Expr* f, Expr* x, Expr* a, Expr* b,
                             Expr* assumptions, bool principal_value) {
    if (!f || !x || !a || !b || x->type != EXPR_SYMBOL) return NULL;
    if (!contains_symbol(f, x)) return NULL;

    bool infinite = false;
    if (!interval_is_symmetric(a, b, &infinite)) {
        /* A full period of a periodic f: the centred period is symmetric. */
        Expr *lo = NULL, *hi = NULL;
        if (principal_value || !sym_period_shift(f, x, a, b, &lo, &hi)) return NULL;
        Expr* r = expr_eq(lo, a) ? NULL
                : integrate_symmetry_try(f, x, lo, hi, assumptions, false);
        expr_free(lo); expr_free(hi);
        return r;
    }

    /* A pole at the center makes the ordinary (non-PV) integral diverge: decline
     * so it is left unevaluated rather than reduced to a spurious 0 / 2*half.
     * (A principal-value request routes through the N-L PV path instead.) */
    if (pole_at_center(f, x)) return NULL;

    Expr* fr = reflect(f, x);
    if (!fr) return NULL;

    /* Odd: f + f(-x) == 0.  Result is 0 provided the half converges (the half
     * carries PrincipalValue when the whole-line integral is a PV). */
    Expr* odd_sum = mk_fn2("Plus", cp(f), cp(fr));
    bool is_odd = proves_zero(odd_sum);
    if (is_odd) {
        expr_free(fr);
        /* Converges: the odd integral is 0, whatever the half's closed form
         * (x^3 Cos[x]/(1 + x^4) on [-1, 1] has none).  The shared certificate
         * decides it -- conditionally convergent tails and symbolic exponents
         * included (a condition becomes a ConditionalExpression); a proved
         * divergence is recorded, so the cascade stops with idiv. */
        if (!principal_value) {
            Expr* cond = NULL;
            IConvVerdict cv = integrate_conv_require(f, x, a, b, assumptions, &cond);
            if (cv == ICONV_PROVED || cv == ICONV_CONDITIONAL)
                return integrate_conv_wrap(expr_new_integer(0), cond);
            if (cv == ICONV_DIVERGES) return NULL;
        }
        Expr* half = half_integral(f, x, b, assumptions, principal_value);
        bool fin = is_finite_value(half, x);
        if (half) expr_free(half);
        if (fin) return expr_new_integer(0);
        return NULL;   /* half diverges / unknown: not our call to make */
    }

    /* Even: f - f(-x) == 0.  Reduce to 2 Integrate[f, {x, 0, c}] (as a principal
     * value when the whole-line integral is one -- the half's interior pole then
     * does not spuriously diverge).  This runs only after residue has declined, so
     * its clean closed forms are preserved; it mainly unlocks the half-line
     * Ramanujan/Mellin path for a non-rational even integrand, and the PV even
     * reduction Integrate[Cos[x]/(x^2-a^2),{x,-Inf,Inf},PV] = 2 PV half. */
    Expr* even_diff = mk_fn2("Plus", cp(f), mk_fn2("Times", expr_new_integer(-1), fr));
    bool is_even = proves_zero(even_diff);
    if (is_even) {
        Expr* half = half_integral(f, x, b, assumptions, principal_value);
        if (is_finite_value(half, x)) {
            if (has_nested_radical(half, false)) return sym_double(half);
            return simplify_take(mk_fn2("Times", expr_new_integer(2), half));
        }
        if (half) expr_free(half);
        return NULL;
    }

    return NULL;
}

/* ---- builtin ------------------------------------------------------------ */

Expr* builtin_integrate_symmetry(Expr* res) {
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
    bool principal_value = false;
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
            if (lhs->type == EXPR_SYMBOL &&
                strcmp(lhs->data.symbol.name, "PrincipalValue") == 0) {
                Expr* rhs = opt->data.function.args[1];
                principal_value = (rhs->type == EXPR_SYMBOL &&
                                   rhs->data.symbol.name == SYM_True);
                continue;
            }
        }
        return NULL;
    }
    return integrate_symmetry_try(f, x, a, b, assumptions, principal_value);
}

void integrate_symmetry_init(void) {
    tc_register_unwind_counter(&g_sym_half_depth);
    symtab_add_builtin("Integrate`Symmetry", builtin_integrate_symmetry);
    symtab_get_def("Integrate`Symmetry")->attributes |=
        ATTR_PROTECTED;
    symtab_set_docstring("Integrate`Symmetry",
        "Integrate`Symmetry[f, {x, a, b}] evaluates a definite integral over an "
        "interval symmetric about the origin, [-c, c] with c finite or Infinity, by "
        "parity: an odd integrand (f(-x) == -f(x)) integrates to 0, and an even "
        "integrand (f(-x) == f(x)) reduces to 2 Integrate[f, {x, 0, c}].  An "
        "interval that is one period of a trigonometric f (f(x + b - a) == f(x)) "
        "is first moved to the centred period [-(b-a)/2, (b-a)/2].  Parity and "
        "period are proved by Simplify; the odd value 0 is claimed only when the "
        "integral converges (a local-exponent certificate at every singular point "
        "and infinite end, or else a finite half integral), so a divergent "
        "principal value is never reported as 0.  Returns unevaluated when the "
        "interval is neither symmetric nor a period, the integrand has no "
        "definite parity, or convergence is not established.");
}
