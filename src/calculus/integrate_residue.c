/* integrate_residue.c
 *
 * Definite integration by the residue theorem.  See integrate_residue.h for the
 * families handled and the surface forms that reach this module.
 *
 * Design.  Each family is a narrow, conjunctive recognizer that (i) checks the
 * bounds, (ii) reduces the integrand to a rational function whose relevant poles
 * it finds with Solve, (iii) classifies each pole against the family's contour
 * (upper half-plane / unit disk / real axis) by the numeric sign of Im or the
 * numeric value of Abs, (iv) sums the enclosed residues with the exported
 * residue_compute() primitive, and (v) closes the sum to a scalar (RootReduce
 * for the algebraic families A/C; Re/Im of the Jordan integral for the Fourier
 * family B).  The residue theorem makes each family's value correct BY
 * CONSTRUCTION once its structural gates hold, so there is NO numeric quadrature
 * (NIntegrate) crosscheck.  The only post-hoc gate is a self-consistency check
 * that the closed form actually reduced to a scalar (no surviving x / Root) and,
 * for the real-valued families, that its imaginary part vanishes (a residual Im
 * betrays a mis-classified pole).  Any failure returns NULL and the
 * Newton-Leibniz path takes over -- no existing integral is weakened.  With
 * symbolic parameters a classification read at a sample point is only a guess:
 * every such decision is logged and must be certified over the whole assumed
 * region (see "Pole-classification certificates" below) before a value stands.
 *
 * Real-axis poles.  A pure rational integrand (Family A) with a real pole is
 * genuinely singular there, so the ordinary improper integral does not converge
 * and the family flags divergence; under PrincipalValue -> True a simple real
 * pole contributes its half residue instead.  In the Fourier family (B) a real pole of the
 * rational part is admitted only when it is a REMOVABLE singularity of f -- a
 * simple pole whose kernel supplies a matching zero (e.g. Sin[x]/x at 0) -- and
 * then contributes a half residue (Pi I Res), the indented-contour value, giving
 * Integrate[Sin[x]/x] = Pi.  A genuine axis pole returns NULL.
 */

#include "integrate_residue.h"
#include "residue.h"
#include "expr.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "arithmetic.h"
#include "sym_names.h"
#include "numeric.h"

#include <stdbool.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* M_PI is POSIX, not C99; glibc hides it under -std=c99 (macOS exposes it). */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Fresh variable names, context-qualified to stay clear of user symbols. */
#define RES_W  "IntegrateResidue`$w"   /* Family C: z = Exp[I x] on |z|=1        */
#define RES_W2 "IntegrateResidue`$w2"  /* res_ess0: Laurent variable w = 1/u     */
#define RES_K  "IntegrateResidue`$k"   /* Mellin-Barnes: residue-sum index        */
#define RES_T  "IntegrateResidue`$t"   /* Chebyshev weight: x = Cos[t] angle       */

/* Classification tolerance for Im/Abs sign decisions (relative to magnitude). */
static const double RES_TOL = 1e-8;

/* -------------------------------------------------------------------------
 * Small construction / evaluation helpers.
 * ---------------------------------------------------------------------- */

static Expr* mk_sym(const char* s)  { return expr_new_symbol(s); }
static Expr* mk_int(int64_t n)      { return expr_new_integer(n); }

static Expr* mk_fn1(const char* h, Expr* a) {
    return expr_new_function(mk_sym(h), (Expr*[]){ a }, 1);
}
static Expr* mk_fn2(const char* h, Expr* a, Expr* b) {
    return expr_new_function(mk_sym(h), (Expr*[]){ a, b }, 2);
}
static Expr* mk_fn3(const char* h, Expr* a, Expr* b, Expr* c) {
    return expr_new_function(mk_sym(h), (Expr*[]){ a, b, c }, 3);
}

/* Evaluate `call`, free it, return the (owned) result. */
static Expr* eval_take(Expr* call) {
    Expr* r = evaluate(call);
    expr_free(call);
    return r;
}

/* head[a] evaluated (a consumed). */
static Expr* ev1(const char* h, Expr* a) { return eval_take(mk_fn1(h, a)); }

/* True iff `e` is the compound `name[...]` by head name. */
static bool head_name_is(const Expr* e, const char* name) {
    return e && e->type == EXPR_FUNCTION &&
           e->data.function.head->type == EXPR_SYMBOL &&
           strcmp(e->data.function.head->data.symbol.name, name) == 0;
}

/* True iff any subexpression of `e` is a call with head `name`. */
static bool contains_head(const Expr* e, const char* name) {
    if (!e) return false;
    if (head_name_is(e, name)) return true;
    if (e->type != EXPR_FUNCTION) return false;
    if (contains_head(e->data.function.head, name)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (contains_head(e->data.function.args[i], name)) return true;
    return false;
}

/* True iff the symbol `x` occurs anywhere in `e`. */
static bool contains_symbol(const Expr* e, const Expr* x) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == x->data.symbol.name;
    if (e->type != EXPR_FUNCTION) return false;
    if (contains_symbol(e->data.function.head, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (contains_symbol(e->data.function.args[i], x)) return true;
    return false;
}

/* -------------------------------------------------------------------------
 * Numeric extraction.
 * ---------------------------------------------------------------------- */

/* Machine double from a concrete real leaf. */
static bool res_real_double(const Expr* e, double* out) {
    switch (e->type) {
        case EXPR_INTEGER: *out = (double)e->data.integer;     return true;
        case EXPR_REAL:    *out = e->data.real;                return true;
        case EXPR_BIGINT:  *out = numeric_mpz_to_double(e->data.bigint);   return true;
#ifdef USE_MPFR
        case EXPR_MPFR:    *out = mpfr_get_d(e->data.mpfr, MPFR_RNDN); return true;
#endif
        default: break;
    }
    int64_t n, d;
    if (is_rational((Expr*)e, &n, &d) && d != 0) { *out = (double)n / (double)d; return true; }
    return false;
}

/* -------------------------------------------------------------------------
 * Symbolic-parameter mode: sign-consistent numeric instantiation.
 *
 * When Integrate is called with an `Assumptions -> ...` option that constrains
 * the integrand's free parameters (e.g. `a > 0`, `0 < a < 1`, `n > 1`), a family
 * cannot classify a parameter-dependent pole or kernel frequency by a direct
 * numeric evaluation -- N[I a] stays symbolic.  Instead we pick ONE generic
 * value for each parameter consistent with the assumptions (`g_inst`, a List of
 * Rule[param, value]) and classify at that point, while the residue arithmetic
 * stays fully symbolic.  A single generic representative determines the
 * half-plane / sign whenever the assumptions pin it on a connected region (a
 * pole that stayed off the contour cannot have crossed it), so the resulting
 * symbolic closed form is correct by construction -- there is no numeric
 * quadrature crosscheck.  Convergence/applicability gates that could vary across
 * the region are instead checked against the assumption-guaranteed bounds (see
 * param_interval), so an under-constrained problem is refused, not guessed.
 *
 * g_inst is NULL outside symbolic-parameter mode, so every helper below behaves
 * exactly as before when no assumptions are supplied.
 * ---------------------------------------------------------------------- */
static Expr* g_inst = NULL;   /* List[Rule[param, Real], ...] or NULL */
static bool  g_all_pos = false;  /* true iff every instantiated parameter is > 0 */
/* The caller's raw Assumptions expression (mirrors g_inst; set/freed by the
 * frame that builds g_inst).  A family uses it with Refine/Simplify to certify a
 * convergence/sign gate over the WHOLE region when the interval machinery cannot
 * -- e.g. Re[A] < 0 for A = -a under a > 0, where param_interval sees the
 * compound -a as unbounded and the open bound a > 0 records lo = 0. */
static Expr* g_assume = NULL;
/* The caller's PrincipalValue -> True option, threaded into the keyhole-log
 * family so a simple pole on the branch cut (0, Inf) is admitted as a Cauchy
 * principal value rather than declined.  Set/restored around each
 * integrate_residue_try frame (NULL-safe default off). */
static bool  g_pv = false;
/* The assumption-guaranteed interval of each parameter (mirrors g_inst), so a
 * family can verify a convergence/applicability gate holds over the WHOLE
 * assumed region -- not merely at the single instantiation point (which would
 * wrongly accept e.g. n > 0 for a gate that needs n > 1). */
typedef struct { const char* sym; double lo, hi; } ParamBound;
static ParamBound g_bounds[16];
static size_t     g_nbounds = 0;
/* True in the COUPLED instantiation mode (a parameter bounded only by another, so
 * the representative point came from FindInstance rather than per-parameter
 * intervals).  Kept distinct from g_nbounds so the directly-bounded parameters
 * (e.g. the exponent a in x^a/(x^2+2b x+c), bounded -1<a<1) can still fill
 * g_bounds for the convergence gate while the trig family still recognises the
 * coupled mode for its degenerate-point retry. */
static bool       g_coupled = false;
/* True when the instantiation holds a complex value (a parameter constrained
 * only by Re/Im facts): only a classification certified over the region (see
 * res_certify) may then stand, since the families that do not log their
 * decisions would classify at a point that says nothing about the rest. */
static bool       g_complex_inst = false;

/* e with the parameter instantiation applied and evaluated (owned), or NULL if
 * no instantiation is active. */
static Expr* apply_inst(Expr* e) {
    if (!g_inst) return NULL;
    /* Quiet: substituting the representative point into a symbolic pole location
     * can hit 1/0 (a denominator that vanishes at that point, e.g. the leading
     * (b - c I)/2 of the z-quadratic for 1/(a + b Cos + c Sin)^2 at b = c = 0),
     * whose Power::infy / Infinity::indet must not leak from this internal probe. */
    return eval_take(mk_fn1("Quiet",
                            mk_fn2("ReplaceAll", expr_copy(e), expr_copy(g_inst))));
}

/* Numeric real & imaginary parts of a CONCRETE numeric e (via N, then Re/Im).
 * N runs inside Quiet: this is an internal classification probe, and a symbolic
 * pole evaluated at a degenerate instantiation point (e.g. a pole location whose
 * denominator vanishes there) would otherwise leak Power::infy / Infinity::indet
 * to the user -- bypassing Quiet[]/Check[].  A non-finite N is caught below. */
static bool res_reim_direct(Expr* e, double* re, double* im) {
    Expr* n = ev1("Quiet", mk_fn1("N", expr_copy(e)));
    if (!n) return false;
    if (is_infinity_sym(n) || is_neg_infinity_form(n) ||
        is_complex_infinity_sym(n) || is_indeterminate_sym(n)) { expr_free(n); return false; }
    Expr* rr = ev1("Re", expr_copy(n));
    Expr* ii = ev1("Im", n);   /* n consumed */
    bool ok = rr && ii && res_real_double(rr, re) && res_real_double(ii, im);
    if (rr) expr_free(rr);
    if (ii) expr_free(ii);
    return ok;
}

/* Numeric real & imaginary parts of e.  Tries a direct evaluation first; when
 * that leaves a symbolic residue and a parameter instantiation is active, it
 * retries under the instantiation, so a parameter-dependent quantity (a pole
 * `I a`, a kernel slope `k`) classifies at the generic point.  Returns false
 * unless both parts come out as finite reals. */
static bool res_reim(Expr* e, double* re, double* im) {
    if (res_reim_direct(e, re, im)) return true;
    if (g_inst) {
        Expr* s = apply_inst(e);
        if (s) { bool ok = res_reim_direct(s, re, im); expr_free(s); return ok; }
    }
    return false;
}

/* PowerExpand e when all parameters are known positive -- exposes the imaginary
 * unit inside radical pole locations (Sqrt[-4 a^2] -> 2 I a) so downstream
 * residue arithmetic and conjugation stay explicit.  Consumes e, returns owned;
 * a no-op outside all-positive symbolic-parameter mode. */
/*
 * PowerExpand is not an identity: Sqrt[u v] -> Sqrt[u] Sqrt[v] and
 * (u^p)^q -> u^(p q) hold only on part of the plane, and a pole location is a
 * NESTED complex radical -- Sqrt[(-2 b^2 - Sqrt[4 b^4 - 4 (b^4 + c^2)])/2] for
 * c^2 + (b^2 + x^2)^2 -- for which the expanded form can be a DIFFERENT root
 * of the denominator, even one in the other half-plane.  The pole was
 * classified (enclosed or not) as the original expression, so the cleaned
 * form is kept only when it is numerically the same point at the
 * instantiation and at two scaled copies of it; otherwise the original is
 * returned.  Without the check Integrate[Cos[a x]/(c^2 + (b^2 + x^2)^2),
 * {x, 0, Infinity}, Assumptions -> a > 0 && b > 0 && c > 0] summed residues
 * at the wrong roots and returned 0 (G&R 3.731.1-4). */
static bool res_same_point_scaled(Expr* p, Expr* q, double scale) {
    Expr* inst = expr_copy(g_inst);
    for (size_t i = 0; i < inst->data.function.arg_count; i++) {
        Expr* r = inst->data.function.args[i];
        double v;
        if (head_name_is(r, "Rule") && r->data.function.arg_count == 2 &&
            res_real_double(r->data.function.args[1], &v)) {
            expr_free(r->data.function.args[1]);
            r->data.function.args[1] = expr_new_real(v * scale);
        }
    }
    Expr* ps = eval_take(mk_fn1("Quiet", mk_fn2("ReplaceAll", expr_copy(p), expr_copy(inst))));
    Expr* qs = eval_take(mk_fn1("Quiet", mk_fn2("ReplaceAll", expr_copy(q), inst)));
    double pr, pi, qr, qi;
    bool same = ps && qs && res_reim_direct(ps, &pr, &pi) && res_reim_direct(qs, &qr, &qi) &&
                fabs(pr - qr) + fabs(pi - qi) <= 1e-9 * (1.0 + fabs(pr) + fabs(pi));
    if (ps) expr_free(ps);
    if (qs) expr_free(qs);
    return same;
}

static Expr* res_powerclean(Expr* e) {
    if (!(g_inst && g_all_pos)) return e;
    Expr* c = ev1("PowerExpand", expr_copy(e));
    if (c && res_same_point_scaled(e, c, 1.0) && res_same_point_scaled(e, c, 1.37) &&
        res_same_point_scaled(e, c, 0.61)) {
        expr_free(e);
        return c;
    }
    if (c) expr_free(c);
    return e;
}

/* Collapse a correct-but-ugly symbolic closed form when every parameter is known
 * positive.  Plain Simplify leaves radical surfaces a residue sum throws up --
 * Sqrt[(a+b)^2 (a-b)^2], Sqrt[-2 a^2], (a^4)^(1/4), ...  PowerExpand exposes them
 * (Sqrt[-c^2] -> I c, Sqrt[square] -> the base) and Refine under the stored
 * assumptions discharges the residual sign choices, then a final Simplify
 * finishes: e.g. the half-line 1/((x^2+a^2)(x^2+b^2)) closes to Pi/(2 a b (a+b)).
 * A no-op (plain Simplify) outside all-positive symbolic mode or when the raw
 * assumptions are unavailable.  Consumes e, returns owned. */
static Expr* res_close_positive(Expr* e) {
    if (!(g_inst && g_all_pos) || !g_assume) return ev1("Simplify", e);
    Expr* pe = ev1("Simplify", ev1("PowerExpand", e));
    if (!pe) return NULL;
    Expr* rf = eval_take(mk_fn2("Refine", pe, expr_copy(g_assume)));
    if (!rf) return NULL;
    return ev1("Simplify", rf);
}

/* Structural node count (cheap size metric; a smaller form is preferred). */
static size_t res_node_count(const Expr* e) {
    if (!e) return 0;
    size_t n = 1;
    if (e->type == EXPR_FUNCTION) {
        n += res_node_count(e->data.function.head);
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            n += res_node_count(e->data.function.args[i]);
    }
    return n;
}

/* True iff e contains a Power whose EXPONENT is not a plain number (Integer /
 * Real / BigInt / Rational) -- i.e. a symbolic-parameter exponent such as x^a or
 * Abs[z]^a.  A general Simplify of such a form grinds or hangs (the same shape
 * that hangs FullSimplify on (1-s)^(-nu) in the Ramanujan path), so the final
 * cleanup below skips its Simplify step for them. */
static bool res_has_symbolic_exponent(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_name_is((Expr*)e, "Power") && e->data.function.arg_count == 2) {
        const Expr* ex = e->data.function.args[1];
        if (ex->type != EXPR_INTEGER && ex->type != EXPR_REAL &&
            ex->type != EXPR_BIGINT && !head_name_is((Expr*)ex, "Rational"))
            return true;
    }
    if (res_has_symbolic_exponent(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (res_has_symbolic_exponent(e->data.function.args[i])) return true;
    return false;
}

/* True iff e is built ONLY from Plus/Times/Log/Rational and Power with an INTEGER
 * exponent, over numeric/symbol atoms -- i.e. an elementary rational-log form with
 * NO radical (Power^Rational) and NO trig/hyperbolic/Arg/Abs/special head.  Such a
 * form is safe to hand to FullSimplify (bounded, no nested-radical or Sec grind),
 * which a plain Simplify cannot fully reduce when a cancelling imaginary unit
 * survives the keyhole sum (the PV Log[x]/(x^2-a^2) lands on Pi^2/(4a)). */
static bool res_elementary_lograt(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER || e->type == EXPR_REAL ||
        e->type == EXPR_BIGINT || e->type == EXPR_SYMBOL) return true;
    if (e->type != EXPR_FUNCTION) return false;        /* string etc. */
    const Expr* h = e->data.function.head;
    if (h->type != EXPR_SYMBOL) return false;
    const char* hn = h->data.symbol.name;
    if (!(hn == SYM_Plus || hn == SYM_Times ||
          hn == SYM_Power || hn == SYM_Log ||
          hn == SYM_Rational || hn == SYM_Complex)) return false;
    if (hn == SYM_Power && e->data.function.arg_count == 2 &&
        e->data.function.args[1]->type != EXPR_INTEGER) return false;  /* radical / sym exp */
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!res_elementary_lograt(e->data.function.args[i])) return false;
    return true;
}

/* Final SOUND cleanup of a family's closed form under the caller's raw
 * Assumptions.  Every family is correct by construction, but several -- the
 * keyhole-log PV family, the conjugate-pair rational close, the hyperbolic strip
 * -- return a form laden with Arg/Abs/Sqrt[a^2]/(a^4)^(1/4) that the Assumptions
 * can discharge yet the per-family close (plain Simplify, or a close gated on
 * g_all_pos) does not.  Refine is SOUND: it rewrites Sqrt[a^2]->a, Abs[a]->a,
 * Arg[pos]->0, Arg[neg]->Pi ONLY when it can PROVE the sign from the assumptions
 * -- unlike the all-positive PowerExpand of res_close_positive, which is not and
 * is therefore never used here.  Simplify then combines the collapsed terms
 * (e.g. the keyhole-log PV #13 Log[x]/(x^2-a^2) closes to Pi^2/(4a) once the
 * sound Arg[-a]->Pi rewrite fires).
 *
 * Deliberately NO ComplexExpand: on a compact nested-radical conjugate-pair form
 * (e.g. 1/(x^4+2a x^2+1) on -1<a<1) ComplexExpand EXPLODES the expression into a
 * giant Re/Im tree that then HANGS Simplify -- while buying the collapsible
 * keyhole-log family nothing Refine does not already give.
 *
 * The candidate REPLACES the original only when strictly smaller by node count,
 * so a form that legitimately stays messy (Arg[I a], which Refine cannot reduce,
 * or a mixed-sign radical whose sign the assumptions do not pin) is never
 * enlarged or corrupted, and a family that already closed cleanly is untouched.
 * The Simplify step is skipped on a symbolic-parameter exponent (x^a), which it
 * would grind on.  Unlike res_close_positive this is decoupled from g_all_pos,
 * so the mixed-sign region and the keyhole-log family benefit too.  Consumes
 * `value`, returns owned. */
static Expr* res_refine_final(Expr* value, Expr* assumptions) {
    if (!value || !assumptions || value->type != EXPR_FUNCTION) return value;
    if (head_name_is(value, "ConditionalExpression")) return value;  /* don't disturb */
    bool sym_exp = res_has_symbolic_exponent(value);

    /* Refine is the sound sign collapse (Sqrt[a^2]->a, Abs[a]->a, Arg[pos]->0,
     * Arg[neg]->Pi), proven from the assumptions -- never the unsound PowerExpand
     * of res_close_positive.  Simplify then combines the collapsed terms.  On a
     * symbolic-parameter exponent (x^a) the Simplify is skipped: it grinds on the
     * (1-s)^(-nu) shape.  No ComplexExpand -- on a nested-radical conjugate-pair
     * form (the #11 quartic) it explodes into a giant tree that hangs Simplify,
     * while buying the collapsible families nothing Refine does not already give. */
    Expr* cand = eval_take(mk_fn2("Refine", expr_copy(value), expr_copy(assumptions)));
    if (cand && !sym_exp)
        cand = eval_take(mk_fn2("Simplify", cand, expr_copy(assumptions)));
    if (!cand) return value;
    /* Finishing pass for the keyhole-log PV shape: once Refine/Simplify have
     * collapsed the Arg/Abs/Sqrt, a cancelling imaginary unit can survive that
     * plain Simplify re-factors apart (Pi^2/(4a) left as a half-combined form with
     * a stray I).  FullSimplify lands the real closed form -- but it is unsafe on
     * radical (#11/#16) and trig (#17 Sec) and symbolic-exponent (#4) forms, so it
     * runs ONLY on a small radical-/trig-free elementary rational-log form. */
    if (res_elementary_lograt(cand) && res_node_count(cand) <= 256) {
        Expr* fs = eval_take(mk_fn2("FullSimplify", expr_copy(cand), expr_copy(assumptions)));
        if (fs) {
            if (res_node_count(fs) < res_node_count(cand)) { expr_free(cand); cand = fs; }
            else expr_free(fs);
        }
    }
    /* Replace only when strictly smaller, so a legitimately-messy result (Arg[I a]
     * Refine cannot reduce; a mixed-sign radical the assumptions do not pin; the
     * already-clean Sec form of the hyperbolic strip) is never enlarged. */
    if (res_node_count(cand) < res_node_count(value)) { expr_free(value); return cand; }
    expr_free(cand);
    return value;
}

/* Bound classification: 0 = symbolic/complex, 1 = finite (value in *v), 2 = +Inf,
 * 3 = -Inf. */
static int res_bound(Expr* e, double* v) {
    if (is_infinity_sym(e))      return 2;
    if (is_neg_infinity_form(e)) return 3;
    double re, im;
    if (!res_reim(e, &re, &im))  return 0;
    if (fabs(im) > RES_TOL * (1.0 + fabs(re))) return 0;   /* genuinely complex */
    *v = re;
    return 1;
}

/* True iff (a, b) is exactly (-Infinity, +Infinity). */
static bool is_neg_pos_infinity(Expr* a, Expr* b) {
    double v;
    return res_bound(a, &v) == 3 && res_bound(b, &v) == 2;
}

/* True iff (a, b) is (0, +Infinity). */
static bool is_zero_pos_infinity(Expr* a, Expr* b) {
    double av, bv;
    return res_bound(a, &av) == 1 && fabs(av) < RES_TOL && res_bound(b, &bv) == 2;
}

/* True iff (a, b) == (-1, 1). */
static bool is_pm1_interval(Expr* a, Expr* b) {
    double av, bv;
    return res_bound(a, &av) == 1 && fabs(av + 1.0) < RES_TOL &&
           res_bound(b, &bv) == 1 && fabs(bv - 1.0) < RES_TOL;
}

/* True iff (a, b) is a full trig period: (0, 2Pi) or (-Pi, Pi). */
static bool is_full_period(Expr* a, Expr* b) {
    double av, bv;
    if (res_bound(a, &av) != 1 || res_bound(b, &bv) != 1) return false;
    double two_pi = 2.0 * M_PI;
    if (fabs(av) < 1e-9 && fabs(bv - two_pi) < 1e-9) return true;          /* (0, 2Pi)  */
    if (fabs(av + M_PI) < 1e-9 && fabs(bv - M_PI) < 1e-9) return true;     /* (-Pi, Pi) */
    return false;
}

/* -------------------------------------------------------------------------
 * Rational structure: numerator / denominator polynomials and their degrees.
 * ---------------------------------------------------------------------- */

/* Degree of polynomial p in x via Length[CoefficientList[p, x]] - 1, or -1 if p
 * is not a polynomial in x. */
static bool res_polyq(Expr* p, Expr* x);
static int res_degree(Expr* p, Expr* x) {
    if (!res_polyq(p, x)) return -1;   /* no CoefficientList::poly leak */
    Expr* cl = eval_take(mk_fn2("CoefficientList", expr_copy(p), expr_copy(x)));
    if (!cl) return -1;
    int deg = -1;
    if (head_name_is(cl, "List")) deg = (int)cl->data.function.arg_count - 1;
    expr_free(cl);
    return deg;
}

/* PolynomialQ[p, x]. */
static bool res_polyq(Expr* p, Expr* x) {
    Expr* v = eval_take(mk_fn2("PolynomialQ", expr_copy(p), expr_copy(x)));
    bool ok = v && v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_True;
    if (v) expr_free(v);
    return ok;
}

/* Together[expr] -> (Numerator, Denominator).  On success both *num, *den are
 * owned; returns false (nothing owned) if either cannot be formed. */
static bool res_num_den(Expr* expr, Expr** num, Expr** den) {
    *num = *den = NULL;
    Expr* tog = ev1("Together", expr_copy(expr));
    if (!tog) return false;
    Expr* n = ev1("Numerator", expr_copy(tog));
    Expr* d = ev1("Denominator", tog);   /* tog consumed */
    if (!n || !d) { if (n) expr_free(n); if (d) expr_free(d); return false; }
    *num = n; *den = d;
    return true;
}

/* -------------------------------------------------------------------------
 * Pole finding + classification.
 * ---------------------------------------------------------------------- */

typedef struct { Expr** v; size_t n, cap; } ExprVec;
static void ev_init(ExprVec* s) { s->v = NULL; s->n = s->cap = 0; }
static void ev_push(ExprVec* s, Expr* e) {
    if (s->n == s->cap) { s->cap = s->cap ? s->cap * 2 : 8;
                          s->v = realloc(s->v, s->cap * sizeof(*s->v)); }
    s->v[s->n++] = e;
}
static void ev_free(ExprVec* s) {
    for (size_t i = 0; i < s->n; i++) expr_free(s->v[i]);
    free(s->v); ev_init(s);
}

/* -------------------------------------------------------------------------
 * Pole-classification certificates.
 *
 * In symbolic-parameter mode a family reads each contour decision -- is the
 * pole q above the real axis, inside the unit circle, is the kernel frequency
 * k positive -- off ONE representative point of the assumed region.  A sample
 * is never a proof: the region can be disconnected (Element[q, Reals] &&
 * q^2 != 1, where the pole z = q of 1/(1 - 2 q Cos[x] + q^2) crosses |z| = 1
 * at q = +-1, so the value read at q ~ 0 was returned for |q| > 1 too), and
 * a pole label can be non-analytic in a complex parameter (Sqrt[-a^2] is I a
 * for Im a < 0 and -I a for Im a > 0, so a real sample point says nothing
 * about Re[a] > 0).  So every parametric decision is LOGGED as the predicate
 * it asserts (Im[q] > 0, Abs[q] < 1, k > 0, Im[q] == 0 for a pole on the
 * contour), and a value is accepted only once the whole log is certified over
 * the region by one of two sound arguments:
 *
 *   (M1) the predicate itself: Refine[pred, region] is True, or
 *        Reduce[region && !pred] is False;
 *   (M3) continuity, for the contour-crossing decisions (half-plane, disk, on
 *        the contour) of a REAL pole polynomial with REAL parameters on a
 *        CONNECTED region: such a pole reaches the real axis only by meeting
 *        its conjugate, and a pole of a trig integrand reaches |z| = 1 only by
 *        meeting its reflection 1/conj(z) -- a double root either way -- or by
 *        escaping to 0 or Infinity.  So when crit = disc * lc (* trailing
 *        coefficient on the circle) has no zero in the region, every crossing
 *        decision is the same at every point of it.
 *
 * A log that neither argument certifies withdraws the value (the region is
 * then split along the critical values when it has one real parameter, see
 * res_critical_split).  Each family's log is rolled back when it declines, so
 * only the decisions behind the value that is returned are certified.
 * ---------------------------------------------------------------------- */
enum { DEC_HP = 1, DEC_DISK = 2, DEC_POS = 4 };
typedef struct { Expr* pred; int kind; } ResDecision;
static ResDecision* g_dec = NULL;
static size_t g_ndec = 0, g_capdec = 0;

static void res_dec_rollback(size_t n) {
    while (g_ndec > n) { g_ndec--; expr_free(g_dec[g_ndec].pred); }
    if (g_ndec == 0 && g_dec) { free(g_dec); g_dec = NULL; g_capdec = 0; }
}

/* Record the decision that the PARAMETRIC quantity q classified as `side` at
 * the instantiation point: DEC_HP side = sign of Im[q]; DEC_DISK side = sign
 * of Abs[q] - 1; DEC_POS side = sign of the real q.  A quantity that is
 * numeric without the instantiation needs no certificate.  No-op outside
 * symbolic-parameter mode. */
static void res_note(Expr* q, int kind, int side) {
    if (!g_inst || !q) return;
    double r, i;
    if (res_reim_direct(q, &r, &i)) return;
    const char* rel = side > 0 ? "Greater" : side < 0 ? "Less" : "Equal";
    Expr* lhs = kind == DEC_HP   ? mk_fn1("Im", expr_copy(q))
              : kind == DEC_DISK ? mk_fn1("Abs", expr_copy(q))
              :                    expr_copy(q);
    Expr* pred = mk_fn2(rel, lhs, mk_int(kind == DEC_DISK ? 1 : 0));
    if (g_ndec == g_capdec) {
        g_capdec = g_capdec ? 2 * g_capdec : 16;
        g_dec = realloc(g_dec, g_capdec * sizeof(*g_dec));
    }
    g_dec[g_ndec].pred = pred;
    g_dec[g_ndec].kind = kind;
    g_ndec++;
}

/* Memo of (predicate, region) -> certified, for the outermost frame: the
 * re-derivations at further points (critical pieces, sign orthants) reach the
 * same symbolic pole labels again. */
#define RES_CERT_CACHE 64
static Expr* g_cc_pred[RES_CERT_CACHE];
static Expr* g_cc_region[RES_CERT_CACHE];
static bool  g_cc_ok[RES_CERT_CACHE];
static size_t g_ncc = 0;
static void res_cert_cache_clear(void) {
    for (size_t i = 0; i < g_ncc; i++) { expr_free(g_cc_pred[i]); expr_free(g_cc_region[i]); }
    g_ncc = 0;
}

/* Forward declarations (defined with the instantiation machinery below). */
static size_t collect_params(const Expr* e, const Expr* x, ParamBound* pb,
                             size_t cap, size_t n);
static bool res_param_known_real(const char* sym, const Expr* fact);
static Expr* res_critical_poly(Expr* f, Expr* x, bool half_line);
static void absorb_fact(ParamBound* pb, size_t np, Expr* fact);

/* True iff e mentions sym outside Re/Im/Abs/Arg/Conjugate and is free of I. */
static bool res_real_side_mentions(const Expr* e, const char* sym, bool* saw) {
    if (!e) return true;
    if (e->type == EXPR_SYMBOL) {
        if (e->data.symbol.name == SYM_I) return false;
        if (e->data.symbol.name == sym) *saw = true;
        return true;
    }
    if (e->type != EXPR_FUNCTION) return true;
    if (head_name_is(e, "Complex")) return false;
    /* Re/Im/Abs/Arg of anything is real: no mention of sym inside counts. */
    if (head_name_is(e, "Re") || head_name_is(e, "Im") || head_name_is(e, "Abs") ||
        head_name_is(e, "Arg")) return true;
    if (head_name_is(e, "Conjugate")) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!res_real_side_mentions(e->data.function.args[i], sym, saw)) return false;
    return true;
}

/* True iff the region makes `sym` real.  Beyond res_param_known_real, the
 * convention of the assumption system: a parameter that occurs in an order
 * relation free of I and of Re/Im/Abs/Arg (a > b > 0, a > Sqrt[b^2 + c^2])
 * is a real parameter -- an order relation is a statement about reals. */
static bool res_known_real(const char* sym, const Expr* region) {
    if (res_param_known_real(sym, region)) return true;
    if (!region || region->type != EXPR_FUNCTION) return false;
    size_t ac = region->data.function.arg_count;
    if (head_name_is(region, "And") || head_name_is(region, "List")) {
        for (size_t i = 0; i < ac; i++)
            if (res_known_real(sym, region->data.function.args[i])) return true;
        return false;
    }
    bool ineq = head_name_is(region, "Inequality");
    if (ineq || head_name_is(region, "Less") || head_name_is(region, "Greater") ||
        head_name_is(region, "LessEqual") || head_name_is(region, "GreaterEqual")) {
        bool saw = false;
        for (size_t i = 0; i < ac; i++) {
            if (ineq && (i & 1)) continue;
            if (!res_real_side_mentions(region->data.function.args[i], sym, &saw)) return false;
        }
        return saw;
    }
    return false;
}

/* A List of the parameter symbols pb[0..np). */
static Expr* res_param_list(const ParamBound* pb, size_t np) {
    Expr** vs = malloc((np ? np : 1) * sizeof(*vs));
    for (size_t i = 0; i < np; i++) vs[i] = mk_sym(pb[i].sym);
    Expr* l = expr_new_function(mk_sym("List"), vs, np);
    free(vs);
    return l;
}

/* q evaluated under a short time budget and Quiet (an internal proof attempt:
 * neither its messages nor a slow Reduce may reach the user). */
static Expr* res_eval_budget(Expr* call, int seconds) {
    return eval_take(mk_fn3("TimeConstrained", mk_fn1("Quiet", call), mk_int(seconds),
                            mk_sym("$Failed")));
}
static bool res_is_sym(const Expr* e, const char* name) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == name;
}

static bool res_free_of_i(const Expr* e);

/* True iff e holds a power with a non-integer exponent. */
static bool res_has_radical(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_name_is(e, "Power") && e->data.function.arg_count == 2 &&
        e->data.function.args[1]->type != EXPR_INTEGER) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (res_has_radical(e->data.function.args[i])) return true;
    return false;
}

/* (M1) True iff `pred` provably holds at every point of `region`. */
static bool res_pred_holds(Expr* pred, Expr* region, Expr* vars, bool all_real) {
    for (size_t i = 0; i < g_ncc; i++)
        if (expr_eq(g_cc_pred[i], pred) && expr_eq(g_cc_region[i], region)) return g_cc_ok[i];
    bool ok = false;
    /* Abs of a radical label: Refine cannot settle it and is slow there
     * (about a second for (-a + Sqrt[a^2 - b^2])/b); the continuity
     * arguments own the unit-circle decisions. */
    bool abs_radical = head_name_is(pred->data.function.args[0], "Abs") &&
                       res_has_radical(pred->data.function.args[0]);
    Expr* r = abs_radical ? NULL
            : res_eval_budget(mk_fn2("Refine", expr_copy(pred), expr_copy(region)), 3);
    ok = res_is_sym(r, SYM_True);
    /* Refine may leave a residual relation in the parameters alone
     * (Im[I b + Sqrt[c - b^2]] > 0 under c > b^2 becomes b > 0): decide it. */
    if (!ok && r && !res_is_sym(r, SYM_False) && r->type == EXPR_FUNCTION &&
        !contains_head(r, "Im") && !contains_head(r, "Re") && !contains_head(r, "Abs") &&
        !contains_head(r, "Arg") && !contains_head(r, "Refine") &&
        !contains_head(r, "TimeConstrained") && res_free_of_i(r)) {
        Expr* call = mk_fn3("Reduce", mk_fn2("And", expr_copy(region), mk_fn1("Not", expr_copy(r))),
                            expr_copy(vars), mk_sym(SYM_Reals));
        Expr* rr = all_real ? res_eval_budget(call, 3) : (expr_free(call), (Expr*)NULL);
        ok = res_is_sym(rr, SYM_False);
        if (rr) expr_free(rr);
    }
    if (r) expr_free(r);
    if (!ok) {
        /* With every parameter real, ComplexExpand turns Im/Abs of an
         * expression in them into a real one Reduce can decide. */
        Expr* p2 = all_real ? ev1("ComplexExpand", expr_copy(pred)) : expr_copy(pred);
        /* An Arg (ComplexExpand's polar form of a radical) is beyond Reduce
         * over the reals: do not ask. */
        if (p2 && !(all_real && (contains_head(p2, "Arg") || contains_head(p2, "Im") ||
                                 contains_head(p2, "Re")))) {
            Expr* neg = mk_fn2("And", expr_copy(region), mk_fn1("Not", p2));
            Expr* call = all_real
                ? mk_fn3("Reduce", neg, expr_copy(vars), mk_sym(SYM_Reals))
                : mk_fn2("Reduce", neg, expr_copy(vars));
            Expr* rr = res_eval_budget(call, 3);
            ok = res_is_sym(rr, SYM_False);
            if (rr) expr_free(rr);
        } else if (p2) expr_free(p2);
    }
    if (g_ncc < RES_CERT_CACHE) {
        g_cc_pred[g_ncc] = expr_copy(pred);
        g_cc_region[g_ncc] = expr_copy(region);
        g_cc_ok[g_ncc] = ok;
        g_ncc++;
    }
    return ok;
}

/* True iff the expression is free of the imaginary unit (no I, no Complex). */
static bool res_free_of_i(const Expr* e) {
    if (!e) return true;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name != SYM_I;
    if (e->type != EXPR_FUNCTION) return true;
    if (head_name_is(e, "Complex")) return false;
    if (!res_free_of_i(e->data.function.head)) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!res_free_of_i(e->data.function.args[i])) return false;
    return true;
}

/* True iff side s of a relation is affine in the parameters vars (every
 * partial derivative is parameter-free). */
static bool res_affine_in(Expr* s, const ParamBound* pb, size_t np) {
    for (size_t i = 0; i < np; i++) {
        Expr* p = mk_sym(pb[i].sym);
        Expr* d = eval_take(mk_fn2("D", expr_copy(s), expr_copy(p)));
        expr_free(p);
        if (!d) return false;
        bool free_ = true;
        for (size_t j = 0; j < np && free_; j++) {
            Expr* q = mk_sym(pb[j].sym);
            if (contains_symbol(d, q)) free_ = false;
            expr_free(q);
        }
        expr_free(d);
        if (!free_) return false;
    }
    return true;
}

/* True iff g is continuous wherever `rest` holds (vars the real parameters):
 * built from numbers and parameters by Plus, Times, nonnegative integer
 * powers, and fractional powers of a base proved nonnegative on `rest`. */
static bool res_continuous_on(Expr* g, Expr* rest, Expr* vars) {
    if (!g || g->type != EXPR_FUNCTION) return true;
    if (head_name_is(g, "Plus") || head_name_is(g, "Times")) {
        for (size_t i = 0; i < g->data.function.arg_count; i++)
            if (!res_continuous_on(g->data.function.args[i], rest, vars)) return false;
        return true;
    }
    if (head_name_is(g, "Power") && g->data.function.arg_count == 2) {
        Expr* bse = g->data.function.args[0];
        Expr* ex = g->data.function.args[1];
        if (!res_continuous_on(bse, rest, vars)) return false;
        if (ex->type == EXPR_INTEGER) return ex->data.integer >= 0;
        int64_t n, d;
        if (!is_rational(ex, &n, &d) || n < 0) return false;
        Expr* q = res_eval_budget(mk_fn3("Reduce",
                      mk_fn2("And", expr_copy(rest), mk_fn2("Less", expr_copy(bse), mk_int(0))),
                      expr_copy(vars), mk_sym(SYM_Reals)), 3);
        bool ok = res_is_sym(q, SYM_False);
        if (q) expr_free(q);
        return ok;
    }
    return false;
}

/* True iff the region is provably connected.  One parameter: Reduce over the
 * reals gives True or a single interval.  Several: a conjunction of relations
 * affine in the parameters (a convex polyhedron) plus domain facts; or an
 * epigraph p > g(others) (p < g, p >= g, p <= g) of a function continuous on a
 * connected region of the other parameters, in which no other fact mentions
 * p -- homeomorphic to that region times a half-line. */
static bool res_region_connected(Expr* region, const ParamBound* pb, size_t np) {
    if (np == 1) {
        Expr* r = res_eval_budget(mk_fn3("Reduce", expr_copy(region), mk_sym(pb[0].sym),
                                         mk_sym(SYM_Reals)), 3);
        bool ok = r && (res_is_sym(r, SYM_True) ||
                        head_name_is(r, "Less") || head_name_is(r, "Greater") ||
                        head_name_is(r, "LessEqual") || head_name_is(r, "GreaterEqual") ||
                        head_name_is(r, "Inequality"));
        if (r) expr_free(r);
        return ok;
    }
    /* Flatten the conjunction. */
    Expr* conj[32];
    size_t nc = 0;
    Expr* stack[32];
    size_t ns = 0;
    stack[ns++] = region;
    while (ns > 0) {
        Expr* e = stack[--ns];
        if (head_name_is(e, "And") || head_name_is(e, "List")) {
            for (size_t i = 0; i < e->data.function.arg_count; i++) {
                if (ns == 32) return false;
                stack[ns++] = e->data.function.args[i];
            }
        } else if (!res_is_sym(e, SYM_True)) {
            if (nc == 32) return false;
            conj[nc++] = e;
        }
    }
    bool affine = true;
    for (size_t k = 0; k < nc && affine; k++) {
        Expr* e = conj[k];
        if (head_name_is(e, "Element")) continue;            /* domain fact */
        bool rel = head_name_is(e, "Less") || head_name_is(e, "Greater") ||
                   head_name_is(e, "LessEqual") || head_name_is(e, "GreaterEqual");
        bool ineq = head_name_is(e, "Inequality");
        if (!rel && !ineq) { affine = false; break; }
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            if (ineq && (i & 1)) continue;
            if (!res_affine_in(e->data.function.args[i], pb, np)) { affine = false; break; }
        }
    }
    if (affine) return true;
    /* Epigraph: every fact (bar Element) mentioning p is p > g_i (or g_i < p,
     * >=, <=) with g_i free of p, all bounds on the same side; the region is
     * then {p > max g_i} over the rest (or {p < min g_i}), connected when the
     * g_i are continuous there and the rest is connected. */
    for (size_t i = 0; i < np; i++) {
        Expr* ps = mk_sym(pb[i].sym);
        int dir = 0;                     /* +1 lower bounds, -1 upper bounds */
        bool clash = false, any = false;
        bool* mine = calloc(nc ? nc : 1, sizeof(bool));
        for (size_t k = 0; k < nc && !clash; k++) {
            Expr* e = conj[k];
            if (head_name_is(e, "Element") || !contains_symbol(e, ps)) continue;
            bool gt = head_name_is(e, "Greater") || head_name_is(e, "GreaterEqual");
            bool lt = head_name_is(e, "Less") || head_name_is(e, "LessEqual");
            if ((!gt && !lt) || e->data.function.arg_count != 2) { clash = true; break; }
            Expr* L = e->data.function.args[0];
            Expr* R = e->data.function.args[1];
            int d;
            if (L->type == EXPR_SYMBOL && L->data.symbol.name == pb[i].sym && !contains_symbol(R, ps))
                d = gt ? 1 : -1;
            else if (R->type == EXPR_SYMBOL && R->data.symbol.name == pb[i].sym && !contains_symbol(L, ps))
                d = gt ? -1 : 1;
            else { clash = true; break; }
            if (dir != 0 && d != dir) { clash = true; break; }
            dir = d; any = true; mine[k] = true;
        }
        if (clash || !any) { free(mine); expr_free(ps); continue; }
        Expr** rest = malloc((nc ? nc : 1) * sizeof(*rest));
        size_t nr = 0;
        for (size_t k = 0; k < nc; k++)
            if (!mine[k]) rest[nr++] = expr_copy(conj[k]);
        Expr* restr = nr == 0 ? mk_sym(SYM_True)
                    : nr == 1 ? rest[0]
                    : expr_new_function(mk_sym("And"), rest, nr);
        free(rest);
        ParamBound sub[32];
        size_t nsub = 0;
        for (size_t j = 0; j < np && nsub < 32; j++) if (j != i) sub[nsub++] = pb[j];
        Expr* subvars = res_param_list(sub, nsub);
        bool ok = true;
        for (size_t k = 0; k < nc && ok; k++) {
            if (!mine[k]) continue;
            Expr* e = conj[k];
            Expr* g = (e->data.function.args[0]->type == EXPR_SYMBOL &&
                       e->data.function.args[0]->data.symbol.name == pb[i].sym)
                    ? e->data.function.args[1] : e->data.function.args[0];
            ok = res_continuous_on(g, restr, subvars);
        }
        if (ok && nsub > 0) ok = res_region_connected(restr, sub, nsub);
        expr_free(subvars);
        expr_free(restr);
        free(mine);
        expr_free(ps);
        if (ok) return true;
    }
    return false;
}

/* The pole polynomial of a full-period trig integrand in z = Exp[I x], with
 * the factors of z removed (z = 0 is never on the circle), and its crossing
 * polynomial disc * lc * trailing coefficient; owned, or NULL.  *real_out:
 * the trig denominator is free of I (a real trig polynomial, whose poles come
 * in pairs z, 1/conj(z)). */
static Expr* res_trig_crit(Expr* f, Expr* x, bool* real_out) {
    *real_out = false;
    Expr* te = ev1("TrigExpand", expr_copy(f));
    Expr* D = te ? ev1("Denominator", ev1("Together", te)) : NULL;
    if (!D) return NULL;
    *real_out = res_free_of_i(D);
    Expr* z = mk_sym(RES_W);
    Expr* rules = mk_fn2("List",
        mk_fn2("Rule", mk_fn1("Cos", expr_copy(x)),
               mk_fn2("Times", mk_fn2("Plus", expr_copy(z), mk_fn2("Power", expr_copy(z), mk_int(-1))),
                      mk_fn2("Power", mk_int(2), mk_int(-1)))),
        mk_fn2("Rule", mk_fn1("Sin", expr_copy(x)),
               mk_fn2("Times", mk_fn2("Plus", expr_copy(z),
                           mk_fn2("Times", mk_int(-1), mk_fn2("Power", expr_copy(z), mk_int(-1)))),
                      mk_fn2("Power", mk_fn2("Times", mk_int(2), mk_sym(SYM_I)), mk_int(-1)))));
    Expr* Dz = ev1("Numerator", ev1("Together", eval_take(mk_fn2("ReplaceAll", D, rules))));
    Expr* crit = NULL;
    if (Dz && !contains_symbol(Dz, x) && res_polyq(Dz, z) && res_degree(Dz, z) >= 1) {
        /* Square-free part, then strip z^k. */
        Expr* g  = eval_take(mk_fn2("PolynomialGCD", expr_copy(Dz),
                                    mk_fn2("D", expr_copy(Dz), expr_copy(z))));
        Expr* sf = g ? eval_take(mk_fn1("Cancel", mk_fn2("Times", expr_copy(Dz),
                                                         mk_fn2("Power", g, mk_int(-1)))))
                     : NULL;
        for (int k = 0; sf && k < 64; k++) {
            Expr* c0 = eval_take(mk_fn2("ReplaceAll", expr_copy(sf),
                                        mk_fn2("Rule", expr_copy(z), mk_int(0))));
            bool zero = c0 && c0->type == EXPR_INTEGER && c0->data.integer == 0;
            if (c0) expr_free(c0);
            if (!zero) break;
            sf = eval_take(mk_fn1("Cancel", mk_fn2("Times", sf, mk_fn2("Power", expr_copy(z), mk_int(-1)))));
        }
        int ds = sf ? res_degree(sf, z) : -1;
        if (ds >= 1 && ds <= 12) {
            /* A pole escaping to Infinity stays outside the circle and one
             * reaching 0 stays inside: only a double root can sit on |z| = 1
             * as it crosses, so the discriminant alone is the crossing set. */
            crit = ds == 1 ? mk_int(1)
                 : eval_take(mk_fn2("Discriminant", expr_copy(sf), expr_copy(z)));
        }
        if (sf) expr_free(sf);
    }
    if (Dz) expr_free(Dz);
    expr_free(z);
    if (crit && (contains_symbol(crit, x) ||
                 (crit->type == EXPR_INTEGER && crit->data.integer == 0))) {
        expr_free(crit); crit = NULL;
    }
    return crit;
}

static Expr* res_desqrt(Expr* e);

/* (M3) True iff every contour-crossing decision of kinds `mask` is constant
 * over `region` by the continuity argument above. */
static bool res_crossing_ok(Expr* f, Expr* x, Expr* region, int mask,
                            const ParamBound* pb, size_t np, Expr* vars) {
    if (np == 0) return false;
    for (size_t i = 0; i < np; i++)
        if (!res_known_real(pb[i].sym, region)) return false;
    Expr* crit = mk_int(1);
    if (mask & DEC_HP) {
        Expr* P; Expr* Q;
        if (!res_num_den(f, &P, &Q)) { expr_free(crit); return false; }
        expr_free(P);
        bool real = res_free_of_i(Q);
        expr_free(Q);
        Expr* c = real ? res_critical_poly(f, x, false) : NULL;
        if (!c) { expr_free(crit); return false; }
        crit = eval_take(mk_fn2("Times", crit, c));
    }
    if (mask & DEC_DISK) {
        bool real;
        Expr* c = res_trig_crit(f, x, &real);
        if (c && !real) { expr_free(c); c = NULL; }
        if (!c) { expr_free(crit); return false; }
        crit = eval_take(mk_fn2("Times", crit, c));
    }
    if (!crit) return false;
    if (!res_region_connected(region, pb, np)) { expr_free(crit); return false; }
    /* The zeros of crit lie among those of its numerator. */
    crit = ev1("Numerator", ev1("Together", crit));
    Expr* r = crit ? res_eval_budget(mk_fn3("Reduce",
                  mk_fn2("And", res_desqrt(region), mk_fn2("Equal", crit, mk_int(0))),
                  expr_copy(vars), mk_sym(SYM_Reals)), 5) : NULL;
    bool ok = res_is_sym(r, SYM_False);
    if (r) expr_free(r);
    return ok;
}

static bool res_has_param_radical(const Expr* e, const Expr* x);

/* Context of the complex-parameter crossing argument (M3'): the parameters
 * written as real variables (a complex p as p_re + I p_im). */
typedef struct {
    Expr* subst;       /* List[p -> p_re + I p_im, ...] for the complex params */
    Expr* region;      /* the region in the real variables                    */
    Expr* vars;        /* List of every real variable                         */
    ParamBound vb[32]; /* the same, as names, for res_region_connected        */
    size_t nv;
} ResRealCtx;

/* -Sqrt[S] as matched: *S set (borrowed) for Power[S, 1/2] (sign +1) or
 * Times[-1, Power[S, 1/2]] (sign -1); 0 otherwise. */
static int res_sqrt_side(Expr* e, Expr** S) {
    if (head_name_is(e, "Power") && e->data.function.arg_count == 2) {
        int64_t n, d;
        if (is_rational(e->data.function.args[1], &n, &d) && n == 1 && d == 2) {
            *S = e->data.function.args[0];
            return 1;
        }
    }
    if (head_name_is(e, "Times") && e->data.function.arg_count == 2 &&
        e->data.function.args[0]->type == EXPR_INTEGER &&
        e->data.function.args[0]->data.integer == -1 &&
        res_sqrt_side(e->data.function.args[1], S) == 1) return -1;
    return 0;
}

/* The region with each square-root bound squared away, an equivalent
 * polynomial statement for Reduce: Sqrt[S] < R is R > 0 && S < R^2 && S >= 0,
 * and L < -Sqrt[S] is L < 0 && S < L^2 && S >= 0 (likewise <=, and the
 * mirrored Greater forms).  Other facts are kept.  Owned. */
static Expr* res_desqrt(Expr* e) {
    if (head_name_is(e, "And") || head_name_is(e, "List")) {
        size_t n = e->data.function.arg_count;
        Expr** a = malloc((n ? n : 1) * sizeof(*a));
        for (size_t i = 0; i < n; i++) a[i] = res_desqrt(e->data.function.args[i]);
        Expr* r = expr_new_function(mk_sym("And"), a, n);
        free(a);
        return r;
    }
    bool lt = head_name_is(e, "Less") || head_name_is(e, "LessEqual");
    bool gt = head_name_is(e, "Greater") || head_name_is(e, "GreaterEqual");
    if ((lt || gt) && e->data.function.arg_count == 2) {
        bool strict = head_name_is(e, "Less") || head_name_is(e, "Greater");
        /* normalise to small < big */
        Expr* sm = lt ? e->data.function.args[0] : e->data.function.args[1];
        Expr* bg = lt ? e->data.function.args[1] : e->data.function.args[0];
        Expr* S = NULL;
        int ss = res_sqrt_side(sm, &S);
        Expr* other = bg;
        bool sqrt_small = ss == 1;                     /* Sqrt[S] < other  */
        if (!sqrt_small) {
            ss = res_sqrt_side(bg, &S);
            other = sm;
            if (ss != -1) return expr_copy(e);         /* other < -Sqrt[S] */
        }
        const char* rel = strict ? "Less" : "LessEqual";
        Expr* sq = mk_fn2("Power", expr_copy(other), mk_int(2));
        Expr* sign = sqrt_small ? mk_fn2(strict ? "Greater" : "GreaterEqual", expr_copy(other), mk_int(0))
                                : mk_fn2(strict ? "Less" : "LessEqual", expr_copy(other), mk_int(0));
        return mk_fn3("And", sign, mk_fn2(rel, expr_copy(S), sq),
                      mk_fn2("GreaterEqual", expr_copy(S), mk_int(0)));
    }
    return expr_copy(e);
}

/* Reduce[region && cond, vars (+ extra), Reals] is False (cond consumed). */
static bool res_rr_empty(ResRealCtx* c, Expr* cond, Expr* extra_vars) {
    Expr* vars = expr_copy(c->vars);
    if (extra_vars) {
        vars = eval_take(mk_fn2("Join", vars, extra_vars));
        if (!vars) { expr_free(cond); return false; }
    }
    Expr* r = res_eval_budget(mk_fn3("Reduce", mk_fn2("And", res_desqrt(c->region), cond),
                                     vars, mk_sym(SYM_Reals)), 5);
    bool ok = res_is_sym(r, SYM_False);
    if (r) expr_free(r);
    return ok;
}

/* e (in the parameters) as Re == 0 && Im == 0 in the real variables. */
static Expr* res_rr_zero(ResRealCtx* c, Expr* e) {
    Expr* es = eval_take(mk_fn2("ReplaceAll", expr_copy(e), expr_copy(c->subst)));
    Expr* re = ev1("ComplexExpand", mk_fn1("Re", expr_copy(es)));
    Expr* im = ev1("ComplexExpand", mk_fn1("Im", es));
    return mk_fn2("And", mk_fn2("Equal", re, mk_int(0)), mk_fn2("Equal", im, mk_int(0)));
}

/* True iff e depends on a complex parameter (a symbol substituted by c->subst). */
static bool res_rr_complex_dep(ResRealCtx* c, const Expr* e) {
    for (size_t i = 0; i < c->subst->data.function.arg_count; i++)
        if (contains_symbol(e, c->subst->data.function.args[i]->data.function.args[0])) return true;
    return false;
}

/* True iff the label q is a continuous function of the parameters on the
 * region, up to a closed set of real codimension 2 (which leaves the open
 * connected region connected): every radical base either depends only on the
 * real parameters with no inner radical (a real radicand: the principal root
 * is continuous along the reals) or has a positive real part throughout; every
 * denominator either never vanishes or depends on a complex parameter (its
 * zero set is then a complex hypersurface, of real codimension 2). */
static bool res_rr_label_continuous(ResRealCtx* c, Expr* q, Expr* x) {
    if (!q || q->type != EXPR_FUNCTION) return true;
    for (size_t i = 0; i < q->data.function.arg_count; i++)
        if (!res_rr_label_continuous(c, q->data.function.args[i], x)) return false;
    if (!(head_name_is(q, "Power") && q->data.function.arg_count == 2)) return true;
    Expr* bse = q->data.function.args[0];
    Expr* ex = q->data.function.args[1];
    ParamBound tmp[4];
    if (collect_params(bse, x, tmp, 4, 0) == 0) return true;      /* constant */
    if (ex->type == EXPR_INTEGER) {
        if (ex->data.integer >= 0 || res_rr_complex_dep(c, bse)) return true;
        return res_rr_empty(c, res_rr_zero(c, bse), NULL);
    }
    if (!res_rr_complex_dep(c, bse) && res_free_of_i(bse) && !res_has_param_radical(bse, x))
        return true;
    Expr* bs = eval_take(mk_fn2("ReplaceAll", expr_copy(bse), expr_copy(c->subst)));
    Expr* re = ev1("ComplexExpand", mk_fn1("Re", bs));
    return res_rr_empty(c, mk_fn2("LessEqual", re, mk_int(0)), NULL);
}

/* (M3') The crossing decisions logged from `from` on, for parameters that may
 * be complex: on a connected region in which no pole ever lies on the
 * contour (nor, for the half-plane, escapes to Infinity), a pole label that is
 * a continuous root of the pole polynomial keeps its side throughout. */
static bool res_contour_free_ok(Expr* f, Expr* x, Expr* region, int mask,
                                const ParamBound* pb, size_t np, size_t from) {
    ResRealCtx c;
    Expr** rules = malloc((np ? np : 1) * sizeof(*rules));
    Expr** vs = malloc((2 * np + 1) * sizeof(*vs));
    size_t nr = 0, nvs = 0;
    c.nv = 0;
    for (size_t i = 0; i < np && c.nv + 2 <= 32; i++) {
        if (res_known_real(pb[i].sym, region)) {
            vs[nvs++] = mk_sym(pb[i].sym);
            c.vb[c.nv].sym = pb[i].sym; c.nv++;
            continue;
        }
        char nre[256], nim[256];
        snprintf(nre, sizeof nre, "IntegrateResidue`$re$%s", pb[i].sym);
        snprintf(nim, sizeof nim, "IntegrateResidue`$im$%s", pb[i].sym);
        Expr* sre = mk_sym(nre);
        Expr* sim = mk_sym(nim);
        c.vb[c.nv].sym = sre->data.symbol.name; c.nv++;
        c.vb[c.nv].sym = sim->data.symbol.name; c.nv++;
        rules[nr++] = mk_fn2("Rule", mk_sym(pb[i].sym),
                             mk_fn2("Plus", expr_copy(sre), mk_fn2("Times", mk_sym(SYM_I), expr_copy(sim))));
        vs[nvs++] = sre;
        vs[nvs++] = sim;
    }
    c.subst = expr_new_function(mk_sym("List"), rules, nr);
    c.vars = expr_new_function(mk_sym("List"), vs, nvs);
    free(rules); free(vs);
    c.region = NULL;
    bool ok = nr > 0;                         /* all real: M3 is the argument */
    if (ok) {
        c.region = ev1("ComplexExpand", eval_take(mk_fn2("ReplaceAll", expr_copy(region),
                                                         expr_copy(c.subst))));
        ok = c.region && res_region_connected(c.region, c.vb, c.nv);
    }
    if (ok && (mask & DEC_HP)) {
        Expr* P; Expr* Q;
        ok = res_num_den(f, &P, &Q);
        if (ok) {
            expr_free(P);
            int d = res_polyq(Q, x) ? res_degree(Q, x) : -1;
            ok = d >= 1;
            if (ok) ok = res_rr_empty(&c, res_rr_zero(&c, Q), mk_fn1("List", expr_copy(x)));
            if (ok) {
                Expr* lc = eval_take(mk_fn3("Coefficient", expr_copy(Q), expr_copy(x), mk_int(d)));
                ok = lc && res_rr_empty(&c, res_rr_zero(&c, lc), NULL);
                if (lc) expr_free(lc);
            }
            expr_free(Q);
        }
    }
    if (ok && (mask & DEC_DISK)) {
        Expr* te = ev1("TrigExpand", expr_copy(f));
        Expr* D = te ? ev1("Denominator", ev1("Together", te)) : NULL;
        Expr* cc = mk_sym("IntegrateResidue`$cos");
        Expr* ss = mk_sym("IntegrateResidue`$sin");
        Expr* Dc = D ? eval_take(mk_fn2("ReplaceAll", D,
                        mk_fn2("List", mk_fn2("Rule", mk_fn1("Cos", expr_copy(x)), expr_copy(cc)),
                                       mk_fn2("Rule", mk_fn1("Sin", expr_copy(x)), expr_copy(ss)))))
                     : NULL;
        ok = Dc && !contains_symbol(Dc, x);
        if (ok) {
            Expr* circ = mk_fn2("Equal", mk_fn2("Plus", mk_fn2("Power", expr_copy(cc), mk_int(2)),
                                                mk_fn2("Power", expr_copy(ss), mk_int(2))), mk_int(1));
            ok = res_rr_empty(&c, mk_fn2("And", res_rr_zero(&c, Dc), circ),
                              mk_fn2("List", expr_copy(cc), expr_copy(ss)));
        }
        if (Dc) expr_free(Dc);
        expr_free(cc); expr_free(ss);
    }
    for (size_t i = from; i < g_ndec && ok; i++) {
        if (g_dec[i].kind == DEC_POS) continue;
        Expr* lhs = g_dec[i].pred->data.function.args[0];        /* Im[q] / Abs[q] */
        ok = res_rr_label_continuous(&c, lhs->data.function.args[0], x);
    }
    expr_free(c.subst); expr_free(c.vars);
    if (c.region) expr_free(c.region);
    return ok;
}

/* True iff every decision logged from index `from` on holds over `region`. */
static bool res_certify(Expr* f, Expr* x, Expr* region, size_t from) {
    if (g_ndec <= from) return true;
    if (!region) return false;
    ParamBound pb[16];
    size_t np = collect_params(f, x, pb, 16, 0);
    Expr* vars = res_param_list(pb, np);
    bool all_real = np > 0;
    for (size_t i = 0; i < np && all_real; i++)
        if (!res_known_real(pb[i].sym, region)) all_real = false;
    int mask = 0;
    for (size_t i = from; i < g_ndec; i++) mask |= g_dec[i].kind;
    int cross = mask & (DEC_HP | DEC_DISK);
    int cross_ok = -1;                         /* lazily: -1 unknown */
    bool ok = true;
    for (size_t i = from; i < g_ndec && ok; i++) {
        if (g_dec[i].kind != DEC_POS) {
            if (cross_ok < 0)
                cross_ok = all_real ? res_crossing_ok(f, x, region, cross, pb, np, vars)
                                    : res_contour_free_ok(f, x, region, cross, pb, np, from);
            if (cross_ok) continue;
        }
        ok = res_pred_holds(g_dec[i].pred, region, vars, all_real);
    }
    expr_free(vars);
    return ok;
}

/* The RHS r of a Solve solution element `{x -> r}` (or bare `x -> r`); borrowed,
 * NULL if the shape does not match. */
static Expr* solve_rhs(Expr* el, const Expr* x) {
    if (head_name_is(el, "Rule") && el->data.function.arg_count == 2) {
        Expr* lhs = el->data.function.args[0];
        if (lhs->type == EXPR_SYMBOL && lhs->data.symbol.name == x->data.symbol.name)
            return el->data.function.args[1];
        return NULL;
    }
    if (head_name_is(el, "List"))
        for (size_t i = 0; i < el->data.function.arg_count; i++) {
            Expr* r = solve_rhs(el->data.function.args[i], x);
            if (r) return r;
        }
    return NULL;
}

/* Solve[Q == 0, x] and collect the DISTINCT root expressions into `roots`
 * (owned).  Solve reports a multiple root with multiplicity (e.g. (1+x^2)^2
 * yields {-I,-I,I,I}); we keep one representative per numeric location, since
 * residue_compute() already accounts for the full pole order at that point --
 * summing the same pole twice would double-count its residue.  Returns false if
 * Solve did not produce a plain List of solutions (symbolic / conditional). */
static bool res_gaussian_factor_roots(Expr* Q, Expr* x, ExprVec* roots);

/* True iff e holds a non-integer power whose base depends on a parameter (a
 * radical pole label such as Sqrt[-a^2]). */
static bool res_has_param_radical(const Expr* e, const Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_name_is(e, "Power") && e->data.function.arg_count == 2 &&
        e->data.function.args[1]->type != EXPR_INTEGER) {
        ParamBound pb[4];
        if (collect_params(e->data.function.args[0], x, pb, 4, 0) > 0) return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (res_has_param_radical(e->data.function.args[i], x)) return true;
    return false;
}

static bool solve_roots(Expr* Q, Expr* x, ExprVec* roots) {
    ev_init(roots);
    Expr* eq   = mk_fn2("Equal", expr_copy(Q), mk_int(0));
    Expr* sols = eval_take(mk_fn2("Solve", eq, expr_copy(x)));
    if (!sols) return false;
    if (!head_name_is(sols, "List")) { expr_free(sols); return false; }
    /* Symbolic-parameter mode: prefer analytic labels (see
     * res_gaussian_factor_roots) over radical ones. */
    if (g_inst) {
        bool radical = false;
        for (size_t i = 0; i < sols->data.function.arg_count && !radical; i++) {
            Expr* r = solve_rhs(sols->data.function.args[i], x);
            if (r && res_has_param_radical(r, x)) radical = true;
        }
        if (radical && res_gaussian_factor_roots(Q, x, roots)) {
            expr_free(sols);
            return true;
        }
    }
    double* kre = NULL; double* kim = NULL; size_t nk = 0, cap = 0;
    for (size_t i = 0; i < sols->data.function.arg_count; i++) {
        Expr* r = solve_rhs(sols->data.function.args[i], x);
        if (!r) { expr_free(sols); ev_free(roots); free(kre); free(kim); return false; }
        double re, im;
        bool numeric = res_reim(r, &re, &im);
        if (numeric) {
            bool dup = false;
            double mag = 1.0 + fabs(re) + fabs(im);
            for (size_t j = 0; j < nk; j++)
                if (fabs(kre[j] - re) <= RES_TOL * mag && fabs(kim[j] - im) <= RES_TOL * mag)
                    { dup = true; break; }
            if (dup) continue;
            if (nk == cap) { cap = cap ? cap * 2 : 8;
                             kre = realloc(kre, cap * sizeof(double));
                             kim = realloc(kim, cap * sizeof(double)); }
            kre[nk] = re; kim[nk] = im; nk++;
        }
        ev_push(roots, expr_copy(r));
    }
    expr_free(sols);
    free(kre); free(kim);
    return true;
}

/* Is the real root r a SIMPLE root of the polynomial Q (i.e. Q'(r) != 0)?  Used
 * to gate the principal-value half residue: a higher-order pole on the axis is
 * not integrable this way. */
static bool res_simple_root(Expr* Q, Expr* x, Expr* r) {
    Expr* dQ = eval_take(mk_fn2("D", expr_copy(Q), expr_copy(x)));
    if (!dQ) return false;
    Expr* at = eval_take(mk_fn2("ReplaceAll", dQ, mk_fn2("Rule", expr_copy(x), expr_copy(r))));
    if (!at) return false;
    double re, im;
    bool ok = res_reim(at, &re, &im);
    expr_free(at);
    return ok && (fabs(re) + fabs(im)) > 1e-7;
}

/* -------------------------------------------------------------------------
 * Residue summation + closure.
 * ---------------------------------------------------------------------- */

/* S = Sum_i weight_i * Res[T, {v, poles[i]}], evaluated.  weight 2 for a fully
 * enclosed pole (2 Pi I), 1 for a half residue on the axis (Pi I).  Returns the
 * evaluated sum (owned) or NULL if any residue could not be computed. */
static Expr* sum_residues(Expr* T, Expr* v, Expr** poles, int* weight, size_t n) {
    Expr* total = mk_int(0);
    for (size_t i = 0; i < n; i++) {
        Expr* r = residue_compute(T, v, poles[i]);
        if (!r) { expr_free(total); return NULL; }
        Expr* term = (weight[i] == 2) ? mk_fn2("Times", mk_int(2), r) : r;
        total = eval_take(mk_fn2("Plus", total, term));
        if (!total) return NULL;
    }
    return total;
}

/* Algebraic closure (families A, C): value = Pi * RootReduce[I * S]. */
static Expr* close_algebraic(Expr* S) {
    /* All-positive symbolic parameters: RootReduce re-introduces nested surds
     * (Sqrt[(a+b)^2 (a-b)^2]) that never collapse, so take the positivity-aware
     * PowerExpand/Refine close instead -- e.g. the two-conjugate-pair rational
     * 1/((x^2+a^2)(x^2+b^2)) on [0,Inf) closes to Pi/(2 a b (a+b)). */
    Expr* alg = ev1("RootReduce", mk_fn2("Times", mk_sym(SYM_I), expr_copy(S)));
    if (!alg) return NULL;
    Expr* base = ev1("Simplify", mk_fn2("Times", mk_sym(SYM_Pi), alg));
    /* All-positive symbolic parameters: RootReduce canonicalises the two-pole
     * sum into nested surds (Sqrt[(a+b)^2 (a-b)^2]) that plain Simplify leaves
     * standing; the positivity-aware PowerExpand/Refine close collapses them --
     * e.g. 1/((x^2+a^2)(x^2+b^2)) on [0,Inf) -> Pi/(2 a b (a+b)). */
    if (g_inst && g_all_pos && base) return res_close_positive(base);
    return base;
}

/* Consistency gates on the closed form.  The residue theorem makes each family's
 * value correct BY CONSTRUCTION once its structural gates hold, so no numeric
 * quadrature (NIntegrate) crosscheck is used.  These two checks only reject a
 * result that did not actually close -- a surviving `x`/`Root`, or (for the real
 * families) a non-vanishing imaginary part that betrays a mis-classified pole.
 *
 * True iff `value` is a finite numeric scalar free of x and Root/RootSum;
 * (out) its numeric real and imaginary parts. */
static bool res_is_finite_scalar(Expr* value, Expr* x, double* re, double* im) {
    if (!value) return false;
    if (contains_symbol(value, x)) return false;
    if (contains_head(value, "Root") || contains_head(value, "RootSum")) return false;
    return res_reim(value, re, im);
}

/* True iff `value` is additionally REAL (imaginary part negligible) -- the
 * correctness invariant for the real-valued families A / C and the Cos/Sin
 * Fourier answers.  A surviving imaginary part means a pole was placed in the
 * wrong half-plane, so the value is rejected. */
static bool res_is_real_scalar(Expr* value, Expr* x, double* out) {
    double re, im;
    if (!res_is_finite_scalar(value, x, &re, &im)) return false;
    if (fabs(im) > 1e-6 * (1.0 + fabs(re))) return false;
    *out = re;
    return true;
}

/* True iff the original kernel expression (Cos[a x] / Sin[a x] / Exp[I a x])
 * VANISHES at the real point r, decided symbolically by PossibleZeroQ.  A simple
 * real-axis pole of the rational part R contributes an integrable (removable)
 * singularity of f = R.K only when the kernel supplies a matching zero there
 * (e.g. Sin[x]/x at 0); otherwise f genuinely diverges on the axis and the
 * ordinary integral does not converge (only a principal value would). */
static bool res_kernel_vanishes_at(Expr* kernel, Expr* x, Expr* r) {
    Expr* at = eval_take(mk_fn2("ReplaceAll", expr_copy(kernel),
                                mk_fn2("Rule", expr_copy(x), expr_copy(r))));
    if (!at) return false;
    Expr* pz = ev1("PossibleZeroQ", at);   /* at consumed */
    bool ok = pz && pz->type == EXPR_SYMBOL && pz->data.symbol.name == SYM_True;
    if (pz) expr_free(pz);
    return ok;
}

/* -------------------------------------------------------------------------
 * Family A -- rational integrands on (-Inf, Inf).
 * ---------------------------------------------------------------------- */

/* True iff the integrand is real on the real axis: free of I and every
 * parameter known real under the assumptions.  The real-valued closures
 * (Re/Im of a Jordan integral, the "imaginary part vanishes" gate) hold only
 * then; with a complex parameter (Im[a] > 0) the value is genuinely complex. */
static bool res_real_on_axis(Expr* f, Expr* x) {
    if (!res_free_of_i(f)) return false;
    ParamBound pb[16];
    size_t np = collect_params(f, x, pb, 16, 0);
    for (size_t i = 0; i < np; i++)
        if (!g_assume || !res_known_real(pb[i].sym, g_assume)) return false;
    return true;
}

/* Family A on the whole line.  Ordinary integral: deg Q >= deg P + 2, the
 * upper-half-plane residues, and a pole ON the axis is a genuine
 * non-integrable singularity (the integral diverges).  Under PrincipalValue a
 * SIMPLE axis pole contributes the indented half residue Pi I Res (the Cauchy
 * value), and deg Q = deg P + 1 is admitted as the symmetric limit at
 * infinity, the large semicircle then carrying Pi I c with c = lim x f(x):
 *   PV = 2 Pi I Sum_UHP Res + Pi I Sum_axis Res - Pi I c.
 * A multiple axis pole has no principal value (it diverges like 1/eps). */
static Expr* residue_family_rational(Expr* f, Expr* x, Expr* a, Expr* b,
                                     bool* diverges) {
    if (!is_neg_pos_infinity(a, b)) return NULL;

    Expr* P; Expr* Q;
    if (!res_num_den(f, &P, &Q)) return NULL;
    if (!contains_symbol(Q, x) || !res_polyq(P, x) || !res_polyq(Q, x)) {
        expr_free(P); expr_free(Q); return NULL;
    }
    int dP = res_degree(P, x), dQ = res_degree(Q, x);
    if (dP < 0 || dQ < dP + (g_pv ? 1 : 2)) {                  /* convergence */
        expr_free(P); expr_free(Q); return NULL;
    }
    /* c = lim x f(x): nonzero only for deg Q = deg P + 1 (PV at infinity). */
    Expr* cinf = dQ == dP + 1
        ? eval_take(mk_fn2("Times",
              mk_fn3("Coefficient", expr_copy(P), expr_copy(x), mk_int(dP)),
              mk_fn2("Power", mk_fn3("Coefficient", expr_copy(Q), expr_copy(x), mk_int(dQ)),
                     mk_int(-1))))
        : NULL;
    expr_free(P);

    ExprVec roots; ExprVec keep; ExprVec axis; ev_init(&keep); ev_init(&axis);
    if (!solve_roots(Q, x, &roots)) { expr_free(Q); if (cinf) expr_free(cinf); return NULL; }

    /* Sum the upper-half-plane residues.  A pole ON the real axis is a genuine
     * pole of the rational integrand (Together has already cancelled any common
     * factor) and, since the degree gate above guarantees convergence at
     * infinity, the ONLY obstruction: the ordinary improper integral does not
     * converge.  Flag that conclusively (the dispatcher emits Integrate::idiv)
     * -- distinct from an undecidable symbolic root, which stays a plain bail. */
    bool real_pole = false, undecidable = false;
    for (size_t i = 0; i < roots.n; i++) {
        double re, im;
        if (!res_reim(roots.v[i], &re, &im)) { undecidable = true; break; } /* symbolic root */
        double mag = 1.0 + fabs(re) + fabs(im);
        if (im > RES_TOL * mag) {                                    /* UHP */
            res_note(roots.v[i], DEC_HP, 1);
            ev_push(&keep, expr_copy(roots.v[i]));
        } else if (im < -RES_TOL * mag) {                            /* LHP */
            res_note(roots.v[i], DEC_HP, -1);
        } else {                                                     /* axis */
            res_note(roots.v[i], DEC_HP, 0);
            if (g_pv && res_simple_root(Q, x, roots.v[i])) {
                bool dup = false;
                for (size_t j = 0; j < axis.n && !dup; j++)
                    if (expr_eq(axis.v[j], roots.v[i])) dup = true;
                if (!dup) ev_push(&axis, expr_copy(roots.v[i]));
            } else { real_pole = true; break; }
        }
    }
    ev_free(&roots);
    expr_free(Q);
    if (real_pole) {
        if (diverges) *diverges = true;
        ev_free(&keep); ev_free(&axis); if (cinf) expr_free(cinf); return NULL;
    }
    if (undecidable || (keep.n + axis.n == 0 && !cinf)) {
        ev_free(&keep); ev_free(&axis); if (cinf) expr_free(cinf); return NULL;
    }

    /* Owned pole copies, PowerExpand-cleaned under all-positive symbolic-
     * parameter mode so a radical location becomes an explicit I a and the
     * residue closes to a clean rational form (Pi/a rather than a Sqrt[-4a^2]
     * surface).  Weight 2: enclosed (2 Pi I); weight 1: axis half residue. */
    size_t nk = keep.n + axis.n;
    Expr** poles = malloc((nk ? nk : 1) * sizeof(*poles));
    int* weight  = malloc((nk ? nk : 1) * sizeof(*weight));
    for (size_t i = 0; i < keep.n; i++) { poles[i] = res_powerclean(expr_copy(keep.v[i])); weight[i] = 2; }
    for (size_t i = 0; i < axis.n; i++) { poles[keep.n + i] = res_powerclean(expr_copy(axis.v[i])); weight[keep.n + i] = 1; }

    Expr* S = sum_residues(f, x, poles, weight, nk);
    for (size_t i = 0; i < nk; i++) expr_free(poles[i]);
    free(poles); free(weight);
    ev_free(&keep); ev_free(&axis);
    if (S && cinf)          /* value = Pi I S, so the semicircle term is -c */
        S = eval_take(mk_fn2("Plus", S, mk_fn2("Times", mk_int(-1), cinf)));
    else if (cinf) expr_free(cinf);
    if (!S) return NULL;

    Expr* value = close_algebraic(S);
    expr_free(S);

    double vv, vi;
    bool ok = value && (res_real_on_axis(f, x) ? res_is_real_scalar(value, x, &vv)
                                               : res_is_finite_scalar(value, x, &vv, &vi));
    if (!ok) { if (value) expr_free(value); return NULL; }
    return value;
}

/* -------------------------------------------------------------------------
 * Family B -- Fourier / Jordan integrands on (-Inf, Inf).
 * ---------------------------------------------------------------------- */

typedef enum { KERN_NONE, KERN_COS, KERN_SIN, KERN_EXP } KernelKind;

/* The "phase argument" u of a Fourier kernel: Cos[u] / Sin[u] / Exp[u] carry it
 * as args[0], while the evaluator normalises Exp[I a x] to the Power form
 * Power[E, u] (u the exponent, args[1]).  Returns a borrowed pointer to u, or
 * NULL if `e` is not one of these shapes.  Power is accepted ONLY with base E,
 * so ordinary powers (x^2, denominators (1+x^2)^-1) are rejected. */
static Expr* kernel_arg(Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return NULL;
    if (head_name_is(e, "Cos") || head_name_is(e, "Sin") || head_name_is(e, "Exp")) {
        if (e->data.function.arg_count != 1) return NULL;
        return e->data.function.args[0];
    }
    if (head_name_is(e, "Power") && e->data.function.arg_count == 2) {
        Expr* base = e->data.function.args[0];
        if (base->type == EXPR_SYMBOL && base->data.symbol.name == SYM_E)
            return e->data.function.args[1];
    }
    return NULL;
}

/* If `e` is a trig/exp kernel Cos[a x] / Sin[a x] / Exp[I a x] (in either the
 * Exp[.] or the normalised Power[E, .] spelling) with a a nonzero real constant,
 * set *kind and *a (the real frequency) and return true. */
static bool match_kernel(Expr* e, Expr* x, KernelKind* kind, double* a) {
    Expr* u = kernel_arg(e);
    if (!u) return false;
    /* Exp-form kernels: literal Exp[.] or the normalised Power[E, .]. */
    bool is_exp = head_name_is(e, "Exp") || head_name_is(e, "Power");
    if (!contains_symbol(u, x)) return false;

    /* u must be linear in x with zero constant term.  PolynomialQ first:
     * CoefficientList of a non-polynomial (Sin[x - 1/x]) emits
     * CoefficientList::poly, which leaked out of a declining definite
     * integral and made Check[] fail it. */
    if (!res_polyq(u, x)) return false;
    Expr* cl = eval_take(mk_fn2("CoefficientList", expr_copy(u), expr_copy(x)));
    if (!cl || !head_name_is(cl, "List") || cl->data.function.arg_count != 2) {
        if (cl) { expr_free(cl); } return false;
    }
    Expr* c0 = cl->data.function.args[0];   /* constant term (must be 0)   */
    Expr* c1 = expr_copy(cl->data.function.args[1]);   /* slope             */
    double c0r, c0i, c1r, c1i;
    bool okc0 = res_reim(c0, &c0r, &c0i);
    bool okc1 = res_reim(c1, &c1r, &c1i);
    expr_free(cl);
    if (!okc0 || !okc1) { expr_free(c1); return false; }
    if (fabs(c0r) > 1e-9 || fabs(c0i) > 1e-9) { expr_free(c1); return false; }   /* nonzero offset */

    if (is_exp) {
        /* slope must be purely imaginary I a: a = Im(slope), Re ~ 0. */
        if (fabs(c1r) > 1e-9 || fabs(c1i) < 1e-9) { expr_free(c1); return false; }
        *kind = KERN_EXP; *a = c1i;
        /* The closure follows the sign of the real frequency a = -I slope. */
        Expr* fr = eval_take(mk_fn2("Times", mk_fn2("Times", mk_int(-1), mk_sym(SYM_I)), c1));
        res_note(fr, DEC_POS, c1i > 0 ? 1 : -1);
        if (fr) expr_free(fr);
    } else {
        /* Cos/Sin: slope must be real a. */
        if (fabs(c1i) > 1e-9 || fabs(c1r) < 1e-9) { expr_free(c1); return false; }
        *kind = head_name_is(e, "Cos") ? KERN_COS : KERN_SIN;
        *a = c1r;
        res_note(c1, DEC_POS, c1r > 0 ? 1 : -1);
        expr_free(c1);
    }
    return true;
}

/* True if e contains a free parameter -- any symbol other than the integration
 * variable x (the head operator symbols Times/Plus/Cos/... are skipped).  Used to
 * tell a numeric kernel frequency / pole location (Cos[2 x], the pole x=3) from a
 * symbolic one (Cos[a x], the pole x=b). */
static bool res_has_param(const Expr* e, const Expr* x) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name != x->data.symbol.name;
    if (e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head && e->data.function.head->type == EXPR_FUNCTION
        && res_has_param(e->data.function.head, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (res_has_param(e->data.function.args[i], x)) return true;
    return false;
}

static Expr* residue_family_fourier(Expr* f, Expr* x, Expr* a, Expr* b) {
    if (!is_neg_pos_infinity(a, b)) return NULL;

    /* Split f into a product of factors and find exactly one trig/exp kernel. */
    Expr** factors; size_t nf;
    Expr* single[1];
    if (head_name_is(f, "Times")) {
        factors = f->data.function.args; nf = f->data.function.arg_count;
    } else { single[0] = f; factors = single; nf = 1; }

    KernelKind kind = KERN_NONE; double freq = 0.0; int kidx = -1;
    for (size_t i = 0; i < nf; i++) {
        KernelKind kk; double kf;
        if (match_kernel(factors[i], x, &kk, &kf)) {
            if (kidx >= 0) return NULL;   /* more than one kernel: not this family */
            kind = kk; freq = kf; kidx = (int)i;
        }
    }
    if (kidx < 0) return NULL;

    /* R = product of the remaining factors. */
    Expr* R;
    if (nf == 1) {
        R = mk_int(1);   /* f was a bare kernel: R = 1 (nonconvergent; handled below) */
    } else {
        Expr** ra = malloc((nf - 1) * sizeof(*ra));
        size_t k = 0;
        for (size_t i = 0; i < nf; i++) if ((int)i != kidx) ra[k++] = expr_copy(factors[i]);
        R = eval_take(expr_new_function(mk_sym("Times"), ra, nf - 1));
        free(ra);
    }
    if (!R) return NULL;

    /* R must be rational in x with deg-drop >= 1 (Jordan: R -> 0). */
    Expr* P; Expr* Q;
    if (!res_num_den(R, &P, &Q) || !contains_symbol(Q, x) ||
        !res_polyq(P, x) || !res_polyq(Q, x)) {
        expr_free(R); if (P) expr_free(P); if (Q) expr_free(Q); return NULL;
    }
    int dP = res_degree(P, x), dQ = res_degree(Q, x);
    expr_free(P);
    if (dP < 0 || dQ < dP + 1) { expr_free(R); expr_free(Q); return NULL; }

    /* Cos/Sin with a NON-REAL rational factor (Cos[x]/(x - I), or a complex
     * parameter): Re/Im of the single Jordan integral is not the Cos/Sin
     * integral, since R(x) is not real on the axis.  Split the kernel into its
     * two exponentials instead, each closed in its own half-plane:
     *   Cos u = (E^(I u) + E^(-I u))/2,  Sin u = (E^(I u) - E^(-I u))/(2 I).
     * Each half is the Exp member of this family (which declines a genuine
     * axis pole unless PrincipalValue is set). */
    if (kind != KERN_EXP && !res_real_on_axis(R, x)) {
        expr_free(Q);
        Expr* u0 = kernel_arg(factors[kidx]);
        Expr* fp = eval_take(mk_fn2("Times", expr_copy(R),
                       mk_fn1("Exp", mk_fn2("Times", mk_sym(SYM_I), expr_copy(u0)))));
        Expr* fm = eval_take(mk_fn2("Times", R,
                       mk_fn1("Exp", mk_fn2("Times", mk_fn2("Times", mk_int(-1), mk_sym(SYM_I)),
                                            expr_copy(u0)))));
        Expr* Jp = fp ? residue_family_fourier(fp, x, a, b) : NULL;
        Expr* Jm = (Jp && fm) ? residue_family_fourier(fm, x, a, b) : NULL;
        if (fp) expr_free(fp);
        if (fm) expr_free(fm);
        if (!Jp || !Jm) { if (Jp) expr_free(Jp); if (Jm) expr_free(Jm); return NULL; }
        Expr* comb = kind == KERN_COS
            ? mk_fn2("Times", mk_fn2("Power", mk_int(2), mk_int(-1)), mk_fn2("Plus", Jp, Jm))
            : mk_fn2("Times", mk_fn2("Power", mk_fn2("Times", mk_int(2), mk_sym(SYM_I)), mk_int(-1)),
                     mk_fn2("Plus", Jp, mk_fn2("Times", mk_int(-1), Jm)));
        Expr* value = ev1("Simplify", comb);
        double re, im;
        if (!value || !res_is_finite_scalar(value, x, &re, &im)) { if (value) expr_free(value); return NULL; }
        return value;
    }

    /* g = R * Exp[expo] (the Jordan integrand), where expo is the EXACT exponent
     * built from the kernel's own argument u (u = a x): Cos/Sin -> I u, Exp -> u.
     * Using the exact u (not the numeric freq) keeps residues exact. */
    Expr* kernel = factors[kidx];   /* borrowed: original Cos/Sin/Exp/Power[E,.] factor */
    Expr* u = kernel_arg(kernel);   /* args[0] for Cos/Sin/Exp; the exponent for Power[E,.] */
    /* A NUMERIC kernel frequency (Cos[x], Exp[I x]) feeds the series-based residue
     * engine a numeric exponent, which it mishandles at a SYMBOLIC pole (the
     * negated pole's e^{i z0} collapses to 1).  Symbolic frequency is exact, so we
     * only decline the PV half-residue for numeric-frequency + symbolic-pole. */
    bool freq_numeric = !res_has_param(u, x);
    Expr* expo = (kind == KERN_EXP) ? expr_copy(u)
                                    : mk_fn2("Times", mk_sym(SYM_I), expr_copy(u));
    Expr* g = eval_take(mk_fn2("Times", expr_copy(R), mk_fn1("Exp", expo)));
    expr_free(R);
    if (!g) { expr_free(Q); return NULL; }

    bool up = freq > 0.0;   /* close upper (a>0) or lower (a<0) half-plane */

    ExprVec roots; ExprVec keep; ExprVec realp;
    ev_init(&keep); ev_init(&realp);
    if (!solve_roots(Q, x, &roots)) { expr_free(Q); expr_free(g); return NULL; }

    bool bad = false;
    bool axis_removable = false;   /* a real pole where the kernel vanishes (Sin[x]/x) */
    bool axis_pv = false;          /* a genuine real pole admitted only via PrincipalValue */
    for (size_t i = 0; i < roots.n && !bad; i++) {
        double re, im;
        if (!res_reim(roots.v[i], &re, &im)) { bad = true; break; }
        double mag = 1.0 + fabs(re) + fabs(im);
        res_note(roots.v[i], DEC_HP, im > RES_TOL * mag ? 1 : im < -RES_TOL * mag ? -1 : 0);
        bool enclosed = up ? (im > RES_TOL * mag) : (im < -RES_TOL * mag);
        bool other    = up ? (im < -RES_TOL * mag) : (im > RES_TOL * mag);
        if (enclosed) ev_push(&keep, expr_copy(roots.v[i]));
        else if (other) { /* opposite half-plane: not enclosed */ }
        else {   /* real axis */
            /* A real pole of R gives an integrable f = R.K when it is simple AND the
             * kernel vanishes there (e.g. Sin[x]/x at 0); the half residue then
             * equals the indented-contour contribution.  Under PrincipalValue the
             * kernel need NOT vanish: a simple genuine axis pole contributes the
             * Cauchy principal value as the indented half-residue (the weight-1 term
             * below), exactly as for a removable pole.  R has real coefficients, so
             * R(x) is real on the axis and PV[R.Cos]=Re(PV[R.e^{iax}]),
             * PV[R.Sin]=Im(...), so the Re/Im split below carries the PV through.
             * The pole must be SIMPLE either way (a double axis pole makes the Cauchy
             * PV diverge as 2A/eps).  For PV both closures are valid: the half-residue
             * is oriented by `sign` (J = Pi I sign S) below, so the lower-plane case
             * (Exp[-I a x], freq<0) is -iPi.Res and the upper case +iPi.Res.  The
             * non-PV removable case stays upper-plane-only (its original scope). */
            if (!res_simple_root(Q, x, roots.v[i])) { bad = true; break; }
            bool vanishes = res_kernel_vanishes_at(kernel, x, roots.v[i]);
            if (up && vanishes)      axis_removable = true;   /* removable, either plane scope */
            else if (g_pv) {
                /* Decline the residue-engine's broken numeric-freq + symbolic-pole
                 * combination; it falls through to a handler that closes it. */
                if (freq_numeric && res_has_param(roots.v[i], x)) { bad = true; break; }
                axis_pv = true;                                /* genuine PV axis pole */
            }
            else { bad = true; break; }
            ev_push(&realp, expr_copy(roots.v[i]));
        }
    }
    ev_free(&roots);
    expr_free(Q);
    /* A removable axis pole mixed with a genuine PV axis pole makes the Cos/Sin
     * Re/Im assembly below unreliable (the removable half-residue of the lifted
     * Exp integrand is purely imaginary and contaminates the Re/Im split): decline
     * the mix for the trig kernels so the result is UNEVALUATED rather than wrong.
     * The pure-PV case (only genuine axis poles) and the pure-removable case are
     * both sound; the Exp kernel takes J directly and needs no Re/Im split. */
    if (!bad && axis_removable && axis_pv && kind != KERN_EXP) bad = true;
    /* No pole in the closing half-plane and none on the axis: by Jordan's
     * lemma (deg Q >= deg P + 1, checked above) the Exp integral is 0 --
     * E^(-I x)/(x - I), whose only pole lies in the other half-plane. */
    if (!bad && keep.n + realp.n == 0 && kind == KERN_EXP) {
        expr_free(g); ev_free(&keep); ev_free(&realp); return mk_int(0);
    }
    if (bad || keep.n + realp.n == 0) {
        expr_free(g); ev_free(&keep); ev_free(&realp); return NULL;
    }

    /* Owned pole copies, PowerExpand-cleaned under symbolic-parameter mode so a
     * radical location (Sqrt[-4 a^2]/2) becomes the explicit I a: the residue at
     * an explicit purely-imaginary pole reduces to a clean real form, and the
     * Conjugate closure below can conjugate it via I -> -I. */
    size_t nk = keep.n + realp.n;
    Expr** poles = malloc(nk * sizeof(*poles));
    int* weight = malloc(nk * sizeof(*weight));
    size_t kk = 0;
    for (size_t i = 0; i < keep.n; i++)  { poles[kk] = res_powerclean(expr_copy(keep.v[i]));  weight[kk] = 2; kk++; }
    for (size_t i = 0; i < realp.n; i++) { poles[kk] = res_powerclean(expr_copy(realp.v[i])); weight[kk] = 1; kk++; }

    Expr* S = sum_residues(g, x, poles, weight, nk);
    for (size_t i = 0; i < nk; i++) expr_free(poles[i]);
    free(poles); free(weight);
    expr_free(g);
    ev_free(&keep); ev_free(&realp);
    if (!S) return NULL;

    /* J = Pi I S, times the closure orientation (upper +, lower -). */
    Expr* sign = up ? mk_int(1) : mk_int(-1);
    Expr* J = ev1("Simplify",
                  ev1("Together",
                      mk_fn2("Times", mk_fn2("Times", mk_sym(SYM_Pi), mk_sym(SYM_I)),
                             mk_fn2("Times", sign, expr_copy(S)))));
    expr_free(S);
    if (!J) return NULL;

    /* Kernel-specific answer: Exp -> J, Cos -> Re[J], Sin -> Im[J].  ComplexExpand
     * treats every free parameter as real (which they are here -- the kernel
     * frequency and the rational factor's parameters), so it reduces Re[J]/Im[J]
     * to a clean closed form and correctly conjugates BOTH the explicit +I and
     * any compact -I (Complex[0,-1]) atoms.  A bare symbolic Re/Im would not
     * reduce Pi/E; the earlier `Conjugate` with an `I -> -I` ReplaceAll shortcut
     * flipped only the interned +I and silently dropped the enclosed-pole term
     * whenever an axis half-residue (mixed +I / -I sum) was also present --
     * e.g. Integrate[Sin[a x]/(x(x^2+b^2)), {x,-Inf,Inf}] collapsed to 0. */
    Expr* value;
    if (kind == KERN_EXP) {
        value = expr_copy(J);
    } else if (kind == KERN_COS) {
        value = ev1("Simplify", ev1("ComplexExpand", mk_fn1("Re", expr_copy(J))));
    } else { /* KERN_SIN */
        value = ev1("Simplify", ev1("ComplexExpand", mk_fn1("Im", expr_copy(J))));
    }
    expr_free(J);

    /* Cos/Sin integrals are real by construction; the Exp integral may be
     * genuinely complex, so only require a finite scalar there. */
    double re, im, vv;
    bool ok = (kind == KERN_EXP) ? (value && res_is_finite_scalar(value, x, &re, &im))
                                 : (value && res_is_real_scalar(value, x, &vv));
    if (!ok) { if (value) expr_free(value); return NULL; }
    return value;
}

/* A term T = C * K[omega x] of a trig SUM: C the x-free coefficient, K a Cos/Sin
 * (not Exp), u its argument (omega x).  False if T is not of that shape. */
static bool fsum_term(Expr* T, Expr* x, Expr** C_out, KernelKind* kind, Expr** u_out) {
    Expr** fac; size_t nf; Expr* one[1];
    if (head_name_is(T, "Times")) { fac = T->data.function.args; nf = T->data.function.arg_count; }
    else { one[0] = T; fac = one; nf = 1; }
    Expr* C = mk_int(1); int kidx = -1; KernelKind kk = KERN_NONE;
    for (size_t i = 0; i < nf; i++) {
        KernelKind k2; double f2;
        if (match_kernel(fac[i], x, &k2, &f2)) {
            if (kidx >= 0 || k2 == KERN_EXP) { expr_free(C); return false; }
            kk = k2; kidx = (int)i;
        } else if (contains_symbol(fac[i], x)) { expr_free(C); return false; }
        else C = eval_take(mk_fn2("Times", C, expr_copy(fac[i])));
    }
    if (kidx < 0) { expr_free(C); return false; }
    *C_out = C; *kind = kk; *u_out = expr_copy(kernel_arg(fac[kidx]));
    return true;
}

/* Multi-frequency Fourier: Integrate[R(x) * Sum_i C_i K[omega_i x], {x,-Inf,Inf}],
 * K one type (all Cos or all Sin), all omega_i the same sign, R rational.  The
 * sum lifts to Sum_i C_i e^(I omega_i x) and the same half-plane contour is
 * closed.  A real-axis pole of R is admitted when the summed numerator makes the
 * ORIGINAL integrand finite there (the x=0 double pole of (Cos[a x]-Cos[b x])/x^2
 * is reduced to a removable/simple one by the cancellation), contributing the
 * indented half-residue of the lifted g; otherwise the integral diverges.  Re
 * (Cos) / Im (Sin) of Pi I Sum Res.  Closes (Cos[a x]-Cos[b x])/x^2 -> Pi(b-a)
 * (In[13]; the even half-line is Pi(b-a)/2); a single Cos[a x]/x^2 declines. */
static Expr* residue_family_fourier_sum(Expr* f, Expr* x, Expr* a, Expr* b) {
    if (!is_neg_pos_infinity(a, b) || !head_name_is(f, "Times")) return NULL;

    /* Split into R-factors and exactly one Plus-of-trig factor N. */
    Expr* Nplus = NULL;
    size_t nfac = f->data.function.arg_count;
    Expr** rp = malloc(nfac * sizeof(*rp));
    size_t nr = 0;
    for (size_t i = 0; i < nfac; i++) {
        Expr* fe = f->data.function.args[i];
        if (head_name_is(fe, "Plus") && contains_symbol(fe, x) &&
            (contains_head(fe, "Cos") || contains_head(fe, "Sin"))) {
            if (Nplus) { for (size_t j = 0; j < nr; j++) expr_free(rp[j]); free(rp); return NULL; }
            Nplus = fe;
        } else rp[nr++] = expr_copy(fe);
    }
    if (!Nplus) { for (size_t j = 0; j < nr; j++) expr_free(rp[j]); free(rp); return NULL; }
    Expr* R = (nr == 0) ? mk_int(1)
            : (nr == 1) ? rp[0]
            : eval_take(expr_new_function(mk_sym("Times"), rp, nr));
    free(rp);

    /* Each term of N -> C_i K[omega_i x]: one kernel type, all omega_i same sign. */
    KernelKind kind = KERN_NONE; int sgn = 0; bool bad = false;
    Expr* Nexp = mk_int(0);                               /* Sum_i C_i e^(I omega_i x) */
    for (size_t i = 0; i < Nplus->data.function.arg_count && !bad; i++) {
        Expr* C; KernelKind k2; Expr* u;
        if (!fsum_term(Nplus->data.function.args[i], x, &C, &k2, &u)) { bad = true; break; }
        if (kind == KERN_NONE) kind = k2;
        else if (kind != k2) { expr_free(C); expr_free(u); bad = true; break; }
        double wre, wim;
        Expr* c1 = eval_take(mk_fn3("Coefficient", expr_copy(u), expr_copy(x), mk_int(1)));
        bool okw = c1 && res_reim(c1, &wre, &wim) && fabs(wim) < RES_TOL && fabs(wre) > RES_TOL;
        if (okw) res_note(c1, DEC_POS, wre > 0.0 ? 1 : -1);
        if (c1) expr_free(c1);
        if (!okw) { expr_free(C); expr_free(u); bad = true; break; }
        int s = wre > 0.0 ? 1 : -1;
        if (sgn == 0) sgn = s; else if (sgn != s) { expr_free(C); expr_free(u); bad = true; break; }
        Expr* term = eval_take(mk_fn2("Times", C,
                         mk_fn1("Exp", mk_fn2("Times", mk_sym(SYM_I), u))));
        Nexp = eval_take(mk_fn2("Plus", Nexp, term));
        if (!Nexp) { bad = true; break; }
    }
    if (bad || kind == KERN_EXP || sgn == 0 || !Nexp) {
        expr_free(R); if (Nexp) expr_free(Nexp); return NULL;
    }

    /* R rational, denominator degree drop >= 1 (Jordan). */
    Expr* P; Expr* Q;
    if (!res_num_den(R, &P, &Q) || !res_polyq(P, x) || !res_polyq(Q, x)) {
        expr_free(R); expr_free(Nexp); if (P) expr_free(P); if (Q) expr_free(Q); return NULL;
    }
    int dP = res_degree(P, x), dQ = res_degree(Q, x);
    expr_free(P);
    if (dP < 0 || dQ < dP + 1) { expr_free(R); expr_free(Nexp); expr_free(Q); return NULL; }
    /* The Re/Im closure below needs R real on the axis (see the single-kernel
     * family); a complex R or parameter declines. */
    if (!res_real_on_axis(R, x)) { expr_free(R); expr_free(Nexp); expr_free(Q); return NULL; }
    Expr* g = eval_take(mk_fn2("Times", R, Nexp));        /* consumes R, Nexp */
    if (!g) { expr_free(Q); return NULL; }

    bool up = (sgn > 0);
    ExprVec roots, keep, realp; ev_init(&keep); ev_init(&realp);
    if (!solve_roots(Q, x, &roots)) { expr_free(Q); expr_free(g); ev_free(&keep); ev_free(&realp); return NULL; }
    bool fail = false;
    for (size_t i = 0; i < roots.n && !fail; i++) {
        double re, im;
        if (!res_reim(roots.v[i], &re, &im)) { fail = true; break; }
        double mag = 1.0 + fabs(re) + fabs(im);
        res_note(roots.v[i], DEC_HP, im > RES_TOL * mag ? 1 : im < -RES_TOL * mag ? -1 : 0);
        if (up ? (im > RES_TOL * mag) : (im < -RES_TOL * mag)) ev_push(&keep, expr_copy(roots.v[i]));
        else if (up ? (im < -RES_TOL * mag) : (im > RES_TOL * mag)) { /* other half-plane */ }
        else {
            /* Real-axis pole: admitted only if the ORIGINAL integrand f is finite
             * there (the summed numerator cancels the singularity, leaving at most
             * a simple pole of the lifted g).  up only. */
            double lr, li;
            Expr* lim = eval_take(mk_fn2("Limit", expr_copy(f),
                            mk_fn2("Rule", expr_copy(x), expr_copy(roots.v[i]))));
            bool finite = up && lim && res_reim(lim, &lr, &li);
            if (lim) expr_free(lim);
            if (!finite) { fail = true; break; }
            /* de-dup (a double root lists once, but guard anyway) */
            bool dup = false;
            for (size_t j = 0; j < realp.n; j++) if (expr_eq(realp.v[j], roots.v[i])) dup = true;
            if (!dup) ev_push(&realp, expr_copy(roots.v[i]));
        }
    }
    ev_free(&roots); expr_free(Q);
    if (fail || keep.n + realp.n == 0) { expr_free(g); ev_free(&keep); ev_free(&realp); return NULL; }

    size_t nk = keep.n + realp.n, kk = 0;
    Expr** poles = malloc(nk * sizeof(*poles));
    int* weight = malloc(nk * sizeof(*weight));
    for (size_t i = 0; i < keep.n; i++)  { poles[kk] = res_powerclean(expr_copy(keep.v[i]));  weight[kk] = 2; kk++; }
    for (size_t i = 0; i < realp.n; i++) { poles[kk] = res_powerclean(expr_copy(realp.v[i])); weight[kk] = 1; kk++; }

    Expr* S = sum_residues(g, x, poles, weight, nk);
    for (size_t i = 0; i < nk; i++) expr_free(poles[i]);
    free(poles); free(weight); expr_free(g); ev_free(&keep); ev_free(&realp);
    if (!S) return NULL;

    Expr* sign = up ? mk_int(1) : mk_int(-1);
    Expr* J = ev1("Simplify", ev1("Together",
                  mk_fn2("Times", mk_fn2("Times", mk_sym(SYM_Pi), mk_sym(SYM_I)),
                         mk_fn2("Times", sign, expr_copy(S)))));
    expr_free(S);
    if (!J) return NULL;
    Expr* value = (kind == KERN_COS)
        ? ev1("Simplify", ev1("ComplexExpand", mk_fn1("Re", expr_copy(J))))
        : ev1("Simplify", ev1("ComplexExpand", mk_fn1("Im", expr_copy(J))));
    expr_free(J);
    double vv;
    if (!value || !res_is_real_scalar(value, x, &vv)) { if (value) expr_free(value); return NULL; }
    return value;
}

/* Multiplicity of z0 as a root of the polynomial P: the number of leading
 * derivatives P, P', P'', ... that vanish at z0, read at the parameter
 * instantiation point (res_reim retries there, and a root's order is a
 * structural integer, the same at any generic point of the assumed region).
 * solve_roots de-duplicates a multiple root to one representative, so this is
 * how the order is recovered for the analytic-part residue.  Borrows P, x, z0. */
static int pole_order(Expr* P, Expr* x, Expr* z0) {
    Expr* d = expr_copy(P);
    int m = 0;
    for (int k = 0; k < 64 && d; k++) {
        Expr* at = eval_take(mk_fn2("ReplaceAll", expr_copy(d),
                       mk_fn2("Rule", expr_copy(x), expr_copy(z0))));
        double re, im;
        bool zero = at && res_reim(at, &re, &im) && fabs(re) < RES_TOL && fabs(im) < RES_TOL;
        if (at) expr_free(at);
        if (!zero) break;
        m++;
        d = eval_take(mk_fn2("D", d, expr_copy(x)));       /* consumes d */
    }
    if (d) expr_free(d);
    return m;
}

/* Residue at a PARAMETRIC pole z0 of Fz = N/D, by the analytic-part derivative
 * rather than a Laurent series:
 *   Res = (1/(m0-1)!) d^{m0-1}/dz^{m0-1}[ N / (lead * Prod_{r != z0}(z-r)^{m_r}) ]|_{z0},
 * where {r} = `droots` are the DISTINCT roots of D, m_r their multiplicities, and
 * lead the leading coefficient of D, so lead * Prod_r (z-r)^{m_r} == D and
 * dropping z0's own factor leaves exactly the pole-free part.  The generic
 * residue engine expands a Series of the shifted integrand, whose cost explodes
 * with the surface form of a symbolic radical pole (Sqrt[4a^2-4b^2] is ~30x
 * slower than Sqrt[a^2-b^2] for the identical value); this closed derivative is
 * ~0.1s where that is >30s.  Borrows all; owned residue (NOT simplified) or NULL. */
static Expr* trig_symbolic_residue(Expr* Fz, Expr* z, Expr* z0, ExprVec* droots) {
    Expr* N0; Expr* D0;
    if (!res_num_den(Fz, &N0, &D0)) return NULL;
    int deg = res_degree(D0, z);
    Expr* lead = eval_take(expr_new_function(mk_sym("Coefficient"),
                     (Expr*[]){ expr_copy(D0), expr_copy(z), mk_int(deg) }, 3));
    int m0 = pole_order(D0, z, z0);
    if (!lead || m0 < 1) { expr_free(N0); expr_free(D0); if (lead) expr_free(lead); return NULL; }
    Expr* drest = lead;                           /* lead * Prod_{r != z0}(z-r)^{m_r} */
    bool bad = false;
    for (size_t i = 0; i < droots->n && !bad; i++) {
        if (expr_eq(droots->v[i], z0)) continue;
        int mr = pole_order(D0, z, droots->v[i]);
        if (mr < 1) { bad = true; break; }
        drest = eval_take(mk_fn2("Times", drest,
                    mk_fn2("Power",
                        mk_fn2("Plus", expr_copy(z),
                               mk_fn2("Times", mk_int(-1), expr_copy(droots->v[i]))),
                        mk_int(mr))));
        if (!drest) bad = true;
    }
    expr_free(D0);
    if (bad || !drest) { expr_free(N0); if (drest) expr_free(drest); return NULL; }
    Expr* G = eval_take(mk_fn2("Times", N0, mk_fn2("Power", drest, mk_int(-1))));
    if (!G) return NULL;
    Expr* deriv = (m0 <= 1) ? G
                            : eval_take(mk_fn2("D", G,
                                  expr_new_function(mk_sym("List"),
                                      (Expr*[]){ expr_copy(z), mk_int(m0 - 1) }, 2)));
    if (!deriv) return NULL;
    Expr* atz0 = eval_take(mk_fn2("ReplaceAll", deriv,
                     mk_fn2("Rule", expr_copy(z), expr_copy(z0))));
    if (!atz0) return NULL;
    return eval_take(mk_fn2("Times", atz0,                 /* / (m0-1)!  (=1 for m0<=2) */
               mk_fn2("Power", mk_fn1("Factorial", mk_int(m0 - 1)), mk_int(-1))));
}

/* -------------------------------------------------------------------------
 * Family C -- rational-in-{Sin,Cos} integrands over a full period.
 * ---------------------------------------------------------------------- */

/* Wrapper (defined below after collect_params) + the generic-instance helper. */
static Expr* residue_family_trig(Expr* f, Expr* x, Expr* a, Expr* b, bool* diverges);
static Expr* build_nonzero_inst(const Expr* f, const Expr* x);

static Expr* residue_family_trig_core(Expr* f, Expr* x, Expr* a, Expr* b,
                                      bool* diverges) {
    if (!is_full_period(a, b)) return NULL;

    Expr* z = mk_sym(RES_W);

    /* TrigExpand, then z = Exp[I x]: Cos[x] -> (z+1/z)/2, Sin[x] -> (z-1/z)/(2 I). */
    Expr* te = ev1("TrigExpand", expr_copy(f));
    if (!te) { expr_free(z); return NULL; }

    Expr* cos_rule = mk_fn2("Rule", mk_fn1("Cos", expr_copy(x)),
        mk_fn2("Times", mk_fn2("Plus", expr_copy(z), mk_fn2("Power", expr_copy(z), mk_int(-1))),
               mk_fn2("Power", mk_int(2), mk_int(-1))));
    Expr* sin_rule = mk_fn2("Rule", mk_fn1("Sin", expr_copy(x)),
        mk_fn2("Times", mk_fn2("Plus", expr_copy(z),
                    mk_fn2("Times", mk_int(-1), mk_fn2("Power", expr_copy(z), mk_int(-1)))),
               mk_fn2("Power", mk_fn2("Times", mk_int(2), mk_sym(SYM_I)), mk_int(-1))));
    Expr* rules = mk_fn2("List", cos_rule, sin_rule);
    Expr* subst = eval_take(mk_fn2("ReplaceAll", te, rules));   /* te consumed */
    if (!subst) { expr_free(z); return NULL; }

    /* Contour integrand F(z) = subst / (I z). */
    Expr* Fz = ev1("Together",
                   mk_fn2("Times", subst,
                          mk_fn2("Power", mk_fn2("Times", mk_sym(SYM_I), expr_copy(z)), mk_int(-1))));
    if (!Fz) { expr_free(z); return NULL; }

    /* Must be rational in z (leftover trig heads over x -> reject). */
    if (contains_symbol(Fz, x)) { expr_free(z); expr_free(Fz); return NULL; }
    Expr* P; Expr* Q;
    if (!res_num_den(Fz, &P, &Q) || !res_polyq(P, z) || !res_polyq(Q, z)) {
        expr_free(z); expr_free(Fz); if (P) expr_free(P); if (Q) expr_free(Q); return NULL;
    }
    expr_free(P);

    ExprVec roots; ExprVec keep; ev_init(&keep);
    if (!solve_roots(Q, z, &roots)) { expr_free(z); expr_free(Fz); expr_free(Q); return NULL; }

    /* A pole ON the unit circle |z|=1 is a pole on the real x-axis where the
     * trig denominator vanishes: the periodic integral does not converge.  Flag
     * it conclusively (dispatcher emits Integrate::idiv); a symbolic root is a
     * plain undecidable bail. */
    bool circle_pole = false, undecidable = false;
    for (size_t i = 0; i < roots.n; i++) {
        double re, im;
        if (!res_reim(roots.v[i], &re, &im)) { undecidable = true; break; }
        double mag = sqrt(re * re + im * im);
        res_note(roots.v[i], DEC_DISK, mag < 1.0 - RES_TOL ? -1 : mag > 1.0 + RES_TOL ? 1 : 0);
        if (mag < 1.0 - RES_TOL)      ev_push(&keep, expr_copy(roots.v[i]));  /* inside disk */
        else if (mag > 1.0 + RES_TOL) { /* outside: skip */ }
        else { circle_pole = true; break; }   /* on the unit circle -> divergent */
    }
    expr_free(Q);
    if (circle_pole) {
        if (diverges) *diverges = true;
        expr_free(z); expr_free(Fz); ev_free(&roots); ev_free(&keep); return NULL;
    }
    if (undecidable || keep.n == 0) {
        expr_free(z); expr_free(Fz); ev_free(&roots); ev_free(&keep); return NULL;
    }

    /* Distinct in-disk poles.  solve_roots lists a multiple root once per
     * multiplicity (an order-n pole n times -- numeric roots are de-duplicated,
     * symbolic ones not), which would over-count; the multiplicity is recovered
     * by counting the copies. */
    ExprVec uniq; ev_init(&uniq);
    for (size_t i = 0; i < keep.n; i++) {
        bool dup = false;
        for (size_t j = 0; j < uniq.n && !dup; j++)
            if (expr_eq(keep.v[i], uniq.v[j])) dup = true;
        if (!dup) ev_push(&uniq, expr_copy(keep.v[i]));
    }

    Expr* value = NULL;
    if (g_inst) {
        /* Symbolic parameters (e.g. 1/(a + b Cos[x])^3, a > b > 0): the in-disk
         * pole was classified at the instantiation point by res_reim above.  Its
         * residue is taken by the analytic-part derivative (fast for a radical
         * pole, unlike the generic Series engine), simplified, then summed; the
         * value is real under the assumptions, so close by Simplify[2 Pi i S]. */
        Expr* S = mk_int(0);
        bool bad = false;
        for (size_t i = 0; i < uniq.n && !bad; i++) {
            /* `roots` are the DISTINCT roots (solve_roots de-duplicates); the
             * pole order is recovered inside by counting vanishing derivatives. */
            Expr* r  = trig_symbolic_residue(Fz, z, uniq.v[i], &roots);
            Expr* rs = r ? ev1("Simplify", r) : NULL;
            if (!rs) { bad = true; break; }
            S = eval_take(mk_fn2("Plus", S, rs));
            if (!S) { bad = true; break; }
        }
        if (!bad && S)
            value = ev1("Simplify", mk_fn2("Times",
                        mk_fn2("Times", mk_int(2),
                               mk_fn2("Times", mk_sym(SYM_Pi), mk_sym(SYM_I))), S));
        else if (S) expr_free(S);
    } else {
        Expr** poles = malloc(uniq.n * sizeof(*poles));
        int* weight  = malloc(uniq.n * sizeof(*weight));
        for (size_t i = 0; i < uniq.n; i++) { poles[i] = uniq.v[i]; weight[i] = 2; }
        Expr* S = sum_residues(Fz, z, poles, weight, uniq.n);
        free(poles); free(weight);
        if (S) { value = close_algebraic(S); expr_free(S); }
    }
    expr_free(Fz); expr_free(z);
    ev_free(&uniq); ev_free(&keep); ev_free(&roots);

    double vv;
    if (!value || !res_is_real_scalar(value, x, &vv)) { if (value) expr_free(value); return NULL; }
    return value;
}

/* -------------------------------------------------------------------------
 * Parametrized contour on the full period (0, 2Pi).
 *
 * Integrate[g(c Exp[I t]) * (I c Exp[I t]), {t, 0, 2Pi}] is the contour integral
 * of g(z) around |z| = c, i.e. 2 Pi i * Sum_{|z_k| < c} Res[g, z_k].  The same
 * unit-circle substitution as the trig family (t -> -I Log[u], so Exp[I t] -> u
 * and Exp[-I t] -> 1/u; the whole t-integral becomes Contour[G, |u|=1] with
 * G = integrand / (I u)), but here for a TRANSCENDENTAL g with an essential
 * singularity or an Exp/trig-of-(1/u) kernel -- the case residue_family_trig
 * declines because G is not rational in u.  The contour value is generally
 * complex (e.g. 2 Pi i), so only the finite-scalar gate applies.
 * ---------------------------------------------------------------------- */

/* --- Singularity classification on the punctured plane --------------------
 *
 * The residue theorem sums, over the ISOLATED singularities inside the
 * contour, the u^-1 coefficient of the Laurent expansion there.  A pole-residue
 * formula (a Laurent series with a finite principal part) holds only at a
 * pole, so the family must know what kind of point each singularity is before
 * it applies one -- and must know that it has found them all.
 *
 * Under u = Exp[I t] the integrand is G = N/D after Together.  The family
 * accepts G only when
 *   - N is ANALYTIC ON C \ {0}: built from u-free terms and u by Plus, Times,
 *     a non-negative integer power, a negative integer power of u itself, and
 *     an entire function (c^L with c free of u, Exp, Sin, Cos, Sinh, Cosh) of
 *     such an expression L;
 *   - D is a polynomial in u times nonvanishing exponential factors E^L (L as
 *     above), which Together may leave in the denominator.
 * Then the singularities are exactly: the roots of the polynomial part of D
 * other than 0, each a POLE of finite order (N is analytic there), and u = 0,
 * which is a pole when no entire-function argument carries a negative power of
 * u and is treated as a possible ESSENTIAL singularity otherwise.  Anything
 * else -- a transcendental denominator such as 1 + E^((u - 1/u)/(2 I)), whose
 * zeros accumulate at u = 0 so that 0 is not even isolated; Tan or Sec of a
 * Laurent polynomial (infinitely many poles); a Log or a non-integer power of
 * u (a branch point) -- is unclassified, and the family declines.
 * ---------------------------------------------------------------------- */

/* True iff u occurs in e other than as the base of a NEGATIVE integer power,
 * i.e. e may grow at u = Infinity (a positive power of u). */
static bool res_has_pos_power(const Expr* e, const Expr* u) {
    if (!e) return false;
    if (expr_eq((Expr*)e, (Expr*)u)) return true;
    if (e->type != EXPR_FUNCTION) return false;
    if (head_name_is((Expr*)e, "Power") && e->data.function.arg_count == 2 &&
        expr_eq(e->data.function.args[0], (Expr*)u) &&
        e->data.function.args[1]->type == EXPR_INTEGER &&
        e->data.function.args[1]->data.integer < 0) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (res_has_pos_power(e->data.function.args[i], u)) return true;
    return false;
}

/* True iff e contains a negative integer power of u (a 1/u^k term). */
static bool res_has_neg_power(const Expr* e, const Expr* u) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_name_is((Expr*)e, "Power") && e->data.function.arg_count == 2 &&
        expr_eq(e->data.function.args[0], (Expr*)u) &&
        e->data.function.args[1]->type == EXPR_INTEGER &&
        e->data.function.args[1]->data.integer < 0) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (res_has_neg_power(e->data.function.args[i], u)) return true;
    return false;
}

/* The argument L of an entire-function atom: c^L (c free of u, E included),
 * Exp / Sin / Cos / Sinh / Cosh [L].  Borrowed pointer, or NULL. */
static Expr* res_entire_atom_arg(const Expr* e, const Expr* u) {
    if (!e || e->type != EXPR_FUNCTION) return NULL;
    size_t ac = e->data.function.arg_count;
    if (head_name_is((Expr*)e, "Power") && ac == 2 &&
        !contains_symbol(e->data.function.args[0], (Expr*)u) &&
        contains_symbol(e->data.function.args[1], (Expr*)u))
        return e->data.function.args[1];
    if (ac == 1 && (head_name_is((Expr*)e, "Exp") || head_name_is((Expr*)e, "Sin") ||
                    head_name_is((Expr*)e, "Cos") || head_name_is((Expr*)e, "Sinh") ||
                    head_name_is((Expr*)e, "Cosh")))
        return e->data.function.args[0];
    return NULL;
}

/* True iff e is analytic on C \ {0} (see above).  *ess0 is set when an entire-
 * function atom has an argument with a negative power of u (0 may be an
 * essential singularity), *ess_inf when one has an argument that grows at
 * Infinity (G is then not meromorphic at Infinity). */
static bool res_punctured_analytic(const Expr* e, const Expr* u, bool* ess0, bool* ess_inf) {
    if (!e || e->type != EXPR_FUNCTION) return true;              /* atoms, u included */
    if (!contains_symbol((Expr*)e, (Expr*)u)) return true;        /* a u-free constant */
    size_t ac = e->data.function.arg_count;
    if (head_name_is((Expr*)e, "Plus") || head_name_is((Expr*)e, "Times")) {
        for (size_t i = 0; i < ac; i++)
            if (!res_punctured_analytic(e->data.function.args[i], u, ess0, ess_inf))
                return false;
        return true;
    }
    Expr* L = res_entire_atom_arg(e, u);
    if (L) {
        if (!res_punctured_analytic(L, u, ess0, ess_inf)) return false;
        if (res_has_neg_power(L, u)) *ess0 = true;
        if (res_has_pos_power(L, u)) *ess_inf = true;
        return true;
    }
    if (head_name_is((Expr*)e, "Power") && ac == 2 &&
        e->data.function.args[1]->type == EXPR_INTEGER) {
        const Expr* base = e->data.function.args[0];
        if (e->data.function.args[1]->data.integer >= 0)
            return res_punctured_analytic(base, u, ess0, ess_inf);
        return expr_eq((Expr*)base, (Expr*)u);                    /* 1/u^k: pole at 0 only */
    }
    return false;                                                 /* Log, u^p, Tan, ... */
}

/* Classify G's singularities (see above).  On success *Dpoly (owned) is the
 * polynomial part of G's denominator, whose nonzero roots are G's only
 * singularities off u = 0, all poles; *ess0 / *ess_inf as for
 * res_punctured_analytic.  False when any singularity is unclassified.
 * Borrows G, u. */
static bool res_classify_punctured(Expr* G, Expr* u, Expr** Dpoly, bool* ess0, bool* ess_inf) {
    *Dpoly = NULL; *ess0 = *ess_inf = false;
    Expr* num; Expr* den;
    if (!res_num_den(G, &num, &den)) return false;
    bool ok = res_punctured_analytic(num, u, ess0, ess_inf);
    expr_free(num);
    if (!ok) { expr_free(den); return false; }
    /* Split off the nonvanishing exponential factors E^L of the denominator. */
    Expr** fac; size_t nf; Expr* one[1];
    if (head_name_is(den, "Times")) { fac = den->data.function.args; nf = den->data.function.arg_count; }
    else { one[0] = den; fac = one; nf = 1; }
    Expr* P = mk_int(1);
    for (size_t i = 0; i < nf && ok; i++) {
        Expr* fe = fac[i];
        Expr* core = fe;                   /* (E^L)^k, k a positive integer, is E^(kL) */
        if (head_name_is(fe, "Power") && fe->data.function.arg_count == 2 &&
            fe->data.function.args[1]->type == EXPR_INTEGER &&
            fe->data.function.args[1]->data.integer > 0)
            core = fe->data.function.args[0];
        bool expo = (head_name_is(core, "Power") && core->data.function.arg_count == 2 &&
                     !contains_symbol(core->data.function.args[0], u) &&
                     contains_symbol(core->data.function.args[1], u)) ||
                    (head_name_is(core, "Exp") && core->data.function.arg_count == 1);
        if (expo) {
            ok = res_punctured_analytic(core, u, ess0, ess_inf);
            continue;
        }
        P = eval_take(mk_fn2("Times", P, expr_copy(fe)));
        if (!P) ok = false;
    }
    expr_free(den);
    if (!ok || !P || !res_polyq(P, u)) { if (P) expr_free(P); return false; }
    *Dpoly = P;
    return true;
}

/* Res[g, u = 0] at a possible essential singularity, read from the expansion at
 * Infinity.  When g is meromorphic at Infinity (g(1/w) has a Laurent series at
 * w = 0) its w^1 coefficient c is the u^-1 coefficient of g's Laurent series on
 * |u| > R, R beyond every finite singularity -- by the residue theorem on a
 * large circle, the SUM of the residues at ALL finite singularities, not the
 * residue at 0 alone.  The finite singularities other than 0 are the classified
 * poles `others`, so Res_0 = c - Sum_p Res_p.  (Reading c alone as the residue
 * at 0 double-counted every pole: Contour[E^(1/u)/(u - 1/2), |u| = 1] came out
 * 2 Pi i (1 + E^2) instead of 2 Pi i.)  If g(1/w) has an essential singularity
 * at w = 0 Series cannot expand and a leftover w makes this decline; the caller
 * does not ask then (ess_inf).  Borrows g, u, others; owned result or NULL. */
static Expr* res_ess0(Expr* g, Expr* u, ExprVec* others) {
    Expr* w = mk_sym(RES_W2);
    Expr* sub = eval_take(mk_fn2("ReplaceAll", expr_copy(g),
                    mk_fn2("Rule", expr_copy(u),
                           mk_fn2("Power", expr_copy(w), mk_int(-1)))));   /* g /. u -> 1/w */
    if (!sub) { expr_free(w); return NULL; }
    Expr* spec = expr_new_function(mk_sym("List"),
                    (Expr*[]){ expr_copy(w), mk_int(0), mk_int(1) }, 3);
    Expr* ser = eval_take(mk_fn2("Series", sub, spec));                   /* Series[., {w,0,1}] */
    Expr* nrm = ser ? ev1("Normal", ser) : NULL;
    Expr* coeff = nrm ? eval_take(expr_new_function(mk_sym("Coefficient"),
                      (Expr*[]){ nrm, expr_copy(w), mk_int(1) }, 3)) : NULL;
    bool ok = coeff && !contains_symbol(coeff, w);     /* w left behind -> Series failed */
    expr_free(w);
    if (!ok) { if (coeff) expr_free(coeff); return NULL; }
    for (size_t i = 0; i < others->n && coeff; i++) {
        Expr* rp = residue_compute(g, u, others->v[i]);
        if (!rp) { expr_free(coeff); return NULL; }
        coeff = eval_take(mk_fn2("Plus", coeff, mk_fn2("Times", mk_int(-1), rp)));
    }
    return coeff;
}

/* True iff f(x + 2 Pi) == f(x), decided by PossibleZeroQ.  The hypothesis of
 * every full-period contour: only a 2 Pi-periodic integrand turns the interval
 * into the closed unit circle. */
static bool is_2pi_periodic_in(Expr* f, Expr* x) {
    Expr* fs = eval_take(mk_fn2("ReplaceAll", expr_copy(f),
                                mk_fn2("Rule", expr_copy(x),
                                       mk_fn2("Plus", expr_copy(x),
                                              mk_fn2("Times", mk_int(2), mk_sym(SYM_Pi))))));
    if (!fs) return false;
    Expr* diff = mk_fn2("Plus", fs, mk_fn2("Times", mk_int(-1), expr_copy(f)));
    Expr* pz = ev1("PossibleZeroQ", diff);
    bool ok = pz && pz->type == EXPR_SYMBOL && pz->data.symbol.name == SYM_True;
    if (pz) expr_free(pz);
    return ok;
}

static Expr* residue_family_contour_param(Expr* f, Expr* x, Expr* a, Expr* b,
                                          bool* diverges) {
    if (!is_full_period(a, b)) return NULL;
    /* Cost gate: the parametrized forms carry Exp[.] (stored as Power[E, .]).
     * A pure rational-in-{Cos,Sin} integrand has no E and is the trig family's;
     * skipping it here keeps the Simplify below off the common path. */
    { Expr* E = mk_sym(SYM_E);
      bool has_e = contains_symbol(f, E);
      expr_free(E);
      if (!has_e) return NULL; }
    /* The circle closes only for a 2 Pi-periodic integrand.  Sin[x]^2/(1 + E^x)
     * on (-Pi, Pi) is not periodic: x -> -I Log[u] made E^x the branch power
     * u^(-I), whose "residue" at u = 0 gave 0 (the integral is Pi/2). */
    if (!is_2pi_periodic_in(f, x)) return NULL;

    Expr* u = mk_sym(RES_W);
    /* t -> -I Log[u]; Simplify collapses E^(k Log u + r) -> u^k E^r.  TrigToExp
     * first, so a trig factor of a multiple angle (Cos[3 t]) becomes the Laurent
     * polynomial (u^3 + u^-3)/2 rather than a Cosh[3 Log[u]] that Simplify keeps. */
    Expr* fexp = ev1("TrigToExp", expr_copy(f));
    if (!fexp) { expr_free(u); return NULL; }
    Expr* raw = eval_take(mk_fn2("ReplaceAll", fexp,
                    mk_fn2("Rule", expr_copy(x),
                        mk_fn2("Times", mk_fn2("Times", mk_int(-1), mk_sym(SYM_I)),
                               mk_fn1("Log", expr_copy(u))))));
    if (!raw) { expr_free(u); return NULL; }
    Expr* G = ev1("Simplify", mk_fn2("Times", raw,
                    mk_fn2("Power", mk_fn2("Times", mk_sym(SYM_I), expr_copy(u)), mk_int(-1))));
    if (!G) { expr_free(u); return NULL; }
    /* Simplify may answer E^(I L) as Cos[L] + I Sin[L] (L a Laurent polynomial
     * in u): put the exponential back, the form the classifier and the
     * essential-singularity residue read. */
    if (contains_head(G, "Sin") || contains_head(G, "Cos")) {
        Expr* Ge = ev1("Factor", ev1("Together", ev1("ExpandAll", ev1("TrigToExp", expr_copy(G)))));
        if (Ge && !contains_head(Ge, "Sin") && !contains_head(Ge, "Cos")) { expr_free(G); G = Ge; }
        else if (Ge) expr_free(Ge);
    }
    if (contains_symbol(G, x)) { expr_free(u); expr_free(G); return NULL; }

    /* Every singularity of G must be classified: the nonzero roots of Dpoly are
     * poles, u = 0 a pole or an essential singularity.  Sin[x]^4/(1 + E^Sin[x])
     * failed this (denominator 1 + E^((u - 1/u)/(2 I)), zeros accumulating at
     * 0) and used to be summed over u = 0 alone, giving 0 for 3 Pi/8. */
    Expr* Dpoly; bool ess0, ess_inf;
    if (!res_classify_punctured(G, u, &Dpoly, &ess0, &ess_inf)) {
        expr_free(u); expr_free(G); return NULL;
    }

    /* The poles off 0: all of them (`others`, for res_ess0) and the ones inside
     * |u| < 1.  A pole on |u| = 1 is a real-axis singularity -> the period
     * integral diverges. */
    ExprVec others, inside; ev_init(&others); ev_init(&inside);
    bool bad = false;
    if (contains_symbol(Dpoly, u)) {
        ExprVec roots;
        if (solve_roots(Dpoly, u, &roots)) {
            for (size_t i = 0; i < roots.n && !bad; i++) {
                double re, im;
                if (!res_reim(roots.v[i], &re, &im)) { bad = true; break; }  /* symbolic pole */
                double mag = sqrt(re * re + im * im);
                if (mag < RES_TOL) continue;                  /* u = 0: handled below */
                res_note(roots.v[i], DEC_DISK, mag < 1.0 - RES_TOL ? -1 : mag > 1.0 + RES_TOL ? 1 : 0);
                bool dup = false;
                for (size_t j = 0; j < others.n && !dup; j++)
                    if (expr_eq(others.v[j], roots.v[i])) dup = true;
                if (dup) continue;
                ev_push(&others, expr_copy(roots.v[i]));
                if (mag < 1.0 - RES_TOL) {
                    ev_push(&inside, expr_copy(roots.v[i]));
                } else if (mag <= 1.0 + RES_TOL) {            /* on the circle: divergent */
                    if (diverges) *diverges = true;
                    bad = true;
                }
            }
            ev_free(&roots);
        } else bad = true;
    }
    expr_free(Dpoly);
    if (bad) { expr_free(u); expr_free(G); ev_free(&others); ev_free(&inside); return NULL; }

    /* Res at u = 0.  A pole (or a regular point): the ordinary residue.  A
     * possible essential singularity: only an exact Laurent coefficient -- the
     * closed Bessel form for P(u) E^(c + a u + b/u), else the expansion at
     * Infinity less the other poles' residues.  Neither available: decline. */
    Expr* zero = mk_int(0);
    Expr* S;
    if (!ess0) {
        S = residue_compute(G, u, zero);
    } else {
        S = residue_exp_essential(G, u, zero);
        if (!S && !ess_inf) S = res_ess0(G, u, &others);
    }
    expr_free(zero);
    for (size_t i = 0; i < inside.n && S; i++) {
        Expr* r = residue_compute(G, u, inside.v[i]);
        if (!r) { expr_free(S); S = NULL; break; }
        S = eval_take(mk_fn2("Plus", S, r));
    }
    ev_free(&others); ev_free(&inside);
    expr_free(G);
    if (!S) { expr_free(u); return NULL; }

    /* value = 2 Pi i * S.  May be genuinely complex, so the finite-scalar gate. */
    Expr* value = ev1("Simplify", mk_fn2("Times",
                      mk_fn2("Times", mk_int(2),
                             mk_fn2("Times", mk_sym(SYM_Pi), mk_sym(SYM_I))), S));
    expr_free(u);
    if (!value) return NULL;
    double re, im;
    if (!res_is_finite_scalar(value, x, &re, &im)) { expr_free(value); return NULL; }
    return value;
}

/* -------------------------------------------------------------------------
 * Finite interval (-1, 1) with the Chebyshev weight 1/Sqrt[1-x^2].
 *
 * Integrate[R(x)/Sqrt[1-x^2], {x, -1, 1}], R rational: x = Cos[t] maps it to
 * Integrate[R(Cos t), {t, 0, Pi}] = (1/2) Integrate[R(Cos t), {t, 0, 2Pi}] (the
 * integrand is even and 2Pi-periodic in t), which the unit-circle trig family
 * evaluates.  Running in the residue stage (before Newton-Leibniz) it also pre-
 * empts the FTC branch's wrong-sign antiderivative for e.g. 1/((1+x^2)Sqrt[1-x^2]).
 * ---------------------------------------------------------------------- */
static Expr* residue_family_chebyshev_weight(Expr* f, Expr* x, Expr* a, Expr* b,
                                             bool* diverges) {
    if (!is_pm1_interval(a, b)) return NULL;
    /* h = f * Sqrt[1-x^2] must be rational in x (so f is exactly a rational over
     * the 1/Sqrt[1-x^2] weight). */
    Expr* sqrtw = mk_fn2("Power",
        mk_fn2("Plus", mk_int(1), mk_fn2("Times", mk_int(-1),
               mk_fn2("Power", expr_copy(x), mk_int(2)))),
        mk_fn2("Power", mk_int(2), mk_int(-1)));            /* Sqrt[1 - x^2] */
    Expr* h = ev1("Simplify", mk_fn2("Times", expr_copy(f), sqrtw));
    if (!h) return NULL;
    Expr* P; Expr* Q;
    if (!res_num_den(h, &P, &Q) || !res_polyq(P, x) || !res_polyq(Q, x)) {
        if (P) expr_free(P);
        if (Q) expr_free(Q);
        expr_free(h); return NULL;
    }
    expr_free(P); expr_free(Q);
    /* R(Cos t), t a fresh angle; the trig family handles {t, 0, 2Pi}. */
    Expr* t = mk_sym(RES_T);
    Expr* Rcos = eval_take(mk_fn2("ReplaceAll", h,                 /* consumes h */
                     mk_fn2("Rule", expr_copy(x), mk_fn1("Cos", expr_copy(t)))));
    if (!Rcos) { expr_free(t); return NULL; }
    Expr* twopi = eval_take(mk_fn2("Times", mk_int(2), mk_sym(SYM_Pi)));
    Expr* zero = mk_int(0);
    Expr* full = residue_family_trig(Rcos, t, zero, twopi, diverges);   /* 2Pi-period value */
    expr_free(Rcos); expr_free(t); expr_free(zero); expr_free(twopi);
    if (!full) return NULL;
    Expr* value = ev1("Simplify",
        mk_fn2("Times", mk_fn2("Power", mk_int(2), mk_int(-1)), full));  /* halve */
    if (!value) return NULL;
    double vv;
    if (!res_is_real_scalar(value, x, &vv)) { expr_free(value); return NULL; }
    return value;
}

/* -------------------------------------------------------------------------
 * Half-line [0, Inf) via even symmetry.
 * ---------------------------------------------------------------------- */

/* True iff f(x) == f(-x) (even), decided by PossibleZeroQ. */
static bool is_even_in(Expr* f, Expr* x) {
    Expr* fm = eval_take(mk_fn2("ReplaceAll", expr_copy(f),
                                mk_fn2("Rule", expr_copy(x), mk_fn2("Times", mk_int(-1), expr_copy(x)))));
    if (!fm) return false;
    Expr* diff = mk_fn2("Plus", expr_copy(f), mk_fn2("Times", mk_int(-1), fm));
    Expr* pz = ev1("PossibleZeroQ", diff);
    bool ok = pz && pz->type == EXPR_SYMBOL && pz->data.symbol.name == SYM_True;
    if (pz) expr_free(pz);
    return ok;
}

static Expr* residue_half_line(Expr* f, Expr* x, Expr* a, Expr* b,
                               bool* diverges) {
    if (!is_zero_pos_infinity(a, b)) return NULL;
    if (!is_even_in(f, x)) return NULL;

    /* -Infinity as DirectedInfinity[-1] via -1 * Infinity. */
    Expr* neg = eval_take(mk_fn2("Times", mk_int(-1), mk_sym(SYM_Infinity)));
    Expr* pos = mk_sym(SYM_Infinity);
    /* Recurse over the full line: a divergent full-line even integrand means the
     * half-line [0, Inf) diverges too, so propagate the flag. */
    Expr* full = integrate_residue_try(f, x, neg, pos, NULL, diverges, g_pv);
    expr_free(neg); expr_free(pos);
    if (!full) return NULL;

    /* full is adopted into the Times node and freed by evaluation -- do not
     * free it again here.  It has already passed the full-line family's own
     * consistency gate, so halving an even integrand needs no further check
     * beyond confirming the halved form is still a real scalar. */
    Expr* half = ev1("Simplify", mk_fn2("Times", mk_fn2("Power", mk_int(2), mk_int(-1)), full));
    double vv;
    if (!half || !res_is_real_scalar(half, x, &vv)) { if (half) expr_free(half); return NULL; }
    return half;
}

/* -------------------------------------------------------------------------
 * Symbolic-parameter instantiation (built from Assumptions).
 * ---------------------------------------------------------------------- */

/* Real machine value of a concrete numeric leaf/expression (via N), real part
 * only.  Returns false for anything that does not reduce to a finite real -- in
 * particular a genuinely symbolic parameter (which is what we want to detect). */
static bool numeric_double(Expr* e, double* out) {
    Expr* n = ev1("Quiet", mk_fn1("N", expr_copy(e)));   /* internal probe: no message leak */
    if (!n) return false;
    bool ok = res_real_double(n, out);
    expr_free(n);
    return ok;
}

/* Collect the distinct free-parameter symbols of `e` (symbols in argument
 * position that are neither the integration variable `x`, the imaginary unit,
 * nor a numeric constant like Pi/E) into `pb` (up to `cap`).  Function heads are
 * skipped.  Returns the count. */
static size_t collect_params(const Expr* e, const Expr* x, ParamBound* pb,
                             size_t cap, size_t n) {
    if (!e) return n;
    if (e->type == EXPR_SYMBOL) {
        if (e->data.symbol.name == x->data.symbol.name) return n;
        if (e->data.symbol.name == SYM_I) return n;
        for (size_t i = 0; i < n; i++)
            if (pb[i].sym == e->data.symbol.name) return n;   /* already seen */
        double tmp;
        if (numeric_double((Expr*)e, &tmp)) return n;    /* a numeric constant */
        if (n < cap) { pb[n].sym = e->data.symbol.name; pb[n].lo = -HUGE_VAL; pb[n].hi = HUGE_VAL; n++; }
        return n;
    }
    if (e->type != EXPR_FUNCTION) return n;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        n = collect_params(e->data.function.args[i], x, pb, cap, n);
    return n;
}

/* A representative point of g_assume with every parameter of f nonzero, as a
 * List[Rule[p, val], ...] (owned), or NULL.  Used to re-classify the trig family
 * away from a degenerate instance (b = c = 0) the plain FindInstance may pick. */
static Expr* build_nonzero_inst(const Expr* f, const Expr* x) {
    if (!g_assume) return NULL;
    ParamBound pb[16];
    size_t np = collect_params(f, x, pb, 16, 0);
    if (np == 0) return NULL;
    Expr** conj = malloc((np + 1) * sizeof(*conj));
    Expr** vs   = malloc(np * sizeof(*vs));
    conj[0] = expr_copy(g_assume);
    for (size_t i = 0; i < np; i++) {
        conj[i + 1] = mk_fn2("Unequal", mk_sym(pb[i].sym), mk_int(0));
        vs[i] = mk_sym(pb[i].sym);
    }
    Expr* aug  = expr_new_function(mk_sym("And"), conj, np + 1);
    Expr* vars = expr_new_function(mk_sym("List"), vs, np);
    free(conj); free(vs);
    Expr* fi = eval_take(mk_fn2("FindInstance", aug, vars));
    if (!fi || !head_name_is(fi, "List") || fi->data.function.arg_count < 1) {
        if (fi) expr_free(fi);
        return NULL;
    }
    Expr* sol = fi->data.function.args[0];
    bool ok = head_name_is(sol, "List") && sol->data.function.arg_count == np;
    for (size_t i = 0; i < np && ok; i++) {
        Expr* rule = sol->data.function.args[i]; double v;
        if (!head_name_is(rule, "Rule") || rule->data.function.arg_count != 2 ||
            !numeric_double(rule->data.function.args[1], &v)) ok = false;
    }
    Expr* g = ok ? expr_copy(sol) : NULL;
    expr_free(fi);
    return g;
}

/* Full-period trig family with a generic-instance retry: if classification is
 * undecidable at the (coupled FindInstance) instantiation point -- a degenerate
 * point such as b = c = 0 for 1/(a + b Cos + c Sin)^2, where the pole quadratic
 * loses degree so no pole can be placed -- retry at a point with every parameter
 * nonzero.  Sound for this family: its integral is analytic wherever no pole lies
 * on the unit circle (the core flags that via *diverges), so the
 * parameter-analytic residue formula extends from a nondegenerate point.  Only
 * the coupled mode (g_nbounds == 0) retries -- a per-parameter interval instance
 * cannot produce this degeneracy -- so the real-axis Fourier family's
 * under-constrained declines are unaffected. */
static Expr* residue_family_trig(Expr* f, Expr* x, Expr* a, Expr* b, bool* diverges) {
    Expr* v = residue_family_trig_core(f, x, a, b, diverges);
    if (v || (diverges && *diverges)) return v;
    if (!g_inst || !g_coupled || !g_assume) return NULL;
    Expr* nz = build_nonzero_inst(f, x);
    if (!nz) return NULL;
    Expr* saved = g_inst; g_inst = nz;
    v = residue_family_trig_core(f, x, a, b, diverges);
    expr_free(g_inst); g_inst = saved;
    return v;
}

/* Tighten the bound of the parameter named by `var` given `var op const`.
 * `dir` = +1 for a lower bound (var > c / var >= c), -1 for an upper bound. */
static void bound_apply(ParamBound* pb, size_t np, const char* var, double c, int dir) {
    for (size_t i = 0; i < np; i++) {
        if (pb[i].sym != var) continue;
        if (dir > 0) { if (c > pb[i].lo) pb[i].lo = c; }
        else         { if (c < pb[i].hi) pb[i].hi = c; }
        return;
    }
}

/* Absorb a single ordered relation `L op R` (op one of Less/LessEqual/Greater/
 * GreaterEqual) into the parameter bounds: whichever side is a bare parameter
 * and the other a numeric constant tightens that parameter's interval. */
static void relation_apply(ParamBound* pb, size_t np, const char* op,
                           Expr* L, Expr* R) {
    bool lt = (op == SYM_Less || op == SYM_LessEqual);
    bool gt = (op == SYM_Greater || op == SYM_GreaterEqual);
    if (!lt && !gt) return;
    double c;
    if (L->type == EXPR_SYMBOL && numeric_double(R, &c))
        bound_apply(pb, np, L->data.symbol.name, c, lt ? -1 : +1);   /* L<c: upper; L>c: lower */
    else if (R->type == EXPR_SYMBOL && numeric_double(L, &c))
        bound_apply(pb, np, R->data.symbol.name, c, lt ? +1 : -1);   /* c<R: lower; c>R: upper */
}

/* Walk an assumption fact expression, tightening parameter bounds.  Handles
 * And / List conjunctions, chained Inequality[e,op,e,op,e,...], and the four
 * ordered binary relations. */
static void absorb_fact(ParamBound* pb, size_t np, Expr* fact) {
    if (!fact || fact->type != EXPR_FUNCTION) return;
    if (fact->data.function.head->type != EXPR_SYMBOL) return;
    const char* h = fact->data.function.head->data.symbol.name;
    size_t ac = fact->data.function.arg_count;
    if (h == SYM_And || h == SYM_List) {
        for (size_t i = 0; i < ac; i++) absorb_fact(pb, np, fact->data.function.args[i]);
        return;
    }
    if (h == SYM_Inequality && ac >= 3) {
        /* e0 op1 e1 op2 e2 ...: each (e_{2i}, op_{2i+1}, e_{2i+2}) is a relation. */
        for (size_t i = 0; i + 2 < ac; i += 2) {
            Expr* opsym = fact->data.function.args[i + 1];
            if (opsym->type != EXPR_SYMBOL) continue;
            relation_apply(pb, np, opsym->data.symbol.name,
                           fact->data.function.args[i], fact->data.function.args[i + 2]);
        }
        return;
    }
    if (ac == 2) relation_apply(pb, np, h,
                                fact->data.function.args[0], fact->data.function.args[1]);
}

/* A generic representative strictly inside [lo, hi], distinct per index to avoid
 * accidental coincidences (a value where two poles collide or a residue happens
 * to vanish).  Deterministic (no RNG): reproducible instantiations. */
static double pick_representative(double lo, double hi, size_t idx) {
    static const double FRACS[] = { 0.4142136, 0.6180340, 0.3183099, 0.5857864,
                                    0.2679492, 0.7320508, 0.5411961 };
    static const double SEEDS[] = { 1.3172, 2.7391, 0.6180, 3.1490,
                                    1.4213, 2.2360, 0.8177 };
    const size_t NF = sizeof(FRACS) / sizeof(FRACS[0]);
    double frac = FRACS[idx % NF], seed = SEEDS[idx % NF];
    bool lo_fin = lo > -HUGE_VAL, hi_fin = hi < HUGE_VAL;
    if (lo_fin && hi_fin) return lo + (hi - lo) * frac;
    if (lo_fin)           return lo + seed;
    if (hi_fin)           return hi - seed;
    return seed;                 /* unbounded: a generic positive value */
}

/* Build the parameter instantiation `List[Rule[p, val], ...]` from the integrand
 * and the assumptions.  The value chosen for each parameter is a generic point
 * of the interval the assumptions pin it to; it is used ONLY to read off the
 * signs (pole half-plane, kernel frequency) that decide which residues the
 * contour encloses -- the residue arithmetic itself stays symbolic, so the
 * closed form is correct by construction, with no numeric crosscheck.
 *
 * Returns NULL (declining symbolic-parameter mode, so the integral stays
 * unevaluated) when the integrand has no free parameters, OR when any parameter
 * is left two-sided unbounded by the assumptions: an unconstrained parameter
 * does not determine the sign of a pole that depends on it, so the
 * classification would be a guess.  A one-sided or interval constraint pins the
 * relevant sign on a connected region, which a single interior point reads off
 * correctly. */
static bool res_expr_contains(const Expr* e, const Expr* s) {
    if (!e) return false;
    if (expr_eq((Expr*)e, (Expr*)s)) return true;
    if (e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (res_expr_contains(e->data.function.args[i], s)) return true;
    return false;
}

static Expr* build_instantiation_v(Expr* f, Expr* x, Expr* assumptions, size_t variant);
static Expr* build_instantiation(Expr* f, Expr* x, Expr* assumptions) {
    return build_instantiation_v(f, x, assumptions, 0);
}

/* `variant` > 0 picks a different generic point of the same per-parameter
 * intervals (see res_verify_regions); the coupled FindInstance mode has only
 * one point and returns NULL for any variant > 0. */
static Expr* build_instantiation_v(Expr* f, Expr* x, Expr* assumptions, size_t variant) {
    ParamBound pb[16];
    size_t np = collect_params(f, x, pb, 16, 0);
    if (np == 0) return NULL;
    if (assumptions) absorb_fact(pb, np, assumptions);

    bool all_bounded = true;
    for (size_t i = 0; i < np; i++)
        if (pb[i].lo <= -HUGE_VAL && pb[i].hi >= HUGE_VAL) { all_bounded = false; break; }

    if (!all_bounded) {
        /* A COUPLED constraint (e.g. a > b > 0, or c > b^2) leaves some parameter
         * bounded only by another, which absorb_fact cannot reduce to a numeric
         * interval.  Ask FindInstance for one consistent representative point of
         * the assumption region -- enough to read off the pole signs.  We STILL
         * record every SOUND per-parameter bound absorb_fact did find (a direct
         * symbol-vs-numeric relation like -1<a<1 or b>0; an unfound bound stays
         * +/-Inf, i.e. conservatively unbounded), so a convergence gate on a
         * directly-bounded exponent (the a in x^a/(x^2+2b x+c)) can discharge even
         * though b, c are only coupled -- while g_coupled marks the mode for the
         * trig family's degenerate-point retry.  g_all_pos stays off (no global
         * positivity proof), so the radical-cleaning PowerExpand is not licensed. */
        if (!assumptions || variant > 0) return NULL;
        /* A parameter the assumptions never mention is not coupled -- it is
         * unconstrained (complex, any sign), and no single point of its range
         * fixes the half-plane of a pole that depends on it. */
        for (size_t i = 0; i < np; i++) {
            if (!(pb[i].lo <= -HUGE_VAL && pb[i].hi >= HUGE_VAL)) continue;
            Expr* ps = mk_sym(pb[i].sym);
            bool mentioned = res_expr_contains(assumptions, ps);
            expr_free(ps);
            if (!mentioned) return NULL;
        }
        Expr** vs = malloc(np * sizeof(*vs));
        for (size_t i = 0; i < np; i++) vs[i] = mk_sym(pb[i].sym);
        Expr* vars = expr_new_function(mk_sym("List"), vs, np);
        free(vs);
        Expr* fi = eval_take(mk_fn2("FindInstance", expr_copy(assumptions), vars));
        if (!fi || !head_name_is(fi, "List") || fi->data.function.arg_count < 1) {
            if (fi) expr_free(fi);
            return NULL;
        }
        Expr* sol = fi->data.function.args[0];                 /* {p -> v, ...} */
        if (!head_name_is(sol, "List") || sol->data.function.arg_count != np) {
            expr_free(fi); return NULL;
        }
        /* A complex parameter (Im[a] > 0) gets a complex point: the
         * classification there is only a guess the certificates must confirm
         * (see res_certify), so any finite numeric point will do. */
        bool ok = true;
        for (size_t i = 0; i < np && ok; i++) {
            Expr* rule = sol->data.function.args[i];
            double vr, vi;
            if (!head_name_is(rule, "Rule") || rule->data.function.arg_count != 2 ||
                !res_reim_direct(rule->data.function.args[1], &vr, &vi)) ok = false;
        }
        if (!ok) { expr_free(fi); return NULL; }
        Expr* g = expr_copy(sol);
        expr_free(fi);
        /* FindInstance's point is a SIMPLE one -- a = b = 1 for a b > 0 -- and a
         * simple point is where distinct poles coincide: Log[x]/((1 + x^2)
         * (a^2 + b^2 x^2)) has the double pole x = I there, so the poles
         * classified (and the residues summed) at that point described a
         * different integral, and 4.234.6 came out 0.  Move to a generic
         * nearby point (irrational-looking factors), kept only if the
         * assumptions still hold there. */
        {
            static const double PERT[] = { 1.0414214, 1.0618034, 0.9681690,
                                           1.0732051, 0.9458619, 1.0267949 };
            Expr* gp = expr_copy(g);
            for (size_t i = 0; i < gp->data.function.arg_count; i++) {
                Expr* r = gp->data.function.args[i];
                double v, vi;
                if (!res_reim_direct(r->data.function.args[1], &v, &vi)) continue;
                if (vi != 0.0) {                       /* complex point */
                    g_complex_inst = true;
                    Expr* nv = eval_take(mk_fn2("Complex", expr_new_real(v * PERT[i % 6]),
                                                expr_new_real(vi * PERT[(i + 1) % 6])));
                    expr_free(r->data.function.args[1]);
                    r->data.function.args[1] = nv;
                    continue;
                }
                double nv = v == 0.0 ? 0.0137 * PERT[i % 6] : v * PERT[i % 6];
                expr_free(r->data.function.args[1]);
                r->data.function.args[1] = expr_new_real(nv);
            }
            Expr* holds = eval_take(mk_fn2("ReplaceAll", expr_copy(assumptions), expr_copy(gp)));
            bool keep = holds && holds->type == EXPR_SYMBOL &&
                        holds->data.symbol.name == SYM_True;
            if (holds) expr_free(holds);
            if (keep) { expr_free(g); g = gp; }
            else expr_free(gp);
        }
        g_all_pos = false;
        g_coupled = true;
        /* Record the sound bounds absorb_fact found (unfound ones are +/-Inf). */
        g_nbounds = np;
        for (size_t i = 0; i < np; i++) g_bounds[i] = pb[i];
        return g;
    }

    /* All-positive parameters licence a PowerExpand-based simplification of
     * radical pole locations (Sqrt[-4 a^2] -> 2 I a) and real-parameter
     * conjugation, which need the positivity branch. */
    g_all_pos = true;
    for (size_t i = 0; i < np; i++)
        if (pb[i].lo < 0.0) { g_all_pos = false; break; }

    /* Record the guaranteed intervals for the convergence/applicability gates. */
    g_coupled = false;
    g_nbounds = np;
    for (size_t i = 0; i < np; i++) g_bounds[i] = pb[i];

    Expr** rules = malloc(np * sizeof(*rules));
    for (size_t i = 0; i < np; i++) {
        double v = pick_representative(pb[i].lo, pb[i].hi, i + 3 * variant);
        rules[i] = mk_fn2("Rule", mk_sym(pb[i].sym), expr_new_real(v));
    }
    Expr* lst = expr_new_function(mk_sym("List"), rules, np);
    free(rules);
    return lst;
}

/* Guaranteed [lo, hi] of `e` over the assumed region: the recorded interval for
 * a parameter symbol, the exact value for a numeric constant, else unbounded.
 * A family uses this (not the single instantiation point) to confirm a
 * convergence gate holds everywhere the assumptions permit. */
static void param_interval(Expr* e, double* lo, double* hi) {
    *lo = -HUGE_VAL; *hi = HUGE_VAL;
    if (e->type == EXPR_SYMBOL) {
        for (size_t i = 0; i < g_nbounds; i++)
            if (g_bounds[i].sym == e->data.symbol.name) {
                *lo = g_bounds[i].lo; *hi = g_bounds[i].hi; return;
            }
    }
    double v;
    if (numeric_double(e, &v)) { *lo = v; *hi = v; }
}

/* True iff `e` is real and strictly NEGATIVE everywhere the assumptions permit.
 * The brittle `param_interval(e).hi < 0` test fails for a compound coefficient
 * (e.g. A = -a, which param_interval sees as unbounded) and for an open bound
 * (a > 0 records lo = 0, so -a's upper bound reads 0, not < 0).  So: first
 * require the representative point to be real and negative (cheap reject), then
 * certify over the whole region with Refine[e < 0, assumptions].  Falls back to
 * the guaranteed interval when there are no assumptions (a concrete numeric A
 * has interval [A, A]).  Used by the convergence gates that need a sign proof.
 * `res_region_pos` is the mirror for strictly positive. */
static bool res_region_sign(Expr* e, bool want_negative) {
    if (!e) return false;
    Expr* s = g_inst ? apply_inst(e) : expr_copy(e);
    double re, im;
    bool sample = s && res_reim(s, &re, &im) && fabs(im) < RES_TOL &&
                  (want_negative ? (re < -RES_TOL) : (re > RES_TOL));
    if (s) expr_free(s);
    if (!sample) return false;
    if (g_assume) {
        Expr* cond = mk_fn2(want_negative ? "Less" : "Greater",
                            expr_copy(e), mk_int(0));
        Expr* q = eval_take(mk_fn2("Refine", cond, expr_copy(g_assume)));
        bool proved = q && q->type == EXPR_SYMBOL &&
                      q->data.symbol.name == SYM_True;
        if (q) expr_free(q);
        if (proved) return true;
        /* Refine could not certify; fall through to the interval test. */
    }
    double lo, hi;
    param_interval(e, &lo, &hi);
    return want_negative ? (hi < -RES_TOL) : (lo > RES_TOL);
}
static bool res_region_neg(Expr* e) { return res_region_sign(e, true);  }
static bool res_region_pos(Expr* e) { return res_region_sign(e, false); }

/* -------------------------------------------------------------------------
 * New contour families (implemented in the phases below).
 * ---------------------------------------------------------------------- */
static Expr* residue_family_rectangular(Expr* f, Expr* x, Expr* a, Expr* b);
static Expr* residue_family_hyperbolic_strip(Expr* f, Expr* x, Expr* a, Expr* b);
static Expr* residue_family_fourier_sum(Expr* f, Expr* x, Expr* a, Expr* b);
static Expr* residue_family_mellin(Expr* f, Expr* x, Expr* a, Expr* b);
static Expr* residue_family_sector(Expr* f, Expr* x, Expr* a, Expr* b);
static Expr* residue_family_mellin_power(Expr* f, Expr* x, Expr* a, Expr* b);
static Expr* residue_family_beta(Expr* f, Expr* x, Expr* a, Expr* b);

/* -------------------------------------------------------------------------
 * Keyhole / Mellin core -- Integrate[v^p R(v), {v, 0, Infinity}].
 *
 * For a branch power v^p (p non-integer, so s = p+1 is not an integer) times a
 * rational R(v) with poles off the positive real axis, the keyhole contour that
 * wraps the branch cut along [0, Inf) gives the Mellin transform
 *
 *      Int_0^Inf v^(s-1) R(v) dv = -Pi Sum_k [ z_k^(s-1) Res(R, z_k) ] e^(-i Pi s)
 *                                              / Sin(Pi s),          s = p + 1,
 *
 * where z_k ranges over the poles of R and z_k^(s-1) uses the branch arg in
 * (0, 2Pi) (so a pole at z_k is |z_k|^(s-1) e^(i theta_k (s-1)), theta_k in
 * (0,2Pi)).  The e^(-i Pi s)/Sin(Pi s) prefactor is the exact reduction of the
 * keyhole's 1/(1 - e^(2 Pi i s)) jump, which lands the value on a Sin (so a
 * numeric s reduces to an algebraic multiple of Pi).  Poles of any order are
 * summed via mellin_pole_contribution (the residue of the FULL integrand
 * z^(s-1) R(z), not z_k^(s-1) Res(R,z_k) which holds for simple poles only).
 * ---------------------------------------------------------------------- */

/* Split F = v^p R(v) with R rational in v and p a v-free NON-integer exponent.
 * On success *p_out and *R_out are owned; returns false (nothing owned) if there
 * is no such branch power or the remaining factor is not rational in v. */
static bool mellin_split(Expr* F, Expr* v, Expr** p_out, Expr** R_out) {
    *p_out = *R_out = NULL;
    Expr** fac; size_t nf; Expr* one[1];
    if (head_name_is(F, "Times")) { fac = F->data.function.args; nf = F->data.function.arg_count; }
    else { one[0] = F; fac = one; nf = 1; }

    Expr* p = NULL;
    ExprVec rest; ev_init(&rest);
    for (size_t i = 0; i < nf; i++) {
        Expr* fe = fac[i];
        bool is_branch = false;
        if (head_name_is(fe, "Power") && fe->data.function.arg_count == 2) {
            Expr* base = fe->data.function.args[0];
            Expr* e    = fe->data.function.args[1];
            if (base->type == EXPR_SYMBOL && base->data.symbol.name == v->data.symbol.name &&
                !contains_symbol(e, v) && e->type != EXPR_INTEGER) {
                if (p) { expr_free(p); ev_free(&rest); return false; }  /* two branch powers */
                p = expr_copy(e);
                is_branch = true;
            }
        }
        if (!is_branch) ev_push(&rest, expr_copy(fe));
    }
    if (!p) { ev_free(&rest); return false; }

    Expr* R;
    if (rest.n == 0) R = mk_int(1);
    else if (rest.n == 1) { R = rest.v[0]; rest.v[0] = NULL; }
    else {
        Expr** ra = malloc(rest.n * sizeof(*ra));
        for (size_t i = 0; i < rest.n; i++) { ra[i] = rest.v[i]; rest.v[i] = NULL; }
        R = eval_take(expr_new_function(mk_sym("Times"), ra, rest.n));
        free(ra);
    }
    ev_free(&rest);
    if (!R) { expr_free(p); return false; }

    /* R must be rational in v. */
    Expr* P; Expr* Q;
    if (!res_num_den(R, &P, &Q) || !res_polyq(P, v) || !res_polyq(Q, v)) {
        if (P) { expr_free(P); } if (Q) { expr_free(Q); }
        expr_free(p); expr_free(R); return false;
    }
    expr_free(P); expr_free(Q);
    *p_out = p; *R_out = R;
    return true;
}

/* The branch value z^(s-1) with arg in (0, 2Pi): |z|^(s-1) Exp[I theta (s-1)],
 * theta = Arg[z] shifted by 2Pi when it is <= 0 (lands a pole below/on the
 * negative axis on the upper lip).  `pm1` is the exponent s-1 = p. */
static Expr* mellin_branch(Expr* z, Expr* pm1) {
    /* theta = Arg[z], lifted into (0, 2Pi]. */
    double re, im;
    Expr* theta = ev1("Arg", expr_copy(z));
    if (!theta) return NULL;
    if (res_reim(z, &re, &im) && atan2(im, re) <= RES_TOL)
        theta = eval_take(mk_fn2("Plus", theta,
                     mk_fn2("Times", mk_int(2), mk_sym(SYM_Pi))));
    Expr* absz = ev1("Abs", expr_copy(z));
    Expr* mag  = mk_fn2("Power", absz, expr_copy(pm1));       /* |z|^(s-1) */
    Expr* phase = mk_fn1("Exp", mk_fn2("Times", mk_sym(SYM_I),
                       mk_fn2("Times", theta, expr_copy(pm1))));
    return eval_take(mk_fn2("Times", mag, phase));
}

/* Res[ z^(s-1) R(z), z_k ] for a pole z_k of ANY order, off the positive real
 * axis.  The keyhole formula sums the residues of the FULL integrand z^(s-1)R(z);
 * for a simple pole this is z_k^(s-1) Res(R,z_k), but for order >= 2 the two
 * differ (z^(s-1) contributes derivative terms) -- summing z_k^(s-1) Res(R,z_k)
 * there is WRONG (a pure double pole has Res(R)=0, silently zeroing the answer).
 *
 * Shift w = z - z_k:  z^(s-1) = z_k^(s-1) (1 + w/z_k)^(s-1).  The branch value
 * z_k^(s-1) (keyhole arg in (0,2Pi)) is mellin_branch; (1 + w/z_k)^(s-1) is
 * analytic at w=0 (regular binomial series, value 1 there -- NOT a Puiseux
 * expansion in w), so the contribution is
 *      z_k^(s-1) * Res_{w=0}[ (1 + w/z_k)^(s-1) R(w + z_k) ],
 * computed by the ordinary residue engine, correct for any pole order (the
 * simple-pole case falls out as m=1).  pm1 = s-1 = p.  Borrows R, v, z, pm1. */
static Expr* mellin_pole_contribution(Expr* R, Expr* v, Expr* z, Expr* pm1) {
    Expr* B = mellin_branch(z, pm1);                          /* z_k^(s-1), keyhole */
    if (!B) return NULL;
    /* Rshift = R /. v -> v + z  (moves the pole to w = 0). */
    Expr* Rshift = eval_take(mk_fn2("ReplaceAll", expr_copy(R),
                       mk_fn2("Rule", expr_copy(v),
                              mk_fn2("Plus", expr_copy(v), expr_copy(z)))));
    /* analytic = (1 + v/z)^pm1, regular at v = 0. */
    Expr* analytic = mk_fn2("Power",
        mk_fn2("Plus", mk_int(1),
            mk_fn2("Times", expr_copy(v), mk_fn2("Power", expr_copy(z), mk_int(-1)))),
        expr_copy(pm1));
    Expr* prod = eval_take(mk_fn2("Times", analytic, Rshift));
    Expr* zero = mk_int(0);
    Expr* r0 = prod ? residue_compute(prod, v, zero) : NULL;  /* any-order residue */
    if (prod) expr_free(prod);
    expr_free(zero);
    if (!r0) { expr_free(B); return NULL; }
    return eval_take(mk_fn2("Times", B, r0));
}

static Expr* mellin_core(Expr* F, Expr* v) {
    Expr* p; Expr* R;
    if (!mellin_split(F, v, &p, &R)) return NULL;

    /* s = p + 1.  Reject a CONCRETE integer s (Sin[Pi s] = 0: the keyhole
     * degenerates, and an integer power is a job for the even/rational half-line
     * families).  Use res_reim_direct -- NOT res_reim -- so the test reads the
     * literal s, never the parameter instantiation: a symbolic exponent (s = 1+a)
     * must survive even when the coupled FindInstance point lands on an integer
     * (a -> 0 gives s = 1), because the generic Csc[Pi s] closed form is correct
     * for all non-integer a and that is the right generic-parameter answer. */
    Expr* s = eval_take(mk_fn2("Plus", expr_copy(p), mk_int(1)));
    if (!s) { expr_free(p); expr_free(R); return NULL; }
    { double sre, sim;
      if (res_reim_direct(s, &sre, &sim) && fabs(sim) < RES_TOL &&
          fabs(sre - floor(sre + 0.5)) < RES_TOL) {
          expr_free(p); expr_free(R); expr_free(s); return NULL;
      } }

    /* Poles of R: roots of its denominator, excluding v = 0.  Convergence needs
     * 0 < Re(s) < deg(den R) - deg(num R): integrable at 0 (Re s > 0) and decay
     * at Infinity (v^(s-1) v^(dNum-dDen) integrable). */
    Expr* P; Expr* Q;
    if (!res_num_den(R, &P, &Q)) { expr_free(p); expr_free(R); expr_free(s); return NULL; }
    int dNum = res_degree(P, v), dDen = res_degree(Q, v);
    expr_free(P);
    /* Convergence over the whole assumed region: 0 < Re(s) < deg(den)-deg(num),
     * checked against the guaranteed interval (a one-sided assumption like a > 0
     * does not bound s above and must be refused).  s must also be real.
     *
     * param_interval only reads a BARE parameter symbol or a numeric constant.
     * s = p + 1, and exactly one of s, p is bare in the cases that matter:
     *   - keyhole x^a R: p = a (bare), s = 1 + a (a Plus) -> read p, add 1;
     *   - rectangular Exp[a x] R(Exp[x]): p = a - 1 (a Plus), but s evaluates to
     *     the bare symbol a -> read s directly.
     * So take the s-interval from s when s is usable, else fall back to p + 1.
     * (Both unbounded -- an exotic exponent like a/2 -- declines, which is safe.) */
    { double slo, shi, sre, sim;
      param_interval(s, &slo, &shi);
      if (slo <= -HUGE_VAL && shi >= HUGE_VAL) {    /* s not a bare bounded symbol */
          double plo, phi;
          param_interval(p, &plo, &phi);
          slo = plo + 1.0; shi = phi + 1.0;
      }
      if (!res_reim(s, &sre, &sim) || fabs(sim) > RES_TOL ||
          slo < -RES_TOL || shi > (double)(dDen - dNum) + RES_TOL) {
          expr_free(Q); expr_free(p); expr_free(R); expr_free(s); return NULL;
      } }
    ExprVec roots;
    if (!solve_roots(Q, v, &roots)) { expr_free(Q); expr_free(p); expr_free(R); expr_free(s); return NULL; }
    /* dQ = Q'(v), for the simple-pole test (Q'(z_k) != 0  <=>  z_k is a simple
     * pole).  Consumes Q. */
    Expr* dQ = eval_take(mk_fn2("D", Q, expr_copy(v)));

    /* Sigma = Sum_k Res[ z^(s-1) R(z), z_k ] over poles z_k off the positive real
     * axis (a pole on (0,Inf) would sit on the contour -> not handled).  A simple
     * pole takes the fast closed form z_k^(s-1) Res(R, z_k); an order >= 2 pole
     * (where that form is WRONG) takes the general full-integrand residue, which
     * is heavier (a Series of the shifted fractional-power integrand) so it is
     * reserved for exactly the poles that need it. */
    Expr* Sigma = mk_int(0);
    bool bad = false;
    bool axis_pv_used = false;   /* an on-axis Cauchy PV half-residue was taken */
    for (size_t i = 0; i < roots.n && !bad; i++) {
        Expr* z = roots.v[i];
        double zre, zim;
        if (!res_reim(z, &zre, &zim)) { bad = true; break; }        /* symbolic pole */
        /* A pole on the positive axis (0, Inf) sits on the branch cut.  Without
         * PrincipalValue the integral diverges -> decline; under PrincipalValue
         * the indented contour gives its Cauchy PV. */
        bool on_axis = (zim > -RES_TOL && zim < RES_TOL && zre > RES_TOL);
        if (on_axis && !g_pv) { bad = true; break; }
        /* Simple iff Q'(z) != 0 (numeric z, dQ a polynomial -> numeric value). */
        Expr* dQz = dQ ? eval_take(mk_fn2("ReplaceAll", expr_copy(dQ),
                            mk_fn2("Rule", expr_copy(v), expr_copy(z)))) : NULL;
        double dre, dim;
        bool simple = dQz && res_reim(dQz, &dre, &dim) &&
                      (fabs(dre) > RES_TOL || fabs(dim) > RES_TOL);
        if (dQz) expr_free(dQz);
        if (on_axis && !simple) { bad = true; break; }   /* higher-order axis pole: divergent PV */
        Expr* contrib;
        if (on_axis) {
            axis_pv_used = true;
            /* Cauchy PV half-residue: the contour indents around z0 above and
             * below the cut, so the pole contributes the AVERAGE of its two
             * keyhole-branch values  z0^p (arg 0)  and  z0^p e^(2 pi i p)
             * (arg 2 pi):  (1/2) Res(R,z0) z0^p (1 + e^(2 pi i p)). */
            Expr* rr = residue_compute(R, v, z);
            if (!rr) { bad = true; break; }
            Expr* e2 = mk_fn1("Exp", mk_fn2("Times", mk_int(2),
                           mk_fn2("Times", mk_sym(SYM_Pi),
                               mk_fn2("Times", mk_sym(SYM_I), expr_copy(p)))));
            Expr* avg = eval_take(mk_fn2("Times",
                            mk_fn2("Power", mk_int(2), mk_int(-1)),
                            mk_fn2("Times", mk_fn2("Power", expr_copy(z), expr_copy(p)),
                                   mk_fn2("Plus", mk_int(1), e2))));
            contrib = eval_take(mk_fn2("Times", avg, rr));
        } else if (simple) {
            Expr* br = mellin_branch(z, p);
            Expr* rr = residue_compute(R, v, z);
            if (!br || !rr) { if (br) expr_free(br); if (rr) expr_free(rr); bad = true; break; }
            contrib = eval_take(mk_fn2("Times", br, rr));
        } else {
            contrib = mellin_pole_contribution(R, v, z, p);
        }
        if (!contrib) { bad = true; break; }
        Sigma = eval_take(mk_fn2("Plus", Sigma, contrib));
        if (!Sigma) { bad = true; break; }
    }
    ev_free(&roots);
    if (dQ) expr_free(dQ);
    if (bad || !Sigma) { if (Sigma) expr_free(Sigma); expr_free(p); expr_free(R); expr_free(s); return NULL; }
    expr_free(R);

    /* value = -Pi Sigma Exp[-I Pi s] / Sin[Pi s]. */
    Expr* raw = mk_fn2("Times",
        mk_fn2("Times", mk_int(-1), mk_sym(SYM_Pi)),
        mk_fn2("Times",
            mk_fn2("Times", Sigma, mk_fn1("Exp",
                mk_fn2("Times", mk_int(-1), mk_fn2("Times", mk_sym(SYM_I),
                    mk_fn2("Times", mk_sym(SYM_Pi), expr_copy(s)))))),
            mk_fn2("Power", mk_fn1("Sin", mk_fn2("Times", mk_sym(SYM_Pi), expr_copy(s))), mk_int(-1))));
    expr_free(s); expr_free(p);

    /* Close: symbolic exponent -> Simplify (lands on Csc[Pi s]); numeric s makes
     * the whole thing an algebraic multiple of Pi -> factor Pi and RootReduce. */
    Expr* value;
    if (g_inst) {
        value = ev1("Simplify", raw);
    } else {
        Expr* alg = ev1("RootReduce",
                        mk_fn2("Times", raw, mk_fn2("Power", mk_sym(SYM_Pi), mk_int(-1))));
        value = alg ? ev1("Simplify", mk_fn2("Times", mk_sym(SYM_Pi), alg)) : NULL;
    }
    if (!value) return NULL;

    /* A Cauchy PV of a real-exponent, real-coefficient integrand is REAL, but the
     * on-axis half-residue's (1 + e^(2 pi i p)) average can leave an uncancelled
     * imaginary part that Simplify does not discharge for a scaled pole z0 = b != 1
     * (e.g. x^(a-1)/(x^2-b^2) PV picks up a spurious +i (Pi/2) b^(a-2)).  The exact
     * value is the real part, so project it.  A no-op when the form is already real
     * (the b = 1 cases), and only applied when an on-axis PV was actually taken. */
    if (axis_pv_used) {
        Expr* reval = ev1("Simplify", ev1("ComplexExpand", mk_fn1("Re", expr_copy(value))));
        if (reval) { expr_free(value); value = reval; }
    }

    double vv, re, im;
    bool ok = res_is_real_scalar(value, v, &vv) || res_is_finite_scalar(value, v, &re, &im);
    if (!ok) { expr_free(value); return NULL; }
    return value;
}

/* Half-line [0, Inf) branch-power integrand v^p R(v): the keyhole/Mellin core. */
static Expr* residue_family_mellin(Expr* f, Expr* x, Expr* a, Expr* b) {
    if (!is_zero_pos_infinity(a, b)) return NULL;
    return mellin_core(f, x);
}

/* -------------------------------------------------------------------------
 * Keyhole with a logarithm -- Integrate[v^p (Log v)^m R(v), {v, 0, Infinity}],
 * R rational, m >= 1, and (this branch) p a non-negative integer.
 *
 * The keyhole contour of g(z) = (Log z)^(k+1) R(z) (branch cut on the positive
 * real axis, Log z with arg in [0, 2Pi)) gives, for each k = 0..m,
 *     -Sum_{j=0}^{k} C(k+1,j) (2 Pi i)^(k+1-j) I_j = 2 Pi i S_{k+1},
 * where I_j = Integrate[(Log x)^j R, {x,0,Inf}] and S_{k+1} = Sum over the poles
 * z_l (off the positive axis) of Res[(Log z)^(k+1) R(z), z_l].  This is lower-
 * triangular in (I_0,...,I_k): I_0 from k=0, then I_1, ..., up to the requested
 * I_m -- solved entirely from residues, no auxiliary quadrature.  An integer
 * power p >= 1 is folded in as R' = v^p R (still rational), reducing to p=0.
 *
 * Non-integer / symbolic p (where z^p itself jumps across the cut) needs the
 * (Log z)^m contour with a (1 - e^{2 Pi i p}) factor and is handled separately
 * (not yet); a pole ON the positive axis needs a principal-value indentation
 * (not yet) -- both decline here, leaving the integral unevaluated.
 * ---------------------------------------------------------------------- */

/* Split F = v^p (Log v)^m R(v), m >= 1.  *p_out (owned, defaults to 0), *m_out,
 * *R_out (owned, rational in v) on success; false (nothing owned) otherwise. */
static bool mellin_log_split(Expr* F, Expr* v, Expr** p_out, int* m_out, Expr** R_out) {
    *p_out = NULL; *R_out = NULL; *m_out = 0;
    const char* vn = v->data.symbol.name;
    Expr** fac; size_t nf; Expr* one[1];
    if (head_name_is(F, "Times")) { fac = F->data.function.args; nf = F->data.function.arg_count; }
    else { one[0] = F; fac = one; nf = 1; }

    Expr* p = NULL; int m = 0;
    ExprVec rest; ev_init(&rest);
    for (size_t i = 0; i < nf; i++) {
        Expr* fe = fac[i];
        /* bare Log[v] */
        if (head_name_is(fe, "Log") && fe->data.function.arg_count == 1 &&
            fe->data.function.args[0]->type == EXPR_SYMBOL &&
            fe->data.function.args[0]->data.symbol.name == vn) { m += 1; continue; }
        if (head_name_is(fe, "Power") && fe->data.function.arg_count == 2) {
            Expr* base = fe->data.function.args[0];
            Expr* e    = fe->data.function.args[1];
            /* (Log[v])^k, k a positive integer */
            if (head_name_is(base, "Log") && base->data.function.arg_count == 1 &&
                base->data.function.args[0]->type == EXPR_SYMBOL &&
                base->data.function.args[0]->data.symbol.name == vn &&
                e->type == EXPR_INTEGER && e->data.integer > 0) {
                m += (int)e->data.integer; continue;
            }
            /* v^e, e v-free: the single branch/power factor */
            if (base->type == EXPR_SYMBOL && base->data.symbol.name == vn &&
                !contains_symbol(e, v)) {
                if (p) { expr_free(p); ev_free(&rest); return false; }  /* two powers */
                p = expr_copy(e); continue;
            }
        }
        ev_push(&rest, expr_copy(fe));
    }
    if (m == 0) { if (p) expr_free(p); ev_free(&rest); return false; }  /* no log: not us */
    if (!p) p = mk_int(0);
    /* A SYMBOLIC exponent (x^(a-1), a a free parameter) is not this family's job:
     * the fold v^p R becomes non-rational in p and the contour value blows up to
     * ComplexInfinity -- the Mellin x^(c-1) Log^m / (1 +/- x^d) handler
     * (integrate_mellin_logpow_try) owns that and is correct for symbolic c.  A
     * CONCRETE non-integer p (e.g. Sqrt[x], p = 1/2) is fine: the keyhole-log's
     * mellin_branch path handles the fractional power, so only reject a p that
     * carries a free parameter, not every non-integer. */
    if (res_has_param(p, v)) { expr_free(p); ev_free(&rest); return false; }

    Expr* R;
    if (rest.n == 0) R = mk_int(1);
    else if (rest.n == 1) { R = rest.v[0]; rest.v[0] = NULL; }
    else {
        Expr** ra = malloc(rest.n * sizeof(*ra));
        for (size_t i = 0; i < rest.n; i++) { ra[i] = rest.v[i]; rest.v[i] = NULL; }
        R = eval_take(expr_new_function(mk_sym("Times"), ra, rest.n));
        free(ra);
    }
    ev_free(&rest);
    if (!R) { expr_free(p); return false; }

    Expr* P; Expr* Q;
    if (!res_num_den(R, &P, &Q) || !res_polyq(P, v) || !res_polyq(Q, v)) {
        if (P) expr_free(P);
        if (Q) expr_free(Q);
        expr_free(p); expr_free(R); return false;
    }
    expr_free(P); expr_free(Q);
    *p_out = p; *m_out = m; *R_out = R;
    return true;
}

/* The keyhole logarithm of a pole z (arg lifted into (0, 2Pi]):
 * klog(z) = Log[Abs[z]] + I*theta.  Owned; borrows z. */
static Expr* klog_of(Expr* z) {
    double re, im;
    Expr* theta = ev1("Arg", expr_copy(z));
    if (!theta) return NULL;
    if (res_reim(z, &re, &im) && atan2(im, re) <= RES_TOL)
        theta = eval_take(mk_fn2("Plus", theta,
                     mk_fn2("Times", mk_int(2), mk_sym(SYM_Pi))));
    return mk_fn2("Plus", mk_fn1("Log", mk_fn1("Abs", expr_copy(z))),
                          mk_fn2("Times", mk_sym(SYM_I), theta));
}

/* Res[(klog z)^pw R(z), z] for a HIGHER-ORDER pole z (order >= 2).  Shift
 * w = z - z_k: klog z = klog(z_k) + Log(1 + w/z_k) (analytic at w=0, z_k off the
 * cut), so the residue is the w^-1 coefficient of
 * (klog(z_k) + Log(1+w/z_k))^pw * R(w+z_k).  The heavier Series inversion of the
 * shifted rational is reserved for poles that genuinely need it -- a SIMPLE pole
 * uses the direct klog(z_k)^pw * Res(R,z_k) in the caller instead, which is
 * robust for algebraic (nested-radical) pole locations.  Borrows R, v, z. */
static Expr* klog_pole_contribution(Expr* R, Expr* v, Expr* z, int pw) {
    Expr* klogzk = klog_of(z);
    if (!klogzk) return NULL;
    Expr* logfac = mk_fn2("Power",
        mk_fn2("Plus", klogzk,
            mk_fn1("Log", mk_fn2("Plus", mk_int(1),
                mk_fn2("Times", expr_copy(v),
                       mk_fn2("Power", expr_copy(z), mk_int(-1)))))),
        mk_int(pw));
    Expr* Rshift = eval_take(mk_fn2("ReplaceAll", expr_copy(R),
                       mk_fn2("Rule", expr_copy(v),
                              mk_fn2("Plus", expr_copy(v), expr_copy(z)))));
    if (!Rshift) { expr_free(logfac); return NULL; }
    Expr* prod = eval_take(mk_fn2("Times", logfac, Rshift));
    Expr* zero = mk_int(0);
    Expr* r = prod ? residue_compute(prod, v, zero) : NULL;
    if (prod) expr_free(prod);
    expr_free(zero);
    return r;
}

/* Keyhole-log for a rational R and log power m (p already folded in). Triangular
 * solve for I_0..I_m; returns the owned I_m (real), or NULL to decline. */
static Expr* a0_keyhole_log(Expr* R, Expr* v, int m) {
    Expr* P; Expr* Q;
    if (!res_num_den(R, &P, &Q)) return NULL;
    int dNum = res_degree(P, v), dDen = res_degree(Q, v);
    expr_free(P);
    if (dDen - dNum < 2) { expr_free(Q); return NULL; }        /* need decay at Inf */
    ExprVec roots;
    if (!solve_roots(Q, v, &roots)) { expr_free(Q); return NULL; }
    Expr* dQ = eval_take(mk_fn2("D", Q, expr_copy(v)));        /* consumes Q */

    Expr** S = calloc((size_t)m + 2, sizeof(Expr*));           /* S[1..m+1] */
    for (int k = 1; k <= m + 1; k++) S[k] = mk_int(0);
    bool bad = false;
    for (size_t i = 0; i < roots.n && !bad; i++) {
        Expr* z = roots.v[i]; double zre, zim;
        if (!res_reim(z, &zre, &zim)) { bad = true; break; }   /* symbolic pole: decline */
        /* Simple iff Q'(z) != 0; a simple pole takes the robust direct form
         * klog(z)^k * Res(R,z), an order >= 2 pole the shifted Series form. */
        Expr* dQz = dQ ? eval_take(mk_fn2("ReplaceAll", expr_copy(dQ),
                            mk_fn2("Rule", expr_copy(v), expr_copy(z)))) : NULL;
        double dre, dim;
        bool simple = dQz && res_reim(dQz, &dre, &dim) &&
                      (fabs(dre) > RES_TOL || fabs(dim) > RES_TOL);
        if (dQz) expr_free(dQz);
        /* A pole on the branch cut (0, Inf).  Its keyhole contribution is the
         * Cauchy principal value: the average of the two branch residues (the
         * indentation half-residues just above the cut, klog = Log z, and just
         * below it, klog = Log z + 2 Pi i).  Admitted when the caller asked for
         * PrincipalValue, or when it is REMOVABLE -- a simple pole at z = 1,
         * where the Log factor's zero (Log 1 = 0) cancels it and the ordinary
         * integral coincides with its principal value.  A higher-order axis pole
         * makes the principal value diverge: decline. */
        bool on_axis = (zim > -RES_TOL && zim < RES_TOL && zre > RES_TOL);
        bool removable_axis = on_axis && simple && fabs(zre - 1.0) < RES_TOL;
        if (on_axis && !(g_pv || removable_axis)) { bad = true; break; }
        if (on_axis && !simple) { bad = true; break; }
        Expr* klogz = NULL, *klogz2 = NULL, *resR = NULL;
        if (simple) {
            klogz = on_axis ? mk_fn1("Log", expr_copy(z)) : klog_of(z);  /* arg-0 branch on the cut */
            resR  = klogz ? residue_compute(R, v, z) : NULL;
            if (!klogz || !resR) { if (klogz) expr_free(klogz); if (resR) expr_free(resR); bad = true; break; }
            if (on_axis)
                klogz2 = eval_take(mk_fn2("Plus", expr_copy(klogz),
                             mk_fn2("Times", mk_int(2),
                                 mk_fn2("Times", mk_sym(SYM_Pi), mk_sym(SYM_I)))));
        }
        for (int k = 1; k <= m + 1 && !bad; k++) {
            Expr* c;
            if (on_axis) {
                /* 1/2 Res(R,z) [ (Log z)^k + (Log z + 2 Pi i)^k ] */
                Expr* br = mk_fn2("Plus",
                    mk_fn2("Power", expr_copy(klogz), mk_int(k)),
                    mk_fn2("Power", expr_copy(klogz2), mk_int(k)));
                c = eval_take(mk_fn2("Times",
                        mk_fn2("Times", mk_fn2("Power", mk_int(2), mk_int(-1)),
                               expr_copy(resR)), br));
            } else if (simple)
                c = eval_take(mk_fn2("Times",
                        mk_fn2("Power", expr_copy(klogz), mk_int(k)), expr_copy(resR)));
            else
                c = klog_pole_contribution(R, v, z, k);
            if (!c) { bad = true; break; }
            S[k] = eval_take(mk_fn2("Plus", S[k], c));
            if (!S[k]) { bad = true; break; }
        }
        if (klogz) expr_free(klogz);
        if (klogz2) expr_free(klogz2);
        if (resR) expr_free(resR);
    }
    ev_free(&roots);
    if (dQ) expr_free(dQ);
    if (bad) { for (int k = 1; k <= m + 1; k++) if (S[k]) expr_free(S[k]); free(S); return NULL; }

    Expr* twopii = eval_take(mk_fn2("Times", mk_int(2),
                        mk_fn2("Times", mk_sym(SYM_Pi), mk_sym(SYM_I))));
    Expr** I = calloc((size_t)m + 1, sizeof(Expr*));
    bool fail = false;
    for (int k = 0; k <= m && !fail; k++) {
        /* num = -2pi i S_{k+1} - Sum_{j<k} C(k+1,j) (2pi i)^(k+1-j) I_j */
        Expr* num = eval_take(mk_fn2("Times", mk_int(-1),
                        mk_fn2("Times", expr_copy(twopii), expr_copy(S[k + 1]))));
        for (int j = 0; j < k && num; j++) {
            Expr* term = eval_take(mk_fn2("Times",
                mk_fn2("Binomial", mk_int(k + 1), mk_int(j)),
                mk_fn2("Times",
                    mk_fn2("Power", expr_copy(twopii), mk_int(k + 1 - j)),
                    expr_copy(I[j]))));
            num = eval_take(mk_fn2("Plus", num,
                       mk_fn2("Times", mk_int(-1), term)));
        }
        Expr* den = eval_take(mk_fn2("Times", mk_int(k + 1), expr_copy(twopii)));
        Expr* quo = (num && den) ? eval_take(mk_fn2("Times", num,
                        mk_fn2("Power", den, mk_int(-1)))) : NULL;
        if (num && !quo) expr_free(num);
        if (den && !quo && !num) expr_free(den);
        I[k] = quo;                                 /* kept complex; closed below */
        if (!I[k]) fail = true;
    }
    Expr* ans = (!fail && I[m]) ? expr_copy(I[m]) : NULL;
    for (int k = 0; k <= m; k++) if (I[k]) expr_free(I[k]);
    for (int k = 1; k <= m + 1; k++) if (S[k]) expr_free(S[k]);
    free(I); free(S); expr_free(twopii);
    if (!ans) return NULL;

    /* Close: each I_k is real but the triangular solve carries it as an exact
     * complex expression (the keyhole klog(z_k) = Log|z_k| + i*arg).
     * ComplexExpand collapses those arg terms -- now that Arg reduces on the
     * roots of unity the poles live at -- and the imaginary parts cancel; a
     * premature per-step Re[] or RootReduce instead buried the poles in Root
     * objects whose Arg never simplified, forcing a decline.  Under a SYMBOLIC
     * parameter (g_inst): skip ComplexExpand entirely.  ComplexExpand on a
     * symbolic pole (Sqrt[a^2], Arg[-Sqrt[a^2]], the cube-root Arg[(-1)^(1/3) a],
     * ...) either balloons into a many-hundred-leaf flat sum that sends Simplify
     * into exponential matcher backtracking (the case-35 hang, Log[x]/(x^2-a^2)
     * PV, and the Log^n/(a^2+x^2) family) or stalls on the cube-root Arg terms
     * (the rational PV cases 31/32).  The plain Simplify under g_assume closes
     * the even cases to the clean real value and leaves the odd cube-root cases
     * in a correct but unreduced Arg form -- mirrors the sibling
     * keyhole_log_general_a. */
    Expr* val = g_inst ? ev1("Simplify", ans)
                       : ev1("Simplify", ev1("ComplexExpand", ans));
    if (!val) return NULL;
    double vv, re, im;
    if (!(res_is_real_scalar(val, v, &vv) || res_is_finite_scalar(val, v, &re, &im))) {
        expr_free(val); return NULL;
    }
    return val;
}

/* Cauchy principal value of a rational integrand on [0, Inf) with a simple pole
 * on the positive real axis.  The ordinary even-fold rational family declares
 * such a pole divergent (it is, as an ordinary integral); under PrincipalValue
 * the m = 0 keyhole handles it directly -- the on-axis pole contributes the
 * indented half-residue (the average of the two branch values Log z and
 * Log z + 2 pi i), the off-axis poles their full keyhole contribution, and
 * I_0 = -Sum closes it.  a0_keyhole_log(R, x, 0) does exactly this; delegating
 * reuses its pole analysis (it declines a higher-order axis pole or a pole at 0).
 * Runs before the even-fold so the even members (x^2/(x^4-a^4), ...) reach the
 * keyhole instead of the rational family's divergence preemption.  Gated on g_pv
 * so a non-PV rational is untouched. */
static Expr* residue_family_rational_halfline_pv(Expr* f, Expr* x, Expr* a, Expr* b) {
    if (!g_pv || !is_zero_pos_infinity(a, b) || !f) return NULL;
    Expr* P; Expr* Q;
    if (!res_num_den(f, &P, &Q)) return NULL;
    bool rat = res_polyq(P, x) && res_polyq(Q, x) && res_degree(Q, x) >= 1;
    expr_free(P); expr_free(Q);
    if (!rat) return NULL;
    return a0_keyhole_log(f, x, 0);
}

/* Res[ z^a (Log z)^k R(z), z ] for a HIGHER-ORDER pole z (order >= 2), with the
 * keyhole branch (arg in (0, 2Pi]).  Shift w = z - z_k: z^a = z_k^a (1+w/z_k)^a
 * and Log z = klog(z_k) + Log(1+w/z_k), both analytic at w=0 (z_k off the cut),
 * so the residue is z_k^a * Res_{w=0}[ (1+w/z_k)^a (klog(z_k)+Log(1+w/z_k))^k
 * R(w+z_k) ].  (A SIMPLE pole uses the direct z_k^a klog(z_k)^k Res(R,z_k) in
 * the caller, robust for algebraic pole locations.)  Borrows R, v, z, a. */
static Expr* klog_branch_pole_contribution(Expr* R, Expr* v, Expr* z, Expr* a, int k) {
    Expr* za  = mellin_branch(z, a);                    /* z_k^a, keyhole */
    Expr* klz = klog_of(z);
    if (!za || !klz) { if (za) expr_free(za); if (klz) expr_free(klz); return NULL; }
    Expr* oneplus = mk_fn2("Plus", mk_int(1),
        mk_fn2("Times", expr_copy(v), mk_fn2("Power", expr_copy(z), mk_int(-1))));
    Expr* apow = mk_fn2("Power", expr_copy(oneplus), expr_copy(a));   /* (1+w/z)^a */
    Expr* lfac = mk_fn2("Power",
        mk_fn2("Plus", klz, mk_fn1("Log", oneplus)), mk_int(k));      /* (klz+Log(1+w/z))^k */
    Expr* Rshift = eval_take(mk_fn2("ReplaceAll", expr_copy(R),
                       mk_fn2("Rule", expr_copy(v),
                              mk_fn2("Plus", expr_copy(v), expr_copy(z)))));
    if (!Rshift) { expr_free(za); expr_free(apow); expr_free(lfac); return NULL; }
    Expr* prod = eval_take(mk_fn2("Times", mk_fn2("Times", apow, lfac), Rshift));
    Expr* zero = mk_int(0);
    Expr* r0 = prod ? residue_compute(prod, v, zero) : NULL;
    if (prod) expr_free(prod);
    expr_free(zero);
    if (!r0) { expr_free(za); return NULL; }
    return eval_take(mk_fn2("Times", za, r0));
}

/* Keyhole-log for a NON-integer branch power a: Integrate[v^a (Log v)^m R(v),
 * {v, 0, Infinity}], R rational, m >= 1.  The keyhole of z^a (Log z)^m R (branch
 * arg in [0, 2Pi)) gives, for each k, the lower-triangular system
 *   (1 - e^(2 Pi i a)) I_k = 2 Pi i T_k + e^(2 Pi i a) Sum_{j<k} C(k,j)
 *                            (2 Pi i)^(k-j) I_j,
 * with T_k = Sum_l Res[z^a (Log z)^k R, z_l] (keyhole branch) and I_j =
 * Integrate[v^a (Log v)^j R].  Solved upward from I_0 = 2 Pi i T_0 /
 * (1 - e^(2 Pi i a)) -- the m=0 case coincides with mellin_core.  (1 - e^(2 Pi i a))
 * is nonzero precisely because a is NOT an integer; the integer case takes the
 * (Log z)^(k+1) contour in a0_keyhole_log instead.  Returns owned I_m, or NULL. */
static Expr* keyhole_log_general_a(Expr* R, Expr* v, Expr* a, int m) {
    Expr* P; Expr* Q;
    if (!res_num_den(R, &P, &Q)) return NULL;
    int dNum = res_degree(P, v), dDen = res_degree(Q, v);
    expr_free(P);
    /* Convergence 0 < Re(s) < dDen - dNum, s = a + 1 (the log is subpolynomial). */
    { Expr* s = eval_take(mk_fn2("Plus", expr_copy(a), mk_int(1)));
      double slo, shi, sre, sim;
      param_interval(s, &slo, &shi);
      if (slo <= -HUGE_VAL && shi >= HUGE_VAL) {
          double alo, ahi; param_interval(a, &alo, &ahi);
          slo = alo + 1.0; shi = ahi + 1.0;
      }
      bool okconv = res_reim(s, &sre, &sim) && fabs(sim) < RES_TOL &&
                    slo > -RES_TOL && shi < (double)(dDen - dNum) + RES_TOL;
      expr_free(s);
      if (!okconv) { expr_free(Q); return NULL; } }

    ExprVec roots;
    if (!solve_roots(Q, v, &roots)) { expr_free(Q); return NULL; }
    Expr* dQ = eval_take(mk_fn2("D", Q, expr_copy(v)));           /* consumes Q */

    Expr** T = calloc((size_t)m + 1, sizeof(Expr*));             /* T[0..m] */
    for (int k = 0; k <= m; k++) T[k] = mk_int(0);
    bool bad = false;
    for (size_t i = 0; i < roots.n && !bad; i++) {
        Expr* z = roots.v[i]; double zre, zim;
        if (!res_reim(z, &zre, &zim)) { bad = true; break; }      /* symbolic pole */
        if (zim > -RES_TOL && zim < RES_TOL && zre > RES_TOL) { bad = true; break; } /* on (0,Inf): PV */
        Expr* dQz = dQ ? eval_take(mk_fn2("ReplaceAll", expr_copy(dQ),
                            mk_fn2("Rule", expr_copy(v), expr_copy(z)))) : NULL;
        double dre, dim;
        bool simple = dQz && res_reim(dQz, &dre, &dim) &&
                      (fabs(dre) > RES_TOL || fabs(dim) > RES_TOL);
        if (dQz) expr_free(dQz);
        Expr* za = NULL, *klz = NULL, *resR = NULL;
        if (simple) {
            za   = mellin_branch(z, a);
            klz  = klog_of(z);
            resR = (za && klz) ? residue_compute(R, v, z) : NULL;
            if (!za || !klz || !resR) {
                if (za) expr_free(za);
                if (klz) expr_free(klz);
                if (resR) expr_free(resR);
                bad = true; break;
            }
        }
        for (int k = 0; k <= m && !bad; k++) {
            Expr* c;
            if (simple)
                c = eval_take(mk_fn2("Times",
                        mk_fn2("Times", expr_copy(za), expr_copy(resR)),
                        mk_fn2("Power", expr_copy(klz), mk_int(k))));
            else
                c = klog_branch_pole_contribution(R, v, z, a, k);
            if (!c) { bad = true; break; }
            T[k] = eval_take(mk_fn2("Plus", T[k], c));
            if (!T[k]) { bad = true; break; }
        }
        if (za) expr_free(za);
        if (klz) expr_free(klz);
        if (resR) expr_free(resR);
    }
    ev_free(&roots);
    if (dQ) expr_free(dQ);
    if (bad) { for (int k = 0; k <= m; k++) if (T[k]) expr_free(T[k]); free(T); return NULL; }

    Expr* twopii = eval_take(mk_fn2("Times", mk_int(2),
                        mk_fn2("Times", mk_sym(SYM_Pi), mk_sym(SYM_I))));
    Expr* efac = ev1("Exp", mk_fn2("Times", expr_copy(twopii), expr_copy(a)));  /* e^(2 Pi i a) */
    Expr* denom = efac ? eval_take(mk_fn2("Plus", mk_int(1),
                             mk_fn2("Times", mk_int(-1), expr_copy(efac)))) : NULL; /* 1 - e^(2 Pi i a) */
    Expr** I = calloc((size_t)m + 1, sizeof(Expr*));
    bool fail = (!efac || !denom);
    for (int k = 0; k <= m && !fail; k++) {
        /* num = 2 Pi i T_k + e^(2 Pi i a) Sum_{j<k} C(k,j) (2 Pi i)^(k-j) I_j */
        Expr* num = eval_take(mk_fn2("Times", expr_copy(twopii), expr_copy(T[k])));
        for (int j = 0; j < k && num; j++) {
            Expr* term = eval_take(mk_fn2("Times",
                mk_fn2("Binomial", mk_int(k), mk_int(j)),
                mk_fn2("Times",
                    mk_fn2("Power", expr_copy(twopii), mk_int(k - j)),
                    expr_copy(I[j]))));
            num = eval_take(mk_fn2("Plus", num,
                       mk_fn2("Times", expr_copy(efac), term)));
        }
        Expr* quo = num ? eval_take(mk_fn2("Times", num,
                        mk_fn2("Power", expr_copy(denom), mk_int(-1)))) : NULL;
        I[k] = quo;                                 /* kept complex; closed below */
        if (!I[k]) fail = true;
    }
    Expr* ans = (!fail && I[m]) ? expr_copy(I[m]) : NULL;
    for (int k = 0; k <= m; k++) if (I[k]) expr_free(I[k]);
    for (int k = 0; k <= m; k++) if (T[k]) expr_free(T[k]);
    free(I); free(T); expr_free(twopii);
    if (efac) expr_free(efac);
    if (denom) expr_free(denom);
    if (!ans) return NULL;

    /* Close: the I_m is real; ComplexExpand collapses the keyhole z_k^a
     * (fractional powers of the pole locations) and the imaginary parts cancel. */
    Expr* val = g_inst ? ev1("Simplify", ans)
                       : ev1("Simplify", ev1("ComplexExpand", ans));
    if (!val) return NULL;
    double vv, re, im;
    if (!(res_is_real_scalar(val, v, &vv) || res_is_finite_scalar(val, v, &re, &im))) {
        expr_free(val); return NULL;
    }
    return val;
}

/* Half-line [0, Inf) log-weighted integrand v^p (Log v)^m R(v). */
static Expr* residue_family_mellin_log(Expr* f, Expr* x, Expr* a, Expr* b) {
    if (!is_zero_pos_infinity(a, b)) return NULL;
    Expr* p; int m; Expr* R;
    if (!mellin_log_split(f, x, &p, &m, &R)) return NULL;
    /* Integer p >= 0: fold in as R' = x^p R, then the a=0 (Log z)^(k+1) contour
     * (e^(2 Pi i p) = 1 makes the general-a denominator vanish).  Non-integer /
     * symbolic p: the general-a keyhole with the (1 - e^(2 Pi i a)) factor. */
    if (p->type == EXPR_INTEGER && p->data.integer >= 0) {
        int64_t pp = p->data.integer;
        expr_free(p);
        Expr* Rp = R;
        if (pp > 0) {
            Rp = eval_take(mk_fn2("Times",
                     mk_fn2("Power", expr_copy(x), mk_int(pp)), R));   /* consumes R */
            if (!Rp) return NULL;
        }
        Expr* val = a0_keyhole_log(Rp, x, m);
        expr_free(Rp);
        return val;
    }
    /* A negative integer power is a pole at 0, not a branch: decline. */
    if (p->type == EXPR_INTEGER) { expr_free(p); expr_free(R); return NULL; }
    Expr* val = keyhole_log_general_a(R, x, p, m);
    expr_free(p); expr_free(R);
    return val;
}

/* Whole-line quasi-periodic integrand on (-Inf, Inf), reduced to the keyhole /
 * Mellin core by the exact substitution w = Exp[x]:
 *   Int_{-Inf}^{Inf} f(x) dx = Int_0^Inf f(Log w) / w dw.
 * Two shapes close:
 *   - f(x) = Exp[c x] R(Exp[x]) (the rectangular-contour strip): f(Log w)/w =
 *     w^(c-1) R(w) is exactly the branch-power Mellin integrand -> mellin_core.
 *   - f(x) = x^k / Sinh x and relatives (x^k/Cosh x, Exp[a x]/Cosh x, ...): the
 *     hyperbolic factors become rational in w under TrigToExp, while a polynomial
 *     x^k factor becomes (Log w)^k, so f(Log w)/w is the keyhole-LOG integrand
 *     (Log w)^k R(w) -> residue_family_mellin_log.  Its pole at w = 1 (x = 0) is
 *     the removable branch-point pole that family already handles.  One residue
 *     engine serves the strip, the branch cut, and the log cut alike. */
/* The common coefficient c of x in every hyperbolic/exp argument of e (each of
 * the form c*x, linear and x-free).  *ok is cleared if an argument is x-dependent
 * but not of that shape, or if two arguments disagree.  Leaves *c_io NULL if no
 * such argument occurs.  Used to normalise Sinh[a x] -> Sinh[x] before the
 * w = Exp[x] reduction (which needs an integer/unit coefficient). */

/* Degree of P in x when P is a POLYNOMIAL in x; -2 when it is not; -1 for a
 * polynomial free of x (Exponent's -Infinity).  Exponent alone reads only the
 * largest power, so x^2 + x^-2 reports 2 and x + 1/x reports 1: the family
 * recognisers below must not mistake an essential singularity on the axis
 * (E^(-x^2 - 1/x^2)) for a Gaussian or an affine exponent. */
static int res_poly_degree(const Expr* P, const Expr* x) {
    Expr* q = eval_take(mk_fn2("PolynomialQ", expr_copy((Expr*)P), expr_copy((Expr*)x)));
    bool poly = q && q->type == EXPR_SYMBOL && q->data.symbol.name == SYM_True;
    if (q) expr_free(q);
    if (!poly) return -2;
    Expr* d = eval_take(mk_fn2("Exponent", expr_copy((Expr*)P), expr_copy((Expr*)x)));
    int deg = (d && d->type == EXPR_INTEGER) ? (int)d->data.integer : -1;
    if (d) expr_free(d);
    return deg;
}

static void res_collect_scale(Expr* e, Expr* x, Expr** c_io, bool* ok) {
    if (!e || e->type != EXPR_FUNCTION || !*ok) return;
    Expr* arg = NULL;
    if (e->data.function.arg_count == 1 &&
        (head_name_is(e, "Sinh") || head_name_is(e, "Cosh") || head_name_is(e, "Tanh") ||
         head_name_is(e, "Csch") || head_name_is(e, "Sech") || head_name_is(e, "Coth") ||
         head_name_is(e, "Exp")))
        arg = e->data.function.args[0];
    else if (head_name_is(e, "Power") && e->data.function.arg_count == 2 &&
             e->data.function.args[0]->type == EXPR_SYMBOL &&
             e->data.function.args[0]->data.symbol.name == SYM_E)
        arg = e->data.function.args[1];
    if (arg && contains_symbol(arg, x)) {
        bool lin = res_poly_degree(arg, x) == 1;
        Expr* c1 = lin ? eval_take(mk_fn3("Coefficient", expr_copy(arg), expr_copy(x), mk_int(1))) : NULL;
        Expr* c0 = lin ? eval_take(mk_fn3("Coefficient", expr_copy(arg), expr_copy(x), mk_int(0))) : NULL;
        bool good = c1 && !contains_symbol(c1, x) &&
                    c0 && c0->type == EXPR_INTEGER && c0->data.integer == 0;
        if (c0) expr_free(c0);
        if (!good) { if (c1) expr_free(c1); *ok = false; return; }
        if (!*c_io) *c_io = c1;
        else { if (!expr_eq(c1, *c_io)) *ok = false; expr_free(c1); }
        return;                                 /* do not descend into the argument */
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        res_collect_scale(e->data.function.args[i], x, c_io, ok);
}

static Expr* residue_family_rectangular(Expr* f, Expr* x, Expr* a, Expr* b) {
    if (!is_neg_pos_infinity(a, b)) return NULL;
    /* Only worth the substitution when Exp[x] or a hyperbolic function occurs. */
    if (!contains_head(f, "Exp") &&
        !(contains_symbol(f, x)))  /* cheap guard; real check is the split below */
        return NULL;

    /* Scale-normalise a common POSITIVE coefficient c (Sinh[a x] -> Sinh[x]) so
     * the w = Exp[x] reduction sees a unit coefficient: substitute x -> x/c
     * (Jacobian 1/c), recurse, and keep the result.  c > 0 keeps (-Inf,Inf)
     * oriented; c != 1 ensures termination (the recursion re-enters with c = 1). */
    {
        Expr* c = NULL; bool ok = true;
        res_collect_scale(f, x, &c, &ok);
        if (ok && c && !(c->type == EXPR_INTEGER && c->data.integer == 1) &&
            res_region_pos(c)) {
            Expr* fsub = eval_take(mk_fn2("ReplaceAll", expr_copy(f),
                            mk_fn2("Rule", expr_copy(x),
                                mk_fn2("Times", expr_copy(x),
                                    mk_fn2("Power", expr_copy(c), mk_int(-1))))));
            Expr* fnorm = fsub ? eval_take(mk_fn2("Times", fsub,
                                     mk_fn2("Power", expr_copy(c), mk_int(-1)))) : NULL;
            expr_free(c);
            if (fnorm) {
                Expr* r = integrate_residue_try(fnorm, x, a, b, NULL, NULL, g_pv);
                expr_free(fnorm);
                if (r) return r;
            }
        } else if (c) expr_free(c);
    }

    Expr* w = mk_sym("IntegrateResidue`$w");
    /* g(w) = (f /. x -> Log[w]) / w. */
    Expr* fl = eval_take(mk_fn2("ReplaceAll", expr_copy(f),
                                mk_fn2("Rule", expr_copy(x), mk_fn1("Log", expr_copy(w)))));
    if (!fl) { expr_free(w); return NULL; }
    Expr* g = eval_take(mk_fn2("Times", fl, mk_fn2("Power", expr_copy(w), mk_int(-1))));
    if (!g) { expr_free(w); return NULL; }

    /* A hyperbolic (or circular) function of Log w rationalises under TrigToExp:
     * Sinh[Log w] = (w - 1/w)/2, etc.  Together clears the resulting 1/w pieces. */
    /* Read on f: a hyperbolic function of Log[w] now evaluates to its rational
     * form as the substitution is made, so g may already carry none. */
    bool had_hyp = contains_head(f, "Sinh") || contains_head(f, "Cosh") ||
                   contains_head(f, "Tanh") || contains_head(f, "Csch") ||
                   contains_head(f, "Sech") || contains_head(f, "Coth");
    if (had_hyp) {
        Expr* g2 = ev1("Together", ev1("TrigToExp", expr_copy(g)));
        if (g2) { expr_free(g); g = g2; }
    }

    /* A leftover Log[w] is the keyhole-log integrand (Log w)^k R(w): route it to
     * the keyhole-log family, which owns the removable w = 1 branch-point pole.
     * This only makes sense once the hyperbolic factors have rationalised; a
     * stray Log from a non-hyperbolic f means it was not of a reducible type. */
    if (contains_head(g, "Log")) {
        Expr* value = NULL;
        if (had_hyp) {
            Expr* zero = mk_int(0), *inf = mk_sym(SYM_Infinity);
            value = residue_family_mellin_log(g, w, zero, inf);
            expr_free(zero); expr_free(inf);
        }
        expr_free(g); expr_free(w);
        return value;
    }
    Expr* value = mellin_core(g, w);
    expr_free(g); expr_free(w);
    return value;
}

/* -------------------------------------------------------------------------
 * Gaussian / shifted-rectangle contour on (-Inf, Inf).
 *
 * An ENTIRE integrand E^(quadratic in x) times a Fourier/exponential kernel.
 * Since e^(A x^2) (Re A < 0) is entire and decays off the real axis, the line of
 * integration may be shifted (a rectangle enclosing no poles, whose vertical
 * sides vanish) -- the pole-free degenerate case of the rectangular contour.
 * TrigToExp turns a Cos/Sin/Cosh/Sinh kernel into a sum of E^(linear), so the
 * integrand becomes a sum of pure Gaussians Sum_i C_i E^(A x^2 + B_i x + D_i),
 * and each integrates by completing the square:
 *
 *     Int_{-Inf}^{Inf} e^(A x^2 + B x + D) dx = Sqrt[-Pi/A] e^(D - B^2/(4 A)),
 *
 * valid for Re A < 0.  This closes e.g. Integrate[Exp[-x^2] Cos[2 a x]] =
 * Sqrt[Pi] e^(-a^2) -- an entire integrand with no residues, so it is NOT a true
 * residue computation, but it is the standard contour route for the family and
 * belongs with the other whole-line contour recognizers. */

/* Coefficient[p, x, k] as a machine extraction; owned. */
static Expr* poly_coeff(Expr* p, Expr* x, int k) {
    return eval_take(mk_fn3("Coefficient", expr_copy(p), expr_copy(x), mk_int(k)));
}

/* True iff e contains E^(... x ...) or Exp[... x ...] -- an exponential whose
 * exponent involves the integration variable (the Gaussian signature). */
static bool contains_exp_of_var(Expr* e, Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_name_is(e, "Power") && e->data.function.arg_count == 2 &&
        e->data.function.args[0]->type == EXPR_SYMBOL &&
        e->data.function.args[0]->data.symbol.name == SYM_E &&
        contains_symbol(e->data.function.args[1], x)) return true;
    if (head_name_is(e, "Exp") && e->data.function.arg_count >= 1 &&
        contains_symbol(e->data.function.args[0], x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (contains_exp_of_var(e->data.function.args[i], x)) return true;
    return false;
}

/* Match a single factor equal to Sech[beta x]^n or 1/Cosh[beta x]^n for an integer
 * n >= 1, with argument exactly beta*x (beta x-free, linear, zero constant term).
 * On success returns true, sets *beta_out (owned by caller) and *n_out = n. */
static bool match_cosh_power_factor(Expr* fe, Expr* x, Expr** beta_out, int* n_out) {
    Expr* u = NULL;        /* the hyperbolic argument beta*x */
    int n = 0;
    if (head_name_is(fe, "Sech") && fe->data.function.arg_count == 1) {
        u = fe->data.function.args[0]; n = 1;
    } else if (head_name_is(fe, "Power") && fe->data.function.arg_count == 2 &&
               fe->data.function.args[1]->type == EXPR_INTEGER) {
        long k = (long) fe->data.function.args[1]->data.integer;
        Expr* base = fe->data.function.args[0];
        if (head_name_is(base, "Sech") && base->data.function.arg_count == 1 && k >= 1) {
            u = base->data.function.args[0]; n = (int) k;
        } else if (head_name_is(base, "Cosh") && base->data.function.arg_count == 1 && k <= -1) {
            u = base->data.function.args[0]; n = (int) (-k);
        }
    }
    if (!u || n < 1) return false;
    Expr* deg = eval_take(mk_fn2("Exponent", expr_copy(u), expr_copy(x)));
    bool lin = deg && deg->type == EXPR_INTEGER && deg->data.integer == 1;
    if (deg) expr_free(deg);
    if (!lin) return false;
    Expr* c1 = poly_coeff(u, x, 1);
    Expr* c0 = poly_coeff(u, x, 0);
    bool ok = c1 && !contains_symbol(c1, x) &&
              c0 && c0->type == EXPR_INTEGER && c0->data.integer == 0;
    if (c0) expr_free(c0);
    if (ok) { *beta_out = c1; *n_out = n; return true; }
    if (c1) expr_free(c1);
    return false;
}

/* Whole-line closed form Integrate[E^(alpha x)/Cosh[beta x]^n, {x,-Inf,Inf}] for an
 * integer n >= 2, via the Gamma reflection of the Mellin-Barnes value (equivalently
 * the order-n residue of the quasi-period fold):
 *   2^(n-1)/(beta (n-1)!) * R(w) * Prod(w),   w = alpha/(2 beta),
 *   n = 2m+1 (odd):  R = Pi/Cos[Pi w],     Prod = Prod_{j=0}^{m-1} ((j+1/2)^2 - w^2)
 *   n = 2m   (even): R = Pi w / Sin[Pi w], Prod = Prod_{j=1}^{m-1} (j^2 - w^2)
 * This reduces to the n=1 form (Pi/beta) Sec[alpha Pi/(2 beta)], which the caller
 * keeps on its own dedicated path.  Even/odd in alpha and manifestly elementary, so
 * the caller's ComplexExpand+Simplify tail collapses it to Sech/Csch * polynomial.
 * alpha, beta borrowed; returns an owned expression. */
static Expr* hyperbolic_strip_term(Expr* alpha, Expr* beta, int n) {
    Expr* w = eval_take(mk_fn2("Times", expr_copy(alpha),
                  mk_fn2("Power", mk_fn2("Times", mk_int(2), expr_copy(beta)),
                         mk_int(-1))));                    /* w = alpha/(2 beta) */
    if (!w) return NULL;
    Expr* R;
    Expr* prod = mk_int(1);
    if (n % 2 == 1) {
        int m = (n - 1) / 2;
        R = mk_fn2("Times", mk_sym(SYM_Pi),
                mk_fn2("Power",
                   mk_fn1("Cos", mk_fn2("Times", mk_sym(SYM_Pi), expr_copy(w))),
                   mk_int(-1)));
        for (int j = 0; j < m; j++) {
            /* (j + 1/2)^2 - w^2 = (2j+1)^2/4 - w^2 */
            Expr* c = mk_fn2("Times", mk_int((long)(2*j+1)*(2*j+1)),
                          mk_fn2("Power", mk_int(4), mk_int(-1)));
            Expr* fac = mk_fn2("Plus", c,
                          mk_fn2("Times", mk_int(-1),
                             mk_fn2("Power", expr_copy(w), mk_int(2))));
            prod = mk_fn2("Times", prod, fac);
        }
    } else {
        int m = n / 2;
        R = mk_fn2("Times", mk_sym(SYM_Pi),
                mk_fn2("Times", expr_copy(w),
                   mk_fn2("Power",
                      mk_fn1("Sin", mk_fn2("Times", mk_sym(SYM_Pi), expr_copy(w))),
                      mk_int(-1))));
        for (int j = 1; j < m; j++) {
            Expr* fac = mk_fn2("Plus", mk_int((long)j*j),
                          mk_fn2("Times", mk_int(-1),
                             mk_fn2("Power", expr_copy(w), mk_int(2))));
            prod = mk_fn2("Times", prod, fac);
        }
    }
    expr_free(w);
    /* coef = 2^(n-1) / (beta (n-1)!) -- Power/Factorial keep it exact for large n. */
    Expr* coef = mk_fn2("Times",
        mk_fn2("Power", mk_int(2), mk_int(n - 1)),
        mk_fn2("Times", mk_fn2("Power", expr_copy(beta), mk_int(-1)),
            mk_fn2("Power", mk_fn1("Factorial", mk_int(n - 1)), mk_int(-1))));
    return eval_take(mk_fn2("Times", coef, mk_fn2("Times", R, prod)));
}

/* Periodic-strip (rectangle) contour for N(x)/Cosh[b x]^n on (-Inf, Inf).  The
 * quasi-period Cosh[b(x + i Pi/b)] = -Cosh[b x] folds the infinite ladder of
 * (order-n) poles into the single enclosed pole at x = i Pi/(2 b):
 *   Integrate[E^(alpha x)/Cosh[b x], {x,-Inf,Inf}] = (Pi/b) Sec[alpha Pi/(2 b)]
 * for |Re alpha| < Re b, and the n >= 2 generalisation in hyperbolic_strip_term for
 * |Re alpha| < n Re b.  TrigToExp turns a Cosh/Sinh/Exp numerator into a sum of such
 * exponentials, so Cosh[a x]/Cosh[b x], Sinh.../Cosh, E^(I a x)/Cosh[b x], and the
 * higher-power Cos[a x]/Cosh[b x]^2 (and relatives) are all covered.  Handles a
 * symbolic non-integer b that the w = Exp[x] rectangular reduction cannot
 * rationalise.  Cosh has no real-axis zero, so no principal value arises. */
static Expr* residue_family_hyperbolic_strip(Expr* f, Expr* x, Expr* a, Expr* b) {
    if (!is_neg_pos_infinity(a, b) || f->type != EXPR_FUNCTION) return NULL;

    /* Locate the Sech[beta x] factor (1/Cosh is stored as Sech); beta its x-free
     * coefficient, with the argument exactly beta*x (linear, no constant). */
    Expr** fac; size_t nf; Expr* one[1];
    if (head_name_is(f, "Times")) { fac = f->data.function.args; nf = f->data.function.arg_count; }
    else { one[0] = f; fac = one; nf = 1; }
    Expr* beta = NULL;
    int npow = 1;                                   /* order of the 1/Cosh factor */
    Expr** Nparts = malloc(nf * sizeof(Expr*));
    size_t np = 0;
    for (size_t i = 0; i < nf; i++) {
        Expr* fe = fac[i];
        if (!beta && match_cosh_power_factor(fe, x, &beta, &npow))
            continue;                               /* consume the Sech^n factor */
        Nparts[np++] = expr_copy(fe);
    }
    if (!beta) { for (size_t i = 0; i < np; i++) expr_free(Nparts[i]); free(Nparts); return NULL; }

    Expr* N = (np == 0) ? mk_int(1)
            : (np == 1) ? Nparts[0]
            : expr_new_function(mk_sym("Times"), Nparts, np);
    free(Nparts);

    /* Numerator as a sum of exponentials C_i E^(alpha_i x). */
    Expr* g = ev1("Expand", ev1("TrigToExp", N));            /* consumes N */
    if (!g) { expr_free(beta); return NULL; }
    Expr** terms; size_t nt; Expr* tone[1];
    if (head_name_is(g, "Plus")) { terms = g->data.function.args; nt = g->data.function.arg_count; }
    else { tone[0] = g; terms = tone; nt = 1; }

    Expr* twob = eval_take(mk_fn2("Times", mk_int(2), expr_copy(beta)));   /* 2 beta */
    Expr* total = mk_int(0);
    bool bad = false;
    for (size_t ti = 0; ti < nt && !bad; ti++) {
        Expr* T = terms[ti];
        Expr** tf; size_t tnf; Expr* tf1[1];
        if (head_name_is(T, "Times")) { tf = T->data.function.args; tnf = T->data.function.arg_count; }
        else { tf1[0] = T; tf = tf1; tnf = 1; }
        Expr* C = mk_int(1);
        Expr* P = mk_int(0);                                 /* accumulated exponent */
        for (size_t fi = 0; fi < tnf && !bad; fi++) {
            Expr* fe = tf[fi];
            bool is_pow_e = head_name_is(fe, "Power") && fe->data.function.arg_count == 2 &&
                fe->data.function.args[0]->type == EXPR_SYMBOL &&
                fe->data.function.args[0]->data.symbol.name == SYM_E;
            if (is_pow_e) P = eval_take(mk_fn2("Plus", P, expr_copy(fe->data.function.args[1])));
            else if (head_name_is(fe, "Exp") && fe->data.function.arg_count >= 1)
                P = eval_take(mk_fn2("Plus", P, expr_copy(fe->data.function.args[0])));
            else if (contains_symbol(fe, x)) bad = true;     /* x outside an exponent */
            else C = eval_take(mk_fn2("Times", C, expr_copy(fe)));
            if (!P || !C) bad = true;
        }
        if (bad) { if (C) expr_free(C); if (P) expr_free(P); break; }
        /* Exponent must be affine in x; alpha = slope (x-free), constant folds into
         * C.  A constant exponent gives Exponent -> -Infinity (alpha = 0, the
         * pure-Sech case), so reject only a genuine degree >= 2. */
        int pdeg = res_poly_degree(P, x);
        bool deg_ok = pdeg != -2 && pdeg <= 1;
        Expr* alpha = deg_ok ? poly_coeff(P, x, 1) : NULL;
        if (!deg_ok || !alpha || contains_symbol(alpha, x)) {
            if (alpha) expr_free(alpha);
            expr_free(C); expr_free(P); bad = true; break;
        }
        Expr* pconst = poly_coeff(P, x, 0);
        if (pconst && !(pconst->type == EXPR_INTEGER && pconst->data.integer == 0))
            C = eval_take(mk_fn2("Times", C, ev1("Exp", pconst)));
        else if (pconst) expr_free(pconst);
        expr_free(P);
        /* Convergence |Re alpha| < n Re beta (Cosh^n ~ e^(n beta|x|)/2^n at infinity):
         * Re alpha - n beta < 0 and -Re alpha - n beta < 0. */
        Expr* nbeta = eval_take(mk_fn2("Times", mk_int(npow), expr_copy(beta)));
        Expr* rea = ev1("ComplexExpand", mk_fn1("Re", expr_copy(alpha)));
        bool conv = nbeta && rea &&
            res_region_neg(mk_fn2("Plus", expr_copy(rea),
                               mk_fn2("Times", mk_int(-1), expr_copy(nbeta)))) &&
            res_region_neg(mk_fn2("Plus", mk_fn2("Times", mk_int(-1), expr_copy(rea)),
                               mk_fn2("Times", mk_int(-1), expr_copy(nbeta))));
        if (rea) expr_free(rea);
        if (nbeta) expr_free(nbeta);
        if (!conv) { expr_free(alpha); expr_free(C); bad = true; break; }
        /* n == 1: C (Pi/beta) Sec[alpha Pi/(2 beta)]; n >= 2: the general Gamma-reflection
         * closed form (elementary, Sech/Csch * polynomial after the tail Simplify). */
        Expr* term;
        if (npow == 1) {
            Expr* sec = ev1("Sec", mk_fn2("Times", expr_copy(alpha),
                            mk_fn2("Times", mk_sym(SYM_Pi),
                                   mk_fn2("Power", expr_copy(twob), mk_int(-1)))));
            term = eval_take(mk_fn2("Times", C,
                        mk_fn2("Times", mk_fn2("Times", mk_sym(SYM_Pi),
                            mk_fn2("Power", expr_copy(beta), mk_int(-1))), sec)));
        } else {
            Expr* Fn = hyperbolic_strip_term(alpha, beta, npow);
            term = Fn ? eval_take(mk_fn2("Times", C, Fn)) : (expr_free(C), (Expr*)NULL);
        }
        expr_free(alpha);
        if (!term) { bad = true; break; }
        total = eval_take(mk_fn2("Plus", total, term));
        if (!total) { bad = true; break; }
    }
    expr_free(g); expr_free(beta); expr_free(twob);
    if (bad || !total) { if (total) expr_free(total); return NULL; }

    Expr* val = g_inst ? ev1("Simplify", total)
                       : ev1("Simplify", ev1("ComplexExpand", total));
    if (!val) return NULL;
    double vv, re, im;
    if (contains_symbol(val, x) ||
        !(res_is_real_scalar(val, x, &vv) || res_is_finite_scalar(val, x, &re, &im))) {
        expr_free(val); return NULL;
    }
    return val;
}

/* Prove e is real: a real numeric literal, a provably-signed quantity (>0 or
 * <0 implies real), or Refine[Element[e, Reals], assumptions] == True.  Borrows
 * e; sound (a false result only declines). */
static bool res_prove_real(Expr* e) {
    if (!e) return false;
    double d;
    if (res_real_double(e, &d)) return true;
    Expr* c1 = expr_copy(e); bool p = res_region_pos(c1); expr_free(c1);
    if (p) return true;
    Expr* c2 = expr_copy(e); bool n = res_region_neg(c2); expr_free(c2);
    if (n) return true;
    if (!g_assume) return false;
    Expr* q = eval_take(mk_fn2("Refine",
                  mk_fn2("Element", expr_copy(e), mk_sym("Reals")),
                  expr_copy(g_assume)));
    bool ok = q && q->type == EXPR_SYMBOL && q->data.symbol.name == SYM_True;
    if (q) expr_free(q);
    return ok;
}

/* Match a reciprocal-hyperbolic factor  Sech[q x]^n / Csch[q x]^n  (also stored
 * as Cosh[q x]^(-n) / Sinh[q x]^(-n)), n >= 1, argument exactly q x (q x-free,
 * no constant offset).  On success sets *scale=q (owned), *n_out=n,
 * *is_cosh=1 for Cosh/Sech else 0.  Mirrors match_cosh_power_factor. */
static bool match_hyp_recip_factor(Expr* fe, Expr* x, Expr** scale_out,
                                   int* n_out, int* is_cosh_out) {
    Expr* u = NULL; int n = 0, is_cosh = -1;
    if (fe->type == EXPR_FUNCTION && fe->data.function.arg_count == 1 &&
        (head_name_is(fe, "Sech") || head_name_is(fe, "Csch"))) {
        u = fe->data.function.args[0]; n = 1; is_cosh = head_name_is(fe, "Sech") ? 1 : 0;
    } else if (head_name_is(fe, "Power") && fe->data.function.arg_count == 2 &&
               fe->data.function.args[1]->type == EXPR_INTEGER) {
        long k = (long) fe->data.function.args[1]->data.integer;
        Expr* base = fe->data.function.args[0];
        if (base->type == EXPR_FUNCTION && base->data.function.arg_count == 1) {
            if ((head_name_is(base, "Sech") || head_name_is(base, "Csch")) && k >= 1) {
                u = base->data.function.args[0]; n = (int) k;
                is_cosh = head_name_is(base, "Sech") ? 1 : 0;
            } else if ((head_name_is(base, "Cosh") || head_name_is(base, "Sinh")) && k <= -1) {
                u = base->data.function.args[0]; n = (int) (-k);
                is_cosh = head_name_is(base, "Cosh") ? 1 : 0;
            }
        }
    }
    if (!u || n < 1 || is_cosh < 0) return false;
    Expr* c1 = poly_coeff(u, x, 1);
    Expr* c0 = poly_coeff(u, x, 0);
    bool ok = c1 && !contains_symbol(c1, x) &&
              c0 && c0->type == EXPR_INTEGER && c0->data.integer == 0;
    if (c0) expr_free(c0);
    if (ok) { *scale_out = c1; *n_out = n; *is_cosh_out = is_cosh; return true; }
    if (c1) expr_free(c1);
    return false;
}

/* Half-line closed-form table for
 *   Integrate[C x^k {1,Sin[p x],Cos[p x]} {Sech,Csch}[q x]^n, {x,0,Infinity}]
 * with q > 0 (and p real for the trig arms).  The five Gradshteyn-Ryzhik entries
 * (each derivable term-by-term from the geometric expansions
 *   1/cosh(qx)=2 Sum (-1)^m e^{-(2m+1)qx},  1/sinh(qx)=2 Sum e^{-(2m+1)qx},
 *   1/cosh^2=4 Sum (-1)^{m+1} m e^{-2mqx},  1/sinh^2=4 Sum m e^{-2mqx}
 * against the Laplace integrals of x^k {sin,cos}(p x) e^{-c x}; the derivation
 * justifies the table, it is not evaluated at run time).  Placed as the FIRST
 * half-line family, before the even-fold residue_half_line reduction: the Sinh
 * family is otherwise unrecognised and falls through either to a non-terminating
 * elementary-antiderivative search (x Sin/Cosh^2) or to the symbolic-parameter
 * keyhole-log grind (x/Sinh), both of which hang.
 *
 *   cos(p x)/cosh(q x)        = (Pi/2q) sech(pPi/2q)
 *   sin(p x)/sinh(q x)        = (Pi/2q) tanh(pPi/2q)
 *   x sin(p x)/cosh(q x)^2    = (Pi/2q^2) csch(pPi/2q)(pPi/2q coth(pPi/2q) - 1)
 *   x/sinh(q x)               = Pi^2/(4 q^2)
 *   x^2/sinh(q x)^2           = Pi^2/(6 q^3)
 */
static Expr* residue_family_hyperbolic_halfline(Expr* f, Expr* x, Expr* a, Expr* b) {
    if (!is_zero_pos_infinity(a, b) || !f || f->type != EXPR_FUNCTION) return NULL;

    Expr** fac; size_t nf; Expr* one[1];
    if (head_name_is(f, "Times")) { fac = f->data.function.args; nf = f->data.function.arg_count; }
    else { one[0] = f; fac = one; nf = 1; }

    Expr* C = mk_int(1);       /* x-free constant cofactor */
    Expr* hb = NULL;           /* hyperbolic scale q      */
    int n = 0, is_cosh = -1;   /* 1/cosh^n or 1/sinh^n    */
    Expr* tb = NULL;           /* trig scale p            */
    int trig_cos = -1;         /* 1 Cos, 0 Sin, -1 none   */
    int kpow = 0;              /* power of x              */
    bool bad = false;

    for (size_t i = 0; i < nf && !bad; i++) {
        Expr* fe = fac[i];
        if (!contains_symbol(fe, x)) { C = eval_take(mk_fn2("Times", C, expr_copy(fe))); continue; }
        /* hyperbolic reciprocal */
        if (!hb) {
            Expr* sc = NULL; int nn = 0, ic = -1;
            if (match_hyp_recip_factor(fe, x, &sc, &nn, &ic)) { hb = sc; n = nn; is_cosh = ic; continue; }
        }
        /* trig numerator */
        if (trig_cos < 0 && fe->type == EXPR_FUNCTION && fe->data.function.arg_count == 1 &&
            (head_name_is(fe, "Cos") || head_name_is(fe, "Sin"))) {
            Expr* u = fe->data.function.args[0];
            Expr* c1 = poly_coeff(u, x, 1);
            Expr* c0 = poly_coeff(u, x, 0);
            bool lin = c1 && !contains_symbol(c1, x) &&
                       c0 && c0->type == EXPR_INTEGER && c0->data.integer == 0;
            if (c0) expr_free(c0);
            if (lin) { tb = c1; trig_cos = head_name_is(fe, "Cos") ? 1 : 0; continue; }
            if (c1) expr_free(c1);
        }
        /* power of x */
        if (expr_eq(fe, x)) { kpow += 1; continue; }
        if (head_name_is(fe, "Power") && fe->data.function.arg_count == 2 &&
            expr_eq(fe->data.function.args[0], x) &&
            fe->data.function.args[1]->type == EXPR_INTEGER &&
            fe->data.function.args[1]->data.integer >= 1 &&
            fe->data.function.args[1]->data.integer <= 2) {
            kpow += (int) fe->data.function.args[1]->data.integer; continue;
        }
        bad = true;               /* an unrecognised x-dependent factor */
    }

    Expr* result = NULL;
    if (!bad && hb && n >= 1) {
        /* q > 0 required for every entry; p real for the trig arms. */
        Expr* hbc = expr_copy(hb);
        bool q_pos = res_region_pos(hbc);
        expr_free(hbc);
        bool p_real = (trig_cos < 0) ? true : res_prove_real(tb);
        if (q_pos && p_real) {
            /* t = p Pi / (2 q) for the trig arms */
            Expr* t = NULL;
            if (trig_cos >= 0)
                t = eval_take(mk_fn2("Times", expr_copy(tb),
                        mk_fn2("Times", mk_sym(SYM_Pi),
                               mk_fn2("Power", mk_fn2("Times", mk_int(2), expr_copy(hb)),
                                      mk_int(-1)))));
            Expr* form = NULL;
            if (is_cosh == 1 && n == 1 && trig_cos == 1 && kpow == 0) {
                /* (Pi/2q) Sech[t] */
                form = eval_take(mk_fn2("Times",
                           mk_fn2("Times", mk_sym(SYM_Pi),
                                  mk_fn2("Power", mk_fn2("Times", mk_int(2), expr_copy(hb)), mk_int(-1))),
                           mk_fn1("Sech", expr_copy(t))));
            } else if (is_cosh == 0 && n == 1 && trig_cos == 0 && kpow == 0) {
                /* (Pi/2q) Tanh[t] */
                form = eval_take(mk_fn2("Times",
                           mk_fn2("Times", mk_sym(SYM_Pi),
                                  mk_fn2("Power", mk_fn2("Times", mk_int(2), expr_copy(hb)), mk_int(-1))),
                           mk_fn1("Tanh", expr_copy(t))));
            } else if (is_cosh == 1 && n == 2 && trig_cos == 0 && kpow == 1) {
                /* (Pi/2q^2) Csch[t] (t Coth[t] - 1) */
                Expr* pref = mk_fn2("Times", mk_sym(SYM_Pi),
                                 mk_fn2("Power", mk_fn2("Times", mk_int(2),
                                        mk_fn2("Power", expr_copy(hb), mk_int(2))), mk_int(-1)));
                Expr* bracket = mk_fn2("Plus",
                                    mk_fn2("Times", expr_copy(t), mk_fn1("Coth", expr_copy(t))),
                                    mk_int(-1));
                form = eval_take(mk_fn2("Times", pref,
                           mk_fn2("Times", mk_fn1("Csch", expr_copy(t)), bracket)));
            } else if (is_cosh == 0 && n == 1 && trig_cos < 0 && kpow == 1) {
                /* Pi^2/(4 q^2) */
                form = eval_take(mk_fn2("Times", mk_fn2("Power", mk_sym(SYM_Pi), mk_int(2)),
                           mk_fn2("Power", mk_fn2("Times", mk_int(4),
                                  mk_fn2("Power", expr_copy(hb), mk_int(2))), mk_int(-1))));
            } else if (is_cosh == 0 && n == 2 && trig_cos < 0 && kpow == 2) {
                /* Pi^2/(6 q^3) */
                form = eval_take(mk_fn2("Times", mk_fn2("Power", mk_sym(SYM_Pi), mk_int(2)),
                           mk_fn2("Power", mk_fn2("Times", mk_int(6),
                                  mk_fn2("Power", expr_copy(hb), mk_int(3))), mk_int(-1))));
            }
            if (t) expr_free(t);
            if (form) result = eval_take(mk_fn2("Times", expr_copy(C), form));
        }
    }
    expr_free(C);
    if (hb) expr_free(hb);
    if (tb) expr_free(tb);
    if (result && contains_symbol(result, x)) { expr_free(result); result = NULL; }
    return result;
}

static Expr* residue_family_gaussian(Expr* f, Expr* x, Expr* a, Expr* b) {
    if (!is_neg_pos_infinity(a, b)) return NULL;
    /* Must be an exponential of x (a genuine Gaussian candidate) -- cheaply
     * rejects the rational / Fourier cases the earlier families already own. */
    if (!contains_exp_of_var(f, x)) return NULL;

    /* Expand any trig/hyperbolic kernel to exponentials and flatten to a sum. */
    Expr* g = ev1("Expand", ev1("TrigToExp", expr_copy(f)));
    if (!g) return NULL;

    Expr** terms; size_t nterms; Expr* one[1];
    if (head_name_is(g, "Plus")) { terms = g->data.function.args; nterms = g->data.function.arg_count; }
    else { one[0] = g; terms = one; nterms = 1; }

    Expr* total = mk_int(0);
    bool bad = false;
    for (size_t ti = 0; ti < nterms && !bad; ti++) {
        Expr* T = terms[ti];
        /* Split T = C * E^P: C the x-free prefactor, P the accumulated exponent. */
        Expr** fac; size_t nf; Expr* f1[1];
        if (head_name_is(T, "Times")) { fac = T->data.function.args; nf = T->data.function.arg_count; }
        else { f1[0] = T; fac = f1; nf = 1; }
        Expr* C = mk_int(1);
        Expr* P = mk_int(0);
        for (size_t fi = 0; fi < nf && !bad; fi++) {
            Expr* fe = fac[fi];
            bool is_exp = head_name_is(fe, "Power") &&
                          fe->data.function.args[0]->type == EXPR_SYMBOL &&
                          fe->data.function.args[0]->data.symbol.name == SYM_E;
            if (is_exp) {
                P = eval_take(mk_fn2("Plus", P, expr_copy(fe->data.function.args[1])));
            } else if (head_name_is(fe, "Exp")) {
                P = eval_take(mk_fn2("Plus", P, expr_copy(fe->data.function.args[0])));
            } else if (contains_symbol(fe, x)) {
                bad = true;                         /* x outside the exponent: not Gaussian */
            } else {
                C = eval_take(mk_fn2("Times", C, expr_copy(fe)));
            }
            if (!P || !C) bad = true;
        }
        if (bad) { if (C) expr_free(C); if (P) expr_free(P); break; }

        /* P must be a degree-2 polynomial in x with a sign-negative leading
         * coefficient (guaranteed over the assumed region, not just sampled). */
        /* PolynomialQ first: Exponent reads only the largest power, so for the
         * Cauchy-Schlomilch exponent -x^2 - x^-2 it says 2 and Coefficient then
         * silently drops the x^-2 term -- the stage returned the bare Gaussian
         * Sqrt[Pi]/2 for Integrate[E^(-x^2 - 1/x^2), {x, 0, Infinity}] (true
         * value Sqrt[Pi]/(2 E^2)).  An essential singularity of the exponent on
         * the real axis is not this family. */
        bool deg2 = res_poly_degree(P, x) == 2;
        Expr* A = deg2 ? poly_coeff(P, x, 2) : NULL;
        Expr* B = deg2 ? poly_coeff(P, x, 1) : NULL;
        Expr* D = deg2 ? poly_coeff(P, x, 0) : NULL;
        if (!deg2 || !A || !B || !D ||
            contains_symbol(A, x) || contains_symbol(B, x) || contains_symbol(D, x)) {
            if (A) expr_free(A);
            if (B) expr_free(B);
            if (D) expr_free(D);
            expr_free(C); expr_free(P); bad = true; break;
        }
        /* Re A < 0 over the whole region (else the Gaussian diverges).  A
         * symbolic leading coefficient such as A = -a under a > 0 is proved via
         * Refine; a concrete A falls back to its [A,A] interval. */
        if (!res_region_neg(A)) {
            expr_free(A); expr_free(B); expr_free(D); expr_free(C); expr_free(P);
            bad = true; break;
        }
        /* term = C e^D Sqrt[-Pi/A] e^(-B^2/(4 A)). */
        Expr* sqrtfac = mk_fn2("Power",
            mk_fn2("Times", mk_int(-1), mk_fn2("Times", mk_sym(SYM_Pi),
                mk_fn2("Power", expr_copy(A), mk_int(-1)))),
            mk_fn2("Power", mk_int(2), mk_int(-1)));           /* Sqrt[-Pi/A] */
        Expr* expfac = ev1("Exp", mk_fn2("Plus", expr_copy(D),
            mk_fn2("Times", mk_fn2("Power", expr_copy(B), mk_int(2)),
                mk_fn2("Power", mk_fn2("Times", mk_int(-4), expr_copy(A)), mk_int(-1)))));
                                                               /* e^(D - B^2/(4A)) */
        Expr* term = eval_take(mk_fn2("Times", C,
            mk_fn2("Times", sqrtfac, expfac)));
        expr_free(A); expr_free(B); expr_free(D); expr_free(P);
        if (!term) { bad = true; break; }
        total = eval_take(mk_fn2("Plus", total, term));
        if (!total) { bad = true; break; }
    }
    expr_free(g);
    if (bad || !total) { if (total) expr_free(total); return NULL; }

    Expr* val = g_inst ? ev1("Simplify", total)
                       : ev1("Simplify", ev1("ComplexExpand", total));
    if (!val) return NULL;
    double vv, re, im;
    if (contains_symbol(val, x) ||
        !(res_is_real_scalar(val, x, &vv) || res_is_finite_scalar(val, x, &re, &im))) {
        expr_free(val); return NULL;
    }
    return val;
}

/* -------------------------------------------------------------------------
 * Sector contour -- Integrate[x^m / (c + x^n), {x, 0, Infinity}], n possibly a
 * symbolic parameter (n > m + 1 for convergence).  The wedge of angle 2Pi/n maps
 * the ray back to itself scaled by Exp[2 Pi i/n], and the single enclosed pole
 * gives the classical closed form
 *
 *      Int_0^Inf x^(s-1)/(c + x^n) dx = (Pi/n) c^(s/n - 1) / Sin(Pi s/n),
 *      s = m + 1,   c > 0,   0 < Re(s) < n.
 *
 * This is the one family that admits a SYMBOLIC exponent n (the keyhole/Mellin
 * residue sum cannot enumerate n poles), so it is what powers Integrate[1/(1 +
 * x^n), ...].  A monomial numerator C x^m carries a constant factor C through. */

/* Split a monomial C * v^m (C free of v, m a nonnegative integer): on success
 * *C_out is owned, *m_out is the integer exponent.  Returns false otherwise. */
/* num = C * v^e with e (possibly SYMBOLIC) x-free; the symbolic-exponent
 * generalisation of monomial_split used by the sector family (x^(2m) numerator). */
static bool monomial_split_sym(Expr* num, Expr* v, Expr** C_out, Expr** e_out) {
    if (!contains_symbol(num, v)) { *C_out = expr_copy(num); *e_out = mk_int(0); return true; }
    if (num->type == EXPR_SYMBOL && num->data.symbol.name == v->data.symbol.name) {
        *C_out = mk_int(1); *e_out = mk_int(1); return true;
    }
    if (head_name_is(num, "Power") && num->data.function.arg_count == 2 &&
        num->data.function.args[0]->type == EXPR_SYMBOL &&
        num->data.function.args[0]->data.symbol.name == v->data.symbol.name &&
        !contains_symbol(num->data.function.args[1], v)) {
        *C_out = mk_int(1); *e_out = expr_copy(num->data.function.args[1]); return true;
    }
    if (head_name_is(num, "Times")) {
        Expr* C = mk_int(1); Expr* e = NULL;
        for (size_t i = 0; i < num->data.function.arg_count; i++) {
            Expr* fe = num->data.function.args[i];
            if (!contains_symbol(fe, v)) { C = eval_take(mk_fn2("Times", C, expr_copy(fe))); continue; }
            if (e) { expr_free(C); expr_free(e); return false; }
            if (fe->type == EXPR_SYMBOL && fe->data.symbol.name == v->data.symbol.name) e = mk_int(1);
            else if (head_name_is(fe, "Power") && fe->data.function.args[0]->type == EXPR_SYMBOL &&
                     fe->data.function.args[0]->data.symbol.name == v->data.symbol.name &&
                     !contains_symbol(fe->data.function.args[1], v))
                e = expr_copy(fe->data.function.args[1]);
            else { expr_free(C); return false; }
        }
        if (!e) e = mk_int(0);
        *C_out = C; *e_out = e; return true;
    }
    return false;
}

static Expr* residue_family_sector(Expr* f, Expr* x, Expr* a, Expr* b) {
    if (!is_zero_pos_infinity(a, b)) return NULL;

    Expr* num; Expr* den;
    if (!res_num_den(f, &num, &den)) return NULL;

    /* Denominator must be exactly c + x^n: a Plus of an x-free constant c and a
     * power x^n (n free of x). */
    if (!head_name_is(den, "Plus") || den->data.function.arg_count != 2) {
        expr_free(num); expr_free(den); return NULL;
    }
    Expr* c = NULL; Expr* n = NULL;
    for (int i = 0; i < 2; i++) {
        Expr* t = den->data.function.args[i];
        if (!contains_symbol(t, x)) c = t;
        else if (head_name_is(t, "Power") && t->data.function.arg_count == 2 &&
                 t->data.function.args[0]->type == EXPR_SYMBOL &&
                 t->data.function.args[0]->data.symbol.name == x->data.symbol.name &&
                 !contains_symbol(t->data.function.args[1], x))
            n = t->data.function.args[1];
    }
    if (!c || !n) { expr_free(num); expr_free(den); return NULL; }

    Expr* C; Expr* e;
    if (!monomial_split_sym(num, x, &C, &e)) { expr_free(num); expr_free(den); return NULL; }

    /* Convergence / positivity gates over the WHOLE assumed region (symbolic m, n
     * are allowed -- x^(2m)/(1+x^(2n))): c > 0, n > 0 real, and 0 < s < n with
     * s = e + 1.  res_region_* proves these from the assumptions (Refine) rather
     * than only an interval, so symbolic exponents like 2n and 2m+1 are admitted. */
    Expr* s   = mk_fn2("Plus", expr_copy(e), mk_int(1));
    Expr* smn = mk_fn2("Plus", expr_copy(s), mk_fn2("Times", mk_int(-1), expr_copy(n)));  /* s - n */
    bool conv = res_region_pos(c) && res_region_pos(n) &&
                res_region_pos(s) && res_region_neg(smn);
    expr_free(smn);
    if (!conv) { expr_free(s); expr_free(e); expr_free(C); expr_free(num); expr_free(den); return NULL; }
    expr_free(e);

    /* value = C (Pi/n) c^(s/n - 1) Csc[Pi s/n]. */
    Expr* son = mk_fn2("Times", expr_copy(s), mk_fn2("Power", expr_copy(n), mk_int(-1)));  /* s/n */
    Expr* cpow = mk_fn2("Power", expr_copy(c),
                        mk_fn2("Plus", expr_copy(son), mk_int(-1)));                        /* c^(s/n-1) */
    Expr* csc = mk_fn2("Power", mk_fn1("Sin", mk_fn2("Times", mk_sym(SYM_Pi), expr_copy(son))), mk_int(-1));
    Expr* raw = mk_fn2("Times", C,
                    mk_fn2("Times", mk_fn2("Times", mk_sym(SYM_Pi), mk_fn2("Power", expr_copy(n), mk_int(-1))),
                           mk_fn2("Times", cpow, csc)));
    expr_free(s); expr_free(son);
    expr_free(num); expr_free(den);

    Expr* value = ev1("Simplify", raw);
    double vv, re, im;
    bool ok = value && (res_is_real_scalar(value, x, &vv) || res_is_finite_scalar(value, x, &re, &im));
    if (!ok) { if (value) expr_free(value); return NULL; }
    return value;
}

/* -------------------------------------------------------------------------
 * Mellin after a power substitution: Integrate[C x^(mu-1) G(kappa x^nu),
 * {x, 0, Inf}] for G in {Exp, Sin, Cos}.  Substituting u = x^nu gives
 * (C/nu) * (Mellin transform of G at s = mu/nu):
 *   Exp[-c u]  -> Gamma[s] c^-s                 (Re s > 0; needs c = -kappa > 0)
 *   Sin[k u]   -> Gamma[s] k^-s Sin[Pi s/2]     (0 < Re s < 1, k > 0)
 *   Cos[k u]   -> Gamma[s] k^-s Cos[Pi s/2]     (0 < Re s < 1, k > 0)
 * This is the generalized-Fresnel / Gamma-Mellin family: x^(s-1) e^(-a x^2) =
 * (1/2) a^(-s/2) Gamma[s/2] (In[9]), x^p Sin[x^2] = (1/2) Gamma[(p+1)/2]
 * Sin[Pi(p+1)/4] (In[10]).  The u = x^nu substitution is the standard sector
 * (wedge) contour; the family is correct by construction once the convergence
 * gates hold over the assumed region. */
static Expr* residue_family_mellin_power(Expr* f, Expr* x, Expr* a, Expr* b) {
    if (!is_zero_pos_infinity(a, b) || f->type != EXPR_FUNCTION) return NULL;

    Expr** fac; size_t nf; Expr* one[1];
    if (head_name_is(f, "Times")) { fac = f->data.function.args; nf = f->data.function.arg_count; }
    else { one[0] = f; fac = one; nf = 1; }

    Expr* p = mk_int(0);                 /* accumulated power-of-x exponent */
    Expr* C = mk_int(1);                 /* x-free prefactor */
    Expr* harg = NULL; int htype = 0;    /* 1 = Exp, 2 = Sin, 3 = Cos */
    bool bad = false;
    for (size_t i = 0; i < nf && !bad; i++) {
        Expr* fe = fac[i];
        bool is_xpow = head_name_is(fe, "Power") && fe->data.function.arg_count == 2 &&
            fe->data.function.args[0]->type == EXPR_SYMBOL &&
            fe->data.function.args[0]->data.symbol.name == x->data.symbol.name &&
            !contains_symbol(fe->data.function.args[1], x);
        bool is_bare_x = fe->type == EXPR_SYMBOL && fe->data.symbol.name == x->data.symbol.name;
        bool is_powE = head_name_is(fe, "Power") && fe->data.function.arg_count == 2 &&
            fe->data.function.args[0]->type == EXPR_SYMBOL &&
            fe->data.function.args[0]->data.symbol.name == SYM_E &&
            contains_symbol(fe->data.function.args[1], x);
        bool is_trig = fe->type == EXPR_FUNCTION && fe->data.function.arg_count == 1 &&
            (head_name_is(fe, "Exp") || head_name_is(fe, "Sin") || head_name_is(fe, "Cos")) &&
            contains_symbol(fe->data.function.args[0], x);
        if (is_xpow)      p = eval_take(mk_fn2("Plus", p, expr_copy(fe->data.function.args[1])));
        else if (is_bare_x) p = eval_take(mk_fn2("Plus", p, mk_int(1)));
        else if (!harg && is_powE) { htype = 1; harg = expr_copy(fe->data.function.args[1]); }
        else if (!harg && is_trig) {
            htype = head_name_is(fe, "Exp") ? 1 : (head_name_is(fe, "Sin") ? 2 : 3);
            harg = expr_copy(fe->data.function.args[0]);
        } else if (contains_symbol(fe, x)) bad = true;
        else C = eval_take(mk_fn2("Times", C, expr_copy(fe)));
        if (!p || !C) bad = true;
    }
    if (bad || !harg) { if (harg) expr_free(harg); if (p) expr_free(p); if (C) expr_free(C); return NULL; }

    /* harg must be the monomial kappa * x^nu (nu a positive integer, kappa x-free). */
    Expr* nu = eval_take(mk_fn2("Exponent", expr_copy(harg), expr_copy(x)));
    bool nu_ok = nu && nu->type == EXPR_INTEGER && nu->data.integer >= 1;
    Expr* kappa = nu_ok ? eval_take(mk_fn3("Coefficient", expr_copy(harg), expr_copy(x), expr_copy(nu))) : NULL;
    bool mono = false;
    if (nu_ok && kappa && !contains_symbol(kappa, x)) {
        Expr* recon = mk_fn2("Times", expr_copy(kappa), mk_fn2("Power", expr_copy(x), expr_copy(nu)));
        Expr* diff = eval_take(mk_fn2("Plus", expr_copy(harg),
                         mk_fn2("Times", mk_int(-1), recon)));
        mono = diff && diff->type == EXPR_INTEGER && diff->data.integer == 0;
        if (diff) expr_free(diff);
    }
    expr_free(harg);
    if (!mono) { if (nu) expr_free(nu); if (kappa) expr_free(kappa); expr_free(p); expr_free(C); return NULL; }

    Expr* sm = eval_take(mk_fn2("Times", mk_fn2("Plus", p, mk_int(1)),
                             mk_fn2("Power", expr_copy(nu), mk_int(-1))));   /* s = (p+1)/nu; consumes p */
    Expr* invnu = mk_fn2("Power", expr_copy(nu), mk_int(-1));
    Expr* result = NULL;
    /* Convergence over the assumed region (res_region_* : Re s > 0, and for
     * Sin/Cos also Re s < 1).  State it as s > 0 / 0 < s < 1 -- the complex
     * spelling Re[s] > 0 cannot be combined with a sibling conjunct (a Refine
     * And-decomposition limitation), so x^(s-1) e^(-a x^2) wants Assumptions ->
     * s > 0 && a > 0. */
    if (htype == 1) {
        /* Exp[kappa x^nu]: decay needs kappa < 0 (c = -kappa > 0); Re s > 0. */
        Expr* smm1 = NULL;
        if (sm && res_region_neg(kappa) && res_region_pos(sm)) {
            Expr* cpos = mk_fn2("Times", mk_int(-1), expr_copy(kappa));       /* c = -kappa */
            result = mk_fn2("Times", expr_copy(C), mk_fn2("Times", expr_copy(invnu),
                        mk_fn2("Times",
                            mk_fn2("Power", cpos, mk_fn2("Times", mk_int(-1), expr_copy(sm))),
                            mk_fn1("Gamma", expr_copy(sm)))));
        }
        (void)smm1;
    } else {
        /* Sin/Cos[kappa x^nu]: kappa > 0 and 0 < Re s < 1. */
        Expr* smm1 = mk_fn2("Plus", expr_copy(sm), mk_int(-1));
        bool conv = res_region_pos(kappa) && res_region_pos(sm) && res_region_neg(smm1);
        expr_free(smm1);
        if (conv) {
            Expr* phase = mk_fn1(htype == 2 ? "Sin" : "Cos",
                              mk_fn2("Times", mk_sym(SYM_Pi),
                                  mk_fn2("Times", expr_copy(sm),
                                      mk_fn2("Power", mk_int(2), mk_int(-1)))));
            result = mk_fn2("Times", expr_copy(C), mk_fn2("Times", expr_copy(invnu),
                        mk_fn2("Times",
                            mk_fn2("Power", expr_copy(kappa), mk_fn2("Times", mk_int(-1), expr_copy(sm))),
                            mk_fn2("Times", mk_fn1("Gamma", expr_copy(sm)), phase))));
        }
    }
    expr_free(nu); expr_free(kappa); expr_free(C); expr_free(sm); expr_free(invnu);
    if (!result) return NULL;

    Expr* val = g_inst ? ev1("Simplify", result)
                       : ev1("Simplify", ev1("ComplexExpand", result));
    if (!val) return NULL;
    double vv, re, im;
    if (contains_symbol(val, x) ||
        !(res_is_real_scalar(val, x, &vv) || res_is_finite_scalar(val, x, &re, &im))) {
        expr_free(val); return NULL;
    }
    return val;
}

/* -------------------------------------------------------------------------
 * Generalized Beta on (0, Inf): Integrate[C x^alpha (x + beta)^(-gamma)] =
 * C beta^(alpha+1-gamma) Gamma[alpha+1] Gamma[gamma-alpha-1] / Gamma[gamma],
 * for beta > 0, alpha + 1 > 0, gamma - alpha - 1 > 0.  The substitution
 * x = beta t reduces it to beta^(alpha+1-gamma) B(alpha+1, gamma-alpha-1); the
 * core ∫₀^∞ t^alpha/(1+t)^gamma is the Beta/keyhole integral, valid for a
 * NON-integer gamma (a branch point at t = -1) that the rational Mellin engine
 * cannot take.  Covers In[16] x^a/(x+b)^c = b^(a+1-c) B(a+1, c-a-1). */
static Expr* residue_family_beta(Expr* f, Expr* x, Expr* a, Expr* b) {
    if (!is_zero_pos_infinity(a, b) || f->type != EXPR_FUNCTION) return NULL;

    Expr** fac; size_t nf; Expr* one[1];
    if (head_name_is(f, "Times")) { fac = f->data.function.args; nf = f->data.function.arg_count; }
    else { one[0] = f; fac = one; nf = 1; }

    Expr* alpha = NULL; Expr* beta = NULL; Expr* delta = NULL; Expr* C = mk_int(1);
    bool bad = false;
    for (size_t i = 0; i < nf && !bad; i++) {
        Expr* fe = fac[i];
        if (head_name_is(fe, "Power") && fe->data.function.arg_count == 2) {
            Expr* base = fe->data.function.args[0];
            Expr* exp  = fe->data.function.args[1];
            if (!alpha && base->type == EXPR_SYMBOL &&
                base->data.symbol.name == x->data.symbol.name && !contains_symbol(exp, x)) {
                alpha = expr_copy(exp); continue;
            }
            /* (x + beta)^delta: base a Plus x + (x-free const), x-coefficient 1. */
            if (!beta && head_name_is(base, "Plus") && contains_symbol(base, x) &&
                !contains_symbol(exp, x)) {
                Expr* deg = eval_take(mk_fn2("Exponent", expr_copy(base), expr_copy(x)));
                bool lin = deg && deg->type == EXPR_INTEGER && deg->data.integer == 1;
                if (deg) expr_free(deg);
                Expr* c1 = lin ? eval_take(mk_fn3("Coefficient", expr_copy(base), expr_copy(x), mk_int(1))) : NULL;
                Expr* c0 = lin ? eval_take(mk_fn3("Coefficient", expr_copy(base), expr_copy(x), mk_int(0))) : NULL;
                bool ok = c1 && c1->type == EXPR_INTEGER && c1->data.integer == 1 &&
                          c0 && !contains_symbol(c0, x);
                if (c1) expr_free(c1);
                if (ok) { beta = c0; delta = expr_copy(exp); continue; }
                if (c0) expr_free(c0);
            }
        }
        if (!alpha && fe->type == EXPR_SYMBOL && fe->data.symbol.name == x->data.symbol.name) {
            alpha = mk_int(1); continue;
        }
        if (!contains_symbol(fe, x)) { C = eval_take(mk_fn2("Times", C, expr_copy(fe))); continue; }
        bad = true;
    }
    if (bad || !alpha || !beta || !delta || !C) {
        if (alpha) expr_free(alpha);
        if (beta) expr_free(beta);
        if (delta) expr_free(delta);
        if (C) expr_free(C);
        return NULL;
    }

    Expr* gamma = eval_take(mk_fn2("Times", mk_int(-1), delta));           /* gamma = -delta */
    Expr* ap1   = mk_fn2("Plus", expr_copy(alpha), mk_int(1));             /* alpha + 1 */
    Expr* gma   = mk_fn2("Plus", expr_copy(gamma),
                      mk_fn2("Times", mk_int(-1), expr_copy(ap1)));        /* gamma - alpha - 1 */
    /* Convergence: beta > 0, alpha + 1 > 0, gamma - alpha - 1 > 0. */
    bool conv = gamma && res_region_pos(beta) && res_region_pos(ap1) && res_region_pos(gma);
    expr_free(alpha);
    if (!conv) { if (gamma) expr_free(gamma); expr_free(ap1); expr_free(gma);
                 expr_free(beta); expr_free(C); return NULL; }

    /* C beta^(alpha+1-gamma) Gamma[alpha+1] Gamma[gamma-alpha-1] / Gamma[gamma]. */
    Expr* bpow = mk_fn2("Power", expr_copy(beta),
                     mk_fn2("Plus", expr_copy(ap1), mk_fn2("Times", mk_int(-1), expr_copy(gamma))));
    Expr* res = mk_fn2("Times", C, mk_fn2("Times", bpow,
                    mk_fn2("Times", mk_fn1("Gamma", ap1),
                        mk_fn2("Times", mk_fn1("Gamma", gma),
                            mk_fn2("Power", mk_fn1("Gamma", expr_copy(gamma)), mk_int(-1))))));
    expr_free(beta); expr_free(gamma);

    Expr* val = ev1("Simplify", res);
    if (!val) return NULL;
    double vv, re, im;
    if (contains_symbol(val, x) ||
        !(res_is_real_scalar(val, x, &vv) || res_is_finite_scalar(val, x, &re, &im))) {
        expr_free(val); return NULL;
    }
    return val;
}

/* -------------------------------------------------------------------------
 * Master entry + builtin.
 * ---------------------------------------------------------------------- */

/* -------------------------------------------------------------------------
 * Mellin-Barnes / Bromwich vertical line: Integrate[F(s) x^-s, {s, c-iInf,
 * c+iInf}] = 2 Pi i Sum over the poles of F to the LEFT of Re(s)=c.
 * ---------------------------------------------------------------------- */

/* A vertical-line endpoint c + (b I) Infinity: set *c_out (owned finite real
 * offset) and *dir = sign(b); false otherwise.  `c + I Infinity` evaluates to
 * Plus[c, Times[Complex[0,b], Infinity]] (the directed infinity is preserved --
 * see classify_plus_term in plus.c), and a bare +/- I Infinity to that Times. */
static bool vline_endpoint(Expr* e, Expr** c_out, int* dir) {
    Expr** terms; size_t nt; Expr* one[1];
    if (head_name_is(e, "Plus")) { terms = e->data.function.args; nt = e->data.function.arg_count; }
    else { one[0] = e; terms = one; nt = 1; }
    int found = 0, d = 0;
    ExprVec rest; ev_init(&rest);
    for (size_t i = 0; i < nt; i++) {
        Expr* t = terms[i];
        if (head_name_is(t, "Times") && t->data.function.arg_count == 2 &&
            is_infinity_sym(t->data.function.args[1]) &&
            head_name_is(t->data.function.args[0], "Complex") &&
            t->data.function.args[0]->data.function.arg_count == 2) {
            Expr* cx = t->data.function.args[0];
            Expr* cre = cx->data.function.args[0];
            Expr* cim = cx->data.function.args[1];
            bool re0 = (cre->type == EXPR_INTEGER && cre->data.integer == 0);
            int sg = expr_numeric_sign(cim);
            if (re0 && sg != 0) { found++; d = sg; continue; }
        }
        ev_push(&rest, expr_copy(t));
    }
    if (found != 1) { ev_free(&rest); return false; }
    Expr* c;
    if (rest.n == 0) c = mk_int(0);
    else if (rest.n == 1) { c = rest.v[0]; rest.v[0] = NULL; }
    else {
        Expr** ca = malloc(rest.n * sizeof(*ca));
        for (size_t i = 0; i < rest.n; i++) { ca[i] = rest.v[i]; rest.v[i] = NULL; }
        c = eval_take(expr_new_function(mk_sym("Plus"), ca, rest.n));
        free(ca);
    }
    ev_free(&rest);
    double re, im;
    if (!c || !res_reim(c, &re, &im) || fabs(im) > RES_TOL) {   /* offset must be finite real */
        if (c) expr_free(c);
        return false;
    }
    *c_out = c; *dir = d;
    return true;
}

/* (a,b) a vertical line: both endpoints c +/- iInf with the SAME real offset and
 * opposite directions.  *c = the offset (numeric), *orient = +1 if a->b runs
 * upward (a at -iInf, b at +iInf), -1 if downward. */
static bool is_vertical_line(Expr* a, Expr* b, double* c, int* orient) {
    Expr* ca = NULL; Expr* cb = NULL; int da = 0, db = 0;
    if (!vline_endpoint(a, &ca, &da)) return false;
    if (!vline_endpoint(b, &cb, &db)) { expr_free(ca); return false; }
    double ra, ia, rb, ib;
    bool ok = res_reim(ca, &ra, &ia) && res_reim(cb, &rb, &ib) &&
              fabs(ra - rb) < RES_TOL * (1.0 + fabs(ra)) && da == -db && da != 0;
    expr_free(ca); expr_free(cb);
    if (!ok) return false;
    *c = ra;
    *orient = (da < 0) ? +1 : -1;   /* a at -iInf, b at +iInf -> upward -> +2 Pi i */
    return true;
}

/* Mellin-Barnes: F(s) = const * Gamma[A + B s] * X^(P + Q s), B a positive
 * numeric, closed to the LEFT.  Gamma[A+Bs] has poles at s = -(A+k)/B, k>=0,
 * with residue (1/B)(-1)^k/k!; the integral = orient * 2 Pi i * Sum_k of the
 * full residue, a series Sum closes to the inverse-Mellin closed form
 * (Gamma[s] x^-s -> 2 Pi i e^-x).  Declines if the integrand is not of this shape
 * or the series does not close.  Borrows f, s. */
static Expr* residue_family_mellin_barnes(Expr* f, Expr* s, double c, int orient) {
    Expr** fac; size_t nf; Expr* one[1];
    if (head_name_is(f, "Times")) { fac = f->data.function.args; nf = f->data.function.arg_count; }
    else { one[0] = f; fac = one; nf = 1; }

    Expr* gammaArg = NULL; Expr* Xbase = NULL; Expr* powExp = NULL;
    ExprVec constf; ev_init(&constf);
    bool bad = false;
    for (size_t i = 0; i < nf && !bad; i++) {
        Expr* t = fac[i];
        if (!contains_symbol(t, s)) { ev_push(&constf, expr_copy(t)); continue; }
        if (head_name_is(t, "Gamma") && t->data.function.arg_count == 1 && !gammaArg) {
            gammaArg = expr_copy(t->data.function.args[0]);
        } else if (head_name_is(t, "Power") && t->data.function.arg_count == 2 &&
                   !contains_symbol(t->data.function.args[0], s) && !Xbase) {
            Xbase  = expr_copy(t->data.function.args[0]);
            powExp = expr_copy(t->data.function.args[1]);
        } else { bad = true; }
    }
    if (bad || !gammaArg || !Xbase || !powExp) {
        if (gammaArg) expr_free(gammaArg);
        if (Xbase) expr_free(Xbase);
        if (powExp) expr_free(powExp);
        ev_free(&constf); return NULL;
    }

    /* A = gammaArg /. s->0, B = d/ds gammaArg (constant for an affine argument);
     * P, Q likewise for the power exponent. */
    Expr* zero = mk_int(0);
    Expr* A = eval_take(mk_fn2("ReplaceAll", expr_copy(gammaArg), mk_fn2("Rule", expr_copy(s), expr_copy(zero))));
    Expr* B = eval_take(mk_fn2("D", expr_copy(gammaArg), expr_copy(s)));
    Expr* P = eval_take(mk_fn2("ReplaceAll", expr_copy(powExp), mk_fn2("Rule", expr_copy(s), expr_copy(zero))));
    Expr* Q = eval_take(mk_fn2("D", expr_copy(powExp), expr_copy(s)));
    expr_free(zero); expr_free(gammaArg); expr_free(powExp);
    double Bv;
    bool okB = B && !contains_symbol(B, s) && A && !contains_symbol(A, s) &&
               P && !contains_symbol(P, s) && Q && !contains_symbol(Q, s) &&
               numeric_double(B, &Bv) && Bv > 0.0;
    double Av;
    /* Rightmost left-pole at s = -A/B must lie to the LEFT of the contour c. */
    if (okB && numeric_double(A, &Av) && !(c > -Av / Bv - RES_TOL)) okB = false;
    if (!okB) {
        if (A) expr_free(A);
        if (B) expr_free(B);
        if (P) expr_free(P);
        if (Q) expr_free(Q);
        expr_free(Xbase); ev_free(&constf); return NULL;
    }

    /* const = Product of the s-free factors. */
    Expr* cst;
    if (constf.n == 0) cst = mk_int(1);
    else if (constf.n == 1) { cst = constf.v[0]; constf.v[0] = NULL; }
    else {
        Expr** ca = malloc(constf.n * sizeof(*ca));
        for (size_t i = 0; i < constf.n; i++) { ca[i] = constf.v[i]; constf.v[i] = NULL; }
        cst = eval_take(expr_new_function(mk_sym("Times"), ca, constf.n));
        free(ca);
    }
    ev_free(&constf);

    /* s_k = -(A+k)/B;  term = const * (1/B) * (-1)^k/k! * X^(P + Q s_k). */
    Expr* k = mk_sym(RES_K);
    Expr* sk = mk_fn2("Times", mk_int(-1),
                   mk_fn2("Times", mk_fn2("Plus", expr_copy(A), expr_copy(k)),
                          mk_fn2("Power", expr_copy(B), mk_int(-1))));
    Expr* expo = mk_fn2("Plus", expr_copy(P), mk_fn2("Times", expr_copy(Q), sk));
    Expr* term = mk_fn2("Times",
        mk_fn2("Times", cst, mk_fn2("Power", expr_copy(B), mk_int(-1))),
        mk_fn2("Times",
            mk_fn2("Times", mk_fn2("Power", mk_int(-1), expr_copy(k)),
                   mk_fn2("Power", mk_fn1("Factorial", expr_copy(k)), mk_int(-1))),
            mk_fn2("Power", expr_copy(Xbase), expo)));
    expr_free(A); expr_free(B); expr_free(P); expr_free(Q); expr_free(Xbase);

    Expr* spec = expr_new_function(mk_sym("List"),
                     (Expr*[]){ expr_copy(k), mk_int(0), mk_sym(SYM_Infinity) }, 3);
    Expr* S = eval_take(mk_fn2("Sum", term, spec));
    expr_free(k);
    if (!S) return NULL;

    /* value = orient * 2 Pi i * S. */
    Expr* two_pi_i = mk_fn2("Times", mk_int(2 * orient),
                         mk_fn2("Times", mk_sym(SYM_Pi), mk_sym(SYM_I)));
    Expr* value = ev1("Simplify", mk_fn2("Times", two_pi_i, S));
    if (!value) return NULL;
    /* The series must have closed (no residual Sum) and eliminated s. */
    if (contains_symbol(value, s) || contains_head(value, "Sum")) {
        expr_free(value); return NULL;
    }
    return value;
}

/* Whole-line log-over-quadratic:  Integrate[C Log[A + x^2]/(D + x^2), {x,-Inf,
 * Inf}] = C (2 Pi / Sqrt[D]) Log[Sqrt[A] + Sqrt[D]]  for A, D > 0  (Gradshteyn-
 * Ryzhik 4.296; via Feynman differentiation w.r.t. the log parameter:
 * d/dA I = C Int 1/((A+x^2)(D+x^2)) = C Pi/(Sqrt[A] Sqrt[D](Sqrt[A]+Sqrt[D])),
 * integrated in Sqrt[A]).  The log argument must be monic in x^2 and the
 * denominator a quadratic with no linear term; a leading denominator coefficient
 * folds into C.  The even-fold half-line path reaches this through
 * residue_half_line, so it also closes Integrate[Log[1+x^2]/(1+x^2),{x,0,Inf}]
 * = Pi Log[2].  (A real root of the log argument -- Log[Abs[x-a]] -- is a
 * separate case handled upstream, not here.) */
static Expr* residue_family_logquad(Expr* f, Expr* x, Expr* a, Expr* b) {
    if (!is_neg_pos_infinity(a, b) || !f) return NULL;
    Expr** fac; size_t nf; Expr* one[1];
    if (head_name_is(f, "Times")) { fac = f->data.function.args; nf = f->data.function.arg_count; }
    else { one[0] = f; fac = one; nf = 1; }

    Expr* logarg = NULL;                 /* g in a sole Log[g] factor */
    Expr* rest[32]; size_t nrest = 0;
    for (size_t i = 0; i < nf; i++) {
        Expr* fe = fac[i];
        if (!logarg && head_name_is(fe, "Log") && fe->data.function.arg_count == 1) {
            logarg = fe->data.function.args[0]; continue;
        }
        if (nrest < 32) rest[nrest++] = fe;
    }
    if (!logarg || !contains_symbol(logarg, x)) return NULL;

    /* Log argument must be A + x^2 (monic, no linear term), A > 0. */
    Expr* gc2 = poly_coeff(logarg, x, 2);
    Expr* gc1 = poly_coeff(logarg, x, 1);
    Expr* gc0 = poly_coeff(logarg, x, 0);
    bool gmonic = gc2 && gc2->type == EXPR_INTEGER && gc2->data.integer == 1 &&
                  gc1 && gc1->type == EXPR_INTEGER && gc1->data.integer == 0 &&
                  gc0 && !contains_symbol(gc0, x);
    if (gc1) expr_free(gc1);
    if (gc2) expr_free(gc2);
    if (!gmonic) { if (gc0) expr_free(gc0); return NULL; }
    Expr* A = gc0;                        /* a^2 */

    /* The rest must be C / (E x^2 + D): numerator x-free, denominator a quadratic
     * with no linear term. */
    Expr* Rrest;
    if (nrest == 0) Rrest = mk_int(1);
    else if (nrest == 1) Rrest = expr_copy(rest[0]);
    else {
        Expr** cps = malloc(nrest * sizeof(Expr*));
        for (size_t i = 0; i < nrest; i++) cps[i] = expr_copy(rest[i]);
        Rrest = expr_new_function(mk_sym("Times"), cps, nrest);
        free(cps);
    }
    Expr* P; Expr* Q;
    if (!res_num_den(Rrest, &P, &Q)) { expr_free(Rrest); expr_free(A); return NULL; }
    expr_free(Rrest);
    Expr* qc2 = poly_coeff(Q, x, 2);
    Expr* qc1 = poly_coeff(Q, x, 1);
    Expr* qc0 = poly_coeff(Q, x, 0);
    bool qok = res_polyq(P, x) && !contains_symbol(P, x) &&
               qc2 && !contains_symbol(qc2, x) &&
               qc1 && qc1->type == EXPR_INTEGER && qc1->data.integer == 0 &&
               qc0 && !contains_symbol(qc0, x) && contains_symbol(Q, x);
    expr_free(Q); if (qc1) expr_free(qc1);
    if (!qok) { expr_free(P); if (qc2) expr_free(qc2); if (qc0) expr_free(qc0); expr_free(A); return NULL; }

    /* b^2 = qc0/qc2 ; C_eff = P/qc2 ; a = Sqrt[A], b = Sqrt[b^2]. */
    Expr* b2   = eval_take(mk_fn2("Times", expr_copy(qc0), mk_fn2("Power", expr_copy(qc2), mk_int(-1))));
    Expr* Ceff = eval_take(mk_fn2("Times", P, mk_fn2("Power", expr_copy(qc2), mk_int(-1))));  /* consumes P */
    expr_free(qc2); expr_free(qc0);

    /* Require A > 0 and b^2 > 0 (so a = Sqrt[A], b = Sqrt[b^2] are real positive). */
    Expr* Ac = expr_copy(A); bool Apos = res_region_pos(Ac); expr_free(Ac);
    Expr* b2c = expr_copy(b2); bool bpos = res_region_pos(b2c); expr_free(b2c);
    if (!Apos || !bpos) { expr_free(A); expr_free(b2); expr_free(Ceff); return NULL; }

    Expr* aroot = mk_fn1("Sqrt", A);          /* consumes A */
    Expr* broot = mk_fn1("Sqrt", b2);         /* consumes b2 */
    /* value = Ceff (2 Pi / broot) Log[aroot + broot]. */
    Expr* val = eval_take(mk_fn2("Times", Ceff,
                    mk_fn2("Times",
                        mk_fn2("Times", mk_int(2), mk_fn2("Times", mk_sym(SYM_Pi),
                               mk_fn2("Power", expr_copy(broot), mk_int(-1)))),
                        mk_fn1("Log", mk_fn2("Plus", aroot, broot)))));
    if (!val) return NULL;
    Expr* out = g_inst ? ev1("Simplify", val) : ev1("Simplify", ev1("ComplexExpand", val));
    if (!out) return NULL;
    double vv, re, im;
    if (contains_symbol(out, x) ||
        !(res_is_real_scalar(out, x, &vv) || res_is_finite_scalar(out, x, &re, &im))) {
        expr_free(out); return NULL;
    }
    return out;
}

/* The family dispatch for one interval shape (the body of integrate_residue_try,
 * factored out so res_verify_regions can re-run it at another instantiation). */
/* Run one family; when it declines without a divergence verdict, its logged
 * classification decisions are rolled back (only the decisions behind the
 * returned value, or behind a divergence claim, are certified). */
#define RES_TRY(call) do {                                                    \
        if (!value) {                                                         \
            size_t dec0_ = g_ndec;                                            \
            bool dv0_ = diverges && *diverges;                                \
            value = (call);                                                   \
            if (!value && (dv0_ || !(diverges && *diverges)))                 \
                res_dec_rollback(dec0_);                                      \
        }                                                                     \
    } while (0)

static Expr* residue_dispatch(Expr* f, Expr* x, Expr* a, Expr* b, bool* diverges) {
    Expr* value = NULL;
    double vlc; int vlo;
    if (is_vertical_line(a, b, &vlc, &vlo)) {
        /* Mellin-Barnes / Bromwich vertical line s = c +/- i Infinity. */
        RES_TRY(residue_family_mellin_barnes(f, x, vlc, vlo));
    } else if (is_full_period(a, b)) {
        /* Full period (0,2Pi)/(-Pi,Pi): unit-circle trig-substitution family,
         * then the parametrized-contour family for transcendental integrands
         * (essential singularities) that are not rational in z = Exp[I x]. */
        RES_TRY(residue_family_trig(f, x, a, b, diverges));
        if (!(diverges && *diverges))
            RES_TRY(residue_family_contour_param(f, x, a, b, diverges));
    } else if (is_pm1_interval(a, b)) {
        /* Finite interval (-1,1) with the Chebyshev weight 1/Sqrt[1-x^2]. */
        RES_TRY(residue_family_chebyshev_weight(f, x, a, b, diverges));
    } else if (is_neg_pos_infinity(a, b)) {
        /* Whole line: the Gaussian / shifted-rectangle (entire E^(quadratic)
         * kernel) first -- it is gated tightly on an exponential of x and short-
         * circuits the non-elementary antiderivative search that otherwise spins.
         * Then Fourier/Jordan if a trig/exp kernel is present, the quasi-periodic
         * (rectangular-contour) family, else rational. */
        RES_TRY(residue_family_gaussian(f, x, a, b));
        RES_TRY(residue_family_fourier(f, x, a, b));
        RES_TRY(residue_family_logquad(f, x, a, b));
        RES_TRY(residue_family_fourier_sum(f, x, a, b));
        RES_TRY(residue_family_rectangular(f, x, a, b));
        RES_TRY(residue_family_hyperbolic_strip(f, x, a, b));
        RES_TRY(residue_family_rational(f, x, a, b, diverges));
    } else if (is_zero_pos_infinity(a, b)) {
        /* Half-line [0,Inf): the hyperbolic-kernel table FIRST -- the Sinh/Csch
         * members are otherwise unrecognised and fall through to a
         * non-terminating antiderivative search (x Sin/Cosh^2) or the symbolic-
         * parameter keyhole-log grind (x/Sinh), both of which hang.  Then even
         * symmetry (exact), the keyhole/Mellin (branch-power / log) and sector
         * (1/(1+x^n)) families. */
        RES_TRY(residue_family_hyperbolic_halfline(f, x, a, b));
        RES_TRY(residue_family_rational_halfline_pv(f, x, a, b));
        RES_TRY(residue_half_line(f, x, a, b, diverges));
        RES_TRY(residue_family_mellin_log(f, x, a, b));
        RES_TRY(residue_family_mellin(f, x, a, b));
        RES_TRY(residue_family_sector(f, x, a, b));
        RES_TRY(residue_family_mellin_power(f, x, a, b));
        RES_TRY(residue_family_beta(f, x, a, b));
    }

    return value;
}
#undef RES_TRY

/* residue_dispatch whose classification log is certified over `region`
 * (borrowed): a value or divergence verdict resting on a decision neither
 * certificate covers is withdrawn (*uncert set).  The log is left as found. */
static Expr* res_dispatch_cert(Expr* f, Expr* x, Expr* a, Expr* b, bool* diverges,
                               Expr* region, bool* uncert) {
    size_t d0 = g_ndec;
    if (uncert) *uncert = false;
    Expr* v = residue_dispatch(f, x, a, b, diverges);
    if ((v || (diverges && *diverges)) && g_ndec > d0 && !res_certify(f, x, region, d0)) {
        if (v) { expr_free(v); v = NULL; }
        if (diverges) *diverges = false;
        if (uncert) *uncert = true;
    }
    res_dec_rollback(d0);
    return v;
}

/* residue_dispatch as a comparison oracle only (its decisions not logged). */
static Expr* res_dispatch_probe(Expr* f, Expr* x, Expr* a, Expr* b, bool* diverges) {
    size_t d0 = g_ndec;
    Expr* v = residue_dispatch(f, x, a, b, diverges);
    res_dec_rollback(d0);
    return v;
}

/* The symbolic-parameter frame of the outermost integrate_residue_try,
 * set aside while a FRESH Integrate runs (a boundary integral p = c of a
 * split): the nested call must build its own instantiation, assumptions and
 * certificate log, not classify at the outer frame's sample point. */
typedef struct {
    Expr* inst; Expr* assume; bool all_pos, coupled, complex_inst;
    ParamBound bounds[16]; size_t nbounds;
    ResDecision* dec; size_t ndec, capdec;
    Expr* cc_pred[RES_CERT_CACHE]; Expr* cc_region[RES_CERT_CACHE];
    bool cc_ok[RES_CERT_CACHE]; size_t ncc;
} ResFrame;

static void res_frame_push(ResFrame* fr) {
    fr->inst = g_inst; fr->assume = g_assume; fr->all_pos = g_all_pos;
    fr->coupled = g_coupled; fr->complex_inst = g_complex_inst;
    fr->nbounds = g_nbounds;
    memcpy(fr->bounds, g_bounds, sizeof(g_bounds));
    fr->dec = g_dec; fr->ndec = g_ndec; fr->capdec = g_capdec;
    memcpy(fr->cc_pred, g_cc_pred, sizeof(g_cc_pred));
    memcpy(fr->cc_region, g_cc_region, sizeof(g_cc_region));
    memcpy(fr->cc_ok, g_cc_ok, sizeof(g_cc_ok));
    fr->ncc = g_ncc;
    g_inst = NULL; g_assume = NULL; g_all_pos = false; g_coupled = false;
    g_complex_inst = false; g_nbounds = 0;
    g_dec = NULL; g_ndec = 0; g_capdec = 0;
    g_ncc = 0;
}

static void res_frame_pop(ResFrame* fr) {
    res_dec_rollback(0);
    res_cert_cache_clear();
    g_inst = fr->inst; g_assume = fr->assume; g_all_pos = fr->all_pos;
    g_coupled = fr->coupled; g_complex_inst = fr->complex_inst;
    g_nbounds = fr->nbounds;
    memcpy(g_bounds, fr->bounds, sizeof(g_bounds));
    g_dec = fr->dec; g_ndec = fr->ndec; g_capdec = fr->capdec;
    memcpy(g_cc_pred, fr->cc_pred, sizeof(g_cc_pred));
    memcpy(g_cc_region, fr->cc_region, sizeof(g_cc_region));
    memcpy(g_cc_ok, fr->cc_ok, sizeof(g_cc_ok));
    g_ncc = fr->ncc;
}

/* A fresh, Quiet Integrate[f0, {x, a, b}, Assumptions -> as] (all consumed but
 * x, a, b) run outside the current symbolic-parameter frame. */
static Expr* res_fresh_integrate(Expr* f0, Expr* x, Expr* a, Expr* b, Expr* as) {
    ResFrame fr;
    res_frame_push(&fr);
    Expr* opt = mk_fn2("Rule", mk_sym("Assumptions"), as);
    Expr* i0 = eval_take(mk_fn1("Quiet",
                   expr_new_function(mk_sym("Integrate"),
                       (Expr*[]){ f0, mk_fn3("List", expr_copy(x), expr_copy(a),
                                             expr_copy(b)), opt }, 3)));
    res_frame_pop(&fr);
    return i0;
}

/* Symbolic-parameter soundness check.  The families classify each pole at ONE
 * representative point of the assumed region and keep the matching symbolic
 * residues.  That is only valid while every symbolic root expression keeps
 * naming the same physical root, and a radical root expression does not: for
 * 1/(1 + 2 a x^2 + b x^4) the roots Sqrt[(-a +- Sqrt[a^2 - b])/b] trade places
 * across a^2 = b, a curve inside a > 0, b > 0.  So the poles classified at
 * (a, b) = (1.32, 2.74) gave a closed form that is wrong wherever a^2 > b
 * (Mathar M6968: 2.36 instead of 0.924).  Re-derive the value with the poles
 * classified at a few other generic points of the same region and require the
 * closed form to agree there; a disagreement means the classification does not
 * extend over the region and the value is withdrawn.  Each comparison is the
 * residue theorem evaluated twice -- still no numeric quadrature.  A point at
 * which no family closes proves nothing either way and is skipped. */
static bool res_verify_regions(Expr* value, Expr* f, Expr* x, Expr* a, Expr* b,
                               Expr* assumptions) {
    if (!value || g_coupled || !g_inst) return true;
    bool ok = true;
    Expr* saved = g_inst;
    for (size_t variant = 1; variant <= 3 && ok; variant++) {
        Expr* alt = build_instantiation_v(f, x, assumptions, variant);
        if (!alt) continue;
        g_inst = alt;
        bool d2 = false;
        Expr* v2 = res_dispatch_probe(f, x, a, b, &d2);
        if (v2) {
            Expr* n1 = apply_inst(value);
            Expr* n2 = apply_inst(v2);
            double r1, i1, r2, i2;
            if (n1 && n2 && res_reim(n1, &r1, &i1) && res_reim(n2, &r2, &i2)) {
                double scale = 1.0 + fabs(r2) + fabs(i2);
                if (fabs(r1 - r2) > 1e-7 * scale || fabs(i1 - i2) > 1e-7 * scale) ok = false;
            }
            if (n1) expr_free(n1);
            if (n2) expr_free(n2);
            expr_free(v2);
        }
        g_inst = saved;
        expr_free(alt);
    }
    g_inst = saved;
    return ok;
}

/* -------------------------------------------------------------------------
 * Sign-orthant split for real parameters of undetermined sign.
 *
 * The families read every half-plane / closure decision off ONE point of the
 * assumed region.  res_verify_regions re-derives the value at further points
 * of the same per-parameter intervals, but it cannot see a parameter whose
 * sign the assumptions leave open: Element[xi, Reals] (Fourier frequency) or
 * a != 0 && Element[a, Reals] (pole +/- I a) put the representative point in
 * one sign orthant, and the closure chosen there -- the upper half-plane for
 * xi > 0 -- was returned for the whole line.  Integrate[E^(I x xi)/(a^2+x^2),
 * {x,-Infinity,Infinity}, Assumptions -> Re[a] > 0 && Element[xi, Reals]]
 * gave Pi E^(a xi)/a, wrong for every xi > 0 (G&R 17.23.14, 3.354.5).
 *
 * The sign of such a parameter is exactly what can flip a closure, so the
 * region is cut into its sign orthants.  In each feasible orthant two points
 * (FindInstance) are classified afresh and the residue value re-derived there;
 * the original closed form is kept when it agrees at every point, otherwise
 * the answer is the Piecewise of the per-orthant closed forms (each checked at
 * its second point).  On a boundary p = 0 the integrand is a different
 * integral (no oscillation, a coalesced pole) and is integrated as such.  An
 * orthant whose feasibility FindInstance cannot decide, or in which no family
 * closes, withdraws the value: a region the answer has not been derived on is
 * not covered by it.
 * ---------------------------------------------------------------------- */

/* True iff `fact` states that the symbol `sym` is real: Element[sym, dom] for
 * a real domain (or Element[{.., sym, ..}, dom]), or a real inequality whose
 * only free symbol is sym (sym > 0, t^2 < Pi^2) with no Re/Im/Abs/Arg inside
 * -- an order relation between expressions in sym alone makes sym real. */
static bool res_fact_symbols_only(const Expr* e, const char* sym, bool* saw) {
    if (!e) return true;
    if (e->type == EXPR_SYMBOL) {
        if (e->data.symbol.name == sym) { *saw = true; return true; }
        double tmp;
        return numeric_double((Expr*)e, &tmp);
    }
    if (e->type != EXPR_FUNCTION) return true;
    if (head_name_is(e, "Re") || head_name_is(e, "Im") ||
        head_name_is(e, "Abs") || head_name_is(e, "Arg") ||
        head_name_is(e, "Conjugate")) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!res_fact_symbols_only(e->data.function.args[i], sym, saw)) return false;
    return true;
}
static bool res_param_known_real(const char* sym, const Expr* fact) {
    if (!fact || fact->type != EXPR_FUNCTION) return false;
    size_t ac = fact->data.function.arg_count;
    if (head_name_is(fact, "And") || head_name_is(fact, "List")) {
        for (size_t i = 0; i < ac; i++)
            if (res_param_known_real(sym, fact->data.function.args[i])) return true;
        return false;
    }
    if (head_name_is(fact, "Element") && ac == 2) {
        const Expr* dom = fact->data.function.args[1];
        if (!(dom->type == EXPR_SYMBOL &&
              (dom->data.symbol.name == SYM_Reals ||
               dom->data.symbol.name == SYM_Integers ||
               dom->data.symbol.name == SYM_Rationals ||
               dom->data.symbol.name == SYM_Primes))) return false;
        const Expr* v = fact->data.function.args[0];
        if (v->type == EXPR_SYMBOL) return v->data.symbol.name == sym;
        if (head_name_is(v, "List") || head_name_is(v, "Alternatives")) {
            for (size_t i = 0; i < v->data.function.arg_count; i++) {
                const Expr* w = v->data.function.args[i];
                if (w->type == EXPR_SYMBOL && w->data.symbol.name == sym) return true;
            }
        }
        return false;
    }
    static const char* rel[] = { "Less", "LessEqual", "Greater", "GreaterEqual",
                                 "Inequality" };
    for (size_t k = 0; k < sizeof(rel) / sizeof(rel[0]); k++) {
        if (!head_name_is(fact, rel[k])) continue;
        bool saw = false;
        for (size_t i = 0; i < ac; i++) {
            const Expr* t = fact->data.function.args[i];
            if (k == 4 && (i & 1)) continue;          /* Inequality's operators */
            if (!res_fact_symbols_only(t, sym, &saw)) return false;
        }
        return saw;
    }
    return false;
}

/* v1 and v2 agree numerically at the current instantiation g_inst. */
static bool res_agree_here(Expr* v1, Expr* v2) {
    Expr* n1 = apply_inst(v1);
    Expr* n2 = apply_inst(v2);
    double r1, i1, r2, i2;
    bool ok = n1 && n2 && res_reim(n1, &r1, &i1) && res_reim(n2, &r2, &i2);
    if (ok) {
        double scale = 1.0 + fabs(r2) + fabs(i2);
        ok = fabs(r1 - r2) <= 1e-7 * scale && fabs(i1 - i2) <= 1e-7 * scale;
    }
    if (n1) expr_free(n1);
    if (n2) expr_free(n2);
    return ok;
}

#define RES_SPLIT_MAX 3

/* assumptions with every Element[_, dom] conjunct replaced by True. */
static Expr* res_drop_domain_facts(const Expr* e) {
    if (head_name_is(e, "Element")) return mk_sym("True");
    if (head_name_is(e, "And")) {
        size_t n = e->data.function.arg_count;
        Expr** a = malloc(n * sizeof(Expr*));
        for (size_t i = 0; i < n; i++) a[i] = res_drop_domain_facts(e->data.function.args[i]);
        Expr* r = eval_take(expr_new_function(mk_sym("And"), a, n));
        free(a);
        return r;
    }
    return expr_copy((Expr*)e);
}

/* Two points of sign orthant `o` (bit k set: parameter S[k] < 0, clear: > 0)
 * of the assumed region, as a List of instantiations; {} when the orthant is
 * empty; NULL when that cannot be decided.  Generic points of the absorbed
 * per-parameter intervals come first -- the same irrational-fraction picks
 * the main instantiation uses, so an exponent never lands on an integer where
 * a family's closed form has a removable pole (x^a/(1+x)^3 at a = 1) -- and
 * are kept only if the assumptions hold there.  A coupled region falls back
 * to FindInstance. */
static Expr* res_orthant_points(const ParamBound* pb, size_t np, const size_t* S,
                                size_t ns, size_t o, Expr* assumptions,
                                Expr* vars, Expr* cond) {
    Expr* pts[2] = { NULL, NULL };
    bool generic_ok = true;
    for (size_t j = 0; j < 2 && generic_ok; j++) {
        Expr** rules = malloc(np * sizeof(*rules));
        for (size_t i = 0; i < np; i++) {
            double lo = pb[i].lo, hi = pb[i].hi;
            for (size_t k = 0; k < ns; k++)
                if (S[k] == i) {
                    if ((o >> k) & 1) { if (hi > 0.0) hi = 0.0; }
                    else              { if (lo < 0.0) lo = 0.0; }
                }
            double v = pick_representative(lo, hi, i + 3 * j + 1);
            rules[i] = mk_fn2("Rule", mk_sym(pb[i].sym), expr_new_real(v));
        }
        pts[j] = expr_new_function(mk_sym("List"), rules, np);
        free(rules);
        Expr* holds = eval_take(mk_fn2("ReplaceAll",
                          mk_fn2("And", expr_copy(assumptions), expr_copy(cond)),
                          expr_copy(pts[j])));
        generic_ok = holds && holds->type == EXPR_SYMBOL &&
                     holds->data.symbol.name == SYM_True;
        if (holds) expr_free(holds);
    }
    if (generic_ok)
        return expr_new_function(mk_sym("List"), pts, 2);
    for (size_t j = 0; j < 2; j++) if (pts[j]) expr_free(pts[j]);
    Expr* fi = eval_take(mk_fn3("FindInstance",
                                mk_fn2("And", expr_copy(assumptions), expr_copy(cond)),
                                expr_copy(vars), mk_int(2)));
    if (fi && head_name_is(fi, "List")) return fi;
    /* Undecided.  The real relaxation (domain conjuncts Element[p, Integers]
     * etc. dropped) contains the region, so if it is empty the orthant is:
     * n >= m + 1 && m >= 0 && n < 0 has no real point. */
    Expr* relaxed = res_drop_domain_facts(assumptions);
    Expr* fr = eval_take(expr_new_function(mk_sym("FindInstance"),
                   (Expr*[]){ mk_fn2("And", relaxed, expr_copy(cond)),
                              expr_copy(vars), mk_sym("Reals") }, 3));
    if (fr && head_name_is(fr, "List") && fr->data.function.arg_count == 0) {
        if (fi) expr_free(fi);
        return fr;                                   /* {}: empty orthant */
    }
    if (fr) expr_free(fr);
    return fi;
}

/* Consumes `value`; returns the value (unchanged, or the Piecewise of the
 * per-orthant forms), or NULL to decline.  Runs at the frame that built the
 * instantiation, with g_inst/g_assume set. */
static Expr* res_sign_split(Expr* value, Expr* f, Expr* x, Expr* a, Expr* b,
                            Expr* assumptions) {
    if (!assumptions) return value;
    ParamBound pb[16];
    size_t np = collect_params(f, x, pb, 16, 0);
    absorb_fact(pb, np, assumptions);
    size_t S[RES_SPLIT_MAX], ns = 0;
    for (size_t i = 0; i < np; i++) {
        if (!(pb[i].lo < 0.0 && pb[i].hi > 0.0)) continue;   /* sign is pinned */
        if (!res_param_known_real(pb[i].sym, assumptions)) continue;
        if (ns == RES_SPLIT_MAX) return value;   /* too many: unchanged */
        S[ns++] = i;
    }
    if (ns == 0) return value;

    Expr** vs = malloc(np * sizeof(*vs));
    for (size_t i = 0; i < np; i++) vs[i] = mk_sym(pb[i].sym);
    Expr* vars = expr_new_function(mk_sym("List"), vs, np);
    free(vs);

    Expr* saved_inst = g_inst;
    bool saved_coupled = g_coupled;
    g_coupled = true;                 /* FindInstance points, not intervals */
    size_t north = (size_t)1 << ns;
    Expr** arm_val  = calloc(north, sizeof(Expr*));
    Expr** arm_cond = calloc(north, sizeof(Expr*));
    bool* infeasible = calloc(north, sizeof(bool));
    bool single = true, fail = false;

    for (size_t o = 0; o < north && !fail; o++) {
        Expr** cj = malloc(ns * sizeof(Expr*));
        for (size_t k = 0; k < ns; k++)
            cj[k] = mk_fn2(((o >> k) & 1) ? "Less" : "Greater",
                           mk_sym(pb[S[k]].sym), mk_int(0));
        Expr* cond = ns == 1 ? cj[0] : expr_new_function(mk_sym("And"), cj, ns);
        free(cj);
        Expr* fi = res_orthant_points(pb, np, S, ns, o, assumptions, vars, cond);
        if (getenv("RES_SPLIT_DEBUG")) fprintf(stderr, "split o=%zu fi=%s n=%zu\n", o, fi ? (head_name_is(fi, "List") ? "List" : "other") : "NULL", fi && head_name_is(fi,"List") ? fi->data.function.arg_count : 0);
        if (!fi || !head_name_is(fi, "List")) { fail = true; }      /* undecided */
        else if (fi->data.function.arg_count == 0) { infeasible[o] = true; }
        else {
            for (size_t j = 0; j < fi->data.function.arg_count && !fail; j++) {
                g_inst = fi->data.function.args[j];
                bool d2 = false;
                Expr* oreg = mk_fn2("And", expr_copy(assumptions), expr_copy(cond));
                Expr* vj = res_dispatch_cert(f, x, a, b, &d2, oreg, NULL);
                expr_free(oreg);
                if (getenv("RES_SPLIT_DEBUG")) { fprintf(stderr, "split o=%zu j=%zu vj=%s agree=%d\n", o, j, vj ? "ok" : "NULL", vj && value ? res_agree_here(value, vj) : -1); }
                if (!vj) { fail = true; break; }
                if (!value || !res_agree_here(value, vj)) single = false;
                if (!arm_val[o]) {
                    /* The families hand back an unevaluated assembly; the arm
                     * is stored as a value (Piecewise holds its arms). */
                    Expr* ve = evaluate(vj);
                    expr_free(vj);
                    arm_val[o] = ve;
                    arm_cond[o] = expr_copy(cond);
                }
                else {
                    if (!res_agree_here(arm_val[o], vj)) fail = true;
                    expr_free(vj);
                }
            }
            g_inst = saved_inst;
        }
        if (fi) expr_free(fi);
        expr_free(cond);
    }
    g_inst = saved_inst;
    g_coupled = saved_coupled;

    Expr* out = NULL;
    if (fail) {
        out = NULL;
    } else if (single) {
        out = value; value = NULL;
    } else {
        /* Piecewise[{{v_o, cond_o}..., {I_p, p == 0}...}, I_last]: the strict
         * orthants, then the boundary integrals p = 0, the last as default. */
        size_t narms = 0;
        Expr** arms = malloc((north + ns) * sizeof(Expr*));
        for (size_t o = 0; o < north; o++) {
            if (!arm_val[o]) continue;
            /* Orthants with the same closed form share one arm.  A sign is
             * dropped from the arm's condition when flipping it never leaves
             * the group (or lands in an infeasible orthant): p > 0 && a > 0 ||
             * p > 0 && a < 0 is p > 0. */
            bool* in = calloc(north, sizeof(bool));
            in[o] = true;
            for (size_t q = o + 1; q < north; q++)
                if (arm_val[q] && expr_eq(arm_val[q], arm_val[o])) {
                    in[q] = true;
                    expr_free(arm_val[q]); arm_val[q] = NULL;
                }
            size_t dc = 0;                      /* don't-care sign bits */
            for (size_t k = 0; k < ns; k++) {
                bool free_k = true;
                for (size_t q = 0; q < north && free_k; q++)
                    if (in[q] && !in[q ^ ((size_t)1 << k)] &&
                        !infeasible[q ^ ((size_t)1 << k)]) free_k = false;
                if (free_k) dc |= (size_t)1 << k;
            }
            Expr** ors = malloc(north * sizeof(Expr*));
            size_t nor = 0;
            bool* seen = calloc(north, sizeof(bool));
            for (size_t q = 0; q < north; q++) {
                if (!in[q] || seen[q & ~dc]) continue;
                seen[q & ~dc] = true;
                Expr* cj[RES_SPLIT_MAX];
                size_t ncj = 0;
                for (size_t k = 0; k < ns; k++)
                    if (!(dc & ((size_t)1 << k)))
                        cj[ncj++] = mk_fn2(((q >> k) & 1) ? "Less" : "Greater",
                                           mk_sym(pb[S[k]].sym), mk_int(0));
                ors[nor++] = ncj == 0 ? mk_sym("True")
                           : ncj == 1 ? cj[0]
                           : expr_new_function(mk_sym("And"), cj, ncj);
            }
            free(seen); free(in);
            for (size_t q = 0; q < north; q++)
                if (arm_cond[q] && (q == o || !arm_val[q])) {
                    expr_free(arm_cond[q]); arm_cond[q] = NULL;
                }
            Expr* c = nor == 1 ? ors[0]
                    : expr_new_function(mk_sym("Or"), ors, nor);
            free(ors);
            /* The same sound cleanup the unsplit value gets, under the arm's
             * own condition (Abs[a] -> a on a > 0, Sqrt[-a^2] -> I Abs[a]). */
            Expr* as_o = mk_fn2("And", expr_copy(assumptions), expr_copy(c));
            Expr* v = res_refine_final(arm_val[o], as_o);
            expr_free(as_o);
            arms[narms++] = mk_fn2("List", v, c);
            arm_val[o] = NULL;
        }
        /* Boundaries p = 0: integrate the boundary integrand on its own.
         * One that does not close (x/(a^2 + x^2) at xi = 0 diverges) is cut
         * out of the answer's region: ConditionalExpression[..., xi != 0]. */
        Expr* excl[RES_SPLIT_MAX];
        size_t nexcl = 0;
        for (size_t k = 0; k < ns; k++) {
            Expr* rule = mk_fn2("Rule", mk_sym(pb[S[k]].sym), mk_int(0));
            Expr* as0 = eval_take(mk_fn1("Simplify",
                            mk_fn2("ReplaceAll", expr_copy(assumptions), expr_copy(rule))));
            bool bnd_excluded = as0 && as0->type == EXPR_SYMBOL &&
                                as0->data.symbol.name == SYM_False;
            if (!bnd_excluded) {
                Expr* f0 = eval_take(mk_fn2("ReplaceAll", expr_copy(f), expr_copy(rule)));
                /* Quiet: an internal probe -- a divergent boundary must not
                 * surface Integrate::idiv for the integral actually asked. */
                Expr* i0 = res_fresh_integrate(f0, x, a, b, expr_copy(as0));
                bool closed = i0 && !contains_head(i0, "Integrate") &&
                              !contains_head(i0, "DirectedInfinity") &&
                              !(i0->type == EXPR_SYMBOL &&
                                (i0->data.symbol.name == SYM_Indeterminate ||
                                 i0->data.symbol.name == SYM_ComplexInfinity));
                if (closed)
                    arms[narms++] = mk_fn2("List", i0,
                                    mk_fn2("Equal", mk_sym(pb[S[k]].sym), mk_int(0)));
                else {
                    if (i0) expr_free(i0);
                    excl[nexcl++] = mk_fn2("Unequal", mk_sym(pb[S[k]].sym), mk_int(0));
                }
            }
            if (as0) expr_free(as0);
            expr_free(rule);
        }
        if (narms == 0) {                 /* nothing derived anywhere */
            for (size_t k = 0; k < nexcl; k++) expr_free(excl[k]);
            free(arms);
            goto done;
        }
        /* Every point of the (conditioned) region falls in a derived orthant
         * or a closed boundary, so the last arm's condition is implied by the
         * failure of the others: it becomes the default. */
        Expr* last = arms[--narms];
        Expr* dval = expr_copy(last->data.function.args[0]);
        expr_free(last);
        Expr* pw;
        if (narms == 0) {
            free(arms);
            pw = dval;
        } else {
            Expr* lst = expr_new_function(mk_sym("List"), arms, narms);
            free(arms);
            pw = mk_fn2("Piecewise", lst, dval);
        }
        if (nexcl > 0) {
            Expr* cond = nexcl == 1 ? excl[0]
                       : expr_new_function(mk_sym("And"), excl, nexcl);
            pw = mk_fn2("ConditionalExpression", pw, cond);
        }
        out = eval_take(pw);
    }

done:
    for (size_t o = 0; o < north; o++) {
        if (arm_val[o])  expr_free(arm_val[o]);
        if (arm_cond[o]) expr_free(arm_cond[o]);
    }
    free(arm_val); free(arm_cond); free(infeasible);
    expr_free(vars);
    if (value) expr_free(value);
    return out;
}

/* -------------------------------------------------------------------------
 * Critical-value split along each parameter.
 *
 * res_verify_regions re-derives the value at a few generic points of the
 * per-parameter intervals, but those points come from one fixed list of
 * offsets (lo + 0.6 .. lo + 3.1 for a half-line a > 0), so a region in which
 * the enclosure differs is visited only if the list happens to land in it.
 * For x^2/(x^4 + (1 - 2 a) x^2 + a^2) (the rational form of
 * 1/(1 + (x - a/x)^2)) the roots are +-Sqrt[(2 a - 1 +- Sqrt[1 - 4 a])/2]: for
 * a > 1/4 the upper half-plane holds +Sqrt[(.. + ..)/2] and -Sqrt[(.. - ..)/2],
 * for a < 1/4 both +Sqrt[..] -- the symbolic labels of the enclosed poles
 * change at a = 1/4, where two poles collide.  Classifying at a = 1.3 and
 * returning that closed form for all a > 0 gave -4.44 at a = 1/8 (true: Pi).
 *
 * Where the labels can change is not a matter of sampling.  The roots of the
 * square-free pole polynomial Q(x; p) move continuously and stay distinct on
 * any parameter interval free of the zeros of disc_x(Q) lc_x(Q) -- poles
 * collide or escape to infinity only there; a pole of a real polynomial
 * reaches the real axis only by meeting its conjugate; and a pole reaches the
 * keyhole's cut endpoint x = 0 only where Q(0; p) = 0.  So the real zeros of
 *   crit(p) = disc_x(Q) lc_x(Q) [Q(0; p) on the half-line]
 * cut each parameter's interval into pieces.  The value is re-derived on every
 * piece (at two points, which must agree with each other); a piece whose
 * value differs from the returned one turns the answer into a Piecewise over
 * the pieces (one parameter) or withdraws it (several parameters: the cut is
 * then a hypersurface, of which only the slice through the representative
 * point was examined).  A piece on which the integral diverges is cut out with
 * ConditionalExpression, and each critical value is integrated on its own.
 * Rational pole polynomials only: a transcendental denominator (trig, keyhole
 * power) is left to res_verify_regions as before.
 * ---------------------------------------------------------------------- */

#define RES_CRIT_DEG 12   /* pole-polynomial degree gate (Discriminant cost) */
#define RES_CRIT_MAX 6    /* critical values per parameter                   */

/* crit(params) as above (owned, evaluated), or NULL when f has no polynomial
 * pole polynomial in x of modest degree, or crit vanishes identically. */
static Expr* res_critical_poly(Expr* f, Expr* x, bool half_line) {
    Expr* P; Expr* Q;
    if (!res_num_den(f, &P, &Q)) return NULL;
    expr_free(P);
    int d = res_degree(Q, x);
    if (d < 1 || d > RES_CRIT_DEG) { expr_free(Q); return NULL; }
    Expr* g  = eval_take(mk_fn2("PolynomialGCD", expr_copy(Q),
                                mk_fn2("D", expr_copy(Q), expr_copy(x))));
    Expr* sf = g ? eval_take(mk_fn1("Cancel", mk_fn2("Times", expr_copy(Q),
                                                     mk_fn2("Power", g, mk_int(-1)))))
                 : NULL;
    expr_free(Q);
    int ds = sf ? res_degree(sf, x) : -1;
    if (ds < 1) { if (sf) expr_free(sf); return NULL; }
    Expr* disc = ds == 1 ? mk_int(1)
               : eval_take(mk_fn2("Discriminant", expr_copy(sf), expr_copy(x)));
    Expr* lc = eval_take(mk_fn3("Coefficient", expr_copy(sf), expr_copy(x), mk_int(ds)));
    Expr* q0 = half_line
             ? eval_take(mk_fn2("ReplaceAll", expr_copy(sf),
                                mk_fn2("Rule", expr_copy(x), mk_int(0))))
             : mk_int(1);
    expr_free(sf);
    if (!disc || !lc || !q0) {
        if (disc) expr_free(disc);
        if (lc) expr_free(lc);
        if (q0) expr_free(q0);
        return NULL;
    }
    Expr* crit = eval_take(mk_fn3("Times", disc, lc, q0));
    if (!crit || contains_symbol(crit, x) ||
        (crit->type == EXPR_INTEGER && crit->data.integer == 0)) {
        if (crit) expr_free(crit);
        return NULL;
    }
    return crit;
}

/* The real zeros of crit_p (a polynomial in the single symbol p) strictly
 * inside (lo, hi), sorted, into exact[] (owned) / num[].  Returns the count,
 * or -1 when Solve cannot list them or there are more than RES_CRIT_MAX. */
static int res_crit_values(Expr* crit_p, const char* p, double lo, double hi,
                           Expr** exact, double* num) {
    Expr* ps = mk_sym(p);
    if (!contains_symbol(crit_p, ps)) { expr_free(ps); return 0; }
    if (!res_polyq(crit_p, ps)) { expr_free(ps); return -1; }
    Expr* sols = eval_take(mk_fn1("Quiet",
                     mk_fn3("Solve", mk_fn2("Equal", expr_copy(crit_p), mk_int(0)),
                            expr_copy(ps), mk_sym("Reals"))));
    if (!sols || !head_name_is(sols, "List")) {
        if (sols) expr_free(sols);
        expr_free(ps);
        return -1;
    }
    int n = 0;
    bool bad = false;
    for (size_t i = 0; i < sols->data.function.arg_count && !bad; i++) {
        Expr* v = solve_rhs(sols->data.function.args[i], ps);
        double d;
        if (!v || !numeric_double(v, &d)) { bad = true; break; }
        double tol = 1e-12 * (1.0 + fabs(d));
        if (!(d > lo + tol && d < hi - tol)) continue;
        bool dup = false;
        for (int j = 0; j < n; j++)
            if (fabs(num[j] - d) <= 1e-10 * (1.0 + fabs(d))) { dup = true; break; }
        if (dup) continue;
        if (n == RES_CRIT_MAX) { bad = true; break; }
        int k = n++;                                   /* insertion sort */
        while (k > 0 && num[k - 1] > d) { num[k] = num[k - 1]; exact[k] = exact[k - 1]; k--; }
        num[k] = d;
        exact[k] = expr_copy(v);
    }
    expr_free(sols);
    expr_free(ps);
    if (bad) { for (int j = 0; j < n; j++) expr_free(exact[j]); return -1; }
    return n;
}

/* The instantiation `inst` with the parameter `p` set to v (owned). */
static Expr* res_inst_with(const Expr* inst, const char* p, double v) {
    Expr* pt = expr_copy((Expr*)inst);
    for (size_t i = 0; i < pt->data.function.arg_count; i++) {
        Expr* r = pt->data.function.args[i];
        if (head_name_is(r, "Rule") && r->data.function.args[0]->type == EXPR_SYMBOL &&
            r->data.function.args[0]->data.symbol.name == p) {
            expr_free(r->data.function.args[1]);
            r->data.function.args[1] = expr_new_real(v);
        }
    }
    return pt;
}

/* True iff the assumptions evaluate to True at the point `pt`. */
static bool res_assume_holds(Expr* assumptions, Expr* pt) {
    Expr* h = eval_take(mk_fn2("ReplaceAll", expr_copy(assumptions), expr_copy(pt)));
    bool ok = h && h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_True;
    if (h) expr_free(h);
    return ok;
}

/* The outcome of re-deriving the value on one piece. */
typedef enum { PIECE_SAME, PIECE_OTHER, PIECE_DIVERGES, PIECE_SKIP, PIECE_FAIL } PieceKind;

/* assumptions && lo < p < hi (exact bounds; a NULL bound is open); owned. */
static Expr* res_piece_region(Expr* assumptions, const char* p, Expr* lo, Expr* hi) {
    Expr* r = expr_copy(assumptions);
    if (lo) r = mk_fn2("And", r, mk_fn2("Greater", mk_sym(p), expr_copy(lo)));
    if (hi) r = mk_fn2("And", r, mk_fn2("Less", mk_sym(p), expr_copy(hi)));
    return r;
}

/* Up to two points of the piece (L, H) of parameter p (the other parameters at
 * their `base` values) at which the assumptions hold, as a List of
 * instantiations (owned): generic picks first, else FindInstance on the
 * slice.  {} when the slice of the region is empty; NULL when undecided. */
static Expr* res_piece_points(Expr* assumptions, Expr* base, const char* p,
                              double L, double H, Expr* lo, Expr* hi) {
    Expr* pts[2];
    size_t n = 0;
    for (size_t j = 0; j < 2; j++) {
        double v = pick_representative(L, H, 2 * j + 1);
        Expr* pt = res_inst_with(base, p, v);
        if (res_assume_holds(assumptions, pt)) pts[n++] = pt;
        else expr_free(pt);
    }
    if (n > 0) return expr_new_function(mk_sym("List"), pts, n);
    /* The slice: every other parameter at its base value. */
    size_t nb = base->data.function.arg_count;
    Expr** rs = malloc((nb ? nb : 1) * sizeof(*rs));
    size_t nr = 0;
    for (size_t i = 0; i < nb; i++) {
        Expr* r = base->data.function.args[i];
        if (head_name_is(r, "Rule") && r->data.function.args[0]->type == EXPR_SYMBOL &&
            r->data.function.args[0]->data.symbol.name == p) continue;
        rs[nr++] = expr_copy(r);
    }
    Expr* others = expr_new_function(mk_sym("List"), rs, nr);
    free(rs);
    Expr* reg = res_piece_region(assumptions, p, lo, hi);
    Expr* slice = eval_take(mk_fn2("ReplaceAll", reg, others));
    Expr* fi = res_eval_budget(expr_new_function(mk_sym("FindInstance"),
                   (Expr*[]){ slice, mk_fn1("List", mk_sym(p)), mk_sym(SYM_Reals), mk_int(2) }, 4), 5);
    if (!fi || !head_name_is(fi, "List")) { if (fi) expr_free(fi); return NULL; }
    size_t m = fi->data.function.arg_count;
    Expr** out = malloc((m ? m : 1) * sizeof(*out));
    size_t k = 0;
    bool ok = true;
    Expr* psym = mk_sym(p);
    for (size_t i = 0; i < m && ok; i++) {
        Expr* sol = fi->data.function.args[i];
        Expr* rhs = head_name_is(sol, "List") && sol->data.function.arg_count == 1
                  ? solve_rhs(sol, psym) : NULL;
        double v;
        if (!rhs || !numeric_double(rhs, &v)) { ok = false; break; }
        out[k++] = res_inst_with(base, p, v);
    }
    expr_free(psym);
    expr_free(fi);
    if (!ok) { for (size_t i = 0; i < k; i++) expr_free(out[i]); free(out); return NULL; }
    Expr* l = expr_new_function(mk_sym("List"), out, k);
    free(out);
    return l;
}

/* Re-derive the value on the open piece (lo, hi) of parameter p (numeric
 * L, H; exact lo, hi, NULL when infinite), at up to two points, each
 * derivation certified over assumptions && lo < p < hi.
 * PIECE_SAME: agrees with `value` (non-NULL) at both; PIECE_OTHER: a
 * different closed form (*arm, owned, evaluated) that agrees with itself at
 * both points; PIECE_DIVERGES: the families flag divergence at both;
 * PIECE_SKIP: the piece holds no point of the region; PIECE_FAIL: anything
 * else. */
static PieceKind res_piece(Expr* value, Expr* f, Expr* x, Expr* a, Expr* b,
                           Expr* assumptions, Expr* base, const char* p,
                           double L, double H, Expr* lo, Expr* hi, Expr** arm) {
    *arm = NULL;
    Expr* pts = res_piece_points(assumptions, base, p, L, H, lo, hi);
    if (!pts) return PIECE_FAIL;
    if (pts->data.function.arg_count == 0) { expr_free(pts); return PIECE_SKIP; }
    Expr* region = res_piece_region(assumptions, p, lo, hi);
    Expr* saved = g_inst;
    bool same = value != NULL, any = false, div = false, fail = false;
    for (size_t j = 0; j < pts->data.function.arg_count && !fail; j++) {
        g_inst = pts->data.function.args[j];
        bool d2 = false;
        Expr* vj = res_dispatch_cert(f, x, a, b, &d2, region, NULL);
        if (!vj) {
            if (d2) div = true; else fail = true;
        } else {
            any = true;
            if (!value || !res_agree_here(value, vj)) same = false;
            if (!*arm) { *arm = evaluate(vj); expr_free(vj); }
            else {
                if (!res_agree_here(*arm, vj)) fail = true;
                expr_free(vj);
            }
        }
        g_inst = saved;
    }
    g_inst = saved;
    expr_free(pts);
    expr_free(region);
    if (div && any) fail = true;                   /* diverges at one point only */
    if (fail) { if (*arm) { expr_free(*arm); *arm = NULL; } return PIECE_FAIL; }
    if (div) return PIECE_DIVERGES;
    if (!any) return PIECE_SKIP;
    if (same) { expr_free(*arm); *arm = NULL; return PIECE_SAME; }
    return PIECE_OTHER;
}

/* The integral at the critical value p = c (exact), closed by a fresh
 * Integrate under the substituted assumptions; NULL when it does not close,
 * with *outside set when c is not a point of the region at all (nothing to
 * integrate or exclude there).  Quiet: a divergent critical value must not
 * surface Integrate::idiv for the integral actually asked. */
static Expr* res_boundary_integral(Expr* f, Expr* x, Expr* a, Expr* b,
                                   Expr* assumptions, const char* p, Expr* c,
                                   bool* outside) {
    *outside = false;
    Expr* rule = mk_fn2("Rule", mk_sym(p), expr_copy(c));
    Expr* as0 = eval_take(mk_fn1("Simplify",
                    mk_fn2("ReplaceAll", expr_copy(assumptions), expr_copy(rule))));
    if (as0 && as0->type == EXPR_SYMBOL && as0->data.symbol.name == SYM_False) {
        *outside = true;
        expr_free(as0); expr_free(rule); return NULL;
    }
    Expr* f0 = eval_take(mk_fn2("ReplaceAll", expr_copy(f), rule));
    Expr* i0 = res_fresh_integrate(f0, x, a, b, as0 ? as0 : mk_sym(SYM_True));
    bool closed = i0 && !contains_head(i0, "Integrate") &&
                  !contains_head(i0, "DirectedInfinity") &&
                  !contains_head(i0, "ConditionalExpression") &&
                  !(i0->type == EXPR_SYMBOL &&
                    (i0->data.symbol.name == SYM_Indeterminate ||
                     i0->data.symbol.name == SYM_ComplexInfinity ||
                     i0->data.symbol.name == SYM_Infinity));
    if (!closed) { if (i0) expr_free(i0); return NULL; }
    return i0;
}

/* Merge the arms {value, cond} of a one-parameter split that carry the same
 * closed form, and fold a critical point into an arm whose closed form takes
 * the point's value there.  Each merged condition is the Reduce of the Or of
 * its parts over the reals, which is equivalent.  Consumes arms[0..n) (each a
 * List[value, cond]); returns the new count, arms rewritten in place. */
static size_t res_merge_arms(Expr** arms, size_t n, const char* p) {
    Expr* ps = mk_sym(p);
    bool* used = calloc(n ? n : 1, sizeof(bool));
    Expr** out = malloc((n ? n : 1) * sizeof(*out));
    size_t m = 0;
    for (size_t i = 0; i < n; i++) {
        if (used[i]) continue;
        used[i] = true;
        Expr* v = arms[i]->data.function.args[0];
        Expr** ors = malloc(n * sizeof(*ors));
        size_t no = 0;
        ors[no++] = expr_copy(arms[i]->data.function.args[1]);
        for (size_t j = i + 1; j < n; j++) {
            if (used[j]) continue;
            Expr* vj = arms[j]->data.function.args[0];
            Expr* cj = arms[j]->data.function.args[1];
            bool join = expr_eq(v, vj);
            if (!join && head_name_is(cj, "Equal") && cj->data.function.arg_count == 2) {
                /* a critical point p == c: join when v(c) is its value */
                Expr* vc = eval_take(mk_fn2("ReplaceAll", expr_copy(v),
                               mk_fn2("Rule", expr_copy(ps), expr_copy(cj->data.function.args[1]))));
                Expr* pz = vc ? ev1("PossibleZeroQ", mk_fn2("Plus", vc,
                                     mk_fn2("Times", mk_int(-1), expr_copy(vj)))) : NULL;
                join = res_is_sym(pz, SYM_True);
                if (pz) expr_free(pz);
            }
            if (join) { used[j] = true; ors[no++] = expr_copy(cj); }
        }
        Expr* c = no == 1 ? ors[0] : expr_new_function(mk_sym("Or"), ors, no);
        free(ors);
        if (no > 1) {
            Expr* rc = res_eval_budget(mk_fn3("Reduce", expr_copy(c), expr_copy(ps),
                                              mk_sym(SYM_Reals)), 3);
            bool good = rc && !res_is_sym(rc, SYM_False) && !head_name_is(rc, "Reduce") &&
                        !(rc->type == EXPR_SYMBOL && strcmp(rc->data.symbol.name, "$Failed") == 0);
            if (good) { expr_free(c); c = rc; }
            else if (rc) expr_free(rc);
        }
        out[m++] = mk_fn2("List", expr_copy(v), c);
    }
    for (size_t i = 0; i < n; i++) expr_free(arms[i]);
    for (size_t i = 0; i < m; i++) arms[i] = out[i];
    free(out); free(used);
    expr_free(ps);
    return m;
}

/* Consumes `value`; returns it unchanged, a Piecewise / ConditionalExpression
 * over the critical pieces (one parameter), or NULL to decline.  *split is set
 * when the answer was rebuilt (the sign split then has nothing to add: a sign
 * change of the single parameter is one of its pieces' boundaries or lies
 * outside the assumed interval).  A NULL `value` -- the main derivation's
 * classification could not be certified over the whole region -- asks for the
 * answer to be BUILT piece by piece; that needs a single real parameter. */
static Expr* res_critical_split(Expr* value, Expr* f, Expr* x, Expr* a, Expr* b,
                                Expr* assumptions, bool* split) {
    *split = false;
    if (!assumptions || !g_inst) return value;
    bool half = is_zero_pos_infinity(a, b);
    bool period = is_full_period(a, b);
    if (!half && !period && !is_neg_pos_infinity(a, b)) return value;

    ParamBound pb[16];
    size_t np = collect_params(f, x, pb, 16, 0);
    absorb_fact(pb, np, assumptions);
    /* The coupled (FindInstance) mode has no per-parameter intervals to cut;
     * with one parameter the whole line is its interval.  A parameter not
     * known real has no real critical values to cut at. */
    bool one_real = np == 1 && res_known_real(pb[0].sym, assumptions);
    if (g_coupled && !one_real) return value;
    if (!value && !one_real) return NULL;
    bool real;
    Expr* crit = period ? res_trig_crit(f, x, &real) : res_critical_poly(f, x, half);
    if (!crit) return value;

    Expr* base = expr_copy(g_inst);
    Expr* out = value;
    bool building = value == NULL;

    for (size_t i = 0; i < np && (out || building); i++) {
        const char* p = pb[i].sym;
        /* crit on the slice through the representative point: every other
         * parameter at its (rationalized) instantiated value. */
        size_t nb = base->data.function.arg_count;
        Expr** rs = malloc((nb ? nb : 1) * sizeof(Expr*));
        size_t keep = 0;
        for (size_t k = 0; k < nb; k++) {
            Expr* r = base->data.function.args[k];
            if (!head_name_is(r, "Rule") || r->data.function.args[0]->type != EXPR_SYMBOL ||
                r->data.function.args[0]->data.symbol.name == p) continue;
            rs[keep++] = mk_fn2("Rule", expr_copy(r->data.function.args[0]),
                                eval_take(mk_fn2("Rationalize",
                                    expr_copy(r->data.function.args[1]), mk_int(0))));
        }
        Expr* others = expr_new_function(mk_sym("List"), rs, keep);
        free(rs);
        Expr* cp = eval_take(mk_fn2("ReplaceAll", expr_copy(crit), others));
        Expr* ex[RES_CRIT_MAX];
        double cv[RES_CRIT_MAX];
        int nc = cp ? res_crit_values(cp, p, pb[i].lo, pb[i].hi, ex, cv) : -1;
        if (cp) expr_free(cp);
        if (nc < 0) { if (out) expr_free(out); out = NULL; break; }   /* undecidable */
        if (nc == 0 && !building) continue;

        /* Pieces (lo, c0), (c0, c1), ..., (c_{n-1}, hi). */
        size_t npc = (size_t)nc + 1;
        PieceKind kind[RES_CRIT_MAX + 1];
        Expr* arm[RES_CRIT_MAX + 1];
        bool differs = building, fail = false;
        for (size_t j = 0; j < npc; j++) {
            arm[j] = NULL;
            kind[j] = PIECE_FAIL;
            if (fail) continue;
            double L = j == 0 ? pb[i].lo : cv[j - 1];
            double H = j == (size_t)nc ? pb[i].hi : cv[j];
            Expr* lo_e = j == 0 ? NULL : ex[j - 1];
            Expr* hi_e = j == (size_t)nc ? NULL : ex[j];
            /* a finite interval end of the parameter is implied by the
             * assumptions themselves; only the cuts need stating */
            kind[j] = res_piece(out, f, x, a, b, assumptions, base, p, L, H,
                                lo_e, hi_e, &arm[j]);
            if (kind[j] == PIECE_FAIL) fail = true;
            if (kind[j] == PIECE_OTHER || kind[j] == PIECE_DIVERGES) differs = true;
        }
        if (fail || (differs && np > 1)) {
            for (size_t j = 0; j < npc; j++) if (arm[j]) expr_free(arm[j]);
            for (int j = 0; j < nc; j++) expr_free(ex[j]);
            if (out) expr_free(out);
            out = NULL;
            break;
        }
        if (!differs) {
            for (int j = 0; j < nc; j++) expr_free(ex[j]);
            continue;
        }

        /* One parameter: Piecewise over the pieces and the critical values. */
        Expr** arms = malloc((2 * npc) * sizeof(Expr*));
        size_t narms = 0;
        bool excluded = false;
        for (size_t j = 0; j < npc; j++) {
            Expr* lo_c = j == 0 ? NULL : ex[j - 1];
            Expr* hi_c = j == (size_t)nc ? NULL : ex[j];
            if (kind[j] == PIECE_SAME || kind[j] == PIECE_OTHER) {
                Expr* cond;
                if (lo_c && hi_c)
                    cond = expr_new_function(mk_sym("Inequality"),
                               (Expr*[]){ expr_copy(lo_c), mk_sym("Less"), mk_sym(p),
                                          mk_sym("Less"), expr_copy(hi_c) }, 5);
                else if (hi_c) cond = mk_fn2("Less", mk_sym(p), expr_copy(hi_c));
                else if (lo_c) cond = mk_fn2("Greater", mk_sym(p), expr_copy(lo_c));
                else           cond = mk_sym(SYM_True);
                Expr* v = kind[j] == PIECE_SAME ? expr_copy(out) : arm[j];
                arm[j] = NULL;
                arms[narms++] = mk_fn2("List", v, cond);
            } else if (kind[j] == PIECE_DIVERGES) {
                excluded = true;
            }
            if (hi_c) {                                /* the critical value itself */
                bool outside;
                Expr* bi = res_boundary_integral(f, x, a, b, assumptions, p, hi_c, &outside);
                if (bi)
                    arms[narms++] = mk_fn2("List", bi, mk_fn2("Equal", mk_sym(p), expr_copy(hi_c)));
                else if (!outside)
                    excluded = true;
            }
        }
        for (int j = 0; j < nc; j++) expr_free(ex[j]);
        if (out) expr_free(out);
        out = NULL;
        if (narms > 0) {
            narms = res_merge_arms(arms, narms, p);
            Expr* live = NULL;
            if (excluded) {
                Expr** lc = malloc(narms * sizeof(Expr*));
                for (size_t k = 0; k < narms; k++) lc[k] = expr_copy(arms[k]->data.function.args[1]);
                live = narms == 1 ? lc[0] : expr_new_function(mk_sym("Or"), lc, narms);
                free(lc);
            }
            /* Every point of the region not excluded lies in one arm, so the
             * last arm's condition is implied by the failure of the others. */
            Expr* last = arms[--narms];
            Expr* dval = expr_copy(last->data.function.args[0]);
            expr_free(last);
            Expr* pw = narms == 0 ? dval
                     : mk_fn2("Piecewise", expr_new_function(mk_sym("List"), arms, narms), dval);
            if (live) pw = mk_fn2("ConditionalExpression", pw, live);
            out = eval_take(pw);
            *split = out != NULL;
        }
        free(arms);
        break;                                         /* np == 1 here */
    }
    expr_free(base);
    expr_free(crit);
    return out;
}

/* Analytic pole labels.  Solve writes the roots of x^2 + a^2 as
 * +-Sqrt[-a^2], which is I a for Im a < 0 and -I a for Im a > 0: a label that
 * is not analytic in a complex parameter, so no certificate over Re[a] > 0
 * can hold for it.  Factoring over Q(I) first exposes the analytic roots
 * +-I a (linear factors), which is what a residue sum over a region needs.
 * Returns the factors' roots in `roots` (owned) when this splits Q into
 * factors of lower degree, false otherwise (roots untouched). */
static bool res_gaussian_factor_roots(Expr* Q, Expr* x, ExprVec* roots) {
    Expr* fac = res_eval_budget(mk_fn2("Factor", expr_copy(Q),
                                mk_fn2("Rule", mk_sym("Extension"), mk_sym(SYM_I))), 5);
    if (!fac || !head_name_is(fac, "Times")) { if (fac) expr_free(fac); return false; }
    ExprVec out; ev_init(&out);
    bool ok = true;
    size_t nlin = 0;
    for (size_t i = 0; i < fac->data.function.arg_count && ok; i++) {
        Expr* fe = fac->data.function.args[i];
        if (head_name_is(fe, "Power") && fe->data.function.arg_count == 2 &&
            fe->data.function.args[1]->type == EXPR_INTEGER &&
            fe->data.function.args[1]->data.integer > 0) fe = fe->data.function.args[0];
        if (!contains_symbol(fe, x)) continue;
        int d = res_degree(fe, x);
        if (d < 1) { ok = false; break; }
        if (d == 1) nlin++;
        Expr* sols = eval_take(mk_fn2("Solve", mk_fn2("Equal", expr_copy(fe), mk_int(0)),
                                      expr_copy(x)));
        if (!sols || !head_name_is(sols, "List")) { if (sols) expr_free(sols); ok = false; break; }
        for (size_t k = 0; k < sols->data.function.arg_count; k++) {
            Expr* r = solve_rhs(sols->data.function.args[k], x);
            if (!r) { ok = false; break; }
            bool dup = false;
            for (size_t j = 0; j < out.n && !dup; j++) if (expr_eq(out.v[j], r)) dup = true;
            if (!dup) ev_push(&out, expr_copy(r));
        }
        expr_free(sols);
    }
    expr_free(fac);
    if (!ok || nlin == 0) { ev_free(&out); return false; }
    *roots = out;
    return true;
}

/* PossibleZeroQ[e] (e consumed). */
static bool res_pzq(Expr* e) {
    Expr* z = ev1("PossibleZeroQ", e);
    bool ok = res_is_sym(z, SYM_True);
    if (z) expr_free(z);
    return ok;
}

/* Piecewise[{{v1, p < 0}}, v2] (or p > 0) over the sign of one real
 * parameter -- what the sign split gives for 1/(x^2 + a^2), a real -- as
 * the single form vpos /. p -> Abs[p] (Pi/(2 Abs[a])) when that form equals
 * each arm on its side and, if p = 0 is admitted, the default there.
 * Consumes v; returns the collapsed form or v unchanged. */
static Expr* res_abs_collapse(Expr* v, Expr* assumptions) {
    if (!head_name_is(v, "Piecewise") || v->data.function.arg_count != 2) return v;
    Expr* arms = v->data.function.args[0];
    if (!head_name_is(arms, "List") || arms->data.function.arg_count != 1) return v;
    Expr* arm = arms->data.function.args[0];
    if (!head_name_is(arm, "List") || arm->data.function.arg_count != 2) return v;
    Expr* c = arm->data.function.args[1];
    bool neg = head_name_is(c, "Less"), pos = head_name_is(c, "Greater");
    if ((!neg && !pos) || c->data.function.arg_count != 2 ||
        c->data.function.args[0]->type != EXPR_SYMBOL ||
        c->data.function.args[1]->type != EXPR_INTEGER ||
        c->data.function.args[1]->data.integer != 0) return v;
    Expr* p = c->data.function.args[0];
    if (!assumptions || !res_known_real(p->data.symbol.name, assumptions)) return v;
    Expr* v1 = arm->data.function.args[0];
    Expr* v2 = v->data.function.args[1];
    Expr* vpos = neg ? v2 : v1;
    Expr* vneg = neg ? v1 : v2;
    if (contains_head(vpos, "Abs")) return v;
    Expr* cand = eval_take(mk_fn2("ReplaceAll", expr_copy(vpos),
                     mk_fn2("Rule", expr_copy(p), mk_fn1("Abs", expr_copy(p)))));
    if (!cand) return v;
    Expr* atneg = eval_take(mk_fn2("ReplaceAll", expr_copy(cand),
                      mk_fn2("Rule", mk_fn1("Abs", expr_copy(p)),
                             mk_fn2("Times", mk_int(-1), expr_copy(p)))));
    bool ok = atneg && res_pzq(mk_fn2("Plus", atneg, mk_fn2("Times", mk_int(-1), expr_copy(vneg))));
    if (ok) {
        /* p == 0 admitted: the default arm's value there must match too. */
        Expr* rule0 = mk_fn2("Rule", expr_copy(p), mk_int(0));
        Expr* as0 = eval_take(mk_fn1("Simplify",
                        mk_fn2("ReplaceAll", expr_copy(assumptions), expr_copy(rule0))));
        if (!res_is_sym(as0, SYM_False)) {
            Expr* d0 = eval_take(mk_fn1("Quiet", mk_fn2("ReplaceAll",
                           mk_fn2("Plus", expr_copy(cand), mk_fn2("Times", mk_int(-1), expr_copy(v2))),
                           expr_copy(rule0))));
            ok = d0 && !contains_head(d0, "DirectedInfinity") &&
                 !res_is_sym(d0, SYM_ComplexInfinity) && !res_is_sym(d0, SYM_Indeterminate) &&
                 res_pzq(d0);
        }
        if (as0) expr_free(as0);
        expr_free(rule0);
    }
    if (!ok) { expr_free(cand); return v; }
    expr_free(v);
    return cand;
}

Expr* integrate_residue_try(Expr* f, Expr* x, Expr* a, Expr* b,
                            Expr* assumptions, bool* diverges,
                            bool principal_value) {
    if (diverges) *diverges = false;
    if (!f || !x || !a || !b || x->type != EXPR_SYMBOL) return NULL;

    /* PrincipalValue context for the keyhole-log family (restored on exit so a
     * nested frame cannot leak its setting back to the caller). */
    bool pv_prev = g_pv;
    g_pv = principal_value;

    /* Enter symbolic-parameter mode when assumptions are supplied and we are the
     * outermost call (g_inst not already set by an enclosing call -- the even
     * half-line family recurses through here).  Only the frame that built the
     * instantiation frees it. */
    bool built_here = false;
    if (assumptions && !g_inst) {
        g_inst = build_instantiation(f, x, assumptions);
        built_here = (g_inst != NULL);
        if (built_here) g_assume = expr_copy(assumptions);
    }

    Expr* value;
    bool uncert = false;   /* the classification did not certify over the region */
    bool certified = false;
    if (built_here) {
        size_t d0 = g_ndec;
        value = residue_dispatch(f, x, a, b, diverges);
        bool logged = g_ndec > d0;
        if ((value || (diverges && *diverges)) && logged) {
            if (res_certify(f, x, assumptions, d0)) certified = true;
            else {
                if (value) { expr_free(value); value = NULL; }
                if (diverges) *diverges = false;    /* no divergence claim either */
                uncert = true;
            }
        }
        res_dec_rollback(d0);
    } else {
        value = residue_dispatch(f, x, a, b, diverges);
    }

    if (built_here && g_complex_inst && !certified && value) {
        expr_free(value);
        value = NULL;
    }
    if (built_here && certified) {
        /* Every decision behind the value holds over the whole region.  The
         * multi-point re-derivation stays as a guard on the pole LABELS (a
         * radical label must name the same root throughout); the splits
         * have nothing to add. */
        if (value && !res_verify_regions(value, f, x, a, b, assumptions)) {
            expr_free(value);
            value = NULL;
        }
    } else if (built_here && uncert) {
        /* Build the answer piece by piece, each piece certified on its own:
         * along the critical values of a single real parameter, else over
         * the sign orthants of the real parameters of open sign. */
        bool crit_split = false;
        value = res_critical_split(NULL, f, x, a, b, assumptions, &crit_split);
        if (!value) value = res_sign_split(NULL, f, x, a, b, assumptions);
    } else {
        if (built_here && value && !res_verify_regions(value, f, x, a, b, assumptions)) {
            expr_free(value);
            value = NULL;
        }
        bool crit_split = false;
        if (built_here && value)
            value = res_critical_split(value, f, x, a, b, assumptions, &crit_split);
        if (built_here && value && !crit_split)
            value = res_sign_split(value, f, x, a, b, assumptions);
        else if (built_here && g_coupled) {
            /* The representative point can sit on a sign boundary (FindInstance
             * picks xi = 0), where the integral is a different one -- often
             * divergent (x/(a^2 + x^2)) -- and no family closes.  The orthants
             * off the boundary are still integrals in their own right. */
            Expr* split = res_sign_split(NULL, f, x, a, b, assumptions);
            if (split) { value = split; if (diverges) *diverges = false; }
        }
    }

    /* Sound assumption-aware cleanup, once, at the outermost frame (where this
     * frame owns g_assume).  A no-op unless it strictly shrinks the form. */
    if (built_here && value) value = res_abs_collapse(value, g_assume);
    if (built_here && value) value = res_refine_final(value, g_assume);

    if (built_here) {
        expr_free(g_inst); g_inst = NULL; g_nbounds = 0; g_coupled = false;
        g_complex_inst = false;
        if (g_assume) { expr_free(g_assume); g_assume = NULL; }
        res_cert_cache_clear();
        res_dec_rollback(0);
    }
    g_pv = pv_prev;
    return value;
}

Expr* builtin_integrate_contour_residue(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    Expr* f = res->data.function.args[0];
    Expr* spec = res->data.function.args[1];
    if (!head_name_is(spec, "List") || spec->data.function.arg_count != 3) return NULL;
    Expr* x = spec->data.function.args[0];
    if (x->type != EXPR_SYMBOL) return NULL;
    Expr* a = spec->data.function.args[1];
    Expr* b = spec->data.function.args[2];
    return integrate_residue_try(f, x, a, b, NULL, NULL, false);
}

void integrate_residue_init(void) {
    symtab_add_builtin("Integrate`ContourResidue", builtin_integrate_contour_residue);
    symtab_get_def("Integrate`ContourResidue")->attributes |=
        ATTR_PROTECTED;
    symtab_set_docstring("Integrate`ContourResidue",
        "Integrate`ContourResidue[f, {x, a, b}] evaluates a definite real "
        "integral by the residue theorem, for rational integrands on "
        "(-Infinity, Infinity), Fourier/Jordan integrands R(x) {Cos|Sin|Exp[I .]}"
        "(a x), rational-in-{Sin,Cos} integrands over a full period (0,2Pi) or "
        "(-Pi,Pi), and their principal-value (simple real-axis pole) and even "
        "half-line [0,Infinity) variants, plus Cauchy's theorem on a pole-free "
        "shifted rectangle for an entire Gaussian E^(A x^2 + B x + C) (Re A < 0) "
        "times a Fourier/exponential kernel (Exp[-x^2] over [0,Infinity) is "
        "Sqrt[Pi]/2, by even symmetry).  Sums the enclosed residues; the value "
        "is correct by construction (no numeric crosscheck) and returned "
        "unevaluated when no family applies or the residue sum does not close to "
        "a scalar.  Symbolic-parameter integrals reach the keyhole/Mellin, sector "
        "and rectangular families through Integrate[f, spec, Assumptions -> ...].");
}
