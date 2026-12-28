/* ============================================================================
 * limit_expoly.c -- Limit of an exponential polynomial with constant bases.
 *
 * THE CLASS
 *   f(x) = P(x; A_1..A_k) / Q(x; A_1..A_k),   A_j = b_j^(k_j G(x)),
 * P, Q polynomials in the atoms A_j (negative powers allowed: they go to the
 * denominator) whose coefficients are arbitrary expressions in x; bases b_j
 * free of x (numbers or parameters, of any sign or phase); exponents real
 * multiples k_j of ONE real scale G(x) with G -> +/-Infinity at the point
 * (the orientation is normalised so G -> +Infinity). An exponent's x-free
 * summand is split off first, b^(c + k G) = b^c b^(k G) (true for principal
 * powers), so b^c joins the coefficient; atoms sharing a base share one
 * symbol, b^(2 G) = A^2 and b^(-G) = A^-1, so Together cancels them.
 *
 * WHY MODULI SUFFICE
 * A monomial m = prod A_j^e_j has modulus exactly
 *   |m| = B_m^G,   B_m = prod |b_j|^(k_j e_j),
 * for real G, and its phase prod Exp[I k_j e_j G Arg b_j] is unimodular. So
 * whether a term c(x) m(x) is negligible against another c*(x) m*(x) depends
 * only on the positive constant beta = B_m / B_m* and on the growth of
 * c / c*, never on the phases -- which is what makes negative and complex
 * bases (r^n under -1 < r < 1, (-2)^n, ((1+I)/2)^n) no harder than positive
 * ones. The assumptions decide beta against 1 (Refine[Abs[r] < 1]).
 *
 * NEGLIGIBILITY  (vanishes(c, beta): is c(x) beta^G(x) -> 0 ?)
 *   Let l = lim Log|c(x)| / G(x)  (an upper bound of it suffices). Then
 *   |c beta^G| = Exp[G (Log|c|/G + Log beta)], so the term -> 0 when
 *   l = -Infinity, or when l is finite and E^l beta < 1. A factor of c with a
 *   finite limit contributes l <= 0 and is dropped; when nothing is left the
 *   test is beta < 1 (beta = 1 needs c -> 0). A factor with no limit
 *   (Sin[x]) is replaced by an upper bound of its modulus from the caller.
 *
 * THE DECISION (rational core)
 *   1. Pick the dominant monomial m* of Q: every other term q_j m_j of Q is
 *      negligible against q* m*. Then Q = q* m* (1 + o(1)).
 *   2. If every P term other than p* m* (the coefficient of the same
 *      monomial, possibly 0) is negligible against q* m*, then
 *      f = (p* / q* + o(1)) / (1 + o(1)) and lim f = lim p* / q* =: L. A
 *      finite L is the answer; an infinite L additionally needs the P terms
 *      negligible against p* m*, and then f = (p* / q*)(1 + o(1)) -> L.
 *   3. Otherwise, if one P monomial m+ dominates every other P term and
 *      |p+ m+| / |q* m*| -> Infinity, then |f| -> Infinity: the answer is
 *      ComplexInfinity, or a directed infinity when every base in m+ / m* is
 *      provably positive (the phase is then 1) and lim p+ / q* has a sign.
 *   Anything else abstains: an oscillation that does not wash out (a neutral
 *   atom |b| = 1 with a surviving coefficient, (-1)^n) is left to the
 *   oscillatory layer, which proves the limit does not exist.
 *
 * ATOMS INSIDE TRANSCENDENTAL HEADS
 *   (a) f depends on x only through ONE atom t, |t| -> 0 (or Infinity): then
 *       lim f is the limit of f(t) as t -> 0 in the complex plane, read off
 *       the Laurent series when f is meromorphic there (an analytic-head gate
 *       keeps every Log / fractional power off its branch cut at t = 0):
 *       Log[1 + (-1/2)^n] / (-1/2)^n -> 1.
 *   (b) A subterm S(t), free of x apart from one decaying atom t, that
 *       vanishes at t = 0 is written c t^k Phi with Phi = S / (c t^k) -> 1,
 *       so the order of vanishing joins the rational core:
 *       n Log[1 + (-1/2)^n] = n t Phi -> 0, hence (1 + (-1/2)^n)^n -> 1.
 *   (c) Log[E] with E an exponential polynomial whose dominant monomial m*
 *       has positive bases is Log[m*] + Log[E / m*] exactly, with
 *       Log[m*] = G sum e_j k_j Log[b_j]: Log[a^n + b^n] / n -> Log[a] for
 *       a > b > 0, hence (a^n + b^n)^(1/n) -> a.
 *   Any other transcendental subterm is an opaque coefficient (kept whole
 *   under the inert head Limit`expolyCoef) whose limit is a sub-limit.
 *
 * SCOPE AND SOUNDNESS
 *   Generic parameters: a base the assumptions allow to vanish is treated as
 *   nonzero, as Limit treats parameters elsewhere. Several scales (2^n and
 *   2^(n^2) together) abstain. Each Refine question is posed against the
 *   ambient $Assumptions, which Limit scopes to its Assumptions option.
 * ========================================================================== */

#include "limit_expoly.h"

#include "expr.h"
#include "eval.h"
#include "common.h"
#include "sym_names.h"
#include "arithmetic.h"   /* is_infinity_sym */
#include "numeric.h"      /* expr_is_numeric_quantity */
#include "core.h"         /* tc_register_unwind_counter */

#include <gmp.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Resource guards: the decision is quadratic in the number of monomials, and
 * every negligibility test costs a few sub-limits. The nesting guard bounds
 * the module re-entering itself through the sub-limits of its coefficients. */
#define EXPOLY_MAX_ATOMS     8
#define EXPOLY_MAX_MONOMIALS 24
#define EXPOLY_MAX_NESTING   4

static int g_expoly_nesting = 0;

static const char* const COEF_HEAD = "Limit`expolyCoef";

/* ---------------------------------------------------------------------- */
/* Tiny builders / predicates (local copies; limit.c's are static)         */
/* ---------------------------------------------------------------------- */
static Expr* mk_int(int64_t v)     { return expr_new_integer(v); }
static Expr* mk_sym(const char* s) { return expr_new_symbol(s); }

static Expr* mk_fn1(const char* n, Expr* a) {
    Expr* args[1] = { a };
    return expr_new_function(mk_sym(n), args, 1);
}

static Expr* mk_fn2(const char* n, Expr* a, Expr* b) {
    Expr* args[2] = { a, b };
    return expr_new_function(mk_sym(n), args, 2);
}

static Expr* mk_fn3(const char* n, Expr* a, Expr* b, Expr* c) {
    Expr* args[3] = { a, b, c };
    return expr_new_function(mk_sym(n), args, 3);
}

static Expr* mk_times(Expr* a, Expr* b) { return mk_fn2("Times", a, b); }
static Expr* mk_div(Expr* a, Expr* b)   { return mk_times(a, mk_fn2("Power", b, mk_int(-1))); }
static Expr* mk_rule(Expr* a, Expr* b)  { return mk_fn2("Rule", a, b); }

/* Evaluate and free the source (evaluate() copies what it needs). */
static Expr* simp(Expr* e) {
    if (!e) return NULL;
    Expr* r = evaluate(e);
    expr_free(e);
    return r;
}

static bool is_sym(const Expr* e, const char* name) {
    return e && e->type == EXPR_SYMBOL && strcmp(e->data.symbol.name, name) == 0;
}

static bool is_lit_int(const Expr* e, int64_t v) {
    return e && e->type == EXPR_INTEGER && e->data.integer == v;
}

static bool is_head_named(const Expr* e, const char* name) {
    return e && e->type == EXPR_FUNCTION && is_sym(e->data.function.head, name);
}

static bool is_neg_infinity(const Expr* e) {
    if (!head_is(e, SYM_Times) || e->data.function.arg_count != 2) return false;
    Expr* a = e->data.function.args[0];
    Expr* b = e->data.function.args[1];
    if (!is_infinity_sym(a) && !is_infinity_sym(b)) return false;
    const Expr* other = is_infinity_sym(a) ? b : a;
    if (other->type == EXPR_INTEGER) return other->data.integer < 0;
    if (other->type == EXPR_REAL)    return other->data.real < 0.0;
    return false;
}

static bool expr_has(const Expr* e, const Expr* target) {
    if (!e) return false;
    if (expr_eq((Expr*)e, (Expr*)target)) return true;
    if (e->type == EXPR_FUNCTION) {
        if (expr_has(e->data.function.head, target)) return true;
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (expr_has(e->data.function.args[i], target)) return true;
    }
    return false;
}

static bool free_of(const Expr* e, const Expr* x) { return !expr_has(e, x); }

static bool has_head_named(const Expr* e, const char* name) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (is_head_named(e, name)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_head_named(e->data.function.args[i], name)) return true;
    return false;
}

/* Any flavour of infinity / undefined anywhere inside `e`. */
static bool has_divergence(const Expr* e) {
    if (!e) return true;
    if (is_infinity_sym((Expr*)e) || is_sym(e, "ComplexInfinity") ||
        is_sym(e, "Indeterminate") || is_sym(e, "Undefined") ||
        head_is(e, SYM_DirectedInfinity) || head_is(e, SYM_Interval)) return true;
    if (e->type == EXPR_FUNCTION) {
        if (has_divergence(e->data.function.head)) return true;
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (has_divergence(e->data.function.args[i])) return true;
    }
    return false;
}

/* An infinite limit value: Infinity, -Infinity, ComplexInfinity, or
 * DirectedInfinity[d]. */
static bool is_infinite_value(const Expr* v) {
    return v && (is_infinity_sym((Expr*)v) || is_neg_infinity(v) ||
                 is_sym(v, "ComplexInfinity") || head_is(v, SYM_DirectedInfinity));
}

static bool is_finite_value(const Expr* v) { return v && !has_divergence(v); }

/* Does `q` (adopted) evaluate to True? */
static bool ask_true(Expr* q_adopt) {
    Expr* r = simp(q_adopt);
    bool yes = is_sym(r, "True");
    expr_free(r);
    return yes;
}

static bool possible_zero(const Expr* e) {
    return ask_true(mk_fn1("PossibleZeroQ", expr_copy((Expr*)e)));
}

/* Refine[q, $Assumptions] === True, for an adopted question q. Refine reads
 * the ambient $Assumptions, which Limit scopes to its Assumptions option. */
static bool refine_true(Expr* q_adopt) {
    return ask_true(mk_fn2("Refine", q_adopt, mk_sym("$Assumptions")));
}

/* Refine[e, $Assumptions] (adopted), e.g. Abs[r] -> r under r > 0. */
static Expr* refine(Expr* e_adopt) {
    return simp(mk_fn2("Refine", e_adopt, mk_sym("$Assumptions")));
}

/* Remove every Limit`expolyCoef wrapper. Owned result. */
static Expr* strip_coef(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    if (is_head_named(e, COEF_HEAD) && e->data.function.arg_count == 1)
        return strip_coef(e->data.function.args[0]);
    size_t n = e->data.function.arg_count;
    Expr** args = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) args[i] = strip_coef(e->data.function.args[i]);
    Expr* out = expr_new_function(expr_copy(e->data.function.head), args, n);
    free(args);
    return simp(out);
}

/* ---------------------------------------------------------------------- */
/* Comparing a positive constant with 1                                    */
/* ---------------------------------------------------------------------- */
static bool mag_gt_one(const Expr* beta, int depth);

/* beta < 1 for a positive constant beta (a product of powers of moduli).
 * Refine decides it directly in the usual cases; a power X^a of a
 * non-negative X whose exponent has a known sign reduces to X against 1
 * (Abs[r]^a < 1 from -1 < r < 1 and a > 0, which Refine does not chain). */
static bool mag_lt_one(const Expr* beta, int depth) {
    if (!beta || depth > 4) return false;
    if (refine_true(mk_fn2("Less", expr_copy((Expr*)beta), mk_int(1)))) return true;
    if (head_is(beta, SYM_Power) && beta->data.function.arg_count == 2) {
        Expr* X = beta->data.function.args[0];
        Expr* a = beta->data.function.args[1];
        /* X^a against 1 is X against 1 only for X >= 0 (r^2 < 1 is false
         * for r < -1 although r < 1). */
        if (!refine_true(mk_fn2("GreaterEqual", expr_copy(X), mk_int(0)))) return false;
        if (refine_true(mk_fn2("Greater", expr_copy(a), mk_int(0))))
            return mag_lt_one(X, depth + 1);
        if (refine_true(mk_fn2("Less", expr_copy(a), mk_int(0))))
            return mag_gt_one(X, depth + 1);
    }
    return false;
}

static bool mag_gt_one(const Expr* beta, int depth) {
    if (!beta || depth > 4) return false;
    if (refine_true(mk_fn2("Greater", expr_copy((Expr*)beta), mk_int(1)))) return true;
    if (head_is(beta, SYM_Power) && beta->data.function.arg_count == 2) {
        Expr* X = beta->data.function.args[0];
        Expr* a = beta->data.function.args[1];
        if (!refine_true(mk_fn2("GreaterEqual", expr_copy(X), mk_int(0)))) return false;
        if (refine_true(mk_fn2("Greater", expr_copy(a), mk_int(0))))
            return mag_gt_one(X, depth + 1);
        if (refine_true(mk_fn2("Less", expr_copy(a), mk_int(0))))
            return mag_lt_one(X, depth + 1);
    }
    return false;
}

/* ---------------------------------------------------------------------- */
/* Atoms                                                                   */
/* ---------------------------------------------------------------------- */
typedef struct {
    Expr* base;      /* b, free of x */
    Expr* kappa;     /* k0: the unit multiple of the scale for this base */
    Expr* sym;       /* the abstraction symbol A = b^(k0 G) */
    Expr* orig;      /* b^(k0 G) itself, to put the atom back */
    Expr* mag;       /* |b|^k0, oriented so the scale -> +Infinity */
    bool  positive;  /* b provably > 0: the atom has phase 1 */
    int   decay;     /* +1: |A| -> 0, -1: |A| -> Infinity, 0: neither/unknown */
} ExpolyAtom;

/* One occurrence b^(c + k G) found by the first pass. */
typedef struct {
    Expr* base;
    Expr* kappa;
} ExpolyOcc;

typedef struct {
    const Expr* x;
    ExpolyAtom atoms[EXPOLY_MAX_ATOMS];
    size_t natoms;
    ExpolyOcc occ[4 * EXPOLY_MAX_ATOMS];
    size_t nocc;
    Expr* G;         /* the common scale (as written), owned */
    bool failed;
    bool interesting;  /* some base is not a positive number */
    bool assumed;
} ExpolyScan;

static void scan_free(ExpolyScan* s) {
    for (size_t i = 0; i < s->natoms; i++) {
        expr_free(s->atoms[i].base);
        expr_free(s->atoms[i].kappa);
        expr_free(s->atoms[i].sym);
        expr_free(s->atoms[i].orig);
        if (s->atoms[i].mag) expr_free(s->atoms[i].mag);
    }
    for (size_t i = 0; i < s->nocc; i++) {
        expr_free(s->occ[i].base);
        expr_free(s->occ[i].kappa);
    }
    if (s->G) expr_free(s->G);
}

/* Is `e` an atom candidate b^g: b free of x, g depending on x? */
static bool is_atom_power(const Expr* e, const Expr* x) {
    return head_is(e, SYM_Power) && e->data.function.arg_count == 2 &&
           free_of(e->data.function.args[0], x) &&
           !free_of(e->data.function.args[1], x) &&
           !is_lit_int(e->data.function.args[0], 0) &&
           !is_lit_int(e->data.function.args[0], 1);
}

static bool has_atom_power(const Expr* e, const Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (is_atom_power(e, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_atom_power(e->data.function.args[i], x)) return true;
    return false;
}

/* Split an x-dependent exponent g into  c + kappa G : c the x-free summands,
 * kappa the x-free factors of what is left, G the rest. All three owned. */
static void split_exponent(const Expr* g, const Expr* x,
                           Expr** c_out, Expr** kappa_out, Expr** G_out) {
    Expr* rest;
    if (head_is(g, SYM_Plus)) {
        size_t n = g->data.function.arg_count, nc = 0, nr = 0;
        Expr** cs = (Expr**)malloc(n * sizeof(Expr*));
        Expr** rs = (Expr**)malloc(n * sizeof(Expr*));
        for (size_t i = 0; i < n; i++) {
            Expr* a = g->data.function.args[i];
            if (free_of(a, x)) cs[nc++] = expr_copy(a);
            else rs[nr++] = expr_copy(a);
        }
        *c_out = nc ? simp(expr_new_function(mk_sym("Plus"), cs, nc)) : mk_int(0);
        rest = (nr == 1) ? rs[0] : simp(expr_new_function(mk_sym("Plus"), rs, nr));
        free(cs); free(rs);
    } else {
        *c_out = mk_int(0);
        rest = expr_copy((Expr*)g);
    }
    if (head_is(rest, SYM_Times)) {
        size_t n = rest->data.function.arg_count, nk = 0, ng = 0;
        Expr** ks = (Expr**)malloc(n * sizeof(Expr*));
        Expr** gs = (Expr**)malloc(n * sizeof(Expr*));
        for (size_t i = 0; i < n; i++) {
            Expr* a = rest->data.function.args[i];
            if (free_of(a, x)) ks[nk++] = expr_copy(a);
            else gs[ng++] = expr_copy(a);
        }
        *kappa_out = nk ? simp(expr_new_function(mk_sym("Times"), ks, nk)) : mk_int(1);
        *G_out = (ng == 1) ? gs[0] : simp(expr_new_function(mk_sym("Times"), gs, ng));
        free(ks); free(gs);
        expr_free(rest);
    } else {
        *kappa_out = mk_int(1);
        *G_out = rest;
    }
}

/* A base that is a positive real number: its atoms are ordinary exponentials
 * the rest of the cascade already handles, so they alone do not engage the
 * layer (they still join it when another atom does). */
static bool is_positive_number(const Expr* b) {
    if (!expr_is_numeric_quantity(b)) return false;
    return ask_true(mk_fn1("Positive", expr_copy((Expr*)b)));
}

/* Pass 1: record every occurrence (base, kappa) and check the single scale.
 * Atoms are not descended into: a tower 2^(2^n) is one atom of scale 2^n. */
static void collect_atoms(const Expr* e, ExpolyScan* s) {
    if (s->failed || !e || e->type != EXPR_FUNCTION) return;
    if (is_atom_power(e, s->x)) {
        Expr *c, *kappa, *G;
        split_exponent(e->data.function.args[1], s->x, &c, &kappa, &G);
        expr_free(c);
        if (!s->G) s->G = expr_copy(G);
        else if (!expr_eq(s->G, G)) s->failed = true;   /* a second scale */
        expr_free(G);
        if (s->failed) { expr_free(kappa); return; }
        Expr* b = e->data.function.args[0];
        for (size_t i = 0; i < s->nocc; i++)
            if (expr_eq(s->occ[i].base, b) && expr_eq(s->occ[i].kappa, kappa)) {
                expr_free(kappa); return;
            }
        if (s->nocc == 4 * EXPOLY_MAX_ATOMS) { expr_free(kappa); s->failed = true; return; }
        s->occ[s->nocc].base = expr_copy(b);
        s->occ[s->nocc].kappa = kappa;
        s->nocc++;
        return;
    }
    collect_atoms(e->data.function.head, s);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        collect_atoms(e->data.function.args[i], s);
}

/* Rational gcd of two positive rationals given as mpq. */
static void mpq_gcd_pos(mpq_t out, const mpq_t a, const mpq_t b) {
    mpz_t n, d;
    mpz_init(n); mpz_init(d);
    mpz_gcd(n, mpq_numref(a), mpq_numref(b));
    mpz_lcm(d, mpq_denref(a), mpq_denref(b));
    mpq_set_num(out, n);
    mpq_set_den(out, d);
    mpq_canonicalize(out);
    mpz_clear(n); mpz_clear(d);
}

/* Read a rational number expression into q. */
static bool expr_to_mpq(const Expr* e, mpq_t q) {
    if (e->type == EXPR_INTEGER) { mpq_set_si(q, e->data.integer, 1); return true; }
    if (e->type == EXPR_BIGINT) { mpq_set_z(q, e->data.bigint); return true; }
    if (head_is(e, SYM_Rational) && e->data.function.arg_count == 2) {
        Expr* n = e->data.function.args[0];
        Expr* d = e->data.function.args[1];
        mpz_t zn, zd;
        mpz_init(zn); mpz_init(zd);
        bool ok = true;
        if (n->type == EXPR_INTEGER) mpz_set_si(zn, n->data.integer);
        else if (n->type == EXPR_BIGINT) mpz_set(zn, n->data.bigint);
        else ok = false;
        if (d->type == EXPR_INTEGER) mpz_set_si(zd, d->data.integer);
        else if (d->type == EXPR_BIGINT) mpz_set(zd, d->data.bigint);
        else ok = false;
        if (ok) { mpq_set_num(q, zn); mpq_set_den(q, zd); mpq_canonicalize(q); }
        mpz_clear(zn); mpz_clear(zd);
        return ok;
    }
    return false;
}

static Expr* mpq_to_expr(const mpq_t q) {
    Expr* n = expr_new_bigint_from_mpz(mpq_numref(q));
    Expr* d = expr_new_bigint_from_mpz(mpq_denref(q));
    return simp(mk_div(n, d));
}

/* Pass 2: one atom per base, with unit k0 such that every occurrence's kappa
 * is an integer multiple of it (the rational gcd of the ratios kappa_i /
 * kappa_1). Occurrences whose ratio is not rational get atoms of their own. */
static void group_atoms(ExpolyScan* s) {
    bool* done = (bool*)calloc(s->nocc ? s->nocc : 1, sizeof(bool));
    for (size_t i = 0; i < s->nocc && !s->failed; i++) {
        if (done[i]) continue;
        mpq_t g, r;
        mpq_init(g); mpq_init(r);
        mpq_set_ui(g, 1, 1);
        done[i] = true;
        bool* member = (bool*)calloc(s->nocc, sizeof(bool));
        member[i] = true;
        for (size_t j = i + 1; j < s->nocc; j++) {
            if (done[j] || !expr_eq(s->occ[j].base, s->occ[i].base)) continue;
            Expr* ratio = simp(mk_div(expr_copy(s->occ[j].kappa), expr_copy(s->occ[i].kappa)));
            if (expr_to_mpq(ratio, r)) {
                mpq_abs(r, r);
                mpq_gcd_pos(g, g, r);
                done[j] = true;
                member[j] = true;
            }
            expr_free(ratio);
        }
        free(member);
        if (s->natoms == EXPOLY_MAX_ATOMS) { s->failed = true; mpq_clear(g); mpq_clear(r); break; }
        Expr* b = s->occ[i].base;
        bool numeric = expr_is_numeric_quantity(b);
        if (!numeric && !s->assumed) { s->failed = true; mpq_clear(g); mpq_clear(r); break; }
        char name[48];
        snprintf(name, sizeof name, "Limit`expolyAtom%zu$", s->natoms + 1);
        ExpolyAtom* a = &s->atoms[s->natoms++];
        a->base = expr_copy(b);
        a->kappa = simp(mk_times(expr_copy(s->occ[i].kappa), mpq_to_expr(g)));
        a->sym = mk_sym(name);
        a->orig = simp(mk_fn2("Power", expr_copy(b), mk_times(expr_copy(a->kappa), expr_copy(s->G))));
        a->mag = NULL;
        a->decay = 0;
        a->positive = numeric ? is_positive_number(b)
                              : refine_true(mk_fn2("Greater", expr_copy(b), mk_int(0)));
        if (!(numeric && a->positive)) s->interesting = true;
        mpq_clear(g); mpq_clear(r);
    }
    free(done);
}

/* Index of the atom for occurrence (b, kappa), and the integer power m with
 * b^(kappa G) = A^m; -1 when none. */
static int atom_of(const ExpolyScan* s, const Expr* b, const Expr* kappa, int64_t* m) {
    for (size_t j = 0; j < s->natoms; j++) {
        if (!expr_eq(s->atoms[j].base, b)) continue;
        Expr* ratio = simp(mk_div(expr_copy((Expr*)kappa), expr_copy(s->atoms[j].kappa)));
        bool ok = ratio->type == EXPR_INTEGER;
        if (ok) *m = ratio->data.integer;
        expr_free(ratio);
        if (ok) return (int)j;
    }
    return -1;
}

/* Rebuild `e` with every atom b^(c + kappa G) replaced by b^c A^m. */
static Expr* abstract_atoms(const Expr* e, ExpolyScan* s) {
    if (s->failed || !e || e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    if (is_atom_power(e, s->x)) {
        Expr *c, *kappa, *G;
        split_exponent(e->data.function.args[1], s->x, &c, &kappa, &G);
        expr_free(G);
        int64_t m = 0;
        int j = atom_of(s, e->data.function.args[0], kappa, &m);
        expr_free(kappa);
        if (j < 0) { expr_free(c); s->failed = true; return expr_copy((Expr*)e); }
        Expr* atom = (m == 1) ? expr_copy(s->atoms[j].sym)
                              : mk_fn2("Power", expr_copy(s->atoms[j].sym), mk_int(m));
        if (is_lit_int(c, 0)) { expr_free(c); return atom; }
        return mk_times(mk_fn2("Power", expr_copy(e->data.function.args[0]), c), atom);
    }
    size_t n = e->data.function.arg_count;
    Expr** args = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) args[i] = abstract_atoms(e->data.function.args[i], s);
    Expr* out = expr_new_function(expr_copy(e->data.function.head), args, n);
    free(args);
    return out;
}

static bool has_atom_sym(const Expr* e, const ExpolyScan* s, int* which) {
    for (size_t j = 0; j < s->natoms; j++)
        if (expr_has(e, s->atoms[j].sym)) { if (which) *which = (int)j; return true; }
    return false;
}

static size_t count_atom_syms(const Expr* e, const ExpolyScan* s, int* last) {
    size_t c = 0;
    for (size_t j = 0; j < s->natoms; j++)
        if (expr_has(e, s->atoms[j].sym)) { c++; if (last) *last = (int)j; }
    return c;
}

/* Put the atoms back: A_j -> b_j^(k_j G). Owned, evaluated. */
static Expr* deabstract(const Expr* e, const ExpolyScan* s) {
    if (!has_atom_sym(e, s, NULL)) return expr_copy((Expr*)e);
    Expr** rs = (Expr**)malloc(s->natoms * sizeof(Expr*));
    for (size_t j = 0; j < s->natoms; j++)
        rs[j] = mk_rule(expr_copy(s->atoms[j].sym), expr_copy(s->atoms[j].orig));
    Expr* out = simp(mk_fn2("ReplaceAll", expr_copy((Expr*)e),
                            expr_new_function(mk_sym("List"), rs, s->natoms)));
    free(rs);
    return out;
}

/* ---------------------------------------------------------------------- */
/* Monomials                                                               */
/* ---------------------------------------------------------------------- */
typedef struct {
    int64_t e[EXPOLY_MAX_ATOMS];
    Expr* coef;     /* owned */
    Expr* B;        /* the modulus base prod |b_j|^(k_j e_j), owned */
} ExpolyMono;

typedef struct {
    ExpolyMono m[EXPOLY_MAX_MONOMIALS];
    size_t n;
} ExpolyPoly;

static void poly_free(ExpolyPoly* p) {
    for (size_t i = 0; i < p->n; i++) {
        expr_free(p->m[i].coef);
        if (p->m[i].B) expr_free(p->m[i].B);
    }
    p->n = 0;
}

static Expr* atom_list_of(const ExpolyScan* s) {
    Expr** syms = (Expr**)malloc(s->natoms * sizeof(Expr*));
    for (size_t j = 0; j < s->natoms; j++) syms[j] = expr_copy(s->atoms[j].sym);
    Expr* l = expr_new_function(mk_sym("List"), syms, s->natoms);
    free(syms);
    return l;
}

/* CoefficientRules[poly, {A_1..A_k}] into p; false when not a polynomial in
 * the atoms or too large. */
static bool read_monomials(Expr* poly, const ExpolyScan* s, ExpolyPoly* p) {
    p->n = 0;
    Expr* atom_list = atom_list_of(s);
    bool ok = ask_true(mk_fn2("PolynomialQ", expr_copy(poly), expr_copy(atom_list)));
    Expr* rules = ok ? simp(mk_fn2("CoefficientRules", expr_copy(poly), expr_copy(atom_list))) : NULL;
    expr_free(atom_list);
    ok = ok && rules && head_is(rules, SYM_List) &&
         rules->data.function.arg_count >= 1 &&
         rules->data.function.arg_count <= EXPOLY_MAX_MONOMIALS;
    for (size_t i = 0; ok && i < rules->data.function.arg_count; i++) {
        Expr* r = rules->data.function.args[i];
        if (!head_is(r, SYM_Rule) || r->data.function.arg_count != 2 ||
            !head_is(r->data.function.args[0], SYM_List) ||
            r->data.function.args[0]->data.function.arg_count != s->natoms) { ok = false; break; }
        ExpolyMono* m = &p->m[p->n];
        Expr* ev = r->data.function.args[0];
        for (size_t j = 0; j < s->natoms; j++) {
            Expr* ej = ev->data.function.args[j];
            if (ej->type != EXPR_INTEGER || ej->data.integer < 0) { ok = false; break; }
            m->e[j] = ej->data.integer;
        }
        if (!ok) break;
        m->coef = expr_copy(r->data.function.args[1]);
        /* B_m = prod |b_j|^(k_j e_j), refined so Abs[r] -> r for r > 0. */
        Expr* B = mk_int(1);
        for (size_t j = 0; j < s->natoms; j++)
            if (m->e[j]) B = mk_times(B, mk_fn2("Power", expr_copy(s->atoms[j].mag), mk_int(m->e[j])));
        m->B = refine(B);
        p->n++;
    }
    if (rules) expr_free(rules);
    if (!ok) poly_free(p);
    return ok;
}

static bool same_monomial(const ExpolyMono* a, const ExpolyMono* b, size_t k) {
    for (size_t j = 0; j < k; j++) if (a->e[j] != b->e[j]) return false;
    return true;
}

static bool is_constant_monomial(const ExpolyMono* a, size_t k) {
    for (size_t j = 0; j < k; j++) if (a->e[j]) return false;
    return true;
}

/* ---------------------------------------------------------------------- */
/* Sub-limits of coefficients                                              */
/* ---------------------------------------------------------------------- */
typedef struct {
    const Expr* x;
    const Expr* top;              /* the f this call was asked about */
    Expr* G;                      /* oriented scale, -> +Infinity */
    ExpolyScan* scan;
    LimitExpolySubFn sub;
    LimitExpolyBoundFn bound;
    void* subctx;
} ExpolyCtx;

static Expr* sublimit(ExpolyCtx* c, Expr* g_adopt) {
    if (!g_adopt) return NULL;
    /* Never ask the caller about the very expression it asked us about. */
    if (expr_eq(g_adopt, (Expr*)c->top)) { expr_free(g_adopt); return NULL; }
    Expr* v = c->sub(g_adopt, c->subctx);
    expr_free(g_adopt);
    if (v && !free_of(v, c->x)) { expr_free(v); v = NULL; }
    return v;
}

/* Limit of a coefficient (free of abstraction symbols; it may hold atoms
 * inside opaque Limit`expolyCoef[...] pieces). Sums, products and integer
 * powers of pieces with finite limits combine by the algebra of limits, so a
 * piece is only ever asked about on its own; anything else goes to the
 * caller's cascade whole. */
static Expr* lim_coef(ExpolyCtx* cx, const Expr* e) {
    if (!has_head_named(e, COEF_HEAD)) return sublimit(cx, expr_copy((Expr*)e));
    if (is_head_named(e, COEF_HEAD) && e->data.function.arg_count == 1)
        return sublimit(cx, expr_copy(e->data.function.args[0]));
    Expr* ex = NULL;
    const Expr* w = e;
    if (head_is(e, SYM_Times) || head_is(e, SYM_Power)) {
        ex = simp(mk_fn1("Expand", expr_copy((Expr*)e)));
        w = ex;
    }
    Expr* out = NULL;
    if (head_is(w, SYM_Plus) || head_is(w, SYM_Times)) {
        size_t n = w->data.function.arg_count;
        Expr** parts = (Expr**)malloc(n * sizeof(Expr*));
        bool ok = true;
        size_t got = 0;
        for (size_t i = 0; ok && i < n; i++) {
            parts[i] = lim_coef(cx, w->data.function.args[i]);
            got = i + 1;
            if (!is_finite_value(parts[i])) ok = false;
        }
        if (ok) {
            out = simp(expr_new_function(mk_sym(head_is(w, SYM_Plus) ? "Plus" : "Times"), parts, n));
        } else {
            for (size_t i = 0; i < got; i++) if (parts[i]) expr_free(parts[i]);
        }
        free(parts);
    } else if (head_is(w, SYM_Power) && w->data.function.arg_count == 2 &&
               w->data.function.args[1]->type == EXPR_INTEGER) {
        Expr* L = lim_coef(cx, w->data.function.args[0]);
        int64_t k = w->data.function.args[1]->data.integer;
        if (is_finite_value(L) && (k > 0 || !possible_zero(L)))
            out = simp(mk_fn2("Power", L, mk_int(k)));
        else if (L) expr_free(L);
    }
    if (!out) out = sublimit(cx, strip_coef(w));
    if (ex) expr_free(ex);
    return out;
}

/* ---------------------------------------------------------------------- */
/* Negligibility                                                           */
/* ---------------------------------------------------------------------- */

/* Is lim (c(x) beta^G(x)) = 0 ?  `c` borrowed (a coefficient), `beta`
 * borrowed (a positive constant). See the header comment for the argument. */
static bool vanishes(ExpolyCtx* cx, const Expr* c, const Expr* beta) {
    if (is_lit_int(c, 0)) return true;
    bool beta_one = is_lit_int(beta, 1);

    /* Split c into factors; a factor with a finite limit is bounded near the
     * point, so it only lowers l and is dropped. */
    size_t nf = head_is(c, SYM_Times) ? c->data.function.arg_count : 1;
    Expr** growth = (Expr**)malloc(nf * sizeof(Expr*));
    size_t ng = 0;
    bool ok = true, zero_factor = false;
    for (size_t i = 0; ok && i < nf; i++) {
        const Expr* fi = head_is(c, SYM_Times) ? c->data.function.args[i] : c;
        if (free_of(fi, cx->x) && !has_head_named(fi, COEF_HEAD)) continue;
        Expr* L = lim_coef(cx, fi);
        if (is_finite_value(L)) {
            if (possible_zero(L)) zero_factor = true;
        } else if (L && is_infinite_value(L)) {
            Expr* plain = strip_coef(fi);
            if (is_infinity_sym(L))      growth[ng++] = plain;
            else if (is_neg_infinity(L)) growth[ng++] = simp(mk_times(mk_int(-1), plain));
            else                         growth[ng++] = mk_fn1("Abs", plain);
        } else {
            /* No limit (an oscillating factor): bound its modulus. */
            Expr* C = cx->bound ? cx->bound((Expr*)fi, cx->subctx) : NULL;
            Expr* LC = C ? sublimit(cx, expr_copy(C)) : NULL;
            if (is_finite_value(LC)) {
                if (possible_zero(LC)) zero_factor = true;
                expr_free(C);
            } else if (LC && is_infinity_sym(LC)) {
                growth[ng++] = C;
            } else {
                if (C) expr_free(C);
                ok = false;
            }
            if (LC) expr_free(LC);
        }
        if (L) expr_free(L);
    }
    if (ok && ng == 0) {
        ok = beta_one ? zero_factor : mag_lt_one(beta, 0);       /* l <= 0 */
    } else if (ok) {
        if (beta_one) ok = false;
        else {
            /* l = lim Log[prod growth] / G. */
            Expr* prod = simp(expr_new_function(mk_sym("Times"), growth, ng));
            ng = 0;
            Expr* l = sublimit(cx, mk_div(mk_fn1("Log", prod), expr_copy(cx->G)));
            ok = false;
            if (l) {
                if (is_neg_infinity(l)) ok = true;
                else if (is_finite_value(l)) {
                    Expr* scaled = simp(mk_times(mk_fn2("Power", mk_sym("E"), expr_copy(l)),
                                                 expr_copy((Expr*)beta)));
                    ok = mag_lt_one(scaled, 0);
                    expr_free(scaled);
                }
                expr_free(l);
            }
        }
    }
    for (size_t i = 0; i < ng; i++) expr_free(growth[i]);
    free(growth);
    return ok;
}

/* vanishes() for the term ratio  (num coef / den coef) * (B_num / B_den)^G. */
static bool term_negligible(ExpolyCtx* cx, const ExpolyMono* num, const ExpolyMono* den) {
    Expr* c = simp(mk_div(expr_copy(num->coef), expr_copy(den->coef)));
    Expr* beta = refine(mk_div(expr_copy(num->B), expr_copy(den->B)));
    bool v = vanishes(cx, c, beta);
    expr_free(c);
    expr_free(beta);
    return v;
}

/* Index of the dominant monomial of a polynomial, or -1. The constant
 * monomial is tried first: it is the usual winner and costs the fewest
 * sub-limits. */
static int dominant_index(ExpolyCtx* cx, const ExpolyPoly* Q, size_t k) {
    size_t order[EXPOLY_MAX_MONOMIALS], no = 0;
    for (size_t i = 0; i < Q->n; i++) if (is_constant_monomial(&Q->m[i], k)) order[no++] = i;
    for (size_t i = 0; i < Q->n; i++) if (!is_constant_monomial(&Q->m[i], k)) order[no++] = i;
    for (size_t t = 0; t < no; t++) {
        size_t m = order[t];
        bool dom = true;
        for (size_t j = 0; dom && j < Q->n; j++)
            if (j != m && !term_negligible(cx, &Q->m[j], &Q->m[m])) dom = false;
        if (dom) return (int)m;
    }
    return -1;
}

/* Numerator and denominator of `e` (rational in the atoms) as monomial
 * lists. */
static bool split_fraction(ExpolyCtx* cx, const Expr* e, ExpolyPoly* P, ExpolyPoly* Q) {
    Expr* tog = simp(mk_fn1("Together", expr_copy((Expr*)e)));
    Expr* num = simp(mk_fn1("Numerator", expr_copy(tog)));
    Expr* den = simp(mk_fn1("Denominator", tog));
    bool ok = read_monomials(num, cx->scan, P) && read_monomials(den, cx->scan, Q);
    expr_free(num);
    expr_free(den);
    if (!ok) { poly_free(P); poly_free(Q); }
    return ok;
}

/* ---------------------------------------------------------------------- */
/* The rational core                                                       */
/* ---------------------------------------------------------------------- */

/* Step 3: |f| -> Infinity through a dominant P monomial. */
static Expr* infinite_verdict(ExpolyCtx* cx, const ExpolyPoly* P, const ExpolyMono* qd) {
    const ExpolyScan* s = cx->scan;
    for (size_t i = 0; i < P->n; i++) {
        const ExpolyMono* pi = &P->m[i];
        if (same_monomial(pi, qd, s->natoms)) continue;
        bool dom = true;
        for (size_t j = 0; dom && j < P->n; j++)
            if (j != i && !term_negligible(cx, &P->m[j], pi)) dom = false;
        if (!dom) continue;
        /* |q* m*| / |p+ m+| -> 0, i.e. f is unbounded. */
        if (!term_negligible(cx, qd, pi)) return NULL;
        /* Phase of m+ / m*: trivial when every atom whose power differs has
         * a positive base; then the direction is that of p+ / q*. */
        bool positive_phase = true;
        for (size_t j = 0; j < s->natoms; j++)
            if (pi->e[j] != qd->e[j] && !s->atoms[j].positive) positive_phase = false;
        if (!positive_phase) return mk_sym("ComplexInfinity");
        Expr* ratio = simp(mk_div(expr_copy(pi->coef), expr_copy(qd->coef)));
        Expr* rho = lim_coef(cx, ratio);
        expr_free(ratio);
        Expr* out = NULL;
        if (rho && is_infinite_value(rho) && !is_sym(rho, "ComplexInfinity")) {
            out = rho; rho = NULL;
        } else if (is_finite_value(rho) && !possible_zero(rho)) {
            if (refine_true(mk_fn2("Greater", expr_copy(rho), mk_int(0))))
                out = mk_sym("Infinity");
            else if (refine_true(mk_fn2("Less", expr_copy(rho), mk_int(0))))
                out = simp(mk_times(mk_int(-1), mk_sym("Infinity")));
            else if (expr_is_numeric_quantity(rho))
                out = simp(mk_fn1("DirectedInfinity", expr_copy(rho)));
        }
        if (rho) expr_free(rho);
        return out;
    }
    return NULL;
}

/* Limit of `fa`, rational in the abstraction symbols. */
static Expr* rational_core(ExpolyCtx* cx, const Expr* fa) {
    const ExpolyScan* s = cx->scan;
    ExpolyPoly P = { .n = 0 }, Q = { .n = 0 };
    if (!split_fraction(cx, fa, &P, &Q)) return NULL;
    Expr* out = NULL;

    int d = dominant_index(cx, &Q, s->natoms);
    if (d >= 0) {
        const ExpolyMono* qd = &Q.m[d];
        /* Step 2: every other P term negligible against q* m*. */
        const ExpolyMono* pd = NULL;
        bool rest_small = true;
        for (size_t i = 0; i < P.n; i++) {
            if (same_monomial(&P.m[i], qd, s->natoms)) { pd = &P.m[i]; continue; }
            if (rest_small && !term_negligible(cx, &P.m[i], qd)) rest_small = false;
        }
        if (rest_small) {
            Expr* L = NULL;
            if (is_constant_monomial(qd, s->natoms)) {
                /* The dominant monomial is 1: lim f = lim f|_(atoms -> 0), in
                 * the user's form ((1 - r)^-1, not -(-1 + r)^-1), whenever
                 * setting the atoms to 0 leaves a well-defined expression. */
                Expr** rs = (Expr**)malloc(s->natoms * sizeof(Expr*));
                for (size_t j = 0; j < s->natoms; j++)
                    rs[j] = mk_rule(expr_copy(s->atoms[j].sym), mk_int(0));
                Expr* f0 = simp(mk_fn2("ReplaceAll", expr_copy((Expr*)fa),
                                       expr_new_function(mk_sym("List"), rs, s->natoms)));
                free(rs);
                if (f0 && !has_divergence(f0)) L = lim_coef(cx, f0);
                if (f0) expr_free(f0);
                if (L && !is_finite_value(L)) { expr_free(L); L = NULL; }
            }
            if (!L) {
                if (pd) {
                    Expr* ratio = simp(mk_div(expr_copy(pd->coef), expr_copy(qd->coef)));
                    L = lim_coef(cx, ratio);
                    expr_free(ratio);
                } else {
                    L = mk_int(0);
                }
            }
            if (is_finite_value(L)) {
                out = L; L = NULL;
            } else if (L && is_infinite_value(L) && pd) {
                bool rel = true;
                for (size_t i = 0; rel && i < P.n; i++)
                    if (&P.m[i] != pd && !term_negligible(cx, &P.m[i], pd)) rel = false;
                if (rel) { out = L; L = NULL; }
            }
            if (L) expr_free(L);
        } else {
            out = infinite_verdict(cx, &P, qd);
        }
    }
    poly_free(&P);
    poly_free(&Q);
    return out;
}

/* ---------------------------------------------------------------------- */
/* Atoms inside transcendental heads                                       */
/* ---------------------------------------------------------------------- */

/* A value on no branch cut of Log / fractional powers: a positive real, or a
 * number with nonzero imaginary part. */
static bool off_branch_cut(const Expr* v) {
    if (refine_true(mk_fn2("Greater", expr_copy((Expr*)v), mk_int(0)))) return true;
    if (expr_is_numeric_quantity(v))
        return ask_true(mk_fn1("Not", mk_fn2("Equal", mk_fn1("Im", expr_copy((Expr*)v)), mk_int(0))));
    return false;
}

/* Is g(t) built only from heads analytic at t = 0 (meromorphic for the
 * reciprocal trig family), with every Log argument and every fractional
 * power's base off its branch cut at t = 0? Only then is the Laurent series
 * at 0 the behaviour from every direction. */
static bool analytic_at_zero(const Expr* g, const Expr* t) {
    if (!g || g->type != EXPR_FUNCTION || free_of(g, t)) return true;
    const Expr* h = g->data.function.head;
    if (h->type != EXPR_SYMBOL) return false;
    const char* nm = h->data.symbol.name;
    size_t n = g->data.function.arg_count;
    static const char* const entire[] = {
        "Plus", "Times", "Sin", "Cos", "Tan", "Cot", "Sec", "Csc",
        "Sinh", "Cosh", "Tanh", "Coth", "Sech", "Csch", "Erf", NULL };
    bool ok = false;
    for (size_t i = 0; entire[i]; i++) if (strcmp(nm, entire[i]) == 0) ok = true;
    if (!ok && strcmp(nm, "Power") == 0 && n == 2) {
        const Expr* b = g->data.function.args[0];
        const Expr* p = g->data.function.args[1];
        if (p->type == EXPR_INTEGER || is_sym(b, "E")) ok = true;
        else {
            Expr* b0 = simp(mk_fn2("ReplaceAll", expr_copy((Expr*)b), mk_rule(expr_copy((Expr*)t), mk_int(0))));
            ok = b0 && off_branch_cut(b0);
            if (b0) expr_free(b0);
        }
    }
    if (!ok && strcmp(nm, "Log") == 0 && n == 1) {
        Expr* a0 = simp(mk_fn2("ReplaceAll", expr_copy(g->data.function.args[0]), mk_rule(expr_copy((Expr*)t), mk_int(0))));
        ok = a0 && off_branch_cut(a0);
        if (a0) expr_free(a0);
    }
    if (!ok && strcmp(nm, "ArcTan") == 0 && n == 1) {
        Expr* a0 = simp(mk_fn2("ReplaceAll", expr_copy(g->data.function.args[0]), mk_rule(expr_copy((Expr*)t), mk_int(0))));
        ok = a0 && refine_true(mk_fn2("Element", expr_copy(a0), mk_sym("Reals")));
        if (a0) expr_free(a0);
    }
    if (!ok) return false;
    for (size_t i = 0; i < n; i++)
        if (!analytic_at_zero(g->data.function.args[i], t)) return false;
    return true;
}

/* Leading term c t^k of g's Laurent series at t = 0 (g analytic there by
 * analytic_at_zero). Returns false when the series cannot be read. */
static bool leading_term(const Expr* g, const Expr* t, int64_t* k, Expr** c) {
    static const int orders[] = { 3, 8 };
    for (size_t oi = 0; oi < 2; oi++) {
        Expr* ser = simp(mk_fn2("Series", expr_copy((Expr*)g),
                                mk_fn3("List", expr_copy((Expr*)t), mk_int(0), mk_int(orders[oi]))));
        if (!ser) return false;
        if (free_of(ser, t) && !head_is(ser, SYM_SeriesData)) {
            bool nz = !possible_zero(ser);
            if (nz) { *k = 0; *c = ser; return true; }
            expr_free(ser);
            return false;            /* identically zero */
        }
        if (!head_is(ser, SYM_SeriesData) || ser->data.function.arg_count != 6) { expr_free(ser); return false; }
        Expr* coefs = ser->data.function.args[2];
        Expr* nmin = ser->data.function.args[3];
        Expr* den = ser->data.function.args[5];
        if (!is_lit_int(den, 1) || nmin->type != EXPR_INTEGER || !head_is(coefs, SYM_List)) {
            expr_free(ser); return false;
        }
        for (size_t i = 0; i < coefs->data.function.arg_count; i++) {
            Expr* ci = coefs->data.function.args[i];
            if (!free_of(ci, t)) { expr_free(ser); return false; }   /* Log[t] term */
            if (!possible_zero(ci)) {
                *k = nmin->data.integer + (int64_t)i;
                *c = expr_copy(ci);
                expr_free(ser);
                return true;
            }
        }
        expr_free(ser);
    }
    return false;
}

/* Rule (a): f depends on x only through the one atom t, |t| -> 0 or
 * Infinity. */
static Expr* single_atom_limit(ExpolyCtx* cx, const Expr* fa, int j) {
    ExpolyAtom* a = &cx->scan->atoms[j];
    if (!a->decay) return NULL;
    Expr* t = a->sym;
    Expr* g = (a->decay > 0) ? expr_copy((Expr*)fa)
            : simp(mk_fn2("ReplaceAll", expr_copy((Expr*)fa),
                          mk_rule(expr_copy(t), mk_fn2("Power", expr_copy(t), mk_int(-1)))));
    Expr* out = NULL;
    int64_t k = 0;
    Expr* c = NULL;
    if (analytic_at_zero(g, t) && leading_term(g, t, &k, &c)) {
        if (k > 0) out = mk_int(0);
        else if (k == 0) { out = c; c = NULL; }
        else out = mk_sym("ComplexInfinity");
    }
    if (c) expr_free(c);
    expr_free(g);
    return out;
}

static Expr* wrap_coef(Expr* e_adopt) {
    if (!e_adopt) return NULL;
    Expr* args[1] = { e_adopt };
    return expr_new_function(mk_sym(COEF_HEAD), args, 1);
}

/* Rule (c): Log[E] = G sum e_j k_j Log[b_j] + Log[E / m*] when E's dominant
 * monomial m* = m*_P / m*_Q has positive bases. NULL when inapplicable. */
static Expr* log_dominant_split(ExpolyCtx* cx, const Expr* E) {
    const ExpolyScan* s = cx->scan;
    ExpolyPoly P = { .n = 0 }, Q = { .n = 0 };
    if (!split_fraction(cx, E, &P, &Q)) return NULL;
    Expr* out = NULL;
    int dp = dominant_index(cx, &P, s->natoms);
    int dq = dp >= 0 ? dominant_index(cx, &Q, s->natoms) : -1;
    if (dp >= 0 && dq >= 0) {
        Expr* lin = mk_int(0);
        bool ok = true;
        Expr* mstar = mk_int(1);
        for (size_t j = 0; j < s->natoms; j++) {
            int64_t ej = P.m[dp].e[j] - Q.m[dq].e[j];
            if (!ej) continue;
            if (!s->atoms[j].positive) { ok = false; break; }
            lin = mk_fn2("Plus", lin, mk_times(mk_int(ej),
                         mk_times(expr_copy(s->atoms[j].kappa), mk_fn1("Log", expr_copy(s->atoms[j].base)))));
            mstar = mk_times(mstar, mk_fn2("Power", expr_copy(s->atoms[j].orig), mk_int(ej)));
        }
        lin = simp(lin);
        mstar = simp(mstar);
        if (ok && !possible_zero(lin)) {
            Expr* rem = simp(mk_div(deabstract(E, s), mstar));
            mstar = NULL;
            out = mk_fn2("Plus", mk_times(lin, expr_copy(s->G)),
                         wrap_coef(mk_fn1("Log", rem)));
            lin = NULL;
        }
        if (lin) expr_free(lin);
        if (mstar) expr_free(mstar);
    }
    poly_free(&P);
    poly_free(&Q);
    return out;
}

/* Is the head application e a rational operation (left to Together)? */
static bool is_rational_node(const Expr* e) {
    if (head_is(e, SYM_Plus) || head_is(e, SYM_Times)) return true;
    return head_is(e, SYM_Power) && e->data.function.arg_count == 2 &&
           e->data.function.args[1]->type == EXPR_INTEGER;
}

/* Walk the rational structure of fa; every transcendental subterm holding an
 * abstraction symbol is rewritten by rule (b) or (c), or made an opaque
 * coefficient. *changed records a rule firing. */
static Expr* rewrite_heads(ExpolyCtx* cx, const Expr* e, bool* changed) {
    const ExpolyScan* s = cx->scan;
    if (!e || e->type != EXPR_FUNCTION || !has_atom_sym(e, s, NULL)) return expr_copy((Expr*)e);
    if (is_rational_node(e)) {
        size_t n = e->data.function.arg_count;
        Expr** args = (Expr**)malloc(n * sizeof(Expr*));
        for (size_t i = 0; i < n; i++) args[i] = rewrite_heads(cx, e->data.function.args[i], changed);
        Expr* out = expr_new_function(expr_copy(e->data.function.head), args, n);
        free(args);
        return out;
    }
    if (head_is(e, SYM_Log) && e->data.function.arg_count == 1) {
        Expr* r = log_dominant_split(cx, e->data.function.args[0]);
        if (r) { *changed = true; return r; }
    }
    int j = -1;
    if (free_of(e, cx->x) && count_atom_syms(e, s, &j) == 1 && s->atoms[j].decay > 0) {
        Expr* t = s->atoms[j].sym;
        int64_t k = 0;
        Expr* c = NULL;
        if (analytic_at_zero(e, t) && leading_term(e, t, &k, &c) && k >= 1) {
            /* S = c t^k Phi with Phi = S / (c t^k) -> 1. */
            Expr* tk = mk_fn2("Power", expr_copy(t), mk_int(k));
            Expr* phi = simp(mk_div(expr_copy((Expr*)e), mk_times(expr_copy(c), expr_copy(tk))));
            Expr* phi_x = deabstract(phi, s);
            expr_free(phi);
            *changed = true;
            return mk_times(mk_times(c, tk), wrap_coef(phi_x));
        }
        if (c) expr_free(c);
    }
    return wrap_coef(deabstract(e, s));
}

/* ---------------------------------------------------------------------- */
/* Entry point                                                             */
/* ---------------------------------------------------------------------- */
Expr* limit_expoly(Expr* f, Expr* x, Expr* point, int side, bool assumed,
                   LimitExpolySubFn sub, LimitExpolyBoundFn bound, void* subctx) {
    if (!f || f->type != EXPR_FUNCTION || !sub) return NULL;
    bool at_pinf = is_infinity_sym(point), at_ninf = is_neg_infinity(point);
    if (!at_pinf && !at_ninf && side == 0) return NULL;   /* two-sided finite point */
    if (!has_atom_power(f, x)) return NULL;
    /* A TimeConstrained unwind skips the decrement below; registered once so
     * the counter is restored on a timeout (check-tc-unwind). */
    static bool nesting_registered = false;
    if (!nesting_registered) {
        tc_register_unwind_counter(&g_expoly_nesting);
        nesting_registered = true;
    }
    if (g_expoly_nesting >= EXPOLY_MAX_NESTING) return NULL;

    ExpolyScan s;
    memset(&s, 0, sizeof s);
    s.x = x;
    s.assumed = assumed;
    collect_atoms(f, &s);
    if (!s.failed && s.nocc > 0) group_atoms(&s);
    if (s.failed || s.natoms == 0 || !s.interesting) { scan_free(&s); return NULL; }

    g_expoly_nesting++;
    ExpolyCtx cx = { x, f, NULL, &s, sub, bound, subctx };
    Expr* out = NULL;
    Expr* fa = NULL;

    /* The scale must tend to a real infinity, and be real near the point:
     * |b^(k G)| = |b|^(k G) needs a real exponent. */
    Expr* LG = sublimit(&cx, expr_copy(s.G));
    int orient = 0;
    if (LG && is_infinity_sym(LG)) orient = +1;
    else if (LG && is_neg_infinity(LG)) orient = -1;
    if (LG) expr_free(LG);
    if (!orient) goto done;
    {
        Expr* near;
        if (at_pinf)      near = mk_fn2("Greater", expr_copy(x), mk_int(0));
        else if (at_ninf) near = mk_fn2("Less", expr_copy(x), mk_int(0));
        else near = mk_fn2(side > 0 ? "Greater" : "Less", expr_copy(x), expr_copy(point));
        Expr* q = mk_fn2("Refine", mk_fn2("Element", expr_copy(s.G), mk_sym("Reals")),
                         mk_fn2("And", mk_sym("$Assumptions"), near));
        if (!ask_true(q)) goto done;
    }
    cx.G = orient > 0 ? expr_copy(s.G) : simp(mk_times(mk_int(-1), expr_copy(s.G)));

    /* Moduli of the atoms: |b|^k0 (orientation folded in), and whether each
     * atom decays or grows. */
    for (size_t j = 0; j < s.natoms; j++) {
        ExpolyAtom* a = &s.atoms[j];
        if (!refine_true(mk_fn2("Element", expr_copy(a->kappa), mk_sym("Reals")))) goto done;
        Expr* k = orient > 0 ? expr_copy(a->kappa) : simp(mk_times(mk_int(-1), expr_copy(a->kappa)));
        a->mag = refine(mk_fn2("Power", mk_fn1("Abs", expr_copy(a->base)), k));
        a->decay = mag_lt_one(a->mag, 0) ? +1 : mag_gt_one(a->mag, 0) ? -1 : 0;
    }

    fa = abstract_atoms(f, &s);
    if (s.failed) goto done;
    fa = simp(fa);

    /* Rational in the atoms: the core decides it. */
    bool rational = true;
    {
        ExpolyPoly P = { .n = 0 }, Q = { .n = 0 };
        rational = split_fraction(&cx, fa, &P, &Q);
        poly_free(&P);
        poly_free(&Q);
    }
    if (rational) { out = rational_core(&cx, fa); goto done; }

    /* Rule (a): x only through one atom. */
    {
        int j = -1;
        if (free_of(fa, x) && count_atom_syms(fa, &s, &j) == 1) {
            out = single_atom_limit(&cx, fa, j);
            goto done;
        }
    }

    /* Rules (b), (c): rewrite the transcendental subterms, then the core. */
    {
        bool changed = false;
        Expr* fr = rewrite_heads(&cx, fa, &changed);
        Expr* frs = simp(fr);
        if (changed || has_atom_sym(frs, &s, NULL)) out = rational_core(&cx, frs);
        expr_free(frs);
    }

done:
    /* An abstraction symbol or a coefficient wrapper in the answer would be a
     * bug, not a limit. */
    if (out && (has_head_named(out, COEF_HEAD) || has_atom_sym(out, &s, NULL))) {
        expr_free(out);
        out = NULL;
    }
    if (fa) expr_free(fa);
    if (cx.G) expr_free(cx.G);
    scan_free(&s);
    g_expoly_nesting--;
    return out;
}
