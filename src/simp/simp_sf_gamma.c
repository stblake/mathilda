/*
 * simp_sf_gamma.c -- special-function Simplify descriptors: the Gamma family.
 *
 * Heads: Gamma[z], Gamma[a, z] (upper incomplete), LogGamma, BarnesG, and the
 * Gamma-ratio heads Pochhammer, Beta, Binomial, Factorial, which are
 * canonicalised onto Gamma.  Every identity below is derived in
 * docs/design/simp_special_functions.md (section Gamma) and checked
 * numerically by tests/test_simp_sf_gamma.c.
 *
 * Recurrences (rank 1, basis v(z) = (C[z], 1), up matrix rows given):
 *
 *   Gamma[z+1]    = z Gamma[z]                       [[z, 0]]
 *       Gamma(z+1) = Int_0^Inf t^z e^-t dt, integrate by parts once.
 *       Bulk: Gamma[z+k]/Gamma[z] = Pochhammer[z, k]  (k > 0),
 *             1/Pochhammer[z+k, -k]                   (k < 0).
 *   Gamma[a+1, z] = a Gamma[a, z] + z^a E^-z         [[a, z^a E^-z]]
 *       Gamma(a+1, z) = Int_z^Inf t^a e^-t dt, by parts:
 *       [-t^a e^-t]_z^Inf + a Int_z^Inf t^(a-1) e^-t dt.
 *   LogGamma[z+1] = LogGamma[z] + Log[z]             [[1, Log[z]]]
 *       Both sides are analytic on C \ (-Inf, 0] and agree for z > 0
 *       (log of the Gamma recurrence), hence agree on the whole slit plane:
 *       the principal-branch identity holds wherever LogGamma is defined.
 *   BarnesG[z+1]  = Gamma[z] BarnesG[z]              [[Gamma[z], 0]]
 *       The defining functional equation of the Barnes G-function.
 *
 * Canonical generators (applied when the expression holds >= 2 Gamma-type
 * atoms, so a lone Beta[a, b] is never expanded for nothing):
 *
 *   Factorial[n]     = Gamma[n + 1]
 *   Pochhammer[a, n] = Gamma[a + n] / Gamma[a]
 *   Beta[a, b]       = Gamma[a] Gamma[b] / Gamma[a + b]     (Euler)
 *   Binomial[n, k]   = Gamma[n + 1] / (Gamma[k + 1] Gamma[n - k + 1])
 *
 *   (as meromorphic identities; at the removable cases where Binomial is
 *   defined by a limit -- negative integer n -- the rewrite, like every
 *   Simplify rewrite, holds generically).
 *
 * Reflection (Euler): Gamma[w] Gamma[1 - w] = Pi / Sin[Pi w].  Gamma[mu] is
 * reflected onto Gamma[1 - mu] only when an atom of the class of 1 - mu is
 * present, and mu is the less canonical of the two (its symbolic part reads
 * negative; numerically, frac(mu) > 1/2).  For mu = k + r - t (k integer,
 * 0 <= r < 1, t the positive-reading symbolic part) the sine phase is folded:
 * Sin[Pi mu] = -(-1)^k Sin[Pi (t - r)], so the family of t stays intact.
 *
 * Multiplication (Gauss): Gamma[m z] = (2 Pi)^((1-m)/2) m^(m z - 1/2)
 * Prod_{j=0}^{m-1} Gamma[z + j/m], applied to Gamma[m s + c] when a Gamma of
 * symbolic part s is present (m = 2 is Legendre's duplication formula).
 *
 * Refold passes put Gamma ratios back into the heads the input was written
 * with (Factorial, Pochhammer, Beta, Binomial) when that scores lower.
 */

#include <stdlib.h>
#include <string.h>
#include "expr.h"
#include "eval.h"
#include "sym_names.h"
#include "simp.h"
#include "simp_internal.h"
#include "simp_sf_engine.h"

/* Gauss multiplication is a heuristic rewrite (one Gamma becomes m), not a
 * decision procedure: it is attempted for multipliers up to this bound. */
#define GAMMA_MULT_MAX 16

/* Largest integer offset m folded by the Beta refold Gamma[u] Gamma[w] /
 * Gamma[u + w + m] (each unit of m costs one Pochhammer factor). */
#define BETA_REFOLD_SHIFT 4

/* ---- recurrences ---------------------------------------------------------- */

static bool up_gamma(Expr* const* a, int d, Expr** M) {
    if (d != 0) return false;
    M[0] = sf_cp(a[0]); M[1] = sf_int(0);
    return true;
}

static Expr* bulk_gamma(Expr* const* a, int d, int64_t k) {
    if (d != 0) return NULL;
    if (k > 0) return sf_call("Pochhammer", (Expr*[]){ sf_cp(a[0]), sf_int(k) }, 2);
    Expr* lo = sf_plus(sf_cp(a[0]), sf_int(k));
    return sf_pow(sf_call("Pochhammer", (Expr*[]){ lo, sf_int(-k) }, 2), sf_int(-1));
}

static bool up_gamma_inc(Expr* const* a, int d, Expr** M) {
    if (d != 0) return false;
    M[0] = sf_cp(a[0]);
    M[1] = sf_times(sf_pow(sf_cp(a[1]), sf_cp(a[0])),
                    sf_pow(sf_sym(SYM_E), sf_times(sf_int(-1), sf_cp(a[1]))));
    return true;
}

static bool up_loggamma(Expr* const* a, int d, Expr** M) {
    if (d != 0) return false;
    M[0] = sf_int(1); M[1] = sf_mk1(SYM_Log, sf_cp(a[0]));
    return true;
}

static bool up_barnesg(Expr* const* a, int d, Expr** M) {
    if (d != 0) return false;
    M[0] = sf_mk1(SYM_Gamma, sf_cp(a[0])); M[1] = sf_int(0);
    return true;
}

/* ---- Gamma-type atoms and their implied Gamma arguments -------------------- */

/* The Gamma arguments an atom stands for (owned into out[], count returned;
 * 0 for a non-Gamma-type atom).  out must hold 3. */
static size_t gamma_args_of(const Expr* e, Expr** out) {
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return 0;
    const char* h = e->data.function.head->data.symbol.name;
    size_t n = e->data.function.arg_count;
    Expr* const* a = e->data.function.args;
    if (h == SYM_Gamma && n == 1) { out[0] = sf_cp(a[0]); return 1; }
    if (h == SYM_Factorial && n == 1) { out[0] = sf_plus(sf_cp(a[0]), sf_int(1)); return 1; }
    if (h == SYM_Pochhammer && n == 2) {
        out[0] = sf_cp(a[0]); out[1] = sf_plus(sf_cp(a[0]), sf_cp(a[1])); return 2;
    }
    if (h == SYM_Beta && n == 2) {
        out[0] = sf_cp(a[0]); out[1] = sf_cp(a[1]);
        out[2] = sf_plus(sf_cp(a[0]), sf_cp(a[1])); return 3;
    }
    if (h == SYM_Binomial && n == 2) {
        out[0] = sf_plus(sf_cp(a[0]), sf_int(1));
        out[1] = sf_plus(sf_cp(a[1]), sf_int(1));
        out[2] = sf_mk1("Expand", sf_plus(sf_minus(sf_cp(a[0]), sf_cp(a[1])), sf_int(1)));
        return 3;
    }
    return 0;
}

/* Number of implied Gamma arguments in e: a lone Beta[a, 1 - a] counts 3,
 * since its own arguments can interact (reflection, a + b = 1). */
static size_t count_gamma_type(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return 0;
    Expr* tmp[3];
    size_t k = gamma_args_of(e, tmp);
    for (size_t i = 0; i < k; i++) expr_free(tmp[i]);
    size_t c = k;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        c += count_gamma_type(e->data.function.args[i]);
    return c;
}

/* Memo of count_gamma_type(root) across one canon walk, keyed on the root
 * AND the walk's generation (a freed root's address can be reused). */
static const Expr* g_count_root = NULL;
static uint64_t    g_count_gen  = 0;
static size_t      g_count_val  = 0;
static size_t root_gamma_count(const Expr* root) {
    uint64_t gen = sf_canon_generation();
    if (root != g_count_root || gen != g_count_gen) {
        g_count_root = root; g_count_gen = gen; g_count_val = count_gamma_type(root);
    }
    return g_count_val;
}

/* ---- class arithmetic ---------------------------------------------------- */

static bool class_eq(const Expr* a, const Expr* b) {
    Expr *sa, *sb; int64_t na, da, nb, db;
    if (!sf_split(a, &sa, &na, &da)) return false;
    if (!sf_split(b, &sb, &nb, &db)) { if (sa) expr_free(sa); return false; }
    bool eq = da == db && ((na - nb) % da) == 0 &&
              ((!sa && !sb) || (sa && sb && expr_eq(sa, sb)));
    if (sa) expr_free(sa);
    if (sb) expr_free(sb);
    return eq;
}

/* Is some implied Gamma argument in `root` in the class of mu?  `skip` is
 * the atom being canonicalised (its own arguments do not count). */
static bool root_has_class(const Expr* e, const Expr* mu, const Expr* skip) {
    if (e->type != EXPR_FUNCTION) return false;
    if (!(skip && expr_eq(e, skip))) {
        Expr* g[3];
        size_t k = gamma_args_of(e, g);
        bool hit = false;
        for (size_t i = 0; i < k; i++) {
            if (!hit && class_eq(g[i], mu)) hit = true;
            expr_free(g[i]);
        }
        if (hit) return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (root_has_class(e->data.function.args[i], mu, skip)) return true;
    return false;
}

/* Is there an implied Gamma argument whose symbolic part is exactly s? */
static bool symbolic_part_is(const Expr* g, const Expr* s) {
    Expr* sp; int64_t num, den;
    if (!sf_split(g, &sp, &num, &den)) return false;
    bool eq = sp && expr_eq(sp, s);
    if (sp) expr_free(sp);
    return eq;
}

static bool root_has_symbolic_part(const Expr* e, const Expr* s) {
    if (e->type != EXPR_FUNCTION) return false;
    Expr* g[3];
    size_t k = gamma_args_of(e, g);
    bool hit = false;
    for (size_t i = 0; i < k; i++) {
        if (!hit && symbolic_part_is(g[i], s)) hit = true;
        expr_free(g[i]);
    }
    if (hit) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (root_has_symbolic_part(e->data.function.args[i], s)) return true;
    return false;
}

static int64_t floor_div(int64_t a, int64_t b) {
    int64_t q = a / b;
    return (a % b != 0 && ((a < 0) != (b < 0))) ? q - 1 : q;
}

/* ---- reflection and multiplication ---------------------------------------- */

/* Gamma[mu] -> Pi / (Sin[Pi mu] Gamma[1 - mu]) with the sine phase folded,
 * when the class of 1 - mu is present and mu is the less canonical side. */
static Expr* gamma_reflect(const Expr* atom, const Expr* root) {
    const Expr* mu = atom->data.function.args[0];
    Expr* s; int64_t num, den;
    if (!sf_split(mu, &s, &num, &den)) return NULL;
    int64_t k = floor_div(num, den), r = num - k * den;    /* c = k + r/den */
    bool less_canonical = s ? sf_reads_negative(s) : (2 * r > den);
    if (!less_canonical) { if (s) expr_free(s); return NULL; }
    Expr* one_minus = sf_mk1("Expand", sf_minus(sf_int(1), sf_cp(mu)));
    bool partner = root_has_class(root, one_minus, atom);
    if (!partner) { expr_free(one_minus); if (s) expr_free(s); return NULL; }
    /* Sin[Pi mu] = Sin[Pi (1 - mu)]: write the sine of the partner's own
     * (positive-reading) argument, so it meets the input's trig verbatim.
     * In the half-integer class 1 - mu = k + 1/2 + t the sine is
     * (-1)^k Cos[Pi t]. */
    Expr* sine;
    Expr* ps; int64_t pn, pd;
    if (s && sf_split(one_minus, &ps, &pn, &pd) && ps && pd == 2) {
        int64_t pk = floor_div(pn, 2);        /* 1 - mu = pk + 1/2 + ps */
        sine = sf_times(sf_int((pk % 2 == 0) ? 1 : -1),
                        sf_mk1(SYM_Cos, sf_times(sf_sym(SYM_Pi), ps)));
    } else {
        if (s && ps) expr_free(ps);
        sine = sf_mk1(SYM_Sin, sf_times(sf_sym(SYM_Pi), sf_cp(one_minus)));
    }
    if (s) expr_free(s);
    Expr* den_e = sf_times(sine, sf_call(SYM_Gamma, (Expr*[]){ one_minus }, 1));
    return sf_div(sf_sym(SYM_Pi), den_e);
}

static int64_t gcd64(int64_t a, int64_t b) {
    if (a < 0) a = -a;
    if (b < 0) b = -b;
    while (b) { int64_t t = a % b; a = b; b = t; }
    return a;
}

/* Numeric coefficient of one term (1 when it has none; 0 if not integer). */
static int64_t term_coeff(const Expr* t) {
    if (t->type == EXPR_FUNCTION && t->data.function.head->type == EXPR_SYMBOL &&
        t->data.function.head->data.symbol.name == SYM_Times && t->data.function.arg_count >= 2) {
        const Expr* c = t->data.function.args[0];
        if (c->type == EXPR_INTEGER) return c->data.integer;
        if (sf_is_call(c, SYM_Rational, 2)) return 0;
    }
    return 1;
}

/* gcd of the integer coefficients of s's terms (1 for a non-integer one). */
static int64_t integer_content(const Expr* s) {
    if (s->type == EXPR_FUNCTION && s->data.function.head->type == EXPR_SYMBOL &&
        s->data.function.head->data.symbol.name == SYM_Plus) {
        int64_t g = 0;
        for (size_t i = 0; i < s->data.function.arg_count; i++) {
            int64_t c = term_coeff(s->data.function.args[i]);
            if (c == 0) return 1;
            g = gcd64(g, c);
        }
        return g ? g : 1;
    }
    int64_t c = term_coeff(s);
    return c > 0 ? c : (c < 0 ? -c : 1);
}

/* Gamma[m s + c] -> Gauss product over Gamma[s + c/m + j/m] when a Gamma of
 * symbolic part s is present. */
static Expr* gamma_multiply(const Expr* atom, const Expr* root) {
    Expr* mu = sf_mk1("Expand", sf_cp(atom->data.function.args[0]));   /* 2 (x+1) -> 2 + 2 x */
    Expr* s = NULL; int64_t num, den;
    bool ok = sf_split(mu, &s, &num, &den);
    expr_free(mu);
    if (!ok || !s) { if (s) expr_free(s); return NULL; }
    /* m = integer content of the symbolic part (2 x -> 2; 2 a + 2 b -> 2) */
    int64_t m = integer_content(s);
    if (m < 2 || m > GAMMA_MULT_MAX) { expr_free(s); return NULL; }
    Expr* s0 = sf_mk1("Expand", sf_times(sf_rat(1, m), sf_cp(s)));
    expr_free(s);
    s = s0;                          /* freed below as `s` */
    if (!root_has_symbolic_part(root, s0)) { expr_free(s); return NULL; }
    /* z = mu / m = s0 + num/(den m).  Prefactor (2 Pi)^((1-m)/2) m^(m z - 1/2)
     * with m = 2^e m' (m' odd) written as
     *     2^((1-m)/2 + e (m z - 1/2)) m'^(m z - 1/2) Pi^((1-m)/2),
     * one power per base -- the evaluator does not merge 2^u 4^v itself, and
     * the input's own prefactor normalises to the same per-base form. */
    Expr* z = sf_plus(sf_cp(s0), sf_rat(num, den * m));
    int64_t e2 = 0, modd = m;
    while (modd % 2 == 0) { modd /= 2; e2++; }
    Expr* mz_half = sf_mk1("Expand", sf_minus(sf_times(sf_int(m), sf_cp(z)), sf_rat(1, 2)));
    Expr* prod = sf_times(sf_pow(sf_int(2), sf_mk1("Expand", sf_plus(sf_rat(1 - m, 2),
                                                    sf_times(sf_int(e2), sf_cp(mz_half))))),
                          sf_pow(sf_sym(SYM_Pi), sf_rat(1 - m, 2)));
    if (modd > 1) prod = sf_times(prod, sf_pow(sf_int(modd), sf_cp(mz_half)));
    expr_free(mz_half);
    for (int64_t j = 0; j < m; j++) {
        Expr* arg = sf_plus(sf_cp(z), sf_rat(j, m));
        prod = sf_call(SYM_Times, (Expr*[]){ prod, sf_call(SYM_Gamma, (Expr*[]){ arg }, 1) }, 2);
    }
    expr_free(z);
    expr_free(s);
    return prod;
}

static Expr* canon_gamma(const Expr* atom, const Expr* root, const AssumeCtx* ctx) {
    (void)ctx;
    if (root_gamma_count(root) < 2) return NULL;
    Expr* r = gamma_multiply(atom, root);
    if (r) return r;
    return gamma_reflect(atom, root);
}

/* ---- canonical generators for the ratio heads ------------------------------ */

static Expr* gamma_of(Expr* a) { return sf_call(SYM_Gamma, (Expr*[]){ a }, 1); }
static Expr* inv(Expr* a) { return sf_call(SYM_Power, (Expr*[]){ a, sf_int(-1) }, 2); }

/* Does e hold a Gamma-type head other than Factorial? */
static bool has_non_factorial_gamma_head(const Expr* e) {
    return sf_contains_head(e, SYM_Gamma) || sf_contains_head(e, SYM_Pochhammer) ||
           sf_contains_head(e, SYM_Beta) || sf_contains_head(e, SYM_Binomial);
}

/* Does the argument have a non-integer rational part (Factorial[n + 1/2])? */
static bool fractional_class(const Expr* mu) {
    Expr* s = NULL; int64_t num, den;
    bool frac = sf_split(mu, &s, &num, &den) && den > 1;
    if (s) expr_free(s);
    return frac;
}

/* Factorial-only expressions in the integer class belong to simp_factorial
 * (the FactorialRules seed), which groups factorials by integer offset with
 * or without assumptions and knows Factorial2.  The engine converts
 * Factorial when it must meet another Gamma-type head, or when the argument
 * lies in a fractional class (Factorial[n + 1/2]), which simp_factorial
 * does not group. */
static Expr* canon_factorial(const Expr* atom, const Expr* root, const AssumeCtx* ctx) {
    (void)ctx;
    if (root_gamma_count(root) < 2) return NULL;
    if (!has_non_factorial_gamma_head(root) && !fractional_class(atom->data.function.args[0]))
        return NULL;
    return gamma_of(sf_plus(sf_cp(atom->data.function.args[0]), sf_int(1)));
}

/* Does mu's symbolic part read negative (Pochhammer[-a, n], Binomial[-n, k])? */
static bool symbolic_part_negative(const Expr* mu) {
    Expr* s = NULL; int64_t num, den;
    bool neg = sf_split(mu, &s, &num, &den) && s && sf_reads_negative(s);
    if (s) expr_free(s);
    return neg;
}

/* Upper negation for an integer second argument (both are polynomial
 * identities in x for integer n, k; see section 3.8 of the design doc):
 *   Pochhammer[x, n] = (-1)^n Pochhammer[1 - x - n, n]
 *   Binomial[x, k]   = (-1)^k Binomial[k - x - 1, k]
 * applied to an atom whose first argument reads negative, so that it meets
 * the positive-reading spelling of the same lattice.  The result keeps the
 * head; the next canon round converts it to Gamma when the root warrants. */
static Expr* integer_negation(const Expr* atom, const AssumeCtx* ctx, bool binomial) {
    const Expr* x = atom->data.function.args[0];
    const Expr* n = atom->data.function.args[1];
    if (!ctx || !symbolic_part_negative(x) || !sf_proved_integer(ctx, n)) return NULL;
    Expr* nx = binomial
        ? sf_mk1("Expand", sf_minus(sf_minus(sf_cp(n), sf_cp(x)), sf_int(1)))
        : sf_mk1("Expand", sf_minus(sf_minus(sf_int(1), sf_cp(x)), sf_cp(n)));
    Expr* sign = sf_call(SYM_Power, (Expr*[]){ sf_int(-1), sf_cp(n) }, 2);
    Expr* body = sf_call(binomial ? SYM_Binomial : SYM_Pochhammer, (Expr*[]){ nx, sf_cp(n) }, 2);
    return sf_call(SYM_Times, (Expr*[]){ sign, body }, 2);
}

static Expr* canon_pochhammer(const Expr* atom, const Expr* root, const AssumeCtx* ctx) {
    Expr* neg = integer_negation(atom, ctx, false);
    if (neg) return neg;
    if (root_gamma_count(root) < 2) return NULL;
    const Expr* a = atom->data.function.args[0];
    const Expr* n = atom->data.function.args[1];
    return sf_call(SYM_Times, (Expr*[]){ gamma_of(sf_plus(sf_cp(a), sf_cp(n))),
                                         inv(gamma_of(sf_cp(a))) }, 2);
}

static Expr* canon_beta(const Expr* atom, const Expr* root, const AssumeCtx* ctx) {
    (void)ctx;
    if (root_gamma_count(root) < 2) return NULL;
    const Expr* a = atom->data.function.args[0];
    const Expr* b = atom->data.function.args[1];
    return sf_call(SYM_Times, (Expr*[]){ gamma_of(sf_cp(a)), gamma_of(sf_cp(b)),
                                         inv(gamma_of(sf_plus(sf_cp(a), sf_cp(b)))) }, 3);
}

static Expr* canon_binomial(const Expr* atom, const Expr* root, const AssumeCtx* ctx) {
    Expr* neg = integer_negation(atom, ctx, true);
    if (neg) return neg;
    if (root_gamma_count(root) < 2) return NULL;
    const Expr* n = atom->data.function.args[0];
    const Expr* k = atom->data.function.args[1];
    Expr* nk1 = sf_mk1("Expand", sf_plus(sf_minus(sf_cp(n), sf_cp(k)), sf_int(1)));
    return sf_call(SYM_Times, (Expr*[]){ gamma_of(sf_plus(sf_cp(n), sf_int(1))),
                                         inv(gamma_of(sf_plus(sf_cp(k), sf_int(1)))),
                                         inv(gamma_of(nk1)) }, 3);
}

/* ---- refold passes ------------------------------------------------------- */

/* Factors of a Times (or the single factor), borrowed. */
static size_t factors_of(const Expr* e, const Expr*** out) {
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Times) {
        *out = (const Expr**)e->data.function.args;
        return e->data.function.arg_count;
    }
    *out = NULL;
    return 0;
}

static bool is_gamma1(const Expr* e) { return sf_is_call(e, SYM_Gamma, 1); }
static bool is_inv_gamma1(const Expr* e) {
    return sf_is_call(e, SYM_Power, 2) && is_gamma1(e->data.function.args[0]) &&
           e->data.function.args[1]->type == EXPR_INTEGER &&
           e->data.function.args[1]->data.integer == -1;
}

static bool expands_to_zero(Expr* d) {
    Expr* x = sf_mk1("Expand", d);
    bool z = x->type == EXPR_INTEGER && x->data.integer == 0;
    expr_free(x);
    return z;
}

/* In one Times, fold Gamma ratios into `head` (Pochhammer / Beta / Binomial).
 * Returns an owned replacement Times or NULL. */
static Expr* refold_times(const Expr* t, const char* head) {
    const Expr** f;
    size_t n = factors_of(t, &f);
    if (n < 2) return NULL;
    bool* used = calloc(n, sizeof(bool));
    Expr* folded = NULL;
    for (size_t i = 0; i < n && !folded; i++) {
        if (!is_gamma1(f[i])) continue;
        const Expr* u = f[i]->data.function.args[0];
        if (head == SYM_Pochhammer) {
            for (size_t j = 0; j < n && !folded; j++) {
                if (!is_inv_gamma1(f[j])) continue;
                const Expr* v = f[j]->data.function.args[0]->data.function.args[0];
                Expr* d = sf_mk1("Expand", sf_minus(sf_cp(u), sf_cp(v)));
                if (d->type == EXPR_INTEGER) { expr_free(d); continue; } /* evaluator's job */
                folded = sf_call(SYM_Pochhammer, (Expr*[]){ sf_cp(v), d }, 2);
                used[i] = used[j] = true;
            }
        } else if (head == SYM_Beta) {
            for (size_t j = i + 1; j < n && !folded; j++) {
                if (!is_gamma1(f[j])) continue;
                const Expr* w = f[j]->data.function.args[0];
                for (size_t k = 0; k < n && !folded; k++) {
                    if (!is_inv_gamma1(f[k])) continue;
                    const Expr* c = f[k]->data.function.args[0]->data.function.args[0];
                    /* Gamma[u] Gamma[w] / Gamma[u + w + m], m an integer:
                     * Beta[u, w] Gamma[u + w] / Gamma[u + w + m].  m != 0
                     * arises when the family stage put Gamma[u + w] on a
                     * shifted basis: (a + b) Gamma[a] Gamma[b]/Gamma[1 + a + b]
                     * is Beta[a, b]. */
                    Expr* m = sf_mk1("Expand", sf_minus(sf_cp(c), sf_plus(sf_cp(u), sf_cp(w))));
                    if (m->type == EXPR_INTEGER && m->data.integer >= -BETA_REFOLD_SHIFT &&
                        m->data.integer <= BETA_REFOLD_SHIFT) {
                        int64_t mm = m->data.integer;
                        folded = sf_call(SYM_Beta, (Expr*[]){ sf_cp(u), sf_cp(w) }, 2);
                        if (mm != 0) {
                            Expr* uw = sf_plus(sf_cp(u), sf_cp(w));
                            Expr* r = bulk_gamma((Expr*[]){ uw }, 0, mm);   /* Gamma[uw+m]/Gamma[uw] */
                            expr_free(uw);
                            folded = sf_call(SYM_Times, (Expr*[]){ folded, inv(r) }, 2);
                        }
                        used[i] = used[j] = used[k] = true;
                    }
                    expr_free(m);
                }
            }
        } else if (head == SYM_Binomial) {
            /* Gamma[N] / (Gamma[K] Gamma[M]) with N - 1 = (K - 1) + (M - 1) */
            for (size_t j = 0; j < n && !folded; j++) {
                if (!is_inv_gamma1(f[j])) continue;
                const Expr* K = f[j]->data.function.args[0]->data.function.args[0];
                for (size_t k = j + 1; k < n && !folded; k++) {
                    if (!is_inv_gamma1(f[k])) continue;
                    const Expr* Mm = f[k]->data.function.args[0]->data.function.args[0];
                    if (expands_to_zero(sf_minus(sf_plus(sf_cp(u), sf_int(1)),
                                                 sf_plus(sf_cp(K), sf_cp(Mm))))) {
                        folded = sf_call(SYM_Binomial,
                                         (Expr*[]){ sf_minus(sf_cp(u), sf_int(1)),
                                                    sf_minus(sf_cp(K), sf_int(1)) }, 2);
                        used[i] = used[j] = used[k] = true;
                    }
                }
            }
        }
    }
    Expr* out = NULL;
    if (folded) {
        Expr** a = malloc(sizeof(Expr*) * (n + 1));
        size_t m = 0;
        a[m++] = folded;
        for (size_t i = 0; i < n; i++) if (!used[i]) a[m++] = sf_cp(f[i]);
        out = sf_call(SYM_Times, a, m);
        free(a);
    }
    free(used);
    return out;
}

static Expr* refold_walk(const Expr* e, const char* head, bool* changed) {
    if (e->type != EXPR_FUNCTION) return sf_cp(e);
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = refold_walk(e->data.function.args[i], head, changed);
    Expr* r = eval_and_free(expr_new_function(sf_cp(e->data.function.head), a, n));
    free(a);
    /* repeat: a Times may hold several foldable ratios */
    for (int guard = 0; guard < 8; guard++) {
        Expr* t = refold_times(r, head);
        if (!t) break;
        expr_free(r);
        r = eval_and_free(t);
        *changed = true;
    }
    return r;
}

/* Gamma[u] -> Factorial[u - 1] where that is no larger (u = c + s, c >= 1). */
static Expr* refold_factorial_walk(const Expr* e, bool* changed) {
    if (e->type != EXPR_FUNCTION) return sf_cp(e);
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = refold_factorial_walk(e->data.function.args[i], changed);
    Expr* r = eval_and_free(expr_new_function(sf_cp(e->data.function.head), a, n));
    free(a);
    if (is_gamma1(r)) {
        Expr* s = NULL; int64_t num, den;
        if (sf_split(r->data.function.args[0], &s, &num, &den) && den == 1 && num >= 1 && s) {
            Expr* f = sf_mk1(SYM_Factorial, sf_minus(sf_cp(r->data.function.args[0]), sf_int(1)));
            expr_free(r);
            r = f;
            *changed = true;
        }
        if (s) expr_free(s);
    }
    return r;
}

static Expr* refold_pass(const Expr* e, const Expr* input, const char* head) {
    if (!sf_contains_head(input, head) || !sf_contains_head(e, SYM_Gamma)) return NULL;
    bool changed = false;
    Expr* r = head == SYM_Factorial ? refold_factorial_walk(e, &changed)
                                    : refold_walk(e, head, &changed);
    if (!changed) { expr_free(r); return NULL; }
    return r;
}

static Expr* pass_refold_pochhammer(const Expr* e, const Expr* in, const AssumeCtx* c) {
    (void)c; return refold_pass(e, in, SYM_Pochhammer);
}
static Expr* pass_refold_beta(const Expr* e, const Expr* in, const AssumeCtx* c) {
    (void)c; return refold_pass(e, in, SYM_Beta);
}
static Expr* pass_refold_binomial(const Expr* e, const Expr* in, const AssumeCtx* c) {
    (void)c; return refold_pass(e, in, SYM_Binomial);
}
static Expr* pass_refold_factorial(const Expr* e, const Expr* in, const AssumeCtx* c) {
    (void)c; return refold_pass(e, in, SYM_Factorial);
}

/* ---- the incomplete and regularized family ------------------------------- *
 *
 * Section 3.6-3.7 of docs/design/simp_special_functions.md.
 *
 *   GammaRegularized[a, z]         = Gamma[a, z] / Gamma[a]
 *   GammaRegularized[a, z0, z1]    = (Gamma[a, z0] - Gamma[a, z1]) / Gamma[a]
 *   Beta[z0, z1, a, b]             = Beta[z1, a, b] - Beta[z0, a, b]
 *   BetaRegularized[z, a, b]       = Beta[z, a, b] Gamma[a + b] / (Gamma[a] Gamma[b])
 *   BetaRegularized[z0, z1, a, b]  = the same with Beta[z0, z1, a, b]
 *   Beta[w, b, a]                  = Beta[a, b] - Beta[1 - w, a, b]   (symmetry)
 *
 * Incomplete Beta lattice (rank 1, affine, coordinates a and b):
 *   Beta[z, a + 1, b] = (a Beta[z, a, b] - z^a (1 - z)^b) / (a + b)
 *   Beta[z, a, b + 1] = (b Beta[z, a, b] + z^a (1 - z)^b) / (a + b)
 */

/* Is e a call of one of the Gamma family's kernels (any arity)? */
static bool is_family_atom(const Expr* e) {
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    return h == SYM_Gamma || h == SYM_GammaRegularized || h == SYM_Beta ||
           h == SYM_BetaRegularized || h == SYM_Pochhammer || h == SYM_Binomial ||
           h == SYM_Factorial || h == SYM_ExpIntegralE;
}

static size_t count_family_atoms(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return 0;
    size_t c = is_family_atom(e) ? 1 : 0;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        c += count_family_atoms(e->data.function.args[i]);
    return c;
}

/* Memo across one canon walk, keyed as root_gamma_count. */
static const Expr* g_fam_root = NULL;
static uint64_t    g_fam_gen  = 0;
static size_t      g_fam_val  = 0;
static size_t root_family_count(const Expr* root) {
    uint64_t gen = sf_canon_generation();
    if (root != g_fam_root || gen != g_fam_gen) {
        g_fam_root = root; g_fam_gen = gen; g_fam_val = count_family_atoms(root);
    }
    return g_fam_val;
}

static Expr* gamma_inc(Expr* a, Expr* z) { return sf_call(SYM_Gamma, (Expr*[]){ a, z }, 2); }
static Expr* beta_inc(Expr* z, Expr* a, Expr* b) { return sf_call(SYM_Beta, (Expr*[]){ z, a, b }, 3); }

/* Gamma[a + b] / (Gamma[a] Gamma[b]) = 1 / Beta[a, b] (owned). */
static Expr* inv_beta_ratio(const Expr* a, const Expr* b) {
    return sf_call(SYM_Times, (Expr*[]){ gamma_of(sf_plus(sf_cp(a), sf_cp(b))),
                                         inv(gamma_of(sf_cp(a))), inv(gamma_of(sf_cp(b))) }, 3);
}

static Expr* canon_gamma_reg(const Expr* atom, const Expr* root, const AssumeCtx* ctx) {
    (void)ctx;
    if (root_family_count(root) < 2) return NULL;
    Expr* const* a = atom->data.function.args;
    Expr* num = atom->data.function.arg_count == 2
        ? gamma_inc(sf_cp(a[0]), sf_cp(a[1]))
        : sf_minus(gamma_inc(sf_cp(a[0]), sf_cp(a[1])), gamma_inc(sf_cp(a[0]), sf_cp(a[2])));
    return sf_call(SYM_Times, (Expr*[]){ num, inv(gamma_of(sf_cp(a[0]))) }, 2);
}

static Expr* canon_beta_reg(const Expr* atom, const Expr* root, const AssumeCtx* ctx) {
    (void)ctx;
    if (root_family_count(root) < 2) return NULL;
    Expr* const* a = atom->data.function.args;
    size_t n = atom->data.function.arg_count;
    const Expr* p = a[n - 2];
    const Expr* q = a[n - 1];
    Expr* num = n == 3
        ? beta_inc(sf_cp(a[0]), sf_cp(p), sf_cp(q))
        : sf_minus(beta_inc(sf_cp(a[1]), sf_cp(p), sf_cp(q)),
                   beta_inc(sf_cp(a[0]), sf_cp(p), sf_cp(q)));
    return sf_call(SYM_Times, (Expr*[]){ num, inv_beta_ratio(p, q) }, 2);
}

static Expr* canon_beta4(const Expr* atom, const Expr* root, const AssumeCtx* ctx) {
    (void)ctx;
    if (root_family_count(root) < 2) return NULL;
    Expr* const* a = atom->data.function.args;
    return sf_minus(beta_inc(sf_cp(a[1]), sf_cp(a[2]), sf_cp(a[3])),
                    beta_inc(sf_cp(a[0]), sf_cp(a[2]), sf_cp(a[3])));
}

/* Is d an integer once expanded? */
static bool integer_offset(const Expr* x, const Expr* y) {
    Expr* d = sf_mk1("Expand", sf_minus(sf_cp(x), sf_cp(y)));
    bool ok = d->type == EXPR_INTEGER;
    expr_free(d);
    return ok;
}

/* Does root hold Beta[1 - w, q + i, p + j] (i, j integers), atom excepted? */
static bool root_has_beta_mirror(const Expr* e, const Expr* omw, const Expr* p,
                                 const Expr* q, const Expr* skip) {
    if (e->type != EXPR_FUNCTION) return false;
    if (e != skip && sf_is_call(e, SYM_Beta, 3)) {
        Expr* const* b = e->data.function.args;
        if (expr_eq(b[0], omw) && integer_offset(b[1], q) && integer_offset(b[2], p))
            return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (root_has_beta_mirror(e->data.function.args[i], omw, p, q, skip)) return true;
    return false;
}

/* Symmetry B_w(p, q) = B(p, q) - B_{1-w}(q, p): reflect the atom whose
 * first argument is the canonically later of the pair {w, 1 - w}, and only
 * when the mirrored atom is present. */
static Expr* canon_beta_inc(const Expr* atom, const Expr* root, const AssumeCtx* ctx) {
    (void)ctx;
    Expr* const* a = atom->data.function.args;
    Expr* omw = sf_mk1("Expand", sf_minus(sf_int(1), sf_cp(a[0])));
    if (expr_compare(a[0], omw) <= 0 || !root_has_beta_mirror(root, omw, a[1], a[2], atom)) {
        expr_free(omw);
        return NULL;
    }
    Expr* full = sf_call(SYM_Beta, (Expr*[]){ sf_cp(a[1]), sf_cp(a[2]) }, 2);
    return sf_minus(full, beta_inc(omw, sf_cp(a[2]), sf_cp(a[1])));
}

static bool up_beta_inc(Expr* const* a, int d, Expr** M) {
    if (d != 0 && d != 1) return false;
    Expr* z = a[0];
    Expr* sum = sf_plus(sf_cp(a[1]), sf_cp(a[2]));
    Expr* w = sf_times(sf_pow(sf_cp(z), sf_cp(a[1])),
                       sf_pow(sf_minus(sf_int(1), sf_cp(z)), sf_cp(a[2])));
    if (d == 0) {
        M[0] = sf_div(sf_cp(a[1]), sf_cp(sum));
        M[1] = sf_div(sf_times(sf_int(-1), w), sum);
    } else {
        M[0] = sf_div(sf_cp(a[2]), sf_cp(sum));
        M[1] = sf_div(w, sum);
    }
    return true;
}

/* ---- Factorial2, Hyperfactorial, Subfactorial ------------------------------ *
 *
 *   Factorial2[m] = 2^q Gamma[q + 1/2] / Sqrt[Pi],  q = (m + 1)/2 an integer
 *   Factorial2[m] = 2^h Gamma[h + 1],               h = m/2 an integer
 *       (2q-1)!! = (2q)!/(2^q q!), then Legendre's duplication; extended to
 *       odd negative m by m!! = (m+2)!!/(m+2), which the Gamma form obeys.
 *   Hyperfactorial[z+1] = (z+1)^(z+1) Hyperfactorial[z]
 *       H(n) = prod_{k<=n} k^k; the functional equation of the K-function
 *       continuation H(z) = K(z+1) (checked numerically at z = 1.3).
 *   Subfactorial[z+1] = (z+1) Subfactorial[z] + (-1)^(z+1)
 *       !z = Gamma(z+1, -1)/e, and Gamma(a+1, x) = a Gamma(a, x) + x^a e^-x
 *       at x = -1.
 */

static Expr* canon_factorial2(const Expr* atom, const Expr* root, const AssumeCtx* ctx) {
    (void)root;
    if (!ctx) return NULL;
    const Expr* m = atom->data.function.args[0];
    Expr* q = sf_mk1("Expand", sf_times(sf_plus(sf_cp(m), sf_int(1)), sf_rat(1, 2)));
    if (q->type == EXPR_FUNCTION || q->type == EXPR_SYMBOL) {
        if (sf_proved_integer(ctx, q)) {
            Expr* g = gamma_of(sf_plus(sf_cp(q), sf_rat(1, 2)));
            return sf_call(SYM_Times, (Expr*[]){ sf_pow(sf_int(2), q), g,
                                                 sf_pow(sf_sym(SYM_Pi), sf_rat(-1, 2)) }, 3);
        }
    }
    expr_free(q);
    Expr* h = sf_mk1("Expand", sf_times(sf_cp(m), sf_rat(1, 2)));
    if ((h->type == EXPR_FUNCTION || h->type == EXPR_SYMBOL) && sf_proved_integer(ctx, h)) {
        Expr* g = gamma_of(sf_plus(sf_cp(h), sf_int(1)));
        return sf_call(SYM_Times, (Expr*[]){ sf_pow(sf_int(2), h), g }, 2);
    }
    expr_free(h);
    return NULL;
}

static bool up_hyperfactorial(Expr* const* a, int d, Expr** M) {
    if (d != 0) return false;
    M[0] = sf_pow(sf_plus(sf_cp(a[0]), sf_int(1)), sf_plus(sf_cp(a[0]), sf_int(1)));
    M[1] = sf_int(0);
    return true;
}

static bool up_subfactorial(Expr* const* a, int d, Expr** M) {
    if (d != 0) return false;
    M[0] = sf_plus(sf_cp(a[0]), sf_int(1));
    M[1] = sf_pow(sf_int(-1), sf_plus(sf_cp(a[0]), sf_int(1)));
    return true;
}

/* ---- refold into the regularized heads ------------------------------------ */

static bool is_inv_of(const Expr* f, const char* head, size_t n) {
    return sf_is_call(f, SYM_Power, 2) && sf_is_call(f->data.function.args[0], head, n) &&
           f->data.function.args[1]->type == EXPR_INTEGER &&
           f->data.function.args[1]->data.integer == -1;
}

/* One Times: Gamma[a, z] / Gamma[a] -> GammaRegularized[a, z];
 * Beta[z, p, q] / Beta[p, q] and Beta[z, p, q] Gamma[p+q] / (Gamma[p] Gamma[q])
 * -> BetaRegularized[z, p, q].  Owned replacement or NULL. */
static Expr* refold_reg_times(const Expr* t) {
    const Expr** f;
    size_t n = factors_of(t, &f);
    if (n < 2) return NULL;
    bool* used = calloc(n, sizeof(bool));
    Expr* folded = NULL;
    for (size_t i = 0; i < n && !folded; i++) {
        if (sf_is_call(f[i], SYM_Gamma, 2)) {
            const Expr* a = f[i]->data.function.args[0];
            for (size_t j = 0; j < n && !folded; j++)
                if (is_inv_of(f[j], SYM_Gamma, 1) &&
                    expr_eq(f[j]->data.function.args[0]->data.function.args[0], a)) {
                    folded = sf_call(SYM_GammaRegularized,
                                     (Expr*[]){ sf_cp(a), sf_cp(f[i]->data.function.args[1]) }, 2);
                    used[i] = used[j] = true;
                }
        } else if (sf_is_call(f[i], SYM_Beta, 3)) {
            const Expr* z = f[i]->data.function.args[0];
            const Expr* p = f[i]->data.function.args[1];
            const Expr* q = f[i]->data.function.args[2];
            for (size_t j = 0; j < n && !folded; j++) {
                if (is_inv_of(f[j], SYM_Beta, 2)) {
                    const Expr* bb = f[j]->data.function.args[0];
                    if (expr_eq(bb->data.function.args[0], p) && expr_eq(bb->data.function.args[1], q)) {
                        used[i] = used[j] = true;
                        folded = sf_call(SYM_BetaRegularized, (Expr*[]){ sf_cp(z), sf_cp(p), sf_cp(q) }, 3);
                    }
                    continue;
                }
                if (!is_gamma1(f[j])) continue;
                if (!expands_to_zero(sf_minus(sf_cp(f[j]->data.function.args[0]),
                                              sf_plus(sf_cp(p), sf_cp(q))))) continue;
                size_t kp = n, kq = n;
                for (size_t k = 0; k < n; k++) {
                    if (k == i || k == j || !is_inv_gamma1(f[k])) continue;
                    const Expr* g = f[k]->data.function.args[0]->data.function.args[0];
                    if (kp == n && expr_eq(g, p)) kp = k;
                    else if (kq == n && expr_eq(g, q)) kq = k;
                }
                if (kp < n && kq < n) {
                    used[i] = used[j] = used[kp] = used[kq] = true;
                    folded = sf_call(SYM_BetaRegularized, (Expr*[]){ sf_cp(z), sf_cp(p), sf_cp(q) }, 3);
                }
            }
        }
    }
    Expr* out = NULL;
    if (folded) {
        Expr** a = malloc(sizeof(Expr*) * (n + 1));
        size_t m = 0;
        a[m++] = folded;
        for (size_t i = 0; i < n; i++) if (!used[i]) a[m++] = sf_cp(f[i]);
        out = sf_call(SYM_Times, a, m);
        free(a);
    }
    free(used);
    return out;
}

static Expr* refold_reg_walk(const Expr* e, bool* changed) {
    if (e->type != EXPR_FUNCTION) return sf_cp(e);
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = refold_reg_walk(e->data.function.args[i], changed);
    Expr* r = eval_and_free(expr_new_function(sf_cp(e->data.function.head), a, n));
    free(a);
    for (int guard = 0; guard < 8; guard++) {
        Expr* t = refold_reg_times(r);
        if (!t) break;
        expr_free(r);
        r = eval_and_free(t);
        *changed = true;
    }
    return r;
}

/* The regularized heads are found whatever the input was written with:
 * FullSimplify[Gamma[a, z]/Gamma[a]] is GammaRegularized[a, z].  A sum over
 * a common denominator ((Gamma[a, z0] - Gamma[a, z1])/Gamma[a]) is folded
 * term by term after expansion. */
static Expr* pass_refold_regularized(const Expr* e, const Expr* in, const AssumeCtx* c) {
    (void)in; (void)c;
    if (!sf_contains_head(e, SYM_Gamma) && !sf_contains_head(e, SYM_Beta)) return NULL;
    bool changed = false;
    Expr* r = refold_reg_walk(e, &changed);
    if (changed) return r;
    expr_free(r);
    Expr* x = sf_mk1("Expand", sf_cp(e));
    r = refold_reg_walk(x, &changed);
    expr_free(x);
    if (changed) return r;
    expr_free(r);
    return NULL;
}

/* ---- LogGamma: exponentials and reflection --------------------------------- */

/* E^(c LogGamma[z] + rest) -> Gamma[z]^c E^rest for integer c: the principal
 * LogGamma is a logarithm of Gamma, so E^LogGamma[z] = Gamma[z] for every z
 * off the poles. */
static Expr* exp_loggamma_term(const Expr* t, Expr** gam) {
    const Expr* lg = NULL; int64_t c = 1;
    if (sf_is_call(t, SYM_LogGamma, 1)) lg = t;
    else if (sf_is_call(t, SYM_Times, 2) && t->data.function.args[0]->type == EXPR_INTEGER &&
             sf_is_call(t->data.function.args[1], SYM_LogGamma, 1)) {
        c = t->data.function.args[0]->data.integer;
        lg = t->data.function.args[1];
    }
    if (!lg) return NULL;
    Expr* g = sf_pow(gamma_of(sf_cp(lg->data.function.args[0])), sf_int(c));
    *gam = *gam ? sf_times(*gam, g) : g;
    return sf_int(0);
}

static Expr* exp_loggamma_walk(const Expr* e, bool* changed) {
    if (e->type != EXPR_FUNCTION) return sf_cp(e);
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = exp_loggamma_walk(e->data.function.args[i], changed);
    Expr* r = eval_and_free(expr_new_function(sf_cp(e->data.function.head), a, n));
    free(a);
    if (!sf_is_call(r, SYM_Power, 2) || !(r->data.function.args[0]->type == EXPR_SYMBOL &&
                                          r->data.function.args[0]->data.symbol.name == SYM_E))
        return r;
    const Expr* x = r->data.function.args[1];
    Expr* gam = NULL;
    Expr* rest;
    if (sf_is_call(x, SYM_Plus, x->data.function.arg_count)) {
        size_t m = x->data.function.arg_count;
        Expr** keep = malloc(sizeof(Expr*) * m);
        size_t k = 0;
        for (size_t i = 0; i < m; i++) {
            Expr* z = exp_loggamma_term(x->data.function.args[i], &gam);
            if (z) expr_free(z);
            else keep[k++] = sf_cp(x->data.function.args[i]);
        }
        rest = k ? eval_and_free(sf_call(SYM_Plus, keep, k)) : sf_int(0);
        free(keep);
    } else {
        Expr* z = exp_loggamma_term(x, &gam);
        if (z) expr_free(z);
        rest = z ? sf_int(0) : sf_cp(x);
    }
    if (!gam) { expr_free(rest); return r; }
    expr_free(r);
    *changed = true;
    return sf_times(gam, sf_pow(sf_sym(SYM_E), rest));
}

static Expr* pass_exp_loggamma(const Expr* e, const Expr* in, const AssumeCtx* c) {
    (void)in; (void)c;
    if (!sf_contains_head(e, SYM_LogGamma)) return NULL;
    bool changed = false;
    Expr* r = exp_loggamma_walk(e, &changed);
    if (changed) return r;
    expr_free(r);
    return NULL;
}

/* LogGamma[w] + LogGamma[1 - w] -> Log[Pi] - Log[Sin[Pi w]] for 0 < w < 1
 * proved: both sides are real there and their exponentials agree by Euler's
 * reflection.  (Off (0, 1) they differ by multiples of 2 Pi I.) */
static Expr* loggamma_reflect_walk(const Expr* e, const AssumeCtx* ctx, bool* changed) {
    if (e->type != EXPR_FUNCTION) return sf_cp(e);
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = loggamma_reflect_walk(e->data.function.args[i], ctx, changed);
    Expr* r = eval_and_free(expr_new_function(sf_cp(e->data.function.head), a, n));
    free(a);
    if (!sf_is_call(r, SYM_Plus, r->data.function.arg_count)) return r;
    size_t m = r->data.function.arg_count;
    Expr* const* t = r->data.function.args;
    for (size_t i = 0; i < m; i++) {
        if (!sf_is_call(t[i], SYM_LogGamma, 1)) continue;
        for (size_t j = i + 1; j < m; j++) {
            if (!sf_is_call(t[j], SYM_LogGamma, 1)) continue;
            const Expr* w = t[i]->data.function.args[0];
            const Expr* u = t[j]->data.function.args[0];
            Expr* sum = sf_mk1("Expand", sf_plus(sf_cp(w), sf_cp(u)));
            bool pair = sum->type == EXPR_INTEGER && sum->data.integer == 1;
            expr_free(sum);
            if (!pair || !gamma_cond_pos(ctx, w) || !gamma_cond_pos(ctx, u)) continue;
            Expr** keep = malloc(sizeof(Expr*) * (m + 1));
            size_t k = 0;
            for (size_t l = 0; l < m; l++) if (l != i && l != j) keep[k++] = sf_cp(t[l]);
            keep[k++] = sf_minus(sf_mk1(SYM_Log, sf_sym(SYM_Pi)),
                                 sf_mk1(SYM_Log, sf_mk1(SYM_Sin, sf_times(sf_sym(SYM_Pi), sf_cp(w)))));
            Expr* out = eval_and_free(sf_call(SYM_Plus, keep, k));
            free(keep);
            expr_free(r);
            *changed = true;
            return out;
        }
    }
    return r;
}

static Expr* pass_loggamma_reflect(const Expr* e, const Expr* in, const AssumeCtx* c) {
    (void)in;
    if (!c || !sf_contains_head(e, SYM_LogGamma)) return NULL;
    bool changed = false;
    Expr* r = loggamma_reflect_walk(e, c, &changed);
    if (changed) return r;
    expr_free(r);
    return NULL;
}

/* ---- the conditional relation table inside the engine --------------------- */

static Expr* cond_table_walk(const Expr* e, const AssumeCtx* ctx, bool* changed) {
    if (e->type != EXPR_FUNCTION) return sf_cp(e);
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = cond_table_walk(e->data.function.args[i], ctx, changed);
    Expr* r = eval_and_free(expr_new_function(sf_cp(e->data.function.head), a, n));
    free(a);
    Expr* t = gamma_cond_rewrite(r, ctx);
    if (!t) return r;
    expr_free(r);
    *changed = true;
    return t;
}

/* The rows of simp_sf_gamma_cond.c applied to the engine's current form, so
 * the unconditional ones (GammaRegularized[a, InverseGammaRegularized[a, s]]
 * = s) fire without assumptions, and the conditional ones on terms the
 * family stage produced. */
static Expr* pass_cond_table(const Expr* e, const Expr* in, const AssumeCtx* c) {
    (void)in;
    bool changed = false;
    Expr* r = cond_table_walk(e, c, &changed);
    if (changed) return r;
    expr_free(r);
    return NULL;
}

/* ---- module table ------------------------------------------------------------ */

static const SfDesc GAMMA_DESCS[] = {
    { &SYM_Gamma,      1, 1, 1, { 0 }, up_gamma,     bulk_gamma, canon_gamma,      NULL, NULL },
    { &SYM_Gamma,      2, 1, 1, { 0 }, up_gamma_inc, NULL,       NULL,             NULL, NULL },
    { &SYM_LogGamma,   1, 1, 1, { 0 }, up_loggamma,  NULL,       NULL,             NULL, NULL },
    { &SYM_BarnesG,    1, 1, 1, { 0 }, up_barnesg,   NULL,       NULL,             NULL, NULL },
    { &SYM_Factorial,  1, 0, 1, { 0 }, NULL,         NULL,       canon_factorial,  NULL, NULL },
    { &SYM_Pochhammer, 2, 0, 1, { 0 }, NULL,         NULL,       canon_pochhammer, NULL, NULL },
    { &SYM_Beta,       2, 0, 1, { 0 }, NULL,         NULL,       canon_beta,       NULL, NULL },
    { &SYM_Binomial,   2, 0, 1, { 0 }, NULL,         NULL,       canon_binomial,   NULL, NULL },
    /* the incomplete and regularized family (section 3.6-3.7) */
    { &SYM_Beta,       3, 2, 1, { 1, 2 }, up_beta_inc, NULL,     canon_beta_inc,   NULL, NULL },
    { &SYM_Beta,       4, 0, 1, { 0 }, NULL,         NULL,       canon_beta4,      NULL, NULL },
    { &SYM_GammaRegularized, 2, 0, 1, { 0 }, NULL,   NULL,       canon_gamma_reg,  NULL, NULL },
    { &SYM_GammaRegularized, 3, 0, 1, { 0 }, NULL,   NULL,       canon_gamma_reg,  NULL, NULL },
    { &SYM_BetaRegularized,  3, 0, 1, { 0 }, NULL,   NULL,       canon_beta_reg,   NULL, NULL },
    { &SYM_BetaRegularized,  4, 0, 1, { 0 }, NULL,   NULL,       canon_beta_reg,   NULL, NULL },
    /* factorial-type heads (section 3.8) */
    { &SYM_Factorial2, 1, 0, 1, { 0 }, NULL,         NULL,       canon_factorial2, NULL, NULL },
    { &SYM_Hyperfactorial, 1, 1, 1, { 0 }, up_hyperfactorial, NULL, NULL,          NULL, NULL },
    { &SYM_Subfactorial,   1, 1, 1, { 0 }, up_subfactorial,   NULL, NULL,          NULL, NULL },
};

static const SfPass GAMMA_PASSES[] = {
    pass_refold_pochhammer, pass_refold_beta, pass_refold_binomial, pass_refold_factorial,
    pass_refold_regularized, pass_exp_loggamma, pass_loggamma_reflect, pass_cond_table,
};

static const char** GAMMA_PASS_HEADS[] = {
    &SYM_Gamma, &SYM_Beta, &SYM_LogGamma, &SYM_GammaRegularized, &SYM_BetaRegularized,
    &SYM_InverseGammaRegularized, &SYM_InverseBetaRegularized,
};

const SfModule SF_MODULE_GAMMA = {
    GAMMA_DESCS, sizeof GAMMA_DESCS / sizeof GAMMA_DESCS[0],
    GAMMA_PASSES, sizeof GAMMA_PASSES / sizeof GAMMA_PASSES[0],
    GAMMA_PASS_HEADS, sizeof GAMMA_PASS_HEADS / sizeof GAMMA_PASS_HEADS[0],
    NULL, NULL,
};
