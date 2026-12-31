/*
 * zero_test.c — PossibleZeroQ: hybrid symbolic-numeric zero recognition.
 *
 * Pipeline (early exit at any stage that yields a definite verdict):
 *
 *   Stage 0.5 (normalisation) — when the input carries a constant-base
 *             exponential with a NON-LINEAR symbol-dependent exponent
 *             (Power[E, f] / Exp[f], f super-linear in a free symbol), ExpandAll
 *             distributes the sums so same-base exponentials
 *             become adjacent Times factors and collapse (E^a * E^(-a) -> 1).
 *             Value-preserving, so the verdict is unchanged; it spares the numeric
 *             ladder the tiny*huge catastrophic cancellation of a same-base
 *             exponential product split across summands (a Gaussian * Erf residual
 *             of an exact-ODE integrating-factor solution otherwise hangs the
 *             ladder).
 *
 *   Stage 0 — O(1) structural shortcuts: literal Integer/Real/BigInt/MPFR
 *             zero, Complex[0, 0], List of zeros, unbound symbol, …
 *
 *   Stage 1 — Rational normalisation via Together ∘ Cancel + Expand,
 *             then is_zero_poly. Decides every identity in Q(x_1,…,x_n).
 *
 *   Stage 2 — Closed-form numeric path: numericalize at machine precision,
 *             compare |z| against the IEEE catastrophic-cancellation
 *             ambiguity threshold scale * 2^(-p/2 + 4). If ambiguous, bump
 *             precision (machine → 200 → 500 → 1000 bits) and retry.
 *             A non-zero result stays roughly constant across precisions;
 *             a true zero shrinks geometrically. Surviving the full ladder
 *             implies "True".  Every magnitude (residual, scale, threshold)
 *             is a log2, so values far outside the double range -- Pi/3^700,
 *             10^500 Pi -- are measured, not rounded to 0 or Inf.
 *
 *   Stage 3 — Schwartz–Zippel. For inputs with free symbols, substitute
 *             each free symbol with a random value, recurse into Stage 2, and
 *             require independent confirmations.  A symbol no assumption
 *             mentions is a generic COMPLEX number: half of the screen draws
 *             it on the real line, half at points of every quadrant.  Real
 *             points alone cannot certify an identity of a principal-branch
 *             expression, which is only piecewise analytic --
 *             (x^4)^(1/4) - Sqrt[x^2] vanishes on R and not at x = 1/2 + I,
 *             Log[E^x] - x not at x = 4 I -- and points of one sheet alone
 *             cannot either
 *             (Sqrt[x^2] - x vanishes for Re x > 0 only).  An assumption
 *             (Element[x, Reals], x > 0, Element[n, Integers], Re[z] > 0)
 *             confines the draw to its region; zero_test_decide_real is the
 *             real-line question.  The draw stream is seeded deterministically
 *             from the input's structural hash, so the verdict is a pure
 *             function of the input (no run-to-run flakiness) and the user's
 *             RNG stream is untouched.
 */
#include "linkedlist.h"
#include "zero_test.h"
#include "zero_test_distrib.h"

#include "arithmetic.h"
#include "attr.h"
#include "eval.h"
#include "expand.h"
#include "expr.h"
#include "internal.h"
#include "numeric.h"
#include "poly/poly.h"
#include "random.h"
#include "simp.h"
#include "simp_trigexp_zero.h"
#include "sym_names.h"
#include "symtab.h"
#include "sym_intern.h"   /* intern_symbol: PossibleZeroQ opaque-atom symbols */
#include "message.h"      /* mth_message: PossibleZeroQ::nonopt */
#include "print.h"        /* expr_to_string */
#include "mtime.h"        /* mth_mono_seconds: MATHILDA_PZQ_PROFILE */
#include "core.h"         /* leaf_count_internal, tc_register_unwind_counter */
#include <stdio.h>

#include <gmp.h>
#include <math.h>
#ifndef M_LN2
#define M_LN2 0.693147180559945309417   /* POSIX, not C99 */
#endif
#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#ifdef USE_MPFR
#include <mpfr.h>
#endif

/* ------------------------------------------------------------------ */
/*  Tunables                                                          */
/* ------------------------------------------------------------------ */

/* Precision ladder, in MPFR bits. The first rung is treated as machine
 * precision (53 bits, IEEE 754). Each subsequent rung roughly squares
 * the precision so a single ambiguous result cannot survive long. */
static const long PRECISION_LADDER[] = { 53, 200, 500, 1000 };
#define PRECISION_LADDER_LEN ((int)(sizeof PRECISION_LADDER / sizeof PRECISION_LADDER[0]))

/* Stage 3 runs in two phases that exploit a sharp cost asymmetry:
 *
 *   - A sample that lands on a NON-zero branch is O(1) at machine precision
 *     and is rejected at ladder rung 0 (cheap).
 *   - Confirming a genuine identity requires climbing the full MPFR ladder
 *     per sample to rule out catastrophic-cancellation false zeros (costly).
 *
 * Phase A ("screen") draws many points but evaluates each only at machine
 * precision, catching branch-dependent non-zeros cheaply. A single 4-sample
 * budget was too small here: for an expression that is identically zero on a
 * real-analytic branch but genuinely non-zero on an adjacent branch (e.g.
 * D[2 Sqrt[1-Cos[x]],x] - Sqrt[1+Cos[x]], zero on (0,pi) but not (pi,2pi)),
 * each random real point lands in a zero interval ~1/2 the time, so all-k-zero
 * — a false positive — had probability ~(1/2)^4 = 6%. With SCREEN_SAMPLES
 * points the half-and-half case drops to ~(1/2)^24, and a lopsided 3:1
 * zero:non-zero split to ~(3/4)^24 ~ 1e-3. More POINTS, spread across many
 * periods of the moderate-magnitude real range, is what defeats it.
 *
 * Phase B ("confirm") is reached only when every screen point looked zero. It
 * climbs the full precision ladder on a few fresh points to reject
 * cancellation-hidden small non-zeros (the classic Schwartz–Zippel guarantee:
 * false-positive <= (degree/|S|)^k for k laddered samples). */
#define ZT_SCREEN_SAMPLES  24
/* Complex-domain screens (Assumptions -> Element[x, Complexes]): every sign
 * orthant of the symbols is visited at least this many times (32: each of the
 * 16 (Re, Im) magnitude-band pairs once), half of the visits with the
 * complex-domain symbols on the real line, up to
 * ZT_CPLX_SCREEN_MAX points (see decide_schwartz_zippel_core). */
#define ZT_CPLX_ORTHANT_VISITS 32
#define ZT_CPLX_SCREEN_MAX     2048
/* Orthant-stratified symbols of a screen whose complex symbols are complex
 * by default, not by an Element[_, Complexes] assumption (see
 * decide_schwartz_zippel_core): 32 << 2 = 128 points at most. */
#define ZT_CPLX_DEFAULT_SIGN_BITS 2
#define ZT_CONFIRM_SAMPLES 4

/* Region-conforming rejection sampling (coupling assumptions). When an
 * assumption couples two free symbols (e.g. x > y) the per-symbol SampleSpec
 * cannot encode it, so each drawn assignment is checked against the coupling
 * facts and RE-DRAWN if it lands outside the assumed region. A half-measure
 * region such as {x > y} conforms on ~1 in 2 draws, so this bound is reached
 * only when the feasible region is tiny / empty (then the point is skipped and,
 * if every point is unreachable, the test honestly returns UNKNOWN). 128 draws
 * put the miss probability for a half-measure region at ~2^-128. */
#define ZT_CONFORM_MAX_TRIES 128

/* Sampling ranges for Stage 3. Samples are real rationals: numerator uniform
 * on [-2^NUMERATOR_BITS, 2^NUMERATOR_BITS], denominator on
 * [1, 2^DENOMINATOR_BITS].
 *
 * The numerator magnitude is kept MODERATE on purpose. A large real argument
 * overflows Exp/Gamma to Inf (silently degrading to UNKNOWN -> True) and
 * inflates special-function magnitudes so that an identically-zero difference
 * cancels far below the noise floor — exactly the catastrophic-cancellation
 * false negatives this sampler must avoid. +-64 still spans ~10 periods of
 * 2*pi, so periodic identities are still probed across many branches, and the
 * full-granularity denominator keeps the distinct-value set large (~2^23) for
 * the Schwartz-Zippel bound.  These bounds apply to each real coordinate: a
 * complex-domain symbol draws its real and imaginary parts from the same
 * magnitude range (sample_random_value_spec). */
#define ZT_NUMERATOR_BITS    6
#define ZT_DENOMINATOR_BITS  16

/* Magnitude-shell ladder for the Stage-3 overflow re-draw. When a sample point
 * numericalizes out of the numeric range (E/Gamma/... overflowing to +/-Inf at
 * the moderate |v| <= 2^ZT_NUMERATOR_BITS shell), the sampler retries the SAME
 * trial from successively smaller |v| upper bounds (2^k). This rescues points
 * that only overflow at the full range — a nowhere-zero function such as
 * E^(-10 t)+E^(-100 t) then decides FALSE at a finite point instead of the whole
 * test aborting to UNKNOWN -> True. Every shell keeps |v| >= 1 (the smallest,
 * 2^0, draws whole part == 1), preserving the floor that guards against
 * polynomial Schwartz-Zippel false positives (see sample_random_value). By the
 * identity theorem an analytic identity holding on [1, 2^k) holds everywhere, so
 * a smaller shell loses no decision power. The first rung is ZT_NUMERATOR_BITS so
 * a non-overflowing input draws exactly as before (byte-for-byte stream). */
static const int ZT_OVERFLOW_SHELL_BITS[] = { ZT_NUMERATOR_BITS, 4, 2, 1, 0 };
#define ZT_OVERFLOW_SHELL_LEN \
    ((int)(sizeof ZT_OVERFLOW_SHELL_BITS / sizeof ZT_OVERFLOW_SHELL_BITS[0]))

/* For a precision-honoured ALGEBRAIC expression whose numeric residual never
 * shrinks across the ladder, a residual exceeding scale * 2^(-ZT_ALG_NONZERO_BITS)
 * is above the machine-noise floor (~2^-52) and is a genuine non-zero, not a
 * cancellation-hidden zero.  Set a few bits inside 52 so a true algebraic zero
 * pinned at machine rounding noise (residual ~ scale * 2^-52) still gets the
 * lenient zero verdict, while a resolvable small value (e.g. Sqrt[10^12+1]-10^6
 * ~ scale * 2^-42) is correctly rejected.  (A true algebraic zero with deeper
 * machine cancellation would SHRINK under MPFR and never reach this branch.) */
#define ZT_ALG_NONZERO_BITS  48

/* Safety bits in the cancellation threshold. The IEEE-cancellation rule of
 * thumb is that a result is "ambiguous" if smaller than scale * 2^(-p/2);
 * we add a couple of extra bits as a guard against fma / parsing slop. */
#define ZT_AMBIGUITY_GUARD_BITS 4

/* Deep-zero early-exit for the precision ladder. Once a residual has been
 * OBSERVED to shrink AND has fallen below scale * 2^(-N), it is a genuine zero
 * and the remaining (500/1000-bit) rungs are pure cost -- the dominant expense
 * on big parametric antiderivative round-trips (a 60k-leaf D[r,x]-f
 * numericalised at 1000 bits costs ~0.8 s per sample).
 *
 * N is NOT a fixed depth: it is the floor of the rung that observed the shrink,
 * ZT_DEEP_ZERO_BITS or (bits - ZT_NONZERO_HEADROOM), whichever is deeper.  A
 * shrink from the machine rung is no evidence of a zero by itself: the machine
 * residual of a constant within 2^-53 of zero is rounding noise, not its
 * magnitude, so the value it "shrinks" to at 200 bits can be the genuine one.
 * With a fixed N = 96, E^Pi - 239432496618343/10346816338556 (8.6*10^-29,
 * 2^-98 of scale) read 0 at machine precision, 2^-98 at 200 bits, and was
 * declared zero -- so that E^Pi == r was True.  A true zero at a 200-bit rung
 * sits ~2^-200 of scale, below its 170-bit floor, so it still exits there.
 * (zt_resolve_machine_nonzero keeps the plain 96-bit depth; see there.) */
#define ZT_DEEP_ZERO_BITS 96

/* A symbol-free constant at a huge operand scale whose residual is still
 * falling at the top of the ladder is read once more, at enough precision to
 * resolve an absolute 2^-ZT_CONST_ABS_BITS against that scale (see
 * decide_numeric_huge_scale), but never above ZT_CONST_MAX_BITS. */
#define ZT_CONST_ABS_BITS 1000
#define ZT_CONST_MAX_BITS 65536
/* The top precision decide_numeric_huge_scale climbs to on an exact point whose
 * residual stayed flat over the whole ladder (a cancellation deeper than it). */
#define ZT_HUGE_EXTEND_MAX_BITS 8000

/* Set by sz_trial_shelled while a smaller shell is left to re-draw a sample
 * point from: an unresolved point is re-drawn only then, and on the last
 * shell keeps its verdict. */
static bool g_zt_redraw_ok = false;

/* ------------------------------------------------------------------ */
/*  Forward declarations                                              */
/* ------------------------------------------------------------------ */

static ZeroTestResult decide_structural(const Expr* e);
static ZeroTestResult decide_rational(const Expr* e);
static ZeroTestResult decide_numeric(const Expr* e, bool* out_overflow);
static ZeroTestResult decide_schwartz_zippel(const Expr* e);
static ZeroTestResult decide_schwartz_zippel_assuming(const Expr* e, const AssumeCtx* ctx);
static bool           has_free_symbols(const Expr* e);
static bool           is_known_constant(const char* sym_name);

/* From src/simp/simp_util.c (declared in the module-internal simp_internal.h,
 * which pulls in the whole simplifier). Matches Rule/RuleDelayed[lhs, _] whose
 * LHS is the named symbol — reused here to parse the Assumptions option. */
extern bool is_rule_with_lhs(const Expr* e, const char* lhs_symbol);

/* ------------------------------------------------------------------ */
/*  Symbol-set helper (linear set of interned pointers)               */
/* ------------------------------------------------------------------ */

typedef struct {
    const char** items;   /* each element is an interned symbol pointer  */
    size_t       count;
    size_t       cap;
} SymPtrSet;

static void sps_init(SymPtrSet* s) { s->items = NULL; s->count = 0; s->cap = 0; }
static void sps_free(SymPtrSet* s) { free(s->items); s->items = NULL; s->count = 0; s->cap = 0; }

static bool sps_contains(const SymPtrSet* s, const char* sym) {
    for (size_t i = 0; i < s->count; ++i) if (s->items[i] == sym) return true;
    return false;
}

static void sps_add(SymPtrSet* s, const char* sym) {
    if (sps_contains(s, sym)) return;
    if (s->count == s->cap) {
        s->cap = s->cap ? s->cap * 2 : 4;
        s->items = realloc(s->items, sizeof(const char*) * s->cap);
    }
    s->items[s->count++] = sym;
}

/* ------------------------------------------------------------------ */
/*  Free-symbol detection                                             */
/* ------------------------------------------------------------------ */

/* True when `sym_name` is one of the named numeric constants the
 * evaluator/numericalize already knows how to fill in. These are NOT free
 * symbols even though they're EXPR_SYMBOL. */
static bool is_known_constant(const char* sym_name) {
    return sym_name == SYM_Pi          || sym_name == SYM_E          ||
           sym_name == SYM_I           || sym_name == SYM_EulerGamma ||
           sym_name == SYM_Catalan     || sym_name == SYM_GoldenRatio||
           sym_name == SYM_Glaisher    || sym_name == SYM_Khinchin   ||
           sym_name == SYM_GoldenAngle || sym_name == SYM_MachinePrecision ||
           sym_name == SYM_Degree      || sym_name == SYM_Infinity   ||
           sym_name == SYM_ComplexInfinity || sym_name == SYM_Indeterminate ||
           sym_name == SYM_True        || sym_name == SYM_False;
}

/* True when `def->own_values` is non-empty — the symbol has been
 * assigned a value and is therefore not "free". */
static bool symbol_has_own_value(const char* sym_name) {
    SymbolDef* def = symtab_get_def(sym_name);
    return def && def->own_values != NULL;
}

/* ---- bound variables of a pure function --------------------------------
 * Function[v, body] and Function[{v1, ..., vk}, body] (a third argument is
 * its attributes) BIND their formal parameters in the body: v is a dummy,
 * like a slot, not a variable of the expression.  RootSum[p, Function[{v},
 * b]] -- the outer sum over a cubic field's conjugates in GeneralisedGoursat
 * answers -- sums b over the roots of p whatever v is called.
 *
 * Read as a free symbol, v was given a random value by the sampler like x,
 * which turned Function[{v}, b(v, x)] into Function[{2.7}, b(2.7, x)]: a
 * summand constant in the root, a different number, and so a decisive FALSE
 * for an identically zero residual (D[F, x] - f for eleven correct answers
 * of benchmark 265).  Its parameters are therefore never collected as free
 * symbols and never substituted inside the body that binds them (a free x
 * beside a Function[{x}, ...] keeps the inner x bound). */
static bool zt_is_named_function(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.arg_count < 2) return false;
    const Expr* h = e->data.function.head;
    if (h->type != EXPR_SYMBOL || h->data.symbol.name != SYM_Function) return false;
    const Expr* p = e->data.function.args[0];
    if (p->type == EXPR_SYMBOL) return true;
    return p->type == EXPR_FUNCTION && p->data.function.head->type == EXPR_SYMBOL &&
           p->data.function.head->data.symbol.name == SYM_List;
}

/* Does the parameter spec of a named Function (its first argument) bind `name`? */
static bool zt_params_bind(const Expr* params, const char* name) {
    if (params->type == EXPR_SYMBOL) return params->data.symbol.name == name;
    for (size_t i = 0; i < params->data.function.arg_count; ++i) {
        const Expr* v = params->data.function.args[i];
        if (v->type == EXPR_SYMBOL && v->data.symbol.name == name) return true;
    }
    return false;
}

/* The chain of parameter specs of the named Functions enclosing a node. */
typedef struct ZtBound { const Expr* params; const struct ZtBound* up; } ZtBound;

static bool zt_is_bound(const ZtBound* b, const char* name) {
    for (; b; b = b->up)
        if (zt_params_bind(b->params, name)) return true;
    return false;
}

/* Walk `e` and collect interned-pointer identities of free symbols into
 * `out`. Symbols appearing only at *head* positions (e.g. Sin in Sin[x])
 * are intentionally ignored: substituting a function name with a number
 * would produce nonsense like 3[x].  A named Function contributes only its
 * body's symbols less its own parameters (see zt_is_named_function). */
static void collect_free_in(const Expr* e, SymPtrSet* out, const ZtBound* bound) {
    if (!e) return;
    if (e->type == EXPR_SYMBOL) {
        const char* name = e->data.symbol.name;
        if (is_known_constant(name)) return;
        if (bound && zt_is_bound(bound, name)) return;
        if (symbol_has_own_value(name)) return;
        sps_add(out, name);
        return;
    }
    if (e->type == EXPR_FUNCTION) {
        if (zt_is_named_function(e)) {
            ZtBound nb = { e->data.function.args[0], bound };
            collect_free_in(e->data.function.args[1], out, &nb);
            return;
        }
        /* Skip head; recurse into args only. */
        for (size_t i = 0; i < e->data.function.arg_count; ++i) {
            collect_free_in(e->data.function.args[i], out, bound);
        }
    }
}

static void collect_free(const Expr* e, SymPtrSet* out) {
    collect_free_in(e, out, NULL);
}

static bool has_free_symbols(const Expr* e) {
    SymPtrSet s; sps_init(&s);
    collect_free(e, &s);
    bool any = s.count > 0;
    sps_free(&s);
    return any;
}

/* True when `e` contains an algebraic-number constant that makes the
 * Stage-1 rational normalization (Together ∘ Cancel) potentially blow up:
 * a radical or root of unity, i.e. `Sqrt[...]` or `Power[base, p/q]` with
 * a non-integer rational exponent (q != 1).  Such subexpressions live in
 * an algebraic extension Q(α); combining them via Together/Cancel — which
 * `decide_rational` invokes WITHOUT an Extension option — is
 * super-polynomial in the extension degree (cyclotomic constants such as
 * (-1)^(2/3) are the pathological case).  When the expression also has free
 * symbols, the numeric Schwartz–Zippel stage decides identities by
 * sampling and never performs symbolic combination, so it is both fast and
 * sufficient (see zero_test_decide). */
static bool expr_has_algebraic_constant(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* head = e->data.function.head;
    if (head && head->type == EXPR_SYMBOL) {
        if (head->data.symbol.name == SYM_Sqrt && e->data.function.arg_count == 1)
            return true;
        if (head->data.symbol.name == SYM_Power && e->data.function.arg_count == 2) {
            int64_t p, q;
            if (is_rational(e->data.function.args[1], &p, &q) && q != 1)
                return true;
        }
        if (expr_has_algebraic_constant(head)) return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (expr_has_algebraic_constant(e->data.function.args[i])) return true;
    return false;
}

/* True if `e` contains a Power with a NON-CONSTANT (free-symbol) exponent, e.g.
 * x^(1-c).  decide_rational's Stage-1 Together ∘ Cancel does not terminate on
 * such symbolic-exponent powers — the pFq second solution x^(1-c) 2F1[...] of the
 * hypergeometric equation is the motivating case.  Like the algebraic-constant
 * guard, we then skip straight to numeric Schwartz–Zippel sampling, which
 * evaluates a symbolic exponent at a numeric sample without any symbolic
 * combination.  No decision power is lost: Stage 1's only trusted verdict is
 * TRUE, which the sampler reaches too (and it additionally decides FALSE). */
static bool expr_has_symbolic_exponent(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* head = e->data.function.head;
    size_t argc = e->data.function.arg_count;
    /* A VARIABLE base with a symbolic exponent — base and exponent both carry a
     * free symbol.  This is the x^(1-c) case that blows up Together ∘ Cancel.  A
     * constant base like E^(x^2/2) or 2^x is NOT matched (E/2 have no free
     * symbol): decide_rational treats those as opaque exp atoms and does not
     * choke, and routing every exp to the sampler would be both slow and, in the
     * variable-coefficient linear-system solver, verdict-changing. */
    if (head && head->type == EXPR_SYMBOL
        && head->data.symbol.name == SYM_Power && argc == 2
        && has_free_symbols(e->data.function.args[0])
        && has_free_symbols(e->data.function.args[1]))
        return true;
    if (expr_has_symbolic_exponent(head)) return true;
    for (size_t i = 0; i < argc; i++)
        if (expr_has_symbolic_exponent(e->data.function.args[i])) return true;
    return false;
}

/* True when the exponent `f` of an exponential depends on a free symbol
 * NON-LINEARLY: it contains a Power[b, e] with a free-symbol base and e != 1
 * (x^2, Sqrt[x]), a Power with a free-symbol exponent (c^x, x^x), a Times of two
 * or more free-symbol factors (x y), or any non-arithmetic function of a free
 * symbol (Sin[x], Log[x], a nested Exp).  A purely AFFINE exponent (c x + d,
 * I x) is benign and must NOT trip the exponential-combining normalisation: at
 * the sampler's moderate range (|x| <~ 64) an affine E^(c x) stays representable
 * (e^64 ~ 1e28, well inside double), so the precision ladder resolves it without
 * climbing, whereas a super-linear E^(x^2/2) reaches e^2048 and overflows —
 * that overflow, paired with a compensating huge (Erf) in another summand, is
 * the tiny*huge cancellation that defeats the ladder.  Narrowing to non-affine
 * exponents also leaves the E^x homogeneous terms of a constant-coefficient ODE
 * untouched, so ExpandAll cannot perturb a residual that is really a trig
 * identity into a sampler-hostile form. */
static bool exp_exponent_is_nonlinear(const Expr* f) {
    if (!f || f->type != EXPR_FUNCTION) return false;   /* symbol / number: affine */
    const Expr* head = f->data.function.head;
    size_t argc = f->data.function.arg_count;
    const char* nm = (head && head->type == EXPR_SYMBOL) ? head->data.symbol.name : NULL;
    if (nm == SYM_Plus) {
        for (size_t i = 0; i < argc; i++)
            if (exp_exponent_is_nonlinear(f->data.function.args[i])) return true;
        return false;
    }
    if (nm == SYM_Times) {
        int nfree = 0;
        for (size_t i = 0; i < argc; i++) {
            const Expr* a = f->data.function.args[i];
            if (exp_exponent_is_nonlinear(a)) return true;
            if (has_free_symbols(a)) nfree++;
        }
        return nfree >= 2;   /* x*const is affine; x*y (two free factors) is not */
    }
    if (nm == SYM_Power && argc == 2) {
        const Expr* b  = f->data.function.args[0];
        const Expr* ex = f->data.function.args[1];
        if (has_free_symbols(ex)) return true;                 /* c^x, x^x */
        if (has_free_symbols(b)
            && !(ex->type == EXPR_INTEGER && ex->data.integer == 1))
            return true;                                       /* x^2, Sqrt[x] */
        return false;
    }
    /* Any other head applied to a free-symbol argument (Sin, Log, nested Exp). */
    for (size_t i = 0; i < argc; i++)
        if (has_free_symbols(f->data.function.args[i])) return true;
    return false;
}

/* True when `e` contains a CONSTANT-base exponential with a NON-LINEAR
 * symbol-dependent exponent: Power[E, f] (base is the constant E) or Exp[f],
 * with exp_exponent_is_nonlinear(f).  This is the shape that produces the
 * tiny*huge magnitude swing which defeats the numeric ladder: a Gaussian E^(-g)
 * and the E^(+g) that appears from differentiating Erf[-I x/Sqrt2] land in
 * DIFFERENT summands, so the Times like-base collector never combines them to
 * E^0 = 1, and every Schwartz-Zippel sample numericalises as a catastrophic
 * cancellation.  Deliberately distinct from
 * expr_has_symbolic_exponent, which matches a VARIABLE base (x^(1-c)) and
 * EXCLUDES the constant-base case; and gated on nonlinearity so an affine E^x
 * (representable, ladder-friendly) does not needlessly trip ExpandAll. */
static bool expr_has_symbolic_exp_kernel(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* head = e->data.function.head;
    size_t argc = e->data.function.arg_count;
    if (head && head->type == EXPR_SYMBOL) {
        const char* nm = head->data.symbol.name;
        /* Power[E, f] with a non-linear free-symbol exponent. */
        if (nm == SYM_Power && argc == 2) {
            const Expr* base = e->data.function.args[0];
            if (base && base->type == EXPR_SYMBOL && base->data.symbol.name == SYM_E
                && exp_exponent_is_nonlinear(e->data.function.args[1]))
                return true;
        }
        /* Exp[f] with a non-linear free-symbol argument. */
        if (nm == SYM_Exp && argc == 1
            && exp_exponent_is_nonlinear(e->data.function.args[0]))
            return true;
    }
    if (expr_has_symbolic_exp_kernel(head)) return true;
    for (size_t i = 0; i < argc; i++)
        if (expr_has_symbolic_exp_kernel(e->data.function.args[i])) return true;
    return false;
}

/* Exponential-combining normalisation (Stage 0.5), applied by the public entry
 * points before any staged decision runs.  When `e` carries a symbol-dependent
 * exponential (expr_has_symbolic_exp_kernel), ExpandAll distributes the sums so
 * same-base exponentials become adjacent Times factors and collapse
 * (E^a * E^(-a) -> E^0 = 1), removing the tiny*huge catastrophic cancellation
 * BEFORE the numeric ladder (Stage 2/3) can climb to 1000 bits on it.  ExpandAll
 * is a pure algebraic identity, so the verdict is provably unchanged; the gate
 * only limits the cost to inputs that can actually exhibit the cancellation.
 * expr_expand_all rebuilds every node via eval_and_free, so the Times like-base
 * collector fires during expansion and the collapse needs no separate
 * evaluate().  Returns a fresh owned tree (caller frees), or NULL when no
 * exponential kernel is present (caller then uses `e` unchanged). */
static Expr* zt_normalize_exp_kernels(const Expr* e) {
    if (!expr_has_symbolic_exp_kernel(e)) return NULL;
    return expr_expand_all((Expr*)e);
}

/* True when `e` is a PURE RATIONAL FUNCTION of its free symbols over Q: every
 * node is an exact rational coefficient (Integer / BigInt / Rational[int,int]),
 * a free symbol (NOT a named constant — GoldenRatio etc. satisfy algebraic
 * relations that a polynomial-in-the-indeterminate view would miss), or a
 * Plus / Times / Power-with-INTEGER-exponent thereof.
 *
 * For such an expression the Stage-1 normalization (Together ∘ Cancel + Expand,
 * over Q) is EXACT and COMPLETE, so a non-zero normalized numerator is a
 * RIGOROUS non-zero — the exact realization of the DeMillo–Lipton–Schwartz–
 * Zippel guarantee, with no probability of a sampling false verdict.  This lets
 * decide_rational commit a trustworthy FALSE (not just its usual TRUE), and
 * removes such inputs from the numeric sampler entirely.
 *
 * Deliberately conservative: inexact coefficients (Real/MPFR — rigor is over Q),
 * Complex/Gaussian atoms (I is algebraic), non-integer or symbolic exponents
 * (radicals / transcendental powers), and every other head (Sin, Log, Sqrt,
 * user functions) make it return false, so the input keeps its previous path. */
static bool is_pure_rational_function_in(const Expr* e, bool gaussian);

/* The same over Q(i): exact Gaussian-rational coefficients (Complex[p, q] with
 * p, q exact rationals) are allowed too.  Mathilda's arithmetic keeps them as
 * numbers -- I^2 evaluates to -1 -- so Expand and Together produce the
 * canonical form over Q(i), and a non-zero normalised numerator is as rigorous
 * a non-zero there as over Q.  (Before, these went to the numeric sampler:
 * 0.5-0.8 ms each, and Rubi asks hundreds per integrand with an I in it.) */
static bool is_pure_gaussian_rational_function(const Expr* e) {
    return is_pure_rational_function_in(e, true);
}

static bool is_pure_rational_function_in(const Expr* e, bool gaussian) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT) return true;
    if (e->type == EXPR_REAL) return false;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return false;
#endif
    if (e->type == EXPR_STRING) return false;
    if (e->type == EXPR_SYMBOL) return !is_known_constant(e->data.symbol.name);
    if (e->type == EXPR_FUNCTION) {
        int64_t rn = 0, rd = 1;
        if (is_rational((Expr*)e, &rn, &rd)) return true;   /* Rational[int,int] */
        Expr* re = NULL; Expr* im = NULL;
        if (is_complex((Expr*)e, &re, &im))                  /* Gaussian: I is algebraic */
            return gaussian && is_pure_rational_function_in(re, false) &&
                   is_pure_rational_function_in(im, false) &&
                   re->type != EXPR_SYMBOL && im->type != EXPR_SYMBOL;
        const Expr* h = e->data.function.head;
        if (!h || h->type != EXPR_SYMBOL) return false;
        const char* nm = h->data.symbol.name;
        size_t argc = e->data.function.arg_count;
        if (nm == SYM_Plus || nm == SYM_Times) {
            for (size_t i = 0; i < argc; ++i)
                if (!is_pure_rational_function_in(e->data.function.args[i], gaussian)) return false;
            return true;
        }
        if (nm == SYM_Power && argc == 2) {
            /* Exponent must be an exact integer (positive or negative) — any
             * rational/symbolic exponent introduces a radical or transcendental. */
            if (!expr_is_integer_like(e->data.function.args[1])) return false;
            return is_pure_rational_function_in(e->data.function.args[0], gaussian);
        }
        return false;
    }
    return false;
}

/* ------------------------------------------------------------------ */
/*  Stage 0: structural shortcuts                                     */
/* ------------------------------------------------------------------ */

static bool integer_is_zero(const Expr* e) {
    if (e->type == EXPR_INTEGER) return e->data.integer == 0;
    if (e->type == EXPR_BIGINT)  return mpz_sgn(e->data.bigint) == 0;
    return false;
}

static bool real_is_zero(const Expr* e) {
    if (e->type == EXPR_REAL) return e->data.real == 0.0;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return mpfr_zero_p(e->data.mpfr) != 0;
#endif
    return false;
}

static ZeroTestResult decide_structural(const Expr* e) {
    if (!e) return ZERO_TEST_TRUE;

    if (integer_is_zero(e) || real_is_zero(e)) return ZERO_TEST_TRUE;

    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT ||
        e->type == EXPR_REAL
#ifdef USE_MPFR
        || e->type == EXPR_MPFR
#endif
        ) {
        /* Definitively non-zero numeric. */
        return ZERO_TEST_FALSE;
    }

    if (e->type == EXPR_STRING) return ZERO_TEST_FALSE;

    if (e->type == EXPR_SYMBOL) {
        const char* name = e->data.symbol.name;
        if (name == SYM_True || name == SYM_False) return ZERO_TEST_FALSE;
        if (name == SYM_Infinity || name == SYM_ComplexInfinity)
            return ZERO_TEST_FALSE;
        /* Pi, E, I, EulerGamma, GoldenRatio, Catalan, Degree, Glaisher,
         * Khinchin — known non-zero numeric constants. */
        if (is_known_constant(name)) return ZERO_TEST_FALSE;
        /* Any other symbol is a free variable — undetermined. */
        return ZERO_TEST_UNKNOWN;
    }

    if (e->type == EXPR_FUNCTION) {
        /* Complex[re, im] — both components must vanish. */
        Expr* re = NULL; Expr* im = NULL;
        if (is_complex((Expr*)e, &re, &im)) {
            ZeroTestResult rr = decide_structural(re);
            ZeroTestResult ri = decide_structural(im);
            if (rr == ZERO_TEST_TRUE && ri == ZERO_TEST_TRUE) return ZERO_TEST_TRUE;
            if (rr == ZERO_TEST_FALSE || ri == ZERO_TEST_FALSE) return ZERO_TEST_FALSE;
            return ZERO_TEST_UNKNOWN;
        }
        /* Rational[n, d] is structurally zero iff numerator is zero. */
        int64_t n = 0, d = 1;
        if (is_rational((Expr*)e, &n, &d)) return n == 0 ? ZERO_TEST_TRUE : ZERO_TEST_FALSE;
        /* ... and of any size: a canonical Rational with a BigInt part is never
         * zero.  Left to the numeric stage, 2^2000/3^1300 (~6e-19) read as 0,
         * its BigInt parts overflowing the double operand scale. */
        if (is_rational_like(e))
            return integer_is_zero(e->data.function.args[0]) ? ZERO_TEST_TRUE : ZERO_TEST_FALSE;
    }

    return ZERO_TEST_UNKNOWN;
}

/* ------------------------------------------------------------------ */
/*  Stage 0b: structural NON-zero certificate                          */
/* ------------------------------------------------------------------ */

/* A SOUND, unconditional proof that `e` is NOT identically zero: returns true
 * only when e is finite and non-vanishing for EVERY value of its free symbols,
 * so a caller may answer ZERO_TEST_FALSE with no numeric sampling and the
 * verdict holds under any assumption.  The lever is that the exponential is
 * entire and has no zeros — E^z != 0 for every (complex) z — so any product of
 * exponentials and finite non-zero constants is non-zero.  That is exactly the
 * class the Schwartz–Zippel sampler mishandles (c * E^f, e.g. -E^(-a x)): its
 * moderate |sample| range drives a symbol-dependent exponent into IEEE
 * overflow/underflow, so every point evaluates to 0 or Inf and the residual is
 * mistaken for an identity.
 *
 * Certified non-zero:
 *   - a finite non-zero numeric literal (Integer/BigInt/Real/MPFR; Rational
 *     with non-zero numerator; Complex with a finite non-zero component);
 *   - a known non-zero constant (E, Pi, EulerGamma, …) — never Infinity, which
 *     is excluded so it is safe as a power base below;
 *   - Exp[_] and Power[E, _] — the exponential has no zeros;
 *   - Power[b, _] with b itself certified non-zero (b finite, != 0  =>  b^e =
 *     e^{e log b} != 0 for any finite e);
 *   - Times[..] with every factor certified non-zero.
 * Anything else returns false — a bare symbol, Plus (cancellation), a power
 * with a possibly-zero or possibly-infinite base, any other head.  A false is
 * always safe: it merely forgoes the shortcut and lets the later stages decide. */
static bool provably_nonzero(const Expr* e) {
    if (!e) return false;
    switch (e->type) {
        case EXPR_INTEGER: return e->data.integer != 0;
        case EXPR_BIGINT:  return mpz_sgn(e->data.bigint) != 0;
        case EXPR_REAL:    return e->data.real != 0.0 && isfinite(e->data.real);
#ifdef USE_MPFR
        case EXPR_MPFR:    return mpfr_number_p(e->data.mpfr) != 0 &&
                                  mpfr_zero_p(e->data.mpfr) == 0;
#endif
        case EXPR_SYMBOL:  return is_known_constant(e->data.symbol.name);
        case EXPR_FUNCTION: {
            /* Complex[re, im]: non-zero iff a component is a finite non-zero. */
            Expr* re = NULL; Expr* im = NULL;
            if (is_complex((Expr*)e, &re, &im))
                return provably_nonzero(re) || provably_nonzero(im);
            int64_t rn = 0, rd = 1;
            if (is_rational(e, &rn, &rd)) return rn != 0;
            const Expr* head = e->data.function.head;
            if (!head || head->type != EXPR_SYMBOL) return false;
            const char* hn = head->data.symbol.name;
            size_t argc = e->data.function.arg_count;
            if (hn == SYM_Exp && argc == 1) return true;
            if (hn == SYM_Power && argc == 2)
                return provably_nonzero(e->data.function.args[0]);
            if (hn == SYM_Times && argc > 0) {
                for (size_t i = 0; i < argc; ++i)
                    if (!provably_nonzero(e->data.function.args[i]))
                        return false;
                return true;
            }
            return false;
        }
        default: return false;
    }
}

/* ------------------------------------------------------------------ */
/*  Stage 1: rational normalization                                   */
/* ------------------------------------------------------------------ */

/* ------------------------------------------------------------------ */
/*  Stage 1a: a visibly non-zero element of Q(x_1, ..., x_n)            */
/* ------------------------------------------------------------------ */

/* A monomial c x_1^k_1 ... x_m^k_m of an expanded polynomial: an exact
 * non-zero rational coefficient (optional) times distinct free symbols to
 * positive integer powers.  Its symbols and exponents go to sym[] / pow[]
 * sorted by symbol (interned pointers), so two monomials are equal exactly
 * when the arrays are.  At most ZT_MONO_MAX symbols. */
#define ZT_MONO_MAX 16
typedef struct { const char* sym[ZT_MONO_MAX]; int64_t pow[ZT_MONO_MAX]; int n; } ZtMono;

static bool zt_exact_rational(const Expr* e, bool* nonzero) {
    int64_t n = 0, d = 1;
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT) { *nonzero = !integer_is_zero(e); return true; }
    if (is_rational((Expr*)e, &n, &d)) { *nonzero = n != 0; return true; }
    if (is_rational_like(e)) { *nonzero = !integer_is_zero(e->data.function.args[0]); return true; }
    return false;
}

/* An exact non-zero element of Q(i): a rational, or Complex[p, q] of rationals. */
static bool zt_exact_nonzero_rational(const Expr* e) {
    bool nz = false;
    if (zt_exact_rational(e, &nz)) return nz;
    Expr* re = NULL; Expr* im = NULL;
    if (is_complex((Expr*)e, &re, &im)) {
        bool nr = false, ni = false;
        return zt_exact_rational(re, &nr) && zt_exact_rational(im, &ni) && (nr || ni);
    }
    return false;
}

static bool zt_mono_add(ZtMono* m, const Expr* f) {
    const Expr* base = f;
    int64_t k = 1;
    if (f->type == EXPR_FUNCTION && f->data.function.head->type == EXPR_SYMBOL &&
        f->data.function.head->data.symbol.name == SYM_Power && f->data.function.arg_count == 2) {
        const Expr* ex = f->data.function.args[1];
        if (ex->type != EXPR_INTEGER || ex->data.integer < 2) return false;
        base = f->data.function.args[0];
        k = ex->data.integer;
    }
    if (base->type != EXPR_SYMBOL || is_known_constant(base->data.symbol.name)) return false;
    if (m->n == ZT_MONO_MAX) return false;
    const char* nm = base->data.symbol.name;
    int i = m->n;
    while (i > 0 && (uintptr_t)m->sym[i - 1] > (uintptr_t)nm) {
        m->sym[i] = m->sym[i - 1]; m->pow[i] = m->pow[i - 1]; i--;
    }
    if (i > 0 && m->sym[i - 1] == nm) return false;      /* x x: not a canonical monomial */
    m->sym[i] = nm; m->pow[i] = k; m->n++;
    return true;
}

static bool zt_monomial(const Expr* t, ZtMono* m) {
    m->n = 0;
    if (t->type == EXPR_FUNCTION && t->data.function.head->type == EXPR_SYMBOL &&
        t->data.function.head->data.symbol.name == SYM_Times) {
        size_t n = t->data.function.arg_count;
        for (size_t i = 0; i < n; i++) {
            const Expr* f = t->data.function.args[i];
            if (i == 0 && zt_exact_nonzero_rational(f)) continue;   /* the coefficient */
            if (!zt_mono_add(m, f)) return false;
        }
        return m->n > 0;
    }
    return zt_mono_add(m, t);
}

static bool zt_visibly_nonzero_rational(const Expr* e, int depth);

/* Does the sum e have a term h v^q -- v a free symbol, q a non-zero exact
 * rational, h visibly non-zero and free of v -- while no other term mentions
 * v?  Then e = h v^q + g with g and h independent of v, which is not constant
 * in v and so not identically zero, whatever g is: Sqrt[b] + x, b + d^-2,
 * (b c - a d)^4 + x, -1/2 + 1/Sqrt[b].  These are the radical and
 * negative-power sums Rubi's EqQ asks about; the sampler took ~0.4 ms each
 * (they carry an algebraic power, which routes past the rational stage). */
/* Does e contain a symbol PossibleZeroQ made by abstracting an opaque call
 * (pzq_abstract: PossibleZeroQ`Private`atomN)? */
static bool zt_has_pzq_atom(const Expr* e) {
    if (e->type == EXPR_SYMBOL)
        return strncmp(e->data.symbol.name, "PossibleZeroQ`Private`atom", 26) == 0;
    if (e->type != EXPR_FUNCTION) return false;
    if (zt_has_pzq_atom(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (zt_has_pzq_atom(e->data.function.args[i])) return true;
    return false;
}

static bool zt_sum_has_isolated_variable(const Expr* e, int depth) {
    size_t n = e->data.function.arg_count;
    /* An abstracted call is a symbol here but not an independent quantity:
     * pzq_abstract leaves pure functions alone, so C[1] is atom1 in a term
     * and still C[1] inside Root[#^3 - x # - C[1] &, k] in another, and
     * whatever an atom's call depends on (x in f[x]) is invisible to the
     * occurrence test below.  E^(3 Log[r]) - x E^(Log[r]) - C[1] with r that
     * Root is identically 0, yet atom1 looked isolated. */
    if (zt_has_pzq_atom(e)) return false;
    for (size_t i = 0; i < n; i++) {
        const Expr* t = e->data.function.args[i];
        const Expr* const* fs = &t;
        size_t nf = 1;
        if (t->type == EXPR_FUNCTION && t->data.function.head->type == EXPR_SYMBOL &&
            t->data.function.head->data.symbol.name == SYM_Times) {
            fs = (const Expr* const*)t->data.function.args;
            nf = t->data.function.arg_count;
        }
        for (size_t k = 0; k < nf; k++) {
            const Expr* f = fs[k];
            const Expr* v = f;
            if (f->type == EXPR_FUNCTION && f->data.function.head->type == EXPR_SYMBOL &&
                f->data.function.head->data.symbol.name == SYM_Power &&
                f->data.function.arg_count == 2) {
                bool nzq = false;
                if (!zt_exact_rational(f->data.function.args[1], &nzq) || !nzq) continue;
                v = f->data.function.args[0];
            }
            if (v->type != EXPR_SYMBOL) continue;
            const char* nm = v->data.symbol.name;
            if (is_known_constant(nm) || symbol_has_own_value(nm)) continue;
            bool isolated = true;
            for (size_t j = 0; j < n && isolated; j++)
                if (j != i && expr_mentions_any(e->data.function.args[j], &nm, 1)) isolated = false;
            /* h: the other factors of the term, non-zero and free of v */
            for (size_t m = 0; m < nf && isolated; m++) {
                if (m == k) continue;
                if (expr_mentions_any(fs[m], &nm, 1) ||
                    !zt_visibly_nonzero_rational(fs[m], depth + 1)) isolated = false;
            }
            if (isolated) return true;
        }
    }
    return false;
}

/* Is e, read as an element of Q(i)(x_1, ..., x_n) over its free symbols,
 * visibly non-zero?  Yes for an exact non-zero (Gaussian) rational, a free symbol, an expanded
 * polynomial whose terms are distinct monomials (no two can cancel, so it is
 * not the zero polynomial), and a product or integer power of such (Q[x] is
 * an integral domain).  Anything else -- a sum of non-monomials, an inexact
 * coefficient, a radical, a named constant -- is "not visibly", and
 * the caller goes on to the full normalisation.
 *
 * Why: Rubi asks EqQ[u, v] = PossibleZeroQ[u - v] || Refine[u == v] tens of
 * thousands of times per integral, mostly of things like b c - a d or
 * -1 + m + 2 p.  decide_rational reached the same FALSE for those through
 * Expand, Together, Cancel and a FLINT round trip: 10-45 us a question, and
 * about a third of an Int.  This answers them by one walk of the expression.
 * The verdict is the one decide_rational gives for the same input (the same
 * symbol criterion, is_pure_gaussian_rational_function's), only reached
 * without the normalisation. */
static bool zt_visibly_nonzero_rational(const Expr* e, int depth) {
    if (depth > 8) return false;
    if (zt_exact_nonzero_rational(e)) return true;
    /* a free symbol, or a named constant (Pi, E, ...: non-zero numbers; they
     * only may not stand as independent indeterminates of a sum below) */
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name != SYM_Indeterminate;
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    size_t n = e->data.function.arg_count;
    if (h == SYM_Power && n == 2) {
        /* b^q with b non-zero is non-zero for any exact rational q (|b^q| =
         * |b|^q on the principal branch). */
        bool nzq = false;
        if (!zt_exact_rational(e->data.function.args[1], &nzq)) return false;
        return zt_visibly_nonzero_rational(e->data.function.args[0], depth + 1);
    }
    if (h == SYM_Times) {
        for (size_t i = 0; i < n; i++)
            if (!zt_visibly_nonzero_rational(e->data.function.args[i], depth + 1)) return false;
        return n > 0;
    }
    if (h == SYM_Plus) {
        enum { MAXT = 64 };
        if (n < 2 || n > MAXT) return false;
        if (zt_sum_has_isolated_variable(e, depth)) return true;
        ZtMono mono[MAXT];
        for (size_t i = 0; i < n; i++) {
            if (!zt_monomial(e->data.function.args[i], &mono[i])) {
                /* a constant term: at most one, and non-zero */
                if (!zt_exact_nonzero_rational(e->data.function.args[i])) return false;
                mono[i].n = 0;
            }
            for (size_t j = 0; j < i; j++) {
                if (mono[j].n != mono[i].n) continue;
                bool same = true;
                for (int k = 0; k < mono[i].n && same; k++)
                    same = mono[j].sym[k] == mono[i].sym[k] && mono[j].pow[k] == mono[i].pow[k];
                if (same) return false;     /* two terms of one monomial: not canonical */
            }
        }
        return true;
    }
    return false;
}

static ZeroTestResult decide_rational(const Expr* e) {
    /* Attempt 1: raw Expand.  Cheap for already-polynomial inputs. */
    Expr* expanded = expr_expand((Expr*)e);
    if (expanded) {
        bool z = is_zero_poly(expanded);
        /* A polynomial whose expansion is visibly non-zero (distinct monomials)
         * is decided here: Expand is exact on Q(i)[x], so Together and Cancel
         * (~0.3 ms for Gaussian coefficients) could only confirm it. */
        bool nz = !z && zt_visibly_nonzero_rational(expanded, 0) &&
                  is_pure_gaussian_rational_function(e);
        expr_free(expanded);
        if (z) return ZERO_TEST_TRUE;
        if (nz) return ZERO_TEST_FALSE;
    }

    /* Attempt 2: Together ∘ Cancel.  Required for sums of rational forms
     * such as 1/x + 1/y - (x + y)/(x y), which Expand alone won't reduce.
     *
     * Both verdicts this attempt can return are gated on
     * is_pure_gaussian_rational_function(e) below: off that class a zero is downgraded
     * to UNKNOWN (Together's branch-unsound log identities) and so is a
     * non-zero (opaque transcendental atoms).  So outside Q(x_1, ..., x_n) the
     * normalisation can never decide anything, and it is skipped -- it is not
     * free there: a symbol-free nest of radicals and I (a Cardano root
     * difference) sent Together into a ~14 s combination over several
     * algebraic generators, only for the result to be discarded before the
     * millisecond numeric ladder decided it. */
    if (!is_pure_gaussian_rational_function(e)) return ZERO_TEST_UNKNOWN;

    Expr* tg = internal_together((Expr*[]){expr_copy((Expr*)e)}, 1);
    if (!tg) return ZERO_TEST_UNKNOWN;
    Expr* canon = internal_cancel((Expr*[]){tg}, 1);
    if (!canon) return ZERO_TEST_UNKNOWN;

    bool z = is_zero_poly(canon);
    if (!z) {
        /* Numerator-only zero-test: a/b == 0 iff a == 0, regardless of b.
         * Together/Cancel may have left a Times[num, Power[den, -1]] form
         * whose numerator is the real test target. */
        Expr* num = internal_numerator((Expr*[]){expr_copy(canon)}, 1);
        if (num) {
            Expr* ne = expr_expand(num);
            if (ne) {
                z = is_zero_poly(ne);
                expr_free(ne);
            }
            expr_free(num);
        }
    }
    expr_free(canon);
    if (z) {
        /* The Together ∘ Cancel normalization returned zero.  This is a RIGOROUS
         * zero only for a pure rational function of the free symbols, where the
         * Q-normalization is exact.  When the expression carries transcendental
         * kernels, Together applies branch-unsound identities on the way — it
         * expands Log[x^2] -> 2 Log[x] and Log[a b] -> Log[a] + Log[b] (correct
         * for the Risch log-tower machinery, but NOT valid across the branch
         * cuts of the principal-value Log) — which can collapse a genuine
         * NON-identity such as Log[x^2] - 2 Log[x] to zero.  Defer those to the
         * numeric sampler, which confirms true identities and detects the branch
         * dependence of the false ones. */
        if (is_pure_gaussian_rational_function(e)) return ZERO_TEST_TRUE;
        return ZERO_TEST_UNKNOWN;
    }
    /* Normalization completed but the numerator is a non-zero polynomial.  If the
     * whole input is a pure rational function of its free symbols over Q, the
     * normalization was exact and complete, so this is a RIGOROUS non-zero
     * (no sampling, no probability of error).  Otherwise stay UNKNOWN: a
     * transcendental atom (Sin[x], Log[x], …) treated as an opaque indeterminate
     * can make a genuine identity look like a non-zero polynomial, so FALSE here
     * would be unsound — defer to the numeric sampler. */
    if (is_pure_gaussian_rational_function(e)) return ZERO_TEST_FALSE;
    return ZERO_TEST_UNKNOWN;
}

/* ------------------------------------------------------------------ */
/*  Stage 2: numeric precision ladder                                 */
/* ------------------------------------------------------------------ */

/* ------------------------------------------------------------------ */
/*  Magnitudes                                                         */
/* ------------------------------------------------------------------ */

/* Every magnitude in the numeric stages -- a residual |z|, an operand scale,
 * a threshold -- is carried as its base-2 LOGARITHM, never as the value
 * itself.  A double holds |v| only in [2^-1074, 2^1024): read as a double, a
 * residual of 3.4e-334 (Pi/3^700) is 0 and "zero", and an operand scale of
 * 10^500 is Inf, which turns every relative test into Inf/NaN arithmetic.  The
 * numeric values themselves are not so limited -- machine numericalization
 * promotes an out-of-range result to an extended-exponent MPFR, and the MPFR
 * rungs have a 2^(+-2^62) exponent range -- so the magnitudes must not be
 * either.  As a log2 a double spans every magnitude MPFR can represent, a
 * product of magnitudes is a sum, a ratio a difference and "x below scale *
 * 2^-k" is "x < scale - k".
 *
 * Conventions: log2(0) = -INFINITY (an exact zero residual); +INFINITY stands
 * for a value no number represents (an IEEE Inf/NaN, a pole). */

/* log2(2^a + 2^b), exact zeros (-Inf) absorbed. */
static double zt_l2_add(double a, double b) {
    if (a == -INFINITY) return b;
    if (b == -INFINITY) return a;
    double hi = a > b ? a : b, lo = a > b ? b : a;
    if (!isfinite(hi)) return hi;
    return hi + log2(1.0 + exp2(lo - hi));
}

/* log2 sqrt(2^(2a) + 2^(2b)): the modulus of re + i im from log2|re|, log2|im|. */
static double zt_l2_hypot(double a, double b) {
    if (a == -INFINITY) return b;
    if (b == -INFINITY) return a;
    double hi = a > b ? a : b, lo = a > b ? b : a;
    if (!isfinite(hi)) return hi;
    return hi + 0.5 * log2(1.0 + exp2(2.0 * (lo - hi)));
}

/* log2 |z| of an MPFR value: exact over the whole exponent range. */
#ifdef USE_MPFR
static double zt_l2_mpfr(mpfr_srcptr v) {
    if (mpfr_zero_p(v)) return -INFINITY;
    if (!mpfr_number_p(v)) return INFINITY;
    long ex = 0;
    double m = mpfr_get_d_2exp(&ex, v, MPFR_RNDN);
    return (double)ex + log2(fabs(m));
}
#endif

/* log2 |z| of a GMP integer, whatever its size. */
static double zt_l2_mpz(const mpz_t z) {
    if (mpz_sgn(z) == 0) return -INFINITY;
    long ex = 0;
    double m = mpz_get_d_2exp(&ex, z);
    return (double)ex + log2(fabs(m));
}

/* log2 |v| for a numeric value: Integer, BigInt, Real, MPFR, Rational of
 * either kind of part (also the Rational[1., 1.*^30] shape numericalize
 * emits), and Complex[re, im] (its modulus).  Returns false if the input is
 * not a recognized numeric form (e.g. still contains symbols). */
static bool expr_log2_abs(const Expr* e, double* out) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER) {
        *out = e->data.integer == 0 ? -INFINITY
                                    : log2(fabs((double)e->data.integer));
        return true;
    }
    if (e->type == EXPR_REAL) {
        double v = e->data.real;
        *out = v == 0.0 ? -INFINITY : (isfinite(v) ? log2(fabs(v)) : INFINITY);
        return true;
    }
    if (e->type == EXPR_BIGINT) { *out = zt_l2_mpz(e->data.bigint); return true; }
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) { *out = zt_l2_mpfr(e->data.mpfr); return true; }
#endif
    Expr* re = NULL; Expr* im = NULL;
    if (is_complex((Expr*)e, &re, &im)) {
        double mr = 0.0, mi = 0.0;
        if (!expr_log2_abs(re, &mr)) return false;
        if (!expr_log2_abs(im, &mi)) return false;
        *out = zt_l2_hypot(mr, mi);
        return true;
    }
    if (e->type == EXPR_FUNCTION && e->data.function.arg_count == 2 &&
        e->data.function.head && e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Rational) {
        double mn = 0.0, md = 0.0;
        if (!expr_log2_abs(e->data.function.args[0], &mn)) return false;
        if (!expr_log2_abs(e->data.function.args[1], &md)) return false;
        if (md == -INFINITY) return false;
        *out = (mn == -INFINITY) ? -INFINITY
             : (isfinite(mn) && isfinite(md)) ? mn - md : INFINITY;
        return true;
    }
    return false;
}

/* Signed real value of a numeric leaf (Integer / Real / BigInt / MPFR /
 * Rational[int, int]).  Returns false for anything that is not a real numeric
 * scalar (symbols, Complex, unevaluated functions).  Used to read a Power's
 * exponent with its sign so magnitude_scale handles reciprocals correctly. */
static bool expr_signed_double(const Expr* e, double* out) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER) { *out = (double)e->data.integer;      return true; }
    if (e->type == EXPR_REAL)    { *out = e->data.real;                 return true; }
    if (e->type == EXPR_BIGINT)  { *out = mpz_get_d(e->data.bigint);    return true; }
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR)    { *out = mpfr_get_d(e->data.mpfr, MPFR_RNDN); return true; }
#endif
    int64_t n = 0, d = 1;
    if (is_rational((Expr*)e, &n, &d) && d != 0) { *out = (double)n / (double)d; return true; }
    return false;
}

/* True iff every node of `e` is an algebraic-number construction: a numeric
 * leaf, Complex[…], Rational[…], Power[base, p/q] (rational exponent), Sqrt[…],
 * Plus[…] or Times[…] of the same.  For such an expression MPFR numericalize
 * honours the requested precision exactly (no special function is silently
 * pinned to machine precision), so a residual that does NOT shrink as bits are
 * added is a genuine non-zero rather than a cancellation-hidden zero.  Bare
 * symbols (transcendental constants Pi/E/…; free variables are substituted out
 * before the numeric stage) and all other heads return false. */
static bool is_algebraic_expr(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER || e->type == EXPR_REAL || e->type == EXPR_BIGINT
#ifdef USE_MPFR
        || e->type == EXPR_MPFR
#endif
        ) return true;
    if (e->type == EXPR_SYMBOL || e->type == EXPR_STRING) return false;
    if (e->type == EXPR_FUNCTION) {
        Expr* re = NULL; Expr* im = NULL;
        if (is_complex((Expr*)e, &re, &im))
            return is_algebraic_expr(re) && is_algebraic_expr(im);
        int64_t rn = 0, rd = 1;
        if (is_rational((Expr*)e, &rn, &rd)) return true;
        const Expr* h = e->data.function.head;
        if (!h || h->type != EXPR_SYMBOL) return false;
        const char* nm = h->data.symbol.name;
        size_t argc = e->data.function.arg_count;
        if (nm == SYM_Power && argc == 2) {
            int64_t pn = 0, pd = 1;
            if (!is_rational(e->data.function.args[1], &pn, &pd)) return false;
            return is_algebraic_expr(e->data.function.args[0]);
        }
        if (nm == SYM_Sqrt && argc == 1)
            return is_algebraic_expr(e->data.function.args[0]);
        if (nm == SYM_Plus || nm == SYM_Times) {
            for (size_t i = 0; i < argc; ++i)
                if (!is_algebraic_expr(e->data.function.args[i])) return false;
            return true;
        }
        return false;
    }
    return false;
}

/* Estimate the operand-magnitude scale of `e`, as log2 (see "Magnitudes"
 * above). This is the denominator in the cancellation-aware ambiguity
 * threshold: results below scale * 2^(-p/2) are indistinguishable from
 * rounding noise, so we treat them as "ambiguous" rather than zero.
 *
 * The estimate uses head-aware recursion so it captures *additive*
 * cancellation (Plus) without spuriously inflating purely multiplicative
 * forms (Times, Rational, Power), where no cancellation can occur:
 *   - Plus[a, b, …]    -> Σ |a_i|       (potential cancellation)
 *   - Times[a, b, …]   -> Π |a_i|       (exact product magnitude)
 *   - Power[a, b]      -> |a|^b         (signed exponent)
 *   - Rational[n, d]   -> |n| / |d|
 *   - Complex[re, im]  -> hypot(|re|, |im|)
 *   - generic f[args]  -> Σ |a_i|       (conservative)
 * Numeric leaves give |value| (an exact zero leaf -Inf, so Complex[0, 10^-20]
 * scores 10^-20); named constants (Pi, E, …) get their numeric value at
 * machine precision; free symbols default to 1 (log2 0).  A compound node
 * whose estimate vanishes scores 1, as a scale of 0 would void every relative
 * test; magnitude_scale, the entry point, is therefore always finite. */
static double magnitude_scale_l2(const Expr* e) {
    if (!e) return 0.0;

    if (e->type == EXPR_INTEGER || e->type == EXPR_REAL ||
        e->type == EXPR_BIGINT
#ifdef USE_MPFR
        || e->type == EXPR_MPFR
#endif
        ) {
        double m = 0.0;
        if (expr_log2_abs(e, &m) && m != INFINITY) return m;
        return 0.0;
    }

    if (e->type == EXPR_SYMBOL) {
        if (is_known_constant(e->data.symbol.name)) {
            Expr* n = numericalize(e, numeric_machine_spec());
            double m = 0.0;
            bool ok = n && expr_log2_abs(n, &m) && isfinite(m);
            if (n) expr_free(n);
            if (ok) return m;
        }
        return 0.0;
    }

    if (e->type == EXPR_FUNCTION) {
        Expr* re = NULL; Expr* im = NULL;
        if (is_complex((Expr*)e, &re, &im))
            return zt_l2_hypot(magnitude_scale_l2(re), magnitude_scale_l2(im));
        if (is_rational_like(e)) {
            double m = 0.0;
            if (expr_log2_abs(e, &m) && m != INFINITY) return m;
            return 0.0;
        }

        const Expr* head = e->data.function.head;
        const char* head_name = (head && head->type == EXPR_SYMBOL)
                                ? head->data.symbol.name : NULL;
        size_t argc = e->data.function.arg_count;

        if (head_name == SYM_Times) {
            double prod = 0.0;
            for (size_t i = 0; i < argc; ++i) prod += magnitude_scale_l2(e->data.function.args[i]);
            return isfinite(prod) ? prod : 0.0;
        }
        if (head_name == SYM_Power && argc == 2) {
            double base = magnitude_scale_l2(e->data.function.args[0]);
            if (base == -INFINITY) base = 0.0;
            /* Use the SIGNED exponent value, not its magnitude: Power[x, -1] has
             * magnitude 1/x, not x.  Scoring a reciprocal/denominator as x^|−1|
             * grossly inflates the operand scale of any expression with a
             * denominator, which then drowns a genuine non-zero below the
             * cancellation noise floor (a Schwartz-Zippel false zero).  A
             * symbolic exponent is scored by its own magnitude. */
            double expv;
            if (!expr_signed_double(e->data.function.args[1], &expv))
                expv = exp2(magnitude_scale_l2(e->data.function.args[1]));
            double v = base * expv;
            if (!isfinite(v)) return base; /* fall back */
            return v;
        }
        if (head_name == SYM_Rational && argc == 2) {
            double n = magnitude_scale_l2(e->data.function.args[0]);
            double d = magnitude_scale_l2(e->data.function.args[1]);
            if (d == -INFINITY) return n == -INFINITY ? 0.0 : n;
            double v = n - d;
            return isfinite(v) ? v : 0.0;
        }
        if (head_name == SYM_Sqrt && argc == 1) {
            double v = magnitude_scale_l2(e->data.function.args[0]);
            return v == -INFINITY ? 0.0 : 0.5 * v;
        }
        /* Exp[a], a real number: |E^a| = 2^(a log2 E), as Power[E, a] above
         * (the generic rule would score Exp[-10^4] as 10^4, not e^-10^4). */
        if (head_name == SYM_Exp && argc == 1) {
            double a = 0.0;
            if (expr_signed_double(e->data.function.args[0], &a) && isfinite(a))
                return a * 1.4426950408889634;   /* log2 E */
        }

        /* Log[a]: |Log[a]| <= |ln|a|| + Pi, so the result's magnitude is the
         * LOGARITHM of the argument's, not the argument's own.  The generic rule
         * below scored Log[43774] (|a| ~ 2^15.4, value ~ 2^3.4) twelve bits under
         * its own "scale"; a constant that then never shrinks up the ladder was
         * read as a cancellation zero, so PossibleZeroQ[Log[n]] was True for
         * every integer n >= 43774 (and Log[10^6], Log[2^201]) -- and solvepoly,
         * trimming hidden-zero leading coefficients, turned x Log[10^6] == 1
         * into "no solution". */
        if (head_name == SYM_Log && argc == 1) {
            double s = magnitude_scale_l2(e->data.function.args[0]);
            if (!isfinite(s)) s = 0.0;
            return log2(fabs(s) * 0.6931471805599453 + 3.141592653589793);
        }

        /* Plus: the L1 norm of the terms.  Generic function (Sin, Cos, Log,
         * Exp, user-defined, …): treat the result magnitude as approximately
         * the sum of operand magnitudes.  Adequate for the threshold
         * heuristic. */
        double sum = -INFINITY;
        for (size_t i = 0; i < argc; ++i)
            sum = zt_l2_add(sum, magnitude_scale_l2(e->data.function.args[i]));
        return isfinite(sum) ? sum : 0.0;
    }

    return 0.0;
}

static double magnitude_scale(const Expr* e) {
    double m = magnitude_scale_l2(e);
    return isfinite(m) ? m : 0.0;
}

/* "Definitely non-zero" threshold, as log2. At precision p, anything that
 * exceeds scale * 2^(-p + ZT_NONZERO_HEADROOM) is well above the rounding-noise
 * floor and is a confident False verdict. Tuned to forgive ~30 bits of
 * cancellation so transcendental identities that cancel down to machine
 * epsilon still survive the first rung. */
#define ZT_NONZERO_HEADROOM 30
static double nonzero_threshold(double scale, long p_bits) {
    long shift = p_bits - ZT_NONZERO_HEADROOM;
    if (shift <= 0) return INFINITY;          /* never reject at trivial precision */
    return scale - (double)shift;
}

/* The deep-zero early-exit floor at a rung of `bits` (see ZT_DEEP_ZERO_BITS). */
static double zt_deep_zero_floor(double scale, long bits) {
    long n = bits - ZT_NONZERO_HEADROOM;
    if (n < ZT_DEEP_ZERO_BITS) n = ZT_DEEP_ZERO_BITS;
    return scale - (double)n;
}

/* Rung-0 (machine) obvious-non-zero gate. A residual exceeding scale * 2^-N is
 * too large to be rounding noise (machine eps ~ 2^-52) or plausible deeper
 * cancellation, so it settles FALSE without climbing the ladder (the fast path
 * for typical non-zeros). N is set well below 52 so that a true zero whose
 * cancellation runs PAST machine precision — residual up to ~2^-12 of scale,
 * i.e. ~2^40x amplification — is sent to the precision ladder for verification
 * rather than being misreported as non-zero here. This is the surgical fix for
 * the catastrophic-cancellation false negatives (e.g. Gamma identities). */
#define ZT_OBVIOUS_NONZERO_BITS 12

/* Operand scale above which a machine-precision "obvious non-zero" is NO LONGER
 * trusted directly.  When the operands are
 * astronomically large, a (1 - near-1) subtraction inside Tanh/Cosh/... loses
 * far more than the 52-bit mantissa, so the rung-0 residual of a genuine
 * cancellation ZERO can be a large fraction of scale (ratio well above the 2^-12
 * gate above) — indistinguishable at machine precision from a true non-zero.  A
 * residual at or above this scale that trips the obvious gate is therefore sent
 * to the full MPFR ladder (decide_numeric_huge_scale) rather than fast-rejected.
 * Set well below the real cancellation cases (Weierstrass antiderivative terms
 * are 2^50-2^73; the #5 reproducers 2^375+) so they are caught with margin,
 * while ordinary-scale computations (< 2^40 ~ 1e12) keep the byte-for-byte
 * unchanged machine fast path. */
#define ZT_HUGE_SCALE_BITS 40
/* At a huge scale, a machine residual within this many bits of the scale is
 * rounding noise (53 mantissa bits + margin): the full ladder decides it. */
#define ZT_HUGE_NOISE_BITS 64

/* Numericalize at the given precision, returning a freshly allocated
 * Expr*. spec.bits == 53 means machine; anything else uses MPFR (if
 * available). Returns NULL on failure or when MPFR is not compiled in
 * and an MPFR rung is requested. */
static Expr* numericalize_at(const Expr* e, long bits) {
    if (bits <= 53) {
        /* the machine rung screens: a doubtful point climbs the MPFR rungs,
         * so it runs in doubles, without N's working-precision raise, and
         * with the subtree memo -- a sample-point residual repeats its
         * subtrees, which at a complex point are often arb calls */
        return numericalize_machine_unplanned_memo(e);
    }
#ifdef USE_MPFR
    NumericSpec s; s.mode = NUMERIC_MODE_MPFR; s.bits = bits;
    return numericalize(e, s);
#else
    (void)e; (void)bits;
    return NULL;
#endif
}

/* True iff `e` is a definite infinity — the symbols Infinity / ComplexInfinity
 * or a DirectedInfinity[...]. A point that numericalizes to one of these is
 * definitively NON-zero (a pole, e.g. Gamma at a non-positive integer), so the
 * sampler must settle it FALSE rather than leaving it UNKNOWN (which would
 * collapse to True). A *cancellation* of infinities such as Gamma[x] - Gamma[x]
 * numericalizes to Indeterminate, not Infinity, so it is correctly NOT caught
 * here and stays UNKNOWN -> True. */
static bool is_pure_numeric(const Expr* e);
static bool expr_is_infinity(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL)
        return e->data.symbol.name == SYM_Infinity ||
               e->data.symbol.name == SYM_ComplexInfinity;
    if (e->type != EXPR_FUNCTION || !e->data.function.head ||
        e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h == SYM_DirectedInfinity) return true;
    /* -Infinity is Times[-1, Infinity], and an infinity may keep a finite
     * numeric term or factor beside it (Infinity + 2. I).  Missed here, it read
     * as a symbolic residue and aborted the whole test to UNKNOWN, which
     * PossibleZeroQ reports as True: ArcTanh[Tanh[x]] - x, whose sample
     * x = -28.8 is ArcTanh[-1.] = -Infinity in doubles, before any point with
     * |Im x| > Pi/2 was drawn.  Exactly one infinite part: two may cancel. */
    if (h != SYM_Times && h != SYM_Plus) return false;
    size_t inf = 0;
    for (size_t i = 0; i < e->data.function.arg_count; ++i) {
        if (expr_is_infinity(e->data.function.args[i])) inf++;
        else if (!is_pure_numeric(e->data.function.args[i])) return false;
    }
    return inf == 1;
}

/* True iff `e` has finished numericalizing to a definite numeric value
 * (Integer, Real, BigInt, MPFR, Complex of same). False if any symbolic
 * residue remains. */
static bool is_pure_numeric(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER || e->type == EXPR_REAL ||
        e->type == EXPR_BIGINT
#ifdef USE_MPFR
        || e->type == EXPR_MPFR
#endif
        ) return true;
    Expr* re = NULL; Expr* im = NULL;
    if (is_complex((Expr*)e, &re, &im)) {
        return is_pure_numeric(re) && is_pure_numeric(im);
    }
    int64_t rn = 0, rd = 1;
    if (is_rational((Expr*)e, &rn, &rd)) return true;
    /* Rational[any-numeric, any-numeric] — handles the inexact-numeric
     * shape numericalize emits for bigint-denominator rationals. */
    if (e->type == EXPR_FUNCTION && e->data.function.arg_count == 2 &&
        e->data.function.head && e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Rational) {
        return is_pure_numeric(e->data.function.args[0]) &&
               is_pure_numeric(e->data.function.args[1]);
    }
    return false;
}

/* True iff `z` is a residue the evaluator declined to reduce to a number purely
 * for MAGNITUDE / range reasons — not because any free symbol or unknown head
 * survived. That is: every node is a pure-numeric leaf, or a function whose head
 * is a NUMERIC FUNCTION (ATTR_NUMERICFUNCTION) applied to such residues. The
 * live case is N[PolyLog[2, z]] for z beyond its numeric window (|z| >~ 300):
 * the dilogarithm engine DECLINES and hands back the unevaluated head
 * PolyLog[2.0, z] (Gamma, the original
 * example, no longer declines: it returns a finite extended-range value whose
 * magnitude overflows a double and is already re-drawn by the IEEE-overflow
 * path). Such a residue is a numeric coordinate the evaluator CAN compute at a
 * smaller argument, so the Stage-3 sampler should re-draw it from a smaller
 * magnitude shell (exactly like an IEEE overflow) rather than aborting the whole
 * test to UNKNOWN -> True on the first such point. An UNDEFINED / purely symbolic
 * head (e.g. UndefinedZQHead[x]) carries NO ATTR_NUMERICFUNCTION, so it is NOT a
 * magnitude decline: it stays a genuine residue and the test still aborts to
 * UNKNOWN (preserving the trip-wire that a truly undecidable input is assumed
 * zero). */
static bool residue_numeric_decline_arg(const Expr* a);

static bool residue_is_numeric_decline(const Expr* z) {
    if (!z) return false;
    if (is_pure_numeric(z)) return true;
    if (z->type == EXPR_FUNCTION) {
        const Expr* h = z->data.function.head;
        if (!h || h->type != EXPR_SYMBOL) return false;
        /* Overflow[] / Underflow[]: arithmetic left the MPFR exponent range --
         * the same out-of-range class as an IEEE overflow, re-drawn from a
         * smaller shell.  Aborting on it made PossibleZeroQ report True for the
         * wrong antiderivative of Sinh[x]/Sqrt[Sinh[x]^2 - 49/16] (its first
         * sample, x = 48.3, overflowed through Sinh[x]^4). */
        if ((h->data.symbol.name == SYM_Overflow || h->data.symbol.name == SYM_Underflow)
            && z->data.function.arg_count == 0)
            return true;
        if (!(get_attributes(h->data.symbol.name) & ATTR_NUMERICFUNCTION))
            return false;
        for (size_t i = 0; i < z->data.function.arg_count; ++i)
            if (!residue_numeric_decline_arg(z->data.function.args[i]))
                return false;
        return true;
    }
    return false;
}

/* An ARGUMENT of a numeric function in a declined residue.  Besides a
 * declined residue itself, that may be a parameter list: HypergeometricPFQ's
 * {a1, ..., ap} and {b1, ..., bq}, MeijerG's nested {{a..}, {a..}}.  A List is
 * structure, not a quantity (it carries no NumericFunction attribute and never
 * will), so it is accepted when each element is again such an argument.
 * Without this every pFq / MeijerG decline at a large sample read as a
 * symbolic residue and aborted the test: HypergeometricPFQ[{0.5, 0.5}, {1.5,
 * 1.5}, -4032.9] (x = -63.5 in the antiderivative of Erf[x]/x) is a magnitude
 * decline exactly like PolyLog[2.0, -500.], and is re-drawn from a smaller
 * shell.  A List is accepted only here, under a numeric head: a bare List
 * residue is not a number. */
static bool residue_numeric_decline_arg(const Expr* a) {
    if (a && a->type == EXPR_FUNCTION && a->data.function.head &&
        a->data.function.head->type == EXPR_SYMBOL &&
        a->data.function.head->data.symbol.name == SYM_List) {
        for (size_t i = 0; i < a->data.function.arg_count; ++i)
            if (!residue_numeric_decline_arg(a->data.function.args[i]))
                return false;
        return true;
    }
    return residue_is_numeric_decline(a);
}

/* Build a NumericSpec for the given precision in bits. */
static NumericSpec spec_at_bits(long bits) {
    if (bits <= 53) return numeric_machine_spec();
#ifdef USE_MPFR
    NumericSpec s; s.mode = NUMERIC_MODE_MPFR; s.bits = bits;
    return s;
#else
    return numeric_machine_spec();
#endif
}

/* log2 of the L1 norm of the numeric values in `vals[0..n)`, -INFINITY when
 * none is finite. */
static double zt_l1_scale(Expr* const* vals, size_t n) {
    double sum = -INFINITY;
    for (size_t i = 0; i < n; ++i) {
        double m = 0.0;
        if (vals[i] && expr_log2_abs(vals[i], &m) && isfinite(m)) sum = zt_l2_add(sum, m);
    }
    return sum;
}

/* The machine-rung value of a top-level Plus e together with its operand
 * scale (magnitude_scale_at's L1 norm of the numericalized terms), from ONE
 * numericalization of the terms: they are read in a single memo pass as a
 * List, the scale is their L1 norm, and the value is their Plus, evaluated.
 * That is the value numericalize gives e itself (a Plus numericalizes its
 * terms and adds them; the machine rung has no working-precision plan to
 * round differently), at half the cost -- reading the scale term by term in
 * passes of its own evaluated the whole residual a second time, without a
 * memo shared across terms.  NULL when e is not a Plus or the terms did not
 * come back as a List of the same length. */
static Expr* zt_machine_plus_value(const Expr* e, double* out_scale) {
    if (!e || e->type != EXPR_FUNCTION || !e->data.function.head ||
        e->data.function.head->type != EXPR_SYMBOL ||
        e->data.function.head->data.symbol.name != SYM_Plus || e->data.function.arg_count < 2)
        return NULL;
    size_t n = e->data.function.arg_count;
    Expr** terms = malloc(sizeof(Expr*) * n);
    if (!terms) return NULL;
    for (size_t i = 0; i < n; ++i) terms[i] = expr_copy(e->data.function.args[i]);
    Expr* list = expr_new_function(expr_new_symbol(SYM_List), terms, n);
    free(terms);
    Expr* vals = numericalize_machine_unplanned_memo(list);
    expr_free(list);
    if (!vals || vals->type != EXPR_FUNCTION || vals->data.function.arg_count != n ||
        !vals->data.function.head || vals->data.function.head->type != EXPR_SYMBOL ||
        vals->data.function.head->data.symbol.name != SYM_List) {
        if (vals) expr_free(vals);
        return NULL;
    }
    double sum = zt_l1_scale(vals->data.function.args, n);
    *out_scale = isfinite(sum) ? sum : magnitude_scale(e);
    /* the List's terms become the Plus's: numbers, so N only adds them */
    Expr** nums = malloc(sizeof(Expr*) * n);
    if (!nums) { expr_free(vals); return NULL; }
    for (size_t i = 0; i < n; ++i) nums[i] = expr_copy(vals->data.function.args[i]);
    expr_free(vals);
    Expr* plus = expr_new_function(expr_new_symbol(SYM_Plus), nums, n);
    free(nums);
    Expr* z = numericalize_machine_unplanned(plus);
    expr_free(plus);
    return z;
}

/* Refined operand-magnitude scale at a given precision. For Plus at the
 * top of `e`, the scale is the L1 norm of the numericalized arguments —
 * this correctly captures cancellation depth even when the inner
 * subexpressions (e.g. Sin[Complex[20, -17i]] with sinh blowup) carry
 * intermediate values orders of magnitude larger than any naive
 * tree-walk estimate would suggest.
 *
 * For non-Plus expressions we fall back to the static, head-aware
 * estimate which is generally tight enough (e.g. Sin[Pi] has scale Pi,
 * |result| 1.2e-16, threshold ~4e-7 → ambiguous → climb). */
static double magnitude_scale_at(const Expr* e, NumericSpec spec) {
    if (!e) return 0.0;
    if (e->type == EXPR_FUNCTION && e->data.function.head &&
        e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Plus) {
        double sum = -INFINITY;
        for (size_t i = 0; i < e->data.function.arg_count; ++i) {
            Expr* n = spec.mode == NUMERIC_MODE_MACHINE
                    ? numericalize_machine_unplanned_memo(e->data.function.args[i])
                    : numericalize(e->data.function.args[i], spec);
            if (n) {
                double m = 0.0;
                if (expr_log2_abs(n, &m) && isfinite(m)) sum = zt_l2_add(sum, m);
                expr_free(n);
            }
        }
        if (isfinite(sum)) return sum;
        /* Fall through to the static estimate. */
    }
    return magnitude_scale(e);
}

/* True iff a value read at an MPFR rung of `bits` did NOT honour that
 * precision: it carries a machine real anywhere (Complex parts included), or an
 * MPFR leaf whose precision falls well short of the rung -- a head that
 * evaluated at a lower precision than asked and wrapped the result.  Such a
 * value is no more accurate than the lower precision it really carries, so a
 * residual that holds steady across rungs proves nothing about it.  (A
 * machine real at an MPFR rung contaminates every sum or product it enters.) */
#define ZT_PREC_SHORTFALL_BITS 64
static bool zt_precision_not_honoured(const Expr* z, long bits) {
    if (!z) return false;
    if (z->type == EXPR_REAL) return true;
#ifdef USE_MPFR
    if (z->type == EXPR_MPFR)
        return numeric_width_precision_bits((long)mpfr_get_prec(z->data.mpfr))
               < bits - ZT_PREC_SHORTFALL_BITS;
#endif
    if (z->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < z->data.function.arg_count; ++i)
        if (zt_precision_not_honoured(z->data.function.args[i], bits)) return true;
    return false;
}

/* Test the expression at a single precision rung. Returns FALSE if the
 * residual decisively exceeds the noise floor; TRUE if the residual is
 * indistinguishable from zero (very small relative to scale); UNKNOWN
 * if the numericalize couldn't reduce. *out_mag receives log2 of the
 * residual magnitude when non-UNKNOWN (-Inf for an exact zero, +Inf for a
 * pole), otherwise -Inf. *out_scale (when non-NULL) receives the log2
 * operand-magnitude scale used for the threshold.  *out_pinned (when
 * non-NULL) is set when an MPFR rung's value came back as a machine real:
 * some head evaluated at machine precision whatever was asked, so this rung
 * is no more accurate than the machine one.
 *
 * `in_scale`: when not NaN, the caller supplies a precomputed operand scale and
 * we SKIP the (expensive) per-argument numericalization in magnitude_scale_at.
 * The operand magnitude is essentially precision-independent (it is a sum/
 * product of operand values, not a cancelling residual), so a scale computed
 * once at machine precision is reused for every higher rung — this removes a
 * redundant full second numericalization pass at each MPFR rung, the dominant
 * cost on large (tens-of-thousands-of-leaves) antiderivative round-trips.
 * Pass NaN to compute the scale at this rung's precision. */
/* Does e carry a machine real (a sample coordinate)? */
static bool zt_point_has_real(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_REAL) return true;
    if (e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < e->data.function.arg_count; ++i)
        if (zt_point_has_real(e->data.function.args[i])) return true;
    return false;
}

/* Does e hold an inexact number (machine real, MPFR) anywhere? */
static bool zt_has_inexact_leaf(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_REAL) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    if (e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < e->data.function.arg_count; ++i)
        if (zt_has_inexact_leaf(e->data.function.args[i])) return true;
    return false;
}

static ZeroTestResult evaluate_rung_core(const Expr* e, long bits,
                                         double* out_mag, double* out_scale,
                                         double in_scale, bool* out_overflow,
                                         bool* out_pinned, Expr** out_value) {
    *out_mag = -INFINITY;
    if (out_value) *out_value = NULL;
    if (out_scale) *out_scale = 0.0;
    if (out_overflow) *out_overflow = false;
    if (out_pinned) *out_pinned = false;
    const uint64_t ext0 = numeric_extended_count();
    /* the machine rung reads the value and the operand scale in one pass */
    double fused_scale = NAN;
    Expr* z = (bits <= 53 && isnan(in_scale)) ? zt_machine_plus_value(e, &fused_scale) : NULL;
    if (!z) { fused_scale = NAN; z = numericalize_at(e, bits); }
    if (!z) return ZERO_TEST_UNKNOWN;
    if (bits <= 53 && numeric_extended_count() != ext0) {
        /* The machine rung made an extended-range COMPLEX value: kept at
         * machine precision with MPFR's exponent (the boundary policy, S3;
         * E^(2 x^2) at a complex x of modulus ~ 15). That keeps 16 digits of
         * a 10^347, which a cancellation against its neighbours turns into
         * noise the size of the answer -- and read as decisive, that noise
         * rejected the correct antiderivative of an asinh-type integrand
         * (shootout asinh-1-2, v0.6598).
         * Before v0.6598 such a complex result overflowed to Overflow[] and the
         * point was re-drawn (residue_is_numeric_decline); a sample point is
         * re-drawn again. An exact input (no machine coordinate) has no point
         * to re-draw and takes the ordinary path below, as a real
         * extended-range value always has (x Pi/3^700, 10^500 (Pi + 10^-30) -
         * 10^500 Pi, Exp[-10^4] - Exp[-10^4 - 10^-20] are decided there). */
        if (zt_point_has_real(e)) {
            expr_free(z);
            if (out_overflow) *out_overflow = true;
            return ZERO_TEST_UNKNOWN;
        }
    }
    if (expr_is_infinity(z)) {
        /* A pole: definitively non-zero. Report an infinite residual so every
         * caller's "obvious non-zero" gate settles it FALSE.  (A symbolic
         * Infinity/ComplexInfinity is left decisive on purpose — it is NOT the
         * IEEE-overflow class handled below.)
         * EXCEPT a machine-precision one: a denominator that cancels to exactly
         * 0.0 in doubles (a degree-30 polynomial in a Trager Log argument at
         * x = -60.7) also numericalizes to ComplexInfinity, and read as a pole it
         * made PossibleZeroQ reject a correct antiderivative.  A genuine pole is
         * still a pole at every precision; a cancellation artifact turns finite
         * once the precision outruns the cancellation (x = -31.35 needs the
         * 1000-bit rung), so each rung but the last defers to the next. */
        expr_free(z);
        for (int i = 0; i + 1 < PRECISION_LADDER_LEN; ++i)
            if (PRECISION_LADDER[i] >= bits || (i == 0 && bits <= 53))
                return evaluate_rung_core(e, PRECISION_LADDER[i + 1], out_mag, out_scale,
                                          in_scale, out_overflow, out_pinned, out_value);
        *out_mag = INFINITY;
        if (out_scale) *out_scale = 0.0;
        return ZERO_TEST_FALSE;
    }
    if (z->type == EXPR_SYMBOL && z->data.symbol.name == SYM_Indeterminate) {
        /* Indeterminate from numbers: 0 ComplexInfinity / 0/0 formed by
         * ROUNDING -- Coth[63.9] is exactly 1.0 in doubles, so
         * (-1 + Coth[x])^(3/2) in a denominator is 1/0 and the point reads
         * Indeterminate.  Like a machine ComplexInfinity above it may resolve at
         * a higher rung; if it never does, the POINT carries no information and
         * is flagged for re-draw from a smaller shell.  It used to abort the
         * whole test to UNKNOWN, which PossibleZeroQ reports as True: the
         * wrong-signed antiderivative of Cosh[x] Coth[x]^2 passed the
         * derivative-divides verifier on its first sample.  SOUND: an
         * expression Indeterminate at every point has no informative sample
         * and still ends UNKNOWN (screen_informative == 0). */
        expr_free(z);
        for (int i = 0; i + 1 < PRECISION_LADDER_LEN; ++i)
            if (PRECISION_LADDER[i] >= bits || (i == 0 && bits <= 53))
                return evaluate_rung_core(e, PRECISION_LADDER[i + 1], out_mag, out_scale,
                                          in_scale, out_overflow, out_pinned, out_value);
        if (out_overflow) *out_overflow = true;
        return ZERO_TEST_UNKNOWN;
    }
    if (!is_pure_numeric(z)) {
        /* A residue the evaluator declined to reduce. If it is a numeric
         * function evaluated on numeric arguments that merely ran out of its
         * numeric window (N[PolyLog[2, z]] -> PolyLog[2.0, z] for large |z|), it
         * is re-drawable just like an IEEE overflow: flag it so the Stage-3 shell
         * ladder shrinks the sample to a resolvable point.
         * A genuinely symbolic residue (an
         * undefined head) is NOT flagged and aborts the test to UNKNOWN as
         * before. */
        bool redraw = residue_is_numeric_decline(z);
        expr_free(z);
        if (redraw && out_overflow) *out_overflow = true;
        return ZERO_TEST_UNKNOWN;
    }
    double mag = 0.0;
    bool ok = expr_log2_abs(z, &mag);
    if (out_pinned && bits > 53) *out_pinned = zt_precision_not_honoured(z, bits);
    if (out_value && ok && isfinite(mag)) *out_value = z;
    else expr_free(z);
    if (ok && mag == INFINITY) {
        /* Numeric but OUT OF RANGE: a symbol-dependent exponent drove E/Gamma/…
         * past the IEEE/MPFR range (+/-Inf), or two independently-overflowing
         * subterms produced a NaN. This POINT carries no information: it is a
         * numeric coordinate the double/MPFR range cannot represent, not a
         * symbolic residue (an unimplemented head is caught by is_pure_numeric
         * above) and not a genuine pole (expr_is_infinity above). Flag it so the
         * Stage-3 sampler re-draws from a smaller magnitude shell (or skips it)
         * rather than aborting the whole test to UNKNOWN — which would collapse
         * to a WRONG True for a nowhere-zero function such as E^(-10 t)+E^(-100 t).
         * SOUND: an overflow is never a zero, and a tiny*huge cancellation lands
         * here as NaN (or, when it cancels symbolically, as Indeterminate on the
         * !is_pure_numeric path) — never a decisive FALSE — so re-drawing can
         * neither invent a zero nor drop a genuine one. */
        if (out_overflow) *out_overflow = true;
        return ZERO_TEST_UNKNOWN;
    }
    if (!ok) return ZERO_TEST_UNKNOWN;
    *out_mag = mag;

    double scale = !isnan(in_scale) ? in_scale
                 : !isnan(fused_scale) ? fused_scale
                                       : magnitude_scale_at(e, spec_at_bits(bits));
    if (out_scale) *out_scale = scale;
    double tol = nonzero_threshold(scale, bits);
    if (mag > tol) return ZERO_TEST_FALSE;
    return ZERO_TEST_TRUE;
}

/* Public rung evaluator: brackets the per-sample numeric evaluation in the
 * arithmetic-warning mute.  Every sample PossibleZeroQ draws flows through here,
 * and a sample landing on a pole of the probed expression forms 1/0 -- a
 * Power::infy that is pure sampling noise: the pole is classified decisively
 * FALSE from the Infinity value in the core above, never from the message.
 * Muting leaves the verdict bit-identical while stopping the leak from reaching
 * the user or (worse) being noted by an enclosing Check[], which would otherwise
 * read a successful probe as a failure.  Single-exit wrapper so the push/pop pair
 * holds across the core's several early returns. */
static ZeroTestResult evaluate_rung(const Expr* e, long bits,
                                    double* out_mag, double* out_scale,
                                    double in_scale, bool* out_overflow,
                                    bool* out_pinned) {
    arith_warnings_mute_push();
    ZeroTestResult r = evaluate_rung_core(e, bits, out_mag, out_scale,
                                          in_scale, out_overflow, out_pinned, NULL);
    arith_warnings_mute_pop();
    return r;
}

/* evaluate_rung that also hands back the rung's numeric value (*out_value,
 * owned by the caller; NULL when the rung produced no finite number). */
static ZeroTestResult evaluate_rung_value(const Expr* e, long bits, double* out_mag,
                                          double in_scale, Expr** out_value) {
    arith_warnings_mute_push();
    ZeroTestResult r = evaluate_rung_core(e, bits, out_mag, NULL, in_scale, NULL, NULL,
                                          out_value);
    arith_warnings_mute_pop();
    return r;
}

/* Huge-scale deep-cancellation decision.
 * Reached only when the operand scale is huge (>= 2^ZT_HUGE_SCALE_BITS) AND the
 * rung-0 residual tripped the obvious-non-zero gate — a situation machine
 * precision CANNOT adjudicate, because a genuine cancellation zero and a genuine
 * small non-zero leave the SAME large residual until the artifact clears many
 * rungs up (empirically: Cosh[14]^30 - (1-Tanh[14]^2)^-15 and that + 1 are
 * bit-identical through 500 bits; they diverge only at the 1000-bit rung).  So
 * we do NOT early-exit on the first shrink (the deep-zero exit in decide_numeric
 * would misfire here): we climb the FULL ladder and let the residual's own trend
 * decide.
 *   - On the first PLATEAU (residual stops falling by >2x), the genuine value
 *     has resolved at this rung: trust the rung's floor verdict (`rr`).  A huge
 *     non-zero with no cancellation plateaus immediately at rung 1 and rejects
 *     after a single extra MPFR evaluation.
 *   - If the residual keeps shrinking to the TOP rung, trust that rung, whose
 *     floor (~scale * 2^-(1000-30)) is finally tight enough to tell a true small
 *     value (which plateaus just below it) from zero (which has fallen far past
 *     it).
 *   - If MPFR is unavailable, keep the lenient machine verdict (TRUE) — the same
 *     fallback decide_numeric uses, and never worse than HEAD's wrong FALSE. */
/* e with every finite machine real replaced by the exact dyadic rational it
 * stands for, or NULL when e holds none.  A sample point drawn as a machine
 * real pins every MPFR rung to machine precision -- a machine number stays
 * one under N -- so climbing the ladder on it could not tell a cancellation
 * artifact from a value: the residual plateaus at its rung-0 noise and reads
 * as non-zero. */
static Expr* zt_exactify_reals(const Expr* e) {
    if (!e) return NULL;
    if (e->type == EXPR_REAL) {
        if (!isfinite(e->data.real)) return NULL;
        mpq_t q;
        mpq_init(q);
        mpq_set_d(q, e->data.real);
        Expr* r = make_rational_mpz(mpq_numref(q), mpq_denref(q));
        mpq_clear(q);
        return r;
    }
    if (e->type != EXPR_FUNCTION) return NULL;
    size_t n = e->data.function.arg_count;
    Expr* h = zt_exactify_reals(e->data.function.head);
    Expr** args = NULL;
    for (size_t i = 0; i < n; i++) {
        Expr* a = zt_exactify_reals(e->data.function.args[i]);
        if (!a) continue;
        if (!args) {
            args = malloc(sizeof(Expr*) * n);
            for (size_t j = 0; j < n; j++) args[j] = NULL;
        }
        args[i] = a;
    }
    if (!h && !args) return NULL;
    Expr** out = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++)
        out[i] = (args && args[i]) ? args[i] : expr_copy((Expr*)e->data.function.args[i]);
    Expr* r = expr_new_function(h ? h : expr_copy(e->data.function.head), out, n);
    free(out);
    free(args);
    return r;
}

static ZeroTestResult decide_numeric_huge_scale(const Expr* e, double mag0,
                                                double scale, bool constant) {
    /* Climb on the exact point: the MPFR rungs then carry real precision. */
    Expr* exact = zt_exactify_reals(e);
    if (exact) e = exact;
    double prev = mag0;
    ZeroTestResult rr = ZERO_TEST_TRUE;
    /* On an exact point every rung carries real precision, so climb them all:
     * a cancellation deeper than the low rungs (1 - Tanh[x/2]^2 cubed at |x| ~
     * 60 needs ~400 bits) leaves the first rungs at the same uncancelled value,
     * which is NOT a plateau of the true value.  Decide on the top two rungs: a
     * zero still falls at least half as fast as the bits added, a genuine value
     * holds. */
    if (exact) {
        double ms[PRECISION_LADDER_LEN];
        ZeroTestResult top = ZERO_TEST_TRUE;
        int got = 0;
        ms[0] = mag0;
        for (int i = 1; i < PRECISION_LADDER_LEN; ++i) {
            double m = 0.0;
            top = evaluate_rung(e, PRECISION_LADDER[i], &m, NULL,
                                isfinite(scale) ? scale : NAN, NULL, NULL);
            if (top == ZERO_TEST_UNKNOWN) { top = ZERO_TEST_TRUE; break; }  /* MPFR gone: lenient */
            ms[i] = m; got = i;
        }
        if (got >= 2) {
            long gained = PRECISION_LADDER[got] - PRECISION_LADDER[got - 1];
            if (ms[got] <= ms[got - 1] - (double)(gained / 2)) top = ZERO_TEST_TRUE;
        }
        /* The residual did not move at all over the whole ladder: the
         * cancellation has not STARTED by the top rung (it is deeper than 1000
         * bits), or the value is genuine.  Keep doubling the precision and
         * decide on the same evidence -- a zero falls by at least half the bits
         * added, a genuine value holds.  Sound in both directions: more
         * precision never invents a zero, and a value that holds stays FALSE.
         * Measured on 257 cM-3-152 (an Euler-substitution antiderivative with
         * E^(x^2) ~ 2^90 under nested (2 Sqrt[q] - 2 u - 1)^k denominators, at
         * x = -7.91): 2^273.9 at 200/500/1000 bits, 2^-330.8 at 2000, 2^-2329
         * at 4000 -- a zero the ladder read FALSE (G-pzq-1).  Reached only on
         * an exact point at a huge scale whose residual is flat, so the extra
         * rungs cost nothing elsewhere. */
        if (top == ZERO_TEST_FALSE && got == PRECISION_LADDER_LEN - 1 &&
            fabs(ms[got] - ms[1]) < 2.0) {
            double mprev = ms[got];
            long bprev = PRECISION_LADDER[got];
            for (long b = 2 * bprev; b <= ZT_HUGE_EXTEND_MAX_BITS; b *= 2) {
                double m = 0.0;
                ZeroTestResult t2 = evaluate_rung(e, b, &m, NULL,
                                                  isfinite(scale) ? scale : NAN, NULL, NULL);
                if (t2 == ZERO_TEST_UNKNOWN) break;
                if (t2 == ZERO_TEST_TRUE || m <= mprev - (double)((b - bprev) / 2)) {
                    top = ZERO_TEST_TRUE;
                    break;
                }
                /* moved but not by enough: a genuine value resolving, stop */
                if (fabs(m - mprev) >= 2.0) break;
                mprev = m; bprev = b;
            }
        }
        expr_free(exact);
        return top;
    }
    bool plateaued = false;
    double mlast[2] = { NAN, NAN };   /* the residuals of the last two rungs */
    for (int i = 1; i < PRECISION_LADDER_LEN; ++i) {
        double m = 0.0;
        /* Reuse the machine-precision operand scale (precision-independent). */
        rr = evaluate_rung(e, PRECISION_LADDER[i], &m, NULL,
                           isfinite(scale) ? scale : NAN, NULL, NULL);
        if (rr == ZERO_TEST_UNKNOWN) { rr = ZERO_TEST_TRUE; plateaued = true; break; }  /* MPFR gone: lenient */
        /* Value resolved: trust the rung. But at rung 1 the baseline `prev` is
         * the MACHINE residual, an arbitrary cancellation artifact, so a
         * "plateau" against it is evidence only of a value (FALSE), never of a
         * zero: a TRUE there keeps climbing. Trusting it read
         * Cosh[14]^30 - (1 - Tanh[14]^2)^-15 + 1 (= 1) as zero once the machine
         * artifact moved from 2^567 to 2^563 -- the same expression, the same
         * MPFR rungs, a different libm path for Tanh (numeric-tower review G4).
         * Certificates come from positive evidence. */
        /* Only a plateau between two MPFR rungs is evidence.  At rung 1 the
         * baseline is the machine residual, which a deep cancellation can
         * UNDER-read (double arithmetic caps it near the scale while the
         * 200-bit rung, still inside the cancellation, reads as large or
         * larger): R(-791127/100000) for Integrate's Euler-substitution
         * answer of (1 + u)(1 + u + u^2)^(3/2)/(2 u^2), u = E^(x^2), is exactly
         * 0 and read False this way (G-pzq-1).  A genuine huge non-zero still
         * rejects, one rung later. */
        if (m >= prev - 1.0 && i > 1) { plateaued = true; break; }
        prev = m;
        mlast[0] = mlast[1]; mlast[1] = m;
    }
    /* Still falling at the top rung, by at least half the bits the last rung
     * added: a zero, whose cancellation is deeper than the top rung's floor
     * allows for (the exact-point branch above decides the same way).  Above
     * the floor is not evidence of a value while the residual still collapses
     * with precision: R(-791127/100000) fell 273.8 -> -24.5 -> -521.6 at
     * 200/500/1000 bits, a zero, and read False against the 1000-bit floor
     * (G-pzq-1).  A genuine value holds once resolved and fails this test. */
    if (!plateaued && rr == ZERO_TEST_FALSE && isfinite(mlast[0]) && isfinite(mlast[1])) {
        long gained = PRECISION_LADDER[PRECISION_LADDER_LEN - 1] - PRECISION_LADDER[PRECISION_LADDER_LEN - 2];
        if (mlast[1] <= mlast[0] - (double)(gained / 2)) rr = ZERO_TEST_TRUE;
    }
    /* A CONSTANT whose residual is still falling at the top rung has not been
     * resolved: the top rung's floor sits at scale * 2^-970, and at a scale of
     * e^10^4 that is 2^13457 -- Exp[10^4] (Sin[Pi/7]^2 + Cos[Pi/7]^2 - 1) + 1,
     * which is 1, read as 0.  A sample point is re-drawn instead; a constant
     * cannot be, so it is read once more at the precision that resolves an
     * absolute 2^-ZT_CONST_ABS_BITS against its scale, and that rung's floor
     * decides (a zero has fallen below it, a value holds above it). */
    if (constant && !plateaued && rr == ZERO_TEST_TRUE && isfinite(scale)) {
        double want = scale + (double)ZT_CONST_ABS_BITS + ZT_NONZERO_HEADROOM;
        if (want > (double)PRECISION_LADDER[PRECISION_LADDER_LEN - 1] &&
            want <= (double)ZT_CONST_MAX_BITS) {
            double m = 0.0;
            bool pinned = false;
            ZeroTestResult top = evaluate_rung(e, (long)ceil(want), &m, NULL,
                                               scale, NULL, &pinned);
            /* the same evidence as above: still falling by half the bits added
             * over the top ladder rung is a zero, not a value above the floor */
            if (top == ZERO_TEST_FALSE && isfinite(mlast[1]) &&
                m <= mlast[1] - (ceil(want) - (double)PRECISION_LADDER[PRECISION_LADDER_LEN - 1]) / 2.0)
                top = ZERO_TEST_TRUE;
            if (top != ZERO_TEST_UNKNOWN && !pinned) rr = top;
        }
    }
    return rr;   /* the plateau rung's verdict, or the top-rung floor's */
}

/* Numeric Stage 2.  Strategy:
 *   1. Machine precision. A residual that is a non-trivial fraction of the
 *      operand scale (above the ZT_OBVIOUS_NONZERO_BITS gate) cannot be
 *      rounding noise and settles FALSE immediately — the fast path for typical
 *      non-zeros (EXCEPT at huge operand scale, where machine precision is
 *      untrustworthy — see decide_numeric_huge_scale). A smaller residual is
 *      AMBIGUOUS: it may be a true zero whose
 *      cancellation runs deeper than machine precision, so we climb rather than
 *      reject it here.
 *   2. Climb the precision ladder and decide on the SHRINKAGE TREND. A true
 *      zero shrinks geometrically as bits are added; a genuine non-zero
 *      plateaus at its true value. A FALSE verdict from a high rung is only
 *      trusted once we have OBSERVED the residual shrink — proof that the
 *      requested precision is honoured downstream. Special functions that
 *      silently stay at machine precision (residual constant across rungs) must
 *      NOT be rejected by a high rung's tiny threshold; they fall back to the
 *      lenient machine verdict. This is what stops the cancellation false
 *      negatives the previous absolute-threshold loop produced. */
/* A machine-precision residual above the obvious-non-zero gate is measured
 * against the TOP-LEVEL operand scale, but cancellation can run deeper than the
 * top level: in D[F] of 1/4 Log[1 + 2x^4 + 2x^3 y + 2x^2 Sqrt[1+x^4] + 2x y^3]
 * (y = (1+x^4)^(1/4)) the Log argument cancels to ~x^0 from terms of order x^4
 * at negative x, and the machine residual of an exact zero lands far above the
 * gate -- a "decisive" FALSE that made PossibleZeroQ reject correct Trager
 * antiderivatives.  A genuine non-zero keeps its value when the precision is
 * raised; cancellation noise does not.  So the machine verdict is resolved up
 * the ladder, on the EXACT point (zt_exactify_reals): a machine-real sample
 * stays machine under N, so climbing on it made every MPFR rung a re-run of the
 * machine one, and their agreement read as a stable non-zero.  A residual that
 * collapses below the deep-zero floor (or by 2^60 from its machine value) is a
 * cancellation-hidden zero (TRUE).  Otherwise the verdict is read off the TOP
 * two rungs, as decide_numeric_huge_scale does: a zero still falls by at least
 * half the bits added, a genuine value holds.  Agreement between LOWER rungs is
 * no evidence -- at x^2 = 205, 1/2 - Tanh[x^2]/2 ~ 1e-178 rounds to 0 at both
 * 200 and 500 bits, so Sech[x^2]^2 - 4 (1/2 - Tanh/2)(1/2 + Tanh/2) sat at
 * 1e-178 on both and an identity was reported non-zero (DSolve corpus
 * 2.2.16-1585).  An unavailable MPFR path keeps the machine verdict (FALSE). */
/* log2 of the relative gap |a - b| / |a| between two readings of the same
 * point (a the higher rung, of magnitude m_a); -Infinity when they agree
 * exactly, +Infinity when the gap cannot be formed. */
static double zt_rel_gap_l2(const Expr* a, const Expr* b, double m_a) {
    Expr* diff = eval_and_free(expr_new_function(expr_new_symbol(SYM_Subtract),
                     (Expr*[]){ expr_copy((Expr*)a), expr_copy((Expr*)b) }, 2));
    double g = INFINITY;
    if (diff && is_pure_numeric(diff) && !expr_log2_abs(diff, &g)) g = INFINITY;
    if (diff) expr_free(diff);
    return g == -INFINITY ? g : g - m_a;
}

/* A FALSE is evidence of a value only once the value has RESOLVED: two rungs
 * of a genuine non-zero agree to far more than ZT_RESOLVED_GAP_BITS, while a
 * cancellation zero the precision has not yet outrun reads as noise of the
 * size of the answer, which changes from rung to rung (and can sit at the
 * same MAGNITUDE on two rungs by accident). */
#define ZT_RESOLVED_GAP_BITS 32

/* Confirm a FALSE read at rung `b_hi` (value v_hi, magnitude m_hi) against the
 * rung below it (v_lo): resolved readings keep FALSE.  Otherwise keep doubling
 * the precision, up to ZT_HUGE_EXTEND_MAX_BITS, and decide on the same evidence
 * as the ladder -- a zero falls by at least half the bits added, a genuine value
 * reads the same twice.  Still unresolved at the cap, a sample point is sent
 * back to the sampler for a smaller-shell re-draw (*out_overflow, when one is
 * left), else the FALSE stands.  Measured on the ArcTan form of the
 * antiderivative of D[x + Log[-E^x + (1 + E^(3 x))^(1/3)]] (paper example
 * E3-6), exactly 0: at x = 63.7477 it reads 1.6, 2.98, 2.975 at 200/500/1000
 * bits -- the same magnitude on the top two rungs, read as a settled value --
 * and 0 from 2000 bits (G-pzq-1).  Takes ownership of v_hi and v_lo. */
static ZeroTestResult zt_confirm_false(const Expr* e, long b_hi, Expr* v_hi, double m_hi,
                                       Expr* v_lo, double scale, bool* out_overflow) {
    ZeroTestResult verdict = ZERO_TEST_FALSE;
    if (!v_hi || !v_lo || zt_rel_gap_l2(v_hi, v_lo, m_hi) <= -(double)ZT_RESOLVED_GAP_BITS)
        goto out;
    for (long b = 2 * b_hi; ; b *= 2) {
        if (b > ZT_HUGE_EXTEND_MAX_BITS) {
            if (out_overflow && g_zt_redraw_ok) {
                *out_overflow = true;
                verdict = ZERO_TEST_UNKNOWN;
            }
            break;
        }
        double m = 0.0;
        Expr* v = NULL;
        ZeroTestResult t = evaluate_rung_value(e, b, &m, isfinite(scale) ? scale : NAN, &v);
        if (t == ZERO_TEST_UNKNOWN) { if (v) expr_free(v); break; }
        if (t == ZERO_TEST_TRUE || m <= m_hi - (double)((b - b_hi) / 2)) {
            if (v) expr_free(v);
            verdict = ZERO_TEST_TRUE;
            break;
        }
        bool resolved = v && zt_rel_gap_l2(v, v_hi, m) <= -(double)ZT_RESOLVED_GAP_BITS;
        expr_free(v_lo);
        v_lo = v_hi; v_hi = v; m_hi = m; b_hi = b;
        if (resolved || !v_hi) break;
    }
out:
    if (v_hi) expr_free(v_hi);
    if (v_lo) expr_free(v_lo);
    return verdict;
}

/* The log2 magnitudes of the smallest and largest exponential E^a in `e` (a
 * point: every exponent is a number), read from Re(a) / ln 2 without evaluating
 * E^a itself.  *lo = +INFINITY, *hi = -INFINITY when there is none (or no
 * exponent reduces to a number). */
static void zt_exp_range(const Expr* e, double* lo, double* hi) {
    if (!e || e->type != EXPR_FUNCTION) return;
    const Expr* h = e->data.function.head;
    if (h && h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Power &&
        e->data.function.arg_count == 2) {
        const Expr* b = e->data.function.args[0];
        if (b->type == EXPR_SYMBOL && b->data.symbol.name == SYM_E) {
            Expr* a = numericalize_machine_unplanned(e->data.function.args[1]);
            if (a) {
                const Expr* re = a;
                if (a->type == EXPR_FUNCTION && a->data.function.head->type == EXPR_SYMBOL &&
                    a->data.function.head->data.symbol.name == SYM_Complex &&
                    a->data.function.arg_count == 2)
                    re = a->data.function.args[0];
                double v = 0.0;
                if (expr_signed_double(re, &v) && isfinite(v)) {
                    v /= M_LN2;
                    if (v < *lo) *lo = v;
                    if (v > *hi) *hi = v;
                }
                expr_free(a);
            }
        }
    }
    /* A hyperbolic function of a carries e^(+-a), a circular one e^(+-I a): the
     * same exponentials in other dress, and they cancel as deeply -- 1 - Tanh[u]^2
     * is ~4 e^(-2|u|), a correct antiderivative's residual at u ~ -57 in
     * benchmark 259 tanh-elem-13 read as non-zero through every rung. */
    if (h && h->type == EXPR_SYMBOL && e->data.function.arg_count == 1) {
        const char* fn = h->data.symbol.name;
        int part = -1;                                /* 0: Re(a) matters, 1: Im(a) */
        if (fn == SYM_Sinh || fn == SYM_Cosh || fn == SYM_Tanh || fn == SYM_Coth ||
            fn == SYM_Sech || fn == SYM_Csch) part = 0;
        else if (fn == SYM_Sin || fn == SYM_Cos || fn == SYM_Tan || fn == SYM_Cot ||
                 fn == SYM_Sec || fn == SYM_Csc) part = 1;
        if (part >= 0) {
            Expr* a = numericalize_machine_unplanned(e->data.function.args[0]);
            if (a) {
                const Expr* c = a;
                bool cplx = a->type == EXPR_FUNCTION && a->data.function.head->type == EXPR_SYMBOL &&
                            a->data.function.head->data.symbol.name == SYM_Complex &&
                            a->data.function.arg_count == 2;
                if (cplx) c = a->data.function.args[part];
                double v = 0.0;
                if ((cplx || part == 0) && expr_signed_double(c, &v) && isfinite(v)) {
                    v = fabs(v) / M_LN2;
                    if (-v < *lo) *lo = -v;
                    if (v > *hi) *hi = v;
                }
                expr_free(a);
            }
        }
    }
    for (size_t i = 0; i < e->data.function.arg_count; ++i)
        zt_exp_range(e->data.function.args[i], lo, hi);
}

/* A sample point's FALSE is evidence only when the ladder can resolve the
 * point.  Exponentials span a dynamic range: from the largest of them (or the
 * structural scale) down to the smaller of the smallest exponential and the
 * residual itself.  A cancellation can need all of it -- Log[g] with
 * g = 4 + 4 E^(12x) + E^(24x) - 4 Sqrt[1 + E^(12x)] - ... is E^(24x) + O(E^(36x)),
 * 2^-1720 at x = -49.6 against operands of 2^2, in the antiderivative of
 * 2/(1 + E^(12x))^(1/4) (benchmark 257 cM-1-176); a derivative of 2^-622
 * built from exponentials of 2^627 needs ~1250 bits (cM-2-351).  When the range
 * exceeds what the top rung resolves, every rung reads the residual without the
 * cancelled quantity, the rungs agree on that wrong value, and their agreement
 * is exactly what the ladder takes for a genuine non-zero: PossibleZeroQ
 * rejected correct antiderivatives.
 *
 * So a FALSE at such a point is re-read at a precision covering the range and
 * at twice it.  The rung's own noise floor cannot decide (after the cancellation
 * only bits - range of the cancelled quantity are significant); the trend does:
 * a zero falls by about the bits added, a genuine value holds.  Past the
 * extension ceiling the point is unrepresentable for this test and goes back to
 * the sampler's re-draw, like an IEEE overflow. */
static ZeroTestResult zt_range_guard(const Expr* sub, ZeroTestResult r, bool* out_overflow) {
    if (r != ZERO_TEST_FALSE) return r;
    double lo = INFINITY, hi = -INFINITY;
    zt_exp_range(sub, &lo, &hi);
    if (!isfinite(lo)) return r;                     /* no exponentials: as before */
    Expr* exact = zt_exactify_reals(sub);
    const Expr* e = exact ? exact : sub;
    double s_struct = magnitude_scale(e);
    double m0 = -INFINITY;
    (void)evaluate_rung(e, PRECISION_LADDER[1], &m0, NULL, NAN, NULL, NULL);
    double top = fmax(isfinite(s_struct) ? s_struct : 0.0, hi);
    double bot = isfinite(m0) ? fmin(lo, m0) : lo;
    double range = top - bot;
    long ladder_top = PRECISION_LADDER[PRECISION_LADDER_LEN - 1];
    /* The explicit exponentials only bound the range from below: a product
     * like (E^(2x))^6 inside a Log argument can cancel to a quantity that never
     * appears as a term (FriCAS's antiderivative of 2 E^(2x) (2 + E^(4x))^(3/2)/
     * (-1 + E^(2x)) at x = 57, benchmark 257 cM-1-126: a range of 825 bits by the
     * exponentials, a cancellation the 1000-bit rung does not resolve).  So
     * every FALSE at such a point must survive a doubling of the precision,
     * starting from at least the top rung. */
    long b1 = (long)ceil(fmax((double)ladder_top, range + 64.0 + ZT_NONZERO_HEADROOM));
    ZeroTestResult rr = ZERO_TEST_UNKNOWN;
    double m1 = 0.0;
    bool p1 = false;
    ZeroTestResult r1 = evaluate_rung(e, b1, &m1, NULL, top, NULL, &p1);
    while (2 * b1 <= ZT_HUGE_EXTEND_MAX_BITS && r1 != ZERO_TEST_UNKNOWN && !p1) {
        long b2 = 2 * b1;
        double m2 = 0.0;
        bool p2 = false;
        ZeroTestResult r2 = evaluate_rung(e, b2, &m2, NULL, top, NULL, &p2);
        if (r2 == ZERO_TEST_UNKNOWN || p2) break;
        if (r2 == ZERO_TEST_TRUE || m2 <= m1 - (double)((b2 - b1) / 2)) {
            rr = ZERO_TEST_TRUE;               /* fell with the added bits: a zero */
            break;
        }
        if (fabs(m2 - m1) <= 1.0) {
            rr = ZERO_TEST_FALSE;              /* the same value at both: genuine */
            break;
        }
        b1 = b2; m1 = m2; r1 = r2;             /* still moving: not resolved yet */
    }
    ZeroTestResult out;
    if (rr != ZERO_TEST_UNKNOWN) {
        out = rr;
    } else if (out_overflow) {
        *out_overflow = true;                  /* unresolvable here: re-draw */
        out = ZERO_TEST_UNKNOWN;
    } else {
        out = r;
    }
    if (exact) expr_free(exact);
    return out;
}

static ZeroTestResult zt_resolve_machine_nonzero(const Expr* e, double mag, double scale,
                                                 bool* out_overflow) {
    Expr* exact = zt_exactify_reals(e);
    if (exact) e = exact;
    double ms[PRECISION_LADDER_LEN];      /* residual at each decided MPFR rung */
    long   bits[PRECISION_LADDER_LEN];    /* ... and that rung's precision      */
    Expr*  vals[2] = { NULL, NULL };      /* values of the last two decided rungs */
    int got = 0;
    ZeroTestResult verdict = ZERO_TEST_FALSE;
    for (int i = 1; i < PRECISION_LADDER_LEN; ++i) {
        double m = 0.0;
        Expr* v = NULL;
        ZeroTestResult rr = evaluate_rung_value(e, PRECISION_LADDER[i], &m,
                                                isfinite(scale) ? scale : NAN, &v);
        if (rr != ZERO_TEST_UNKNOWN && v) {
            if (vals[0]) expr_free(vals[0]);
            vals[0] = vals[1]; vals[1] = v;
        } else if (v) {
            expr_free(v);
        }
        /* an undecidable rung (Indeterminate from a still-cancelling 0 * Infinity,
         * or MPFR unavailable) says nothing: try the next one */
        if (rr == ZERO_TEST_UNKNOWN) continue;
        /* an MPFR-rung pole is a genuine pole (evaluate_rung_core already defers
         * a machine-precision 0.0 denominator up the ladder): non-zero */
        if (m == INFINITY) { got = -1; break; }
        /* (The fixed 96-bit depth, not the rung floor decide_numeric uses:
         * this path is entered on a machine residual ABOVE the obvious gate --
         * a deep cancellation, whose top-level numeric scale under-reads the
         * structural one, so the rung floor would miss genuine zeros in the
         * tails, e.g. at x ~ -55 in Bronstein's torsion antiderivatives.) */
        if (isfinite(scale) && m < scale - ZT_DEEP_ZERO_BITS) {
            verdict = ZERO_TEST_TRUE;
            got = -1;                     /* decided: skip the trend tests */
            break;
        }
        ms[got] = m; bits[got] = PRECISION_LADDER[i]; ++got;
    }
    if (got >= 1) {
        /* a residual that collapsed by 2^60 or more from its machine value over
         * the ladder was cancellation noise all along */
        if (ms[got - 1] < mag - 60.0) verdict = ZERO_TEST_TRUE;
        /* the top two decided rungs: a zero falls by >= half the bits added */
        else if (got >= 2) {
            long gained = bits[got - 1] - bits[got - 2];
            if (ms[got - 1] <= ms[got - 2] - (double)(gained / 2))
                verdict = ZERO_TEST_TRUE;
        }
        /* Still at or below the top rung's precision floor, measured against the
         * STRUCTURAL operand scale (magnitude_scale reaches inside every Plus,
         * where the top-level numeric scale only sees the already-cancelled
         * summands): the cancellation outruns the ladder, and the point cannot
         * tell a zero from a value.  At u ~ -355, 1/2 + Tanh[u]/2 ~ e^-710 ~
         * 1e-308 sits unchanged through 1000 bits.  Such a point is an
         * unrepresentable coordinate, exactly like an IEEE overflow: flag it for
         * the sampler's shell re-draw instead of voting FALSE.  Sound -- a
         * re-draw neither invents a zero nor drops a genuine one: a non-zero
         * function is resolvably non-zero at the smaller-shell points. */
        if (verdict == ZERO_TEST_FALSE && out_overflow) {
            double s_struct = magnitude_scale(e);
            long top = bits[got - 1];
            if (isfinite(s_struct) && top > ZT_NONZERO_HEADROOM &&
                ms[got - 1] < s_struct - (double)(top - ZT_NONZERO_HEADROOM)) {
                *out_overflow = true;
                verdict = ZERO_TEST_UNKNOWN;
            }
        }
        /* a FALSE off the top two rungs needs their values to agree */
        if (verdict == ZERO_TEST_FALSE && got >= 2) {
            verdict = zt_confirm_false(e, bits[got - 1], vals[1], ms[got - 1], vals[0],
                                       scale, out_overflow);
            vals[0] = vals[1] = NULL;
        }
    }
    if (vals[0]) expr_free(vals[0]);
    if (vals[1]) expr_free(vals[1]);
    if (exact) expr_free(exact);
    return verdict;
}

/* log2 of the smallest non-zero EXACT rational leaf of `e` (Integer, BigInt,
 * Rational of either size), +INFINITY when it has none.  For a constant this
 * bounds the precision at which every exact term is still visible: below
 * scale - leaf bits, the term 10^-400 in I (Pi + 10^-400) - I Pi rounds away
 * at every ladder rung and the residual reads an exact 0. */
static double zt_min_exact_leaf_l2(const Expr* e) {
    if (!e) return INFINITY;
    if (expr_is_integer_like((Expr*)e) || is_rational_like(e)) {
        double m = 0.0;
        if (expr_log2_abs(e, &m) && isfinite(m)) return m;
        return INFINITY;
    }
    if (e->type != EXPR_FUNCTION) return INFINITY;
    double best = INFINITY;
    for (size_t i = 0; i < e->data.function.arg_count; ++i) {
        double m = zt_min_exact_leaf_l2(e->data.function.args[i]);
        if (m < best) best = m;
    }
    return best;
}

static ZeroTestResult decide_numeric(const Expr* e, bool* out_overflow) {
    double mag = -INFINITY, scale = 0.0;
    bool ovf = false;
    ZeroTestResult r = evaluate_rung(e, PRECISION_LADDER[0], &mag, &scale, NAN,
                                     &ovf, NULL);
    if (out_overflow) *out_overflow = ovf;
    if (r == ZERO_TEST_UNKNOWN) {
        /* A constant whose machine value left the representable range (Inf - Inf
         * = NaN in 10^500 (Pi + 10^-30) - 10^500 Pi when a term stays a double)
         * cannot be re-drawn like a sample point, and an out-of-range value is
         * never evidence of a zero: read it on the MPFR rungs instead, whose
         * exponent range holds it.  A sample point (out_overflow given) goes
         * back to the sampler's shell re-draw as before. */
        if (ovf && !out_overflow) {
            double m1 = -INFINITY, s1 = 0.0;
            ZeroTestResult r1 = evaluate_rung(e, PRECISION_LADDER[1], &m1, &s1,
                                              NAN, NULL, NULL);
            if (r1 == ZERO_TEST_UNKNOWN || !isfinite(m1)) return ZERO_TEST_UNKNOWN;
            return zt_resolve_machine_nonzero(e, m1, s1, NULL);
        }
        return ZERO_TEST_UNKNOWN;
    }

    /* A CONSTANT (no sample point to re-draw) holding an exact term smaller
     * than the top rung can see relative to its scale: read it once at the
     * precision that keeps every exact term (zt_min_exact_leaf_l2).  A genuine
     * non-zero then shows above that rung's floor and is settled FALSE; a
     * zero, or a value that still reads at the floor, goes on as before.  Not
     * reached for ordinary constants, whose leaves are all within the ladder. */
    if (!out_overflow) {
        double leaf = zt_min_exact_leaf_l2(e);
        double need = scale - leaf + 64.0 + ZT_NONZERO_HEADROOM;
        if (isfinite(leaf) && need > (double)PRECISION_LADDER[PRECISION_LADDER_LEN - 1] &&
            need <= (double)ZT_CONST_MAX_BITS) {
            double m = 0.0;
            bool pinned = false;
            ZeroTestResult rr = evaluate_rung(e, (long)ceil(need), &m, NULL, scale, NULL, &pinned);
            if (rr == ZERO_TEST_FALSE && !pinned) return ZERO_TEST_FALSE;
        }
    }

    /* Huge-scale deep-cancellation guard (#5): at an astronomically large
     * operand scale, a machine residual above the obvious gate may be a
     * catastrophic-cancellation artifact rather than a genuine value, so the
     * fast reject below is NOT sound here — climb the full ladder instead. */
    /* The gate is the machine NOISE level, not the obvious-non-zero one: at a
     * huge scale every residual down to ~scale - 53 is rounding noise of the
     * terms, and which side of scale - 12 the noise lands on is an accident of
     * the libm path -- Cosh[14]^30 - (1 - Tanh[14]^2)^-15 + 1 (= 1) left 2^567
     * through ctanh and 2^563 through tanh, and the second went to the
     * deep-cancellation exit below and read as zero (numeric-tower review G4).
     * ZT_HUGE_NOISE_BITS = 53 mantissa bits + the 11-bit margin. */
    if (scale >= ZT_HUGE_SCALE_BITS && mag > scale - ZT_HUGE_NOISE_BITS)
        return decide_numeric_huge_scale(e, mag, scale, out_overflow == NULL);

    if (mag > scale - ZT_OBVIOUS_NONZERO_BITS)
        return zt_resolve_machine_nonzero(e, mag, scale, out_overflow);

    double prev_mag = mag;
    bool honored = false;
    /* The verdict of the latest rung whose value honoured its precision yet
     * did not shrink (see the never-shrank branch); UNKNOWN while none. */
    ZeroTestResult plateau_rr = ZERO_TEST_UNKNOWN;
    for (int i = 1; i < PRECISION_LADDER_LEN; ++i) {
        double m = -INFINITY;
        bool pinned = false;
        /* Reuse the machine-precision operand scale (precision-independent) so
         * each higher rung numericalizes the tree ONCE, not twice. */
        /* Higher rungs never overflow when rung 0 did not (MPFR's exponent range
         * exceeds the double's), so no out_overflow is threaded here. */
        ZeroTestResult rr = evaluate_rung(e, PRECISION_LADDER[i], &m, NULL,
                                          scale, NULL, &pinned);
        if (rr == ZERO_TEST_UNKNOWN) {
            /* MPFR path unavailable beyond here — accept the lenient machine
             * verdict (the rung-0 residual was below the non-zero gate). */
            return ZERO_TEST_TRUE;
        }
        if (prev_mag == -INFINITY && m != -INFINITY && !pinned) {
            /* The rung below came out an EXACT zero and this one, evaluated at
             * its full precision (no machine-pinned head in the value), did not.
             * An exact zero at the lower rung is no baseline: the residual has
             * nothing to plateau against, and the lenient "never shrank" verdict
             * below would read any value as a zero -- Exp[1 + 10^-20] - E is 0.
             * at machine precision and 2.7*10^-20 at 200 bits.  The change itself
             * proves the precision is honoured, so this rung becomes the
             * baseline and the next rung decides: a cancellation zero keeps
             * falling, a value holds and is judged against that rung's floor. */
            honored = true;
            prev_mag = m;
            continue;
        }
        if (m < prev_mag - 1.0) {
            /* Residual shrank: precision honoured, still consistent with zero. */
            honored = true;
            prev_mag = m;
            plateau_rr = ZERO_TEST_UNKNOWN;
            /* Deep-zero early exit: the residual has shrunk geometrically AND is
             * now far below any plausible cancellation floor, so it is a genuine
             * zero.  Stop before the costly 500/1000-bit rungs (see
             * ZT_DEEP_ZERO_BITS).  This is the surgical fix for the "correct but
             * over budget" large-antiderivative round-trips (POSSIBLE_ZEROQ_
             * FAILURES.md case B2): it does not change any verdict — a genuine
             * non-zero cannot shrink below its own magnitude — only the number of
             * rungs climbed for a confirmed zero. */
            if (m < zt_deep_zero_floor(scale, PRECISION_LADDER[i]))
                return ZERO_TEST_TRUE;
            continue;
        }
        /* Residual plateaued at this rung. */
        if (honored) {
            /* Precision is honoured (earlier shrinkage proved it) yet the
             * residual stopped falling: its true non-zero value has emerged.
             * Trust the rung's noise-floor verdict (FALSE if above the floor,
             * TRUE if still within it). */
            return rr;
        }
        /* Never shrank: the residual reads the same at machine precision and
         * at this MPFR rung.  When this rung honoured its precision (no machine
         * real, no MPFR leaf short of the rung -- `pinned` false), that is
         * either a genuine value or a cancellation deeper than this rung (at
         * |x| ~ 60, 1 - Tanh[x/2]^2 needs ~400 bits, so the 200-bit rung still
         * shows the UNcancelled value).  Keep climbing: a cancellation zero
         * falls once a rung outruns it, a genuine value still holds at the top
         * rung, whose noise-floor verdict then decides (plateau_rr, below).
         * Before this, every non-algebraic plateau took the lenient "zero"
         * below, so PossibleZeroQ[22/7 - Pi] was True (its machine residual
         * sits 2^-12.25 of scale, just under the obvious-non-zero gate) and with
         * it 22/7 == Pi, Max[Pi, 80143857/25510582], Reduce[x == Pi && x ==
         * 22/7], ...; as was Sqrt[2] - 54608393/38613965, algebraic but under
         * the algebraic floor.  Only a pinned rung (a head that ignored the
         * requested precision) keeps the lenient machine verdict. */
        if (!pinned) {
            plateau_rr = rr;
            prev_mag = m;
            continue;
        }
        if (is_algebraic_expr(e) && m > scale - ZT_ALG_NONZERO_BITS) {
            /* An ALGEBRAIC expression has no head that ignores the precision,
             * so on an exact point a pinned rung is the numericalizer's own
             * cancellation shortfall: terms of 2^243 cancelling to a zero
             * leave a 200-bit value with the precision it has left, and the
             * residual of a correct Trager/Goursat answer sat at 2^-59 on the
             * machine and 200-bit rungs (G-s7-cbrt-second-level-011, once D
             * of its RootSum came out with powers up to x^32).  Keep climbing
             * then: a cancellation zero falls once a rung outruns it, a genuine
             * value holds at the top rung, whose floor decides (plateau_rr).
             * A machine coordinate stays machine under N, so a sample point is
             * first made exact; a pin by an inexact input leaf keeps FALSE. */
            if (zt_point_has_real(e)) {
                Expr* ex = zt_exactify_reals(e);
                if (ex) {
                    ZeroTestResult rx = decide_numeric(ex, out_overflow);
                    expr_free(ex);
                    return rx;
                }
            }
            if (!zt_has_inexact_leaf(e)) {
                plateau_rr = rr;
                prev_mag = m;
                continue;
            }
            return ZERO_TEST_FALSE;
        }
        return ZERO_TEST_TRUE;
    }
    /* Still holding steady at the top rung, precision honoured throughout:
     * the value is genuine, and the top rung's floor decides. */
    if (plateau_rr != ZERO_TEST_UNKNOWN) return plateau_rr;
    return ZERO_TEST_TRUE;
}

/* Cheap machine-precision screen verdict for Stage 3. FALSE only when the point
 * is OBVIOUSLY non-zero (residual a non-trivial fraction of scale, beyond the
 * cancellation band); TRUE when zero-ish at machine precision; UNKNOWN when it
 * cannot be reduced. A single machine-precision evaluation — the deep
 * cancellation check is deferred to the confirm phase's full ladder, so a
 * borderline-cancelling true-zero point is NOT falsely rejected by the screen. */
static ZeroTestResult screen_point(const Expr* e, bool* out_overflow) {
    double mag = -INFINITY, scale = 0.0;
    ZeroTestResult r = evaluate_rung(e, PRECISION_LADDER[0], &mag, &scale, NAN,
                                     out_overflow, NULL);
    if (r == ZERO_TEST_UNKNOWN) return ZERO_TEST_UNKNOWN;
    if (mag > scale - ZT_OBVIOUS_NONZERO_BITS) {
        /* Huge-scale deep-cancellation guard (#5): at an astronomically large
         * operand scale the machine FALSE may be a catastrophic-cancellation
         * artifact.  Don't settle the screen on it — return UNKNOWN so sz_trial
         * escalates this point to the full ladder (decide_numeric ->
         * decide_numeric_huge_scale), which climbs MPFR to adjudicate. */
        if (scale >= ZT_HUGE_SCALE_BITS) return ZERO_TEST_UNKNOWN;
        /* Deep cancellation below the top-level scale: confirm up the ladder. */
        return zt_resolve_machine_nonzero(e, mag, scale, out_overflow);
    }
    return ZERO_TEST_TRUE;
}

/* ------------------------------------------------------------------ */
/*  Stage 3: Schwartz–Zippel random substitution                      */
/* ------------------------------------------------------------------ */

/* Reuse the global PRNG owned by random.c via a thin shim: construct
 * a Mathilda-level RandomInteger[{lo, hi}] call and evaluate it. This
 * adds a few allocations per sample, which is fine for k=4 trials. */
static int64_t draw_int_range(int64_t lo, int64_t hi) {
    /* random_internal_int_range, not a RandomInteger[] call: these points are
     * part of the decision procedure, and routing them through the user-facing
     * builtin tied them to whichever generator it happens to use. When
     * RandomInteger moved to xoshiro the point set changed and the integrator
     * began claiming to solve the non-elementary Integrate[E^(Log[x]^2), x].
     * This also drops a handful of Expr allocations per sample. */
    return random_internal_int_range(lo, hi);
}

/* Build a random REAL sample value of moderate magnitude. A Real leaf
 * (EXPR_REAL) is used rather than an exact Rational[n, d] because several
 * Mathilda numeric heads only take the fast numeric path when the components
 * are already Real.  This is the draw of a REAL-domain symbol; a symbol with
 * no assumption is complex (sample_random_value_spec, SDOM_CPLX). */
/* Sign stratification for the Stage-3 screen.  When g_zt_sign_pattern >= 0,
 * the sign of symbol number g_zt_sym_index is bit g_zt_sym_index of the pattern
 * (screen trial t uses pattern t), so the first 2^n screen points visit every
 * orthant of n symbols.  An answer wrong only where a > 0, b > 0 and
 * x^2 < Min[a, b] lives in one orthant that independent random signs reach
 * rarely -- 96 random-sign screen points still missed it.  -1 = random signs. */
static int g_zt_sign_pattern = -1;
static int g_zt_sym_index = 0;
/* Symbols 0 .. g_zt_sign_bits - 1 take their sign from the pattern; the
 * others draw it at random (the complex screen narrows it to cplx_bits). */
static int g_zt_sign_bits = 30;
/* Real-axis schedule for complex-domain symbols in the screen: 1 = this
 * trial draws them real, 0 = complex, -1 = a random third real (the
 * confirm phase and every non-screen draw). */
static int g_zt_cplx_real = -1;
/* Magnitude band of a real visit of the complex-domain screen (-1: none).
 * The real draws are otherwise log-uniform on [1/8, 2^b], so a failure on a
 * short real segment -- (0, 1), where both radicands of a Kummer monomial are
 * negative and sit on their cuts -- was hit by ~1 real draw in 4, and an
 * orthant's 8 real visits missed it ~12% of the time.  Band k of 4 pins the
 * magnitude to [1/8, 1/2), [1/2, 1), [1, 2) or [2, 2^b]. */
static int g_zt_cplx_band = -1;
/* Magnitude bands of the real and imaginary parts of a COMPLEX visit of the
 * complex-domain screen (-1: none, i.e. both log-uniform on [1/8, 2^b]).  A
 * branch error off the real axis is confined to a bounded region between two
 * cuts -- the Legendre form of Int dx/Sqrt[1 + x^3] whose branch factor flips
 * on a patch around x = -1 - I of diameter ~2 -- and independent log-uniform
 * parts put ~1 complex draw in 25 there, so an orthant's 8 complex visits
 * missed it about half the time and the wrong answer was certified.  Pinning
 * both parts to bands (4 x 4 combinations, cycled) puts every scale of both
 * parts into every orthant. */
static int g_zt_cplx_re_band = -1;
static int g_zt_cplx_im_band = -1;

static bool zt_negative_draw(void) {
    if (g_zt_sign_pattern >= 0 && g_zt_sym_index < g_zt_sign_bits)
        return ((g_zt_sign_pattern >> g_zt_sym_index) & 1) != 0;
    return draw_int_range(0, 1) != 0;
}

/* A magnitude log-uniform on [2^-3, 2^num_bits] (see sample_random_value for
 * why: every scale, including |v| < 1, must be sampled). */
static double zt_log_uniform_magnitude(int num_bits) {
    double lo = -3.0, hi = (double)num_bits;
    if (g_zt_cplx_band >= 0) {
        static const double band_lo[4] = { -3.0, -1.0, 0.0, 1.0 };
        static const double band_hi[3] = { -1.0, 0.0, 1.0 };
        lo = band_lo[g_zt_cplx_band & 3];
        if ((g_zt_cplx_band & 3) < 3) hi = band_hi[g_zt_cplx_band & 3];
        if (hi < lo) hi = lo;
    }
    int64_t steps = (int64_t)1 << ZT_DENOMINATOR_BITS;
    int64_t k = draw_int_range(0, steps - 1);
    return exp2(lo + (hi - lo) * ((double)k + 0.5) / (double)steps);
}

static Expr* sample_random_value(int num_bits) {
    int64_t num_bound = (int64_t)1 << num_bits;
    int64_t den_bound = (int64_t)1 << ZT_DENOMINATOR_BITS;

    /* Sample magnitude is LOG-UNIFORM on [2^-3, 2^num_bits]: every scale gets
     * the same weight, both signs equally.
     *
     * It used to be bounded below by 1 (an integer part in [1, num_bound]),
     * on the identity theorem: "an analytic identity that holds on [1, 64]
     * holds everywhere".  That is false for principal-branch expressions,
     * which are only PIECEWISE analytic: -Sqrt[x^4 - 1]/(x^3 + x^5) is an
     * antiderivative of Sqrt[(x^2+1)/(x^2-1)] (3x^4 - 2x^2 - 3)/(x^4 (x^2+1)^2)
     * for |x| > 1 and of its NEGATIVE for |x| < 1, and PossibleZeroQ said True
     * (a false positive: 19 wrong ParallelMixedTower answers of the DDI corpus
     * passed).  A uniform draw also left a failing interval like [-3.3, -0.4]
     * unsampled about half the time.
     *
     * The floor 1/8 (not 0) keeps the guard the old floor stood for: a draw
     * near 0 drives a high-degree monomial (Sqrt[2] u^7) into the rounding band
     * and misreads a genuine non-zero as an identity.  Such a non-zero is still
     * caught by the large-magnitude draws, and any single non-zero point decides
     * FALSE.  The upper bound stays moderate (<= 2^num_bits) so Exp/Gamma do not
     * overflow. */
    double val = zt_log_uniform_magnitude(num_bits);
    (void)num_bound; (void)den_bound;
    if (zt_negative_draw()) val = -val;
    return expr_new_real(val);
}

/* ------------------------------------------------------------------ */
/*  Assumption-aware sampling                                          */
/*                                                                     */
/*  PossibleZeroQ[expr, Assumptions -> a] (and an ambient Assuming[] / */
/*  $Assumptions scope) restricts the Schwartz–Zippel draw to the      */
/*  assumed region.  An identity that holds only there — Sin[n Pi] for */
/*  integer n, Sqrt[x^2]-x for x>=0, Log[Exp[z]]-z on the principal    */
/*  strip — is genuinely non-zero at a generic real point, so the      */
/*  plain sampler correctly reports FALSE; conforming the samples is   */
/*  exactly what turns those into the intended TRUE.                   */
/*                                                                     */
/*  Correctness here is SOUNDNESS-only: a spec may sample any SUBSET   */
/*  of the assumed region (over-restriction is always safe); the one   */
/*  bug to avoid is drawing a point OUTSIDE it, which would misreport  */
/*  a genuine identity as non-zero.  No Simplify is ever invoked — by  */
/*  design PossibleZeroQ is a self-contained numeric/structural test.  */
/* ------------------------------------------------------------------ */

typedef enum { SDOM_REAL, SDOM_INT, SDOM_CPLX } SampleDomain;

/* One draw channel — a real value, or the real / imaginary part of a complex
 * value.  `sign` is -1 / 0 / +1; strict vs. non-strict is irrelevant because
 * the unconstrained magnitude draw keeps |v| >= 1/8 and so never lands on 0.
 * A finite two-sided [lo, hi] range takes precedence and disables the |v|>=1
 * shell (a range such as (-1, 1) lies entirely inside it, and theta near 0
 * must be sampleable). */
typedef struct {
    bool   has_lo, has_hi;
    double lo, hi;
    int    sign;
} Channel;

typedef struct {
    SampleDomain domain;
    Channel val;      /* value channel (REAL/INT) or real-part channel (CPLX) */
    Channel im;       /* imaginary-part channel (CPLX only)                    */
    bool mentioned;   /* some assumption fact constrains this symbol; when false
                       * the REAL domain is a default, not an assumption        */
} SampleSpec;

static void channel_init(Channel* c) {
    c->has_lo = false; c->has_hi = false; c->lo = 0.0; c->hi = 0.0; c->sign = 0;
}

/* Numericalize a (possibly symbolic-constant) bound such as Pi/2 or -1 to a
 * double.  Plain numeric leaves are read directly; anything else is run
 * through machine-precision numericalize first. */
static bool bound_to_double(const Expr* e, double* out) {
    if (expr_signed_double(e, out)) return true;
    Expr* n = numericalize(e, numeric_machine_spec());
    if (!n) return false;
    bool ok = expr_signed_double(n, out);
    expr_free(n);
    return ok;
}

/* Uniform double in [0, 1) drawn from the internal integer stream. */
static double draw_unit(void) {
    int64_t gran = (int64_t)1 << ZT_DENOMINATOR_BITS;
    return (double)draw_int_range(0, gran - 1) / (double)gran;
}

/* Draw one real value honouring `c`.  `integer` rounds to the integer grid.
 * `num_bits` caps the unconstrained magnitude shell at 2^num_bits (the overflow
 * re-draw shrinks it); it is IGNORED by the two-sided finite-range branch, whose
 * magnitude is pinned by the assumed interval and cannot shrink without leaving
 * the assumed region. */
static double sample_channel(const Channel* c, bool integer, int num_bits) {
    if (c->has_lo && c->has_hi) {
        /* Two-sided finite range: sample inside it (shell dropped). */
        double lo = c->lo, hi = c->hi;
        if (hi < lo) { double t = lo; lo = hi; hi = t; }
        if (integer) {
            int64_t ilo = (int64_t)ceil(lo);
            int64_t ihi = (int64_t)floor(hi);
            if (ihi < ilo) return (double)ilo;         /* empty grid: clamp */
            return (double)draw_int_range(ilo, ihi);
        }
        return lo + (hi - lo) * draw_unit();
    }
    /* Unconstrained magnitude: moderate, sign-honoured; integers on [1, 2^b],
     * reals log-uniform on [1/8, 2^b] (as sample_random_value). */
    int64_t num_bound = (int64_t)1 << num_bits;
    double v;
    if (integer) {
        v = (double)draw_int_range(1, num_bound);
    } else {
        v = zt_log_uniform_magnitude(num_bits);
    }
    if (c->sign < 0) v = -v;
    else if (c->sign == 0 && zt_negative_draw()) v = -v;
    return v;
}

/* Draw a conforming sample value for one free symbol.  spec == NULL restores
 * the legacy real-only draw byte-for-byte (see sample_random_value). */
static Expr* sample_random_value_spec(const SampleSpec* spec, int num_bits) {
    if (!spec) return sample_random_value(num_bits);
    if (spec->domain == SDOM_INT)
        return expr_new_integer((int64_t)sample_channel(&spec->val, true, num_bits));
    if (spec->domain == SDOM_CPLX) {
        bool real_visit = !spec->im.has_lo && !spec->im.has_hi && spec->im.sign == 0 &&
            (g_zt_cplx_real >= 0 ? g_zt_cplx_real == 1 : draw_int_range(0, 2) == 0);
        /* a real visit of the screen draws its magnitude from its band */
        int saved_band = g_zt_cplx_band;
        if (!real_visit) g_zt_cplx_band = g_zt_cplx_re_band;
        double re = sample_channel(&spec->val, false, num_bits);
        g_zt_cplx_band = real_visit ? -1 : g_zt_cplx_im_band;
        double im = sample_channel(&spec->im, false, num_bits);
        g_zt_cplx_band = saved_band;
        /* The screen's sign pattern gives Re and Im the SAME bit (both draws
         * read bit g_zt_sym_index), so the complex visits of a one-symbol test
         * lay in quadrants I and III only and a failure confined to II or IV
         * was never sampled: a Bronstein candidate for Sqrt[1 + Sin[x]], wrong
         * near u = -1/5 + I/10, passed.  On a banded complex visit the Im sign
         * is instead Re's sign flipped by the parity of the band pair, so each
         * quadrant meets every Re band and every Im band. */
        if (!real_visit && g_zt_cplx_im_band >= 0 && g_zt_cplx_re_band >= 0 &&
            !spec->im.has_lo && !spec->im.has_hi && spec->im.sign == 0) {
            bool flip = ((g_zt_cplx_re_band + g_zt_cplx_im_band) & 1) != 0;
            bool re_neg = re < 0.0;
            im = (re_neg != flip) ? -fabs(im) : fabs(im);
        }
        /* The real line is part of C, and a measure-zero part that random
         * complex draws never reach: an antiderivative that fails only on a
         * real-axis branch cut (Sqrt[(1-x)/(1+x)] on x < -1, where the integrand
         * is defined) must be caught too.  So a third of the draws are real,
         * unless Im is constrained (an explicit Im fact keeps its channel). */
        /* (a plain Real, not Complex[re, 0.]: a signed zero would put the point
         *  just beside the cut, where the identity still holds) */
        if (real_visit)
            return expr_new_real(re);
        Expr* parts[2] = { expr_new_real(re), expr_new_real(im) };
        return expr_new_function(expr_new_symbol(SYM_Complex), parts, 2);
    }
    return expr_new_real(sample_channel(&spec->val, false, num_bits));
}

/* Which channel a fact's variable operand refers to, for free symbol `sym`:
 * 0 = the bare symbol, 1 = Re[sym], 2 = Im[sym], -1 = not this symbol. */
static int channel_of_operand(const Expr* e, const char* sym) {
    if (!e) return -1;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == sym ? 0 : -1;
    if (e->type == EXPR_FUNCTION && e->data.function.arg_count == 1 &&
        e->data.function.head && e->data.function.head->type == EXPR_SYMBOL) {
        const char* h = e->data.function.head->data.symbol.name;
        const Expr* a = e->data.function.args[0];
        if (a && a->type == EXPR_SYMBOL && a->data.symbol.name == sym) {
            if (h == SYM_Re) return 1;
            if (h == SYM_Im) return 2;
        }
    }
    return -1;
}

/* Intersect two channel constraints (b tightens a). */
static Channel merge_channel(Channel a, Channel b) {
    Channel r = a;
    if (b.has_lo && (!r.has_lo || b.lo > r.lo)) { r.has_lo = true; r.lo = b.lo; }
    if (b.has_hi && (!r.has_hi || b.hi < r.hi)) { r.has_hi = true; r.hi = b.hi; }
    if (r.sign == 0) r.sign = b.sign;
    return r;
}

/* Resolve a one-sided bound into either the signed magnitude shell (bound at
 * 0 — keeps |v| >= 1, avoids reintroducing the small-magnitude shell that
 * manufactures polynomial false positives) or an explicit range (nonzero
 * bound). A two-sided range is left as-is. */
static void finalize_channel(Channel* c) {
    double span = (double)((int64_t)2 << ZT_NUMERATOR_BITS);
    if (c->has_lo && c->has_hi) return;
    if (c->has_lo && !c->has_hi) {
        if (c->lo == 0.0) { c->sign = 1; c->has_lo = false; }
        else { c->has_hi = true; c->hi = c->lo + span; }
    } else if (c->has_hi && !c->has_lo) {
        if (c->hi == 0.0) { c->sign = -1; c->has_hi = false; }
        else { c->has_lo = true; c->lo = c->hi - span; }
    }
}

/* Build a SampleSpec for `sym` by scanning the assumption fact set.  Handles
 * Element[_, Domain], the binary relations (Greater/GreaterEqual/Less/
 * LessEqual/Equal), and Inequality[a, op, MID, op, b], where the constrained
 * operand may be the bare symbol, Re[sym], or Im[sym].  Facts it does not
 * recognise (Unequal, Or, ...) are ignored — a generic sample satisfies them
 * with probability 1. */
static SampleSpec extract_spec(const AssumeCtx* ctx, const char* sym) {
    Channel ch_bare, ch_re, ch_im;
    channel_init(&ch_bare); channel_init(&ch_re); channel_init(&ch_im);
    bool seen_int = false, seen_cplx = false;
    bool seen_re = false, seen_im = false, seen_im_zero = false;
    bool mentioned = false;

    for (size_t i = 0; ctx && i < ctx->count; ++i) {
        const Expr* f = ctx->facts[i];
        if (!f || f->type != EXPR_FUNCTION || !f->data.function.head ||
            f->data.function.head->type != EXPR_SYMBOL) continue;
        const char* h = f->data.function.head->data.symbol.name;
        size_t argc = f->data.function.arg_count;

        if (h == SYM_Element && argc == 2) {
            if (channel_of_operand(f->data.function.args[0], sym) != 0) continue;
            mentioned = true;
            const Expr* dom = f->data.function.args[1];
            if (!dom || dom->type != EXPR_SYMBOL) continue;
            const char* dn = dom->data.symbol.name;
            if      (dn == SYM_Integers)            seen_int = true;
            else if (strcmp(dn, "PositiveIntegers") == 0)    { seen_int = true; ch_bare.has_lo = true; ch_bare.lo = 0.0; }
            else if (strcmp(dn, "NonnegativeIntegers") == 0) { seen_int = true; ch_bare.has_lo = true; ch_bare.lo = 0.0; }
            else if (strcmp(dn, "NegativeIntegers") == 0)    { seen_int = true; ch_bare.has_hi = true; ch_bare.hi = 0.0; }
            else if (strcmp(dn, "NonpositiveIntegers") == 0) { seen_int = true; ch_bare.has_hi = true; ch_bare.hi = 0.0; }
            else if (dn == SYM_Complexes)           seen_cplx = true;
            /* Reals / Rationals / Algebraics confirm the REAL default. */
            continue;
        }

        if ((h == SYM_Greater || h == SYM_GreaterEqual ||
             h == SYM_Less    || h == SYM_LessEqual   || h == SYM_Equal) && argc == 2) {
            int ch; const Expr* cst; bool var_left;
            ch = channel_of_operand(f->data.function.args[0], sym);
            if (ch >= 0) { cst = f->data.function.args[1]; var_left = true; }
            else { ch = channel_of_operand(f->data.function.args[1], sym); cst = f->data.function.args[0]; var_left = false; }
            if (ch < 0) continue;
            mentioned = true;
            double c;
            if (!bound_to_double(cst, &c)) continue;
            if (ch == 1) seen_re = true;
            if (ch == 2) seen_im = true;
            Channel* tgt = (ch == 1) ? &ch_re : (ch == 2) ? &ch_im : &ch_bare;
            if (h == SYM_Equal) {
                if (ch == 2 && c == 0.0) seen_im_zero = true;
                tgt->has_lo = true; tgt->lo = c; tgt->has_hi = true; tgt->hi = c;
                continue;
            }
            bool ge = (h == SYM_Greater || h == SYM_GreaterEqual);
            bool lower = var_left ? ge : !ge;   /* does this lower-bound the var? */
            if (lower) { tgt->has_lo = true; tgt->lo = c; }
            else       { tgt->has_hi = true; tgt->hi = c; }
            continue;
        }

        if (h == SYM_Inequality && argc == 5) {
            int ch = channel_of_operand(f->data.function.args[2], sym);
            if (ch < 0) continue;
            mentioned = true;
            if (ch == 1) seen_re = true;
            if (ch == 2) seen_im = true;
            Channel* tgt = (ch == 1) ? &ch_re : (ch == 2) ? &ch_im : &ch_bare;
            double a, b;
            if (bound_to_double(f->data.function.args[0], &a)) { tgt->has_lo = true; tgt->lo = a; }
            if (bound_to_double(f->data.function.args[4], &b)) { tgt->has_hi = true; tgt->hi = b; }
            continue;
        }
        /* Unequal / Or / everything else: generic samples satisfy them. */
    }

    SampleSpec spec;
    spec.mentioned = mentioned;
    if (seen_int)                                    spec.domain = SDOM_INT;
    else if (seen_im_zero)                           spec.domain = SDOM_REAL;
    else if (seen_cplx || seen_re || seen_im)        spec.domain = SDOM_CPLX;
    else                                             spec.domain = SDOM_REAL;

    channel_init(&spec.val); channel_init(&spec.im);
    /* For REAL/INT (incl. Im[s]==0) the real value IS the real part, so fold
     * bare + Re[s] constraints together. For CPLX, Re[s] drives the real part
     * and Im[s] the imaginary part. */
    spec.val = merge_channel(ch_bare, ch_re);
    if (spec.domain == SDOM_CPLX) spec.im = ch_im;
    finalize_channel(&spec.val);
    if (spec.domain == SDOM_CPLX) finalize_channel(&spec.im);
    return spec;
}

/* Substitute every free symbol in `e` with an entry from `(syms, vals)`,
 * returning a fresh expression. Walks the tree directly so we don't pay
 * the pattern-matcher overhead of building rules. */
static Expr* substitute_symbols(const Expr* e, const char** syms, Expr** vals, size_t n) {
    if (!e) return NULL;

    if (e->type == EXPR_SYMBOL) {
        for (size_t i = 0; i < n; ++i) {
            if (e->data.symbol.name == syms[i]) return expr_copy(vals[i]);
        }
        return expr_copy((Expr*)e);
    }

    if (e->type == EXPR_FUNCTION) {
        if (n > 0 && zt_is_named_function(e)) {
            /* the body is substituted for the symbols its parameters do not
             * shadow; the parameter spec and the attributes stay as written */
            const Expr* params = e->data.function.args[0];
            const char** ks = malloc(sizeof(const char*) * n);
            Expr** kv = malloc(sizeof(Expr*) * n);
            size_t m = 0;
            for (size_t i = 0; i < n; ++i)
                if (!zt_params_bind(params, syms[i])) { ks[m] = syms[i]; kv[m] = vals[i]; ++m; }
            size_t argc = e->data.function.arg_count;
            Expr** new_args = malloc(sizeof(Expr*) * argc);
            for (size_t i = 0; i < argc; ++i)
                new_args[i] = i == 1 ? substitute_symbols(e->data.function.args[1], ks, kv, m)
                                     : expr_copy((Expr*)e->data.function.args[i]);
            free(ks); free(kv);
            Expr* fn = expr_new_function(expr_copy((Expr*)e->data.function.head), new_args, argc);
            free(new_args);
            return fn;
        }
        Expr* new_head = substitute_symbols(e->data.function.head, syms, vals, n);
        size_t argc = e->data.function.arg_count;
        Expr** new_args = malloc(sizeof(Expr*) * (argc > 0 ? argc : 1));
        for (size_t i = 0; i < argc; ++i) {
            new_args[i] = substitute_symbols(e->data.function.args[i], syms, vals, n);
        }
        Expr* fn = expr_new_function(new_head, new_args, argc);
        free(new_args);
        return fn;
    }

    return expr_copy((Expr*)e);
}

/* ------------------------------------------------------------------ */
/*  Region-conforming rejection sampling for coupling assumptions      */
/* ------------------------------------------------------------------ */

/* True if `h` names a DENSE (positive-measure) relation. These carve a
 * half-space / interval, so a point can be rejection-sampled into the feasible
 * region in O(1) expected draws. Equal is deliberately absent: it pins a
 * MEASURE-ZERO variety the sampler can never hit, so a coupling equality keeps
 * the fact_keeps_false_sound FALSE->UNKNOWN downgrade instead. */
static bool is_dense_relation_head(const char* h) {
    return h == SYM_Greater || h == SYM_GreaterEqual ||
           h == SYM_Less    || h == SYM_LessEqual    ||
           h == SYM_Inequality || h == SYM_Unequal;
}

/* Evaluate a 2-operand comparison on concrete doubles. An unrecognised
 * operator (should not occur for the heads routed here) reports "does not
 * hold" — a conservative reject. */
static bool relation_true_binary(const char* h, double a, double b) {
    if (h == SYM_Greater)      return a >  b;
    if (h == SYM_GreaterEqual) return a >= b;
    if (h == SYM_Less)         return a <  b;
    if (h == SYM_LessEqual)    return a <= b;
    if (h == SYM_Equal)        return a == b;
    if (h == SYM_Unequal)      return a != b;
    return false;
}

/* Collect the variables appearing in a relation fact's OPERANDS (skipping the
 * operator symbols of an Inequality[a, op, b, op, c, ...], which sit at the
 * odd indices and would otherwise be miscounted as free variables). */
static void collect_relation_vars(const Expr* f, SymPtrSet* out) {
    if (!f || f->type != EXPR_FUNCTION || !f->data.function.head ||
        f->data.function.head->type != EXPR_SYMBOL) return;
    const char* h = f->data.function.head->data.symbol.name;
    size_t argc = f->data.function.arg_count;
    if (h == SYM_Inequality) {
        for (size_t i = 0; i < argc; i += 2)        /* operands at even indices */
            collect_free(f->data.function.args[i], out);
    } else {
        for (size_t i = 0; i < argc; ++i)
            collect_free(f->data.function.args[i], out);
    }
}

/* True iff the fully-substituted (concrete) relation `fs` holds numerically.
 * Operands are numericalised to doubles via bound_to_double; any operand that
 * fails to numericalise (e.g. a symbol the draw did not ground), or an
 * unrecognised shape, counts as NOT holding — a conservative reject (sampling
 * a few points fewer is always sound; sampling outside the region is the bug
 * this guards against). No Simplify, no evaluator re-entry. */
static bool concrete_fact_holds(const Expr* fs) {
    if (!fs || fs->type != EXPR_FUNCTION || !fs->data.function.head ||
        fs->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = fs->data.function.head->data.symbol.name;
    size_t argc = fs->data.function.arg_count;

    if (h == SYM_Inequality) {
        /* Inequality[x0, op1, x1, op2, x2, ...]: every (xi opi x{i+1}) must hold. */
        if (argc < 3 || (argc % 2) == 0) return false;
        double prev;
        if (!bound_to_double(fs->data.function.args[0], &prev)) return false;
        for (size_t i = 1; i + 1 < argc; i += 2) {
            const Expr* op = fs->data.function.args[i];
            if (!op || op->type != EXPR_SYMBOL) return false;
            double cur;
            if (!bound_to_double(fs->data.function.args[i + 1], &cur)) return false;
            if (!relation_true_binary(op->data.symbol.name, prev, cur)) return false;
            prev = cur;
        }
        return true;
    }

    if (argc == 2 && is_dense_relation_head(h)) {
        double a, b;
        if (!bound_to_double(fs->data.function.args[0], &a)) return false;
        if (!bound_to_double(fs->data.function.args[1], &b)) return false;
        return relation_true_binary(h, a, b);
    }
    return false;
}

/* True iff the drawn assignment (syms -> vals) satisfies EVERY coupling fact.
 * Each fact is grounded with the drawn values and checked numerically. */
static bool assignment_conforms(const Expr** facts, size_t nfacts,
                                const char** syms, Expr** vals, size_t nsyms) {
    for (size_t i = 0; i < nfacts; ++i) {
        Expr* fs = substitute_symbols(facts[i], syms, vals, nsyms);
        bool ok = concrete_fact_holds(fs);
        expr_free(fs);
        if (!ok) return false;
    }
    return true;
}

/* The verdict of one substituted point (screen or full ladder). */
static ZeroTestResult zt_point_verdict_raw(const Expr* sub, bool screen, bool* out_overflow);
#ifdef USE_MPFR
/* Branch cuts reached through complex arithmetic.  A radicand / Log argument b
 * that is mathematically real and negative but is computed through complex
 * arithmetic (TrigToExp forms: (-I - I E^(-2 I x))/(-1 + E^(-2 I x)) is Cot[x],
 * real at real x) carries an imaginary part that is rounding noise of either
 * sign at every rung, and Sqrt or Log of the computed value lands on either
 * side of the cut.  The EXACT b is real, so the expression has a definite
 * principal value there; the noise only hides it.
 *
 * zt_cut_class reads b at the exact point.  At 200 bits: Re b < 0 and |Im b| <
 * 2^-150 |Re b| (a signed zero included) make it a candidate.  It is then read
 * again at 400 and 800 bits, and the relative size of the imaginary part
 * decides.  Rounding noise falls with the precision -- by at least half the
 * bits added at each step, to below 2^-740 |Re b| at 800 bits -- and is
 * ZT_CUT_REAL: b is replaced by Re[b], whose principal value is the
 * expression's.  A genuine tiny imaginary part reads the same at two
 * successive precisions and is ZT_CUT_NONE: the computed value is already the
 * principal one, on its own side of the cut, and is kept.  Anything else is
 * ZT_CUT_AMBIGUOUS, a point no precision resolves, re-drawn on a FALSE.
 *
 * The stability test, not a size threshold, is what separates the two: a
 * genuine part can be arbitrarily small.  At x = -0.333 + 17.83 I the radicand
 * -2 + E^x^2 has Im = 6.3*10^-139 (2^-458 relative), below any fixed gap; read
 * as noise and snapped onto the cut, it moved the point onto a removable
 * singularity of the residual (a Log argument 72 + 6 Y r^2 + Y r^5 that
 * vanishes with E^x^2 there), and the correct antiderivative of
 * x (-2 + E^x^2)^(1/3) + ... was rejected by PossibleZeroQ.
 *
 * Replacing rather than re-drawing matters: on a whole real interval (Cot < 0
 * above) every point is such a point, and a residual wrong only there --
 * Sqrt[Cot] Sqrt[Tan] - 1 = -2 where Tan < 0, with both radicands in exp form
 * -- was invisible, read TRUE by correlated noise or by re-drawing out of the
 * interval.  A b computed as a REAL (no Complex head, as for (1 - x)/(1 + x))
 * never qualifies: its principal value is already the computed one. */
enum { ZT_CUT_NONE, ZT_CUT_REAL, ZT_CUT_AMBIGUOUS };
/* two reads of a genuine normal component agree to this many bits */
#define ZT_CUT_STABLE_BITS 8.0

/* Which line a function's cuts lie on.  ZT_AXIS_REAL: Log, the radicals and
 * ArcSin / ArcCos / ArcTanh / ArcCoth / ArcCosh / ArcSec / ArcCsc / ArcSech
 * (cuts on the real axis: the side is the sign of Im).  ZT_AXIS_IMAG: ArcTan /
 * ArcCot / ArcSinh / ArcCsch (cuts on the imaginary axis: the side is the sign
 * of Re).  Every one of them must be snapped, not only Log and the radicals:
 * noise in a shared subexpression (Sqrt[-q] reads eps + 1.94 I) moves ArcTan[s]
 * and Log[1 + I s] across their cuts TOGETHER, and the residual stays
 * consistent; snapping one and not the other reads D[F] - f for
 * F = Integrate[ArcTan[Sqrt[x]], x] as Pi at every x < -1. */
enum { ZT_AXIS_REAL, ZT_AXIS_IMAG };

/* b read at `bits` against its cut line: ZT_READ_CPLX with *rel = log2 of
 * |component normal to the line| / |component along it| (-INFINITY for a zero
 * normal component) when the value is complex and, for a Log / radical base
 * (`neg`), on the negative real side; ZT_READ_ON when the value is real (no
 * Complex head) and on the cut line itself; ZT_READ_OFF otherwise (the
 * positive half-line of a `neg` base, an unreadable value). */
enum { ZT_READ_OFF, ZT_READ_CPLX, ZT_READ_ON };
static int zt_cut_read(const Expr* b, long bits, int axis, bool neg, double* rel) {
    Expr* v = numericalize_at(b, bits);
    Expr* re = NULL; Expr* im = NULL;
    double r = 0.0, l2t = 0.0, l2n = 0.0;
    int st = ZT_READ_OFF;
    if (v && is_complex(v, &re, &im)) {
        Expr* tang = axis == ZT_AXIS_REAL ? re : im;
        Expr* norm = axis == ZT_AXIS_REAL ? im : re;
        if (expr_log2_abs(tang, &l2t) && isfinite(l2t) && expr_log2_abs(norm, &l2n) &&
            (!neg || (expr_signed_double(re, &r) && r < 0.0))) {
            *rel = l2n - l2t;
            st = ZT_READ_CPLX;
        }
    } else if (v && expr_signed_double(v, &r) && axis == ZT_AXIS_REAL && (!neg || r < 0.0)) {
        st = ZT_READ_ON;
    }
    if (v) expr_free(v);
    return st;
}

/* The machine pre-read: is b plainly off its cut line (or real-computed on
 * the real axis, already its principal value)?  A value read in doubles that is
 * more than 2^-30 (relative) from the line cannot be rounding noise on it, so
 * the 200-bit read is skipped -- an answer with ~200 cut functions paid it at
 * every point (cM-4-306's check, 0.57 s -> 0.85 s).  A failed or non-finite
 * read decides nothing. */
static bool zt_plainly_off_cut(const Expr* b, int axis, bool neg) {
    Expr* v = numericalize_at(b, 53);
    if (!v) return false;
    Expr* re = NULL; Expr* im = NULL;
    double r = 0.0, i = 0.0;
    bool off = false;
    if (is_complex(v, &re, &im)) {
        if (expr_signed_double(re, &r) && expr_signed_double(im, &i) && isfinite(r) && isfinite(i)) {
            double tang = fabs(axis == ZT_AXIS_REAL ? r : i);
            double norm = fabs(axis == ZT_AXIS_REAL ? i : r);
            off = norm > ldexp(tang, -30) || (neg && r > 0.0);
        }
    } else if (expr_signed_double(v, &r) && isfinite(r)) {
        /* a real machine value says nothing about the noise the MPFR rungs
         * will carry (1 + I Sqrt[-3.77] is exactly -0.94 in doubles, complex
         * at 200 bits): it is off only a half-line it is not on, or off an
         * imaginary-axis cut */
        off = (neg && r > 0.0) || (axis == ZT_AXIS_IMAG && r != 0.0);
    }
    expr_free(v);
    return off;
}

static int zt_cut_class_exact(const Expr* b, int axis, bool neg);

/* The class of base b of the sample tree.  The machine pre-read is taken on b
 * itself -- its machine reals are the doubles the exact twin's dyadic
 * rationals convert back to, so the read is the same -- and only a base that
 * is not plainly off its cut is made exact (zt_exactify_reals) for the MPFR
 * reads.  Exactifying the whole sample tree first cost more than evaluating
 * it: a 10k-leaf residual at a complex point spent 2.8 ms of 5 ms on it,
 * where its one or two distinct radicands were all plainly off their cuts. */
static int zt_cut_class(const Expr* b, int axis, bool neg) {
    if (!b || b->type != EXPR_FUNCTION) return ZT_CUT_NONE;
    if (zt_plainly_off_cut(b, axis, neg)) return ZT_CUT_NONE;
    Expr* ex = zt_exactify_reals(b);
    int c = zt_cut_class_exact(ex ? ex : b, axis, neg);
    if (ex) expr_free(ex);
    return c;
}

/* zt_cut_class past the machine pre-read, on the exact base b. */
static int zt_cut_class_exact(const Expr* b, int axis, bool neg) {
    double prev = 0.0;
    if (zt_cut_read(b, 200, axis, neg, &prev) != ZT_READ_CPLX || prev >= -150.0)
        return ZT_CUT_NONE;
    /* Rounding noise falls with the precision, by at least half the bits
     * added; a genuine component, however small, reads the same twice. */
    long bits = 200;
    for (long nb = 400; nb <= 800; nb *= 2) {
        double rel = 0.0;
        int st = zt_cut_read(b, nb, axis, neg, &rel);
        /* exact on the line (no Complex head, or a zero normal component) */
        if (st == ZT_READ_ON || (st == ZT_READ_CPLX && rel == -INFINITY)) return ZT_CUT_REAL;
        if (st != ZT_READ_CPLX) return ZT_CUT_AMBIGUOUS;
        if (isfinite(prev) && fabs(rel - prev) <= ZT_CUT_STABLE_BITS) return ZT_CUT_NONE;
        /* a fall short of the noise rate is neither noise nor a settled value
         * (an exact zero at the rung below is no baseline: compare onward) */
        if (isfinite(prev) && rel > prev - (double)((nb - bits) / 2)) return ZT_CUT_AMBIGUOUS;
        prev = rel;
        bits = nb;
    }
    /* fell at the noise rate twice, to the noise floor of the top read */
    return prev < -(double)(bits - 60) ? ZT_CUT_REAL : ZT_CUT_AMBIGUOUS;
}

/* The argument of a function with a branch cut (a Log or a non-integer Power
 * base, or an inverse trig / hyperbolic argument), else NULL; *axis is the
 * line its cuts lie on, *neg whether only the negative half of it counts. */
static const Expr* zt_cut_base(const Expr* e, int* axis, bool* neg) {
    if (!e || e->type != EXPR_FUNCTION) return NULL;
    const Expr* h = e->data.function.head;
    size_t n = e->data.function.arg_count;
    if (!h || h->type != EXPR_SYMBOL) return NULL;
    const char* hn = h->data.symbol.name;
    *axis = ZT_AXIS_REAL; *neg = false;
    if (hn == SYM_Log && n == 1) { *neg = true; return e->data.function.args[0]; }
    if (hn == SYM_Power && n == 2) {
        const Expr* p = e->data.function.args[1];
        if (p->type == EXPR_INTEGER || p->type == EXPR_BIGINT) return NULL;
        /* a machine exponent of integer value is an Integer once made exact */
        if (p->type == EXPR_REAL && isfinite(p->data.real) && p->data.real == floor(p->data.real))
            return NULL;
        *neg = true;
        return e->data.function.args[0];
    }
    if (n != 1) return NULL;
    if (hn == SYM_ArcSin || hn == SYM_ArcCos || hn == SYM_ArcTanh || hn == SYM_ArcCoth ||
        hn == SYM_ArcCosh || hn == SYM_ArcSec || hn == SYM_ArcCsc || hn == SYM_ArcSech)
        return e->data.function.args[0];
    if (hn == SYM_ArcTan || hn == SYM_ArcCot || hn == SYM_ArcSinh || hn == SYM_ArcCsch) {
        *axis = ZT_AXIS_IMAG;
        return e->data.function.args[0];
    }
    return NULL;
}

/* A real radicand can be computed through complex arithmetic at a real point
 * in two ways: through a complex constant (I, Complex[..]), or through a cut
 * function INSIDE another cut function's base -- Sqrt[x - 1] Sqrt[x + 1] is
 * real at x < -1 (it is -Sqrt[x^2 - 1]) but is the product of two imaginary
 * MPFR square roots whose real parts are rounding noise of either sign, so
 * Log[x + Sqrt[x - 1] Sqrt[x + 1]] read +I Pi at 200 bits and -I Pi at 500,
 * and PossibleZeroQ rejected a correct antiderivative of ArcCosh[x]/Sqrt[x^2 - 1]
 * (Bronstein ED-1, for one sample stream in 30).  *cplx is set for either;
 * only a tree with a Log or a radical has a cut (*cut).  Without a nested cut
 * function and without a complex constant, every cut base at a real point is
 * computed in real arithmetic, so the gate keeps the 200-bit radicand reads
 * off those points.  `inside`: e lies in the base of an enclosing cut head. */
static void zt_cut_scan_in(const Expr* e, bool* cplx, bool* cut, bool inside) {
    if (!e) return;
    if (e->type == EXPR_SYMBOL) { if (e->data.symbol.name == SYM_I) *cplx = true; return; }
    if (e->type != EXPR_FUNCTION) return;
    const Expr* h = e->data.function.head;
    if (h && h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Complex) *cplx = true;
    int ax; bool ng;
    const Expr* base = zt_cut_base(e, &ax, &ng);
    if (base) {
        *cut = true;
        if (inside) *cplx = true;              /* a cut function in a cut base */
    }
    for (size_t i = 0; i < e->data.function.arg_count && !(*cplx && *cut); i++) {
        const Expr* a = e->data.function.args[i];
        zt_cut_scan_in(a, cplx, cut, inside || a == base);
    }
}

static void zt_cut_scan(const Expr* e, bool* cplx, bool* cut) {
    zt_cut_scan_in(e, cplx, cut, false);
}

/* The cut classes already read at one sample point, keyed by the exact base.
 * zt_cut_class is a function of the base alone (its value at the point, read
 * at fixed precisions), so a base that recurs -- a derivative residual repeats
 * (1 - Sin[lambda x])^(a/(2 lambda)) and its siblings dozens of times -- is
 * classified once: the same verdict, one machine pre-read (and at most one
 * 200/400/800-bit read) instead of one per copy. */
typedef struct { const Expr** keys; uint64_t* hash; int* cls; size_t n, cap; } ZtCutMemo;

static int zt_cut_class_memo(ZtCutMemo* m, const Expr* b, int axis, bool neg) {
    if (!m || !b || b->type != EXPR_FUNCTION) return zt_cut_class(b, axis, neg);
    /* the class depends on (b, axis, neg): fold the two flags into the key */
    uint64_t h = expr_hash(b) ^ ((uint64_t)(axis * 2 + (neg ? 1 : 0)) * UINT64_C(0x9E3779B97F4A7C15));
    for (size_t i = 0; i < m->n; ++i)
        if (m->hash[i] == h && expr_eq((Expr*)m->keys[i], (Expr*)b)) return m->cls[i];
    int c = zt_cut_class(b, axis, neg);
    if (m->n == m->cap) {
        size_t nc = m->cap ? 2 * m->cap : 16;
        const Expr** nk = realloc((void*)m->keys, nc * sizeof(*nk));
        if (!nk) return c;
        m->keys = nk;
        uint64_t* nh = realloc(m->hash, nc * sizeof(*nh));
        if (!nh) return c;
        m->hash = nh;
        int* ncl = realloc(m->cls, nc * sizeof(*ncl));
        if (!ncl) return c;
        m->cls = ncl;
        m->cap = nc;
    }
    m->keys[m->n] = b; m->hash[m->n] = h; m->cls[m->n] = c; m->n++;
    return c;
}

/* The sample tree e with every base b whose EXACT twin (b with its machine
 * reals made exact) is ZT_CUT_REAL replaced by Re[b], inner ones first; NULL
 * when nothing changed.  The class is read on the exact twin, where rounding
 * noise falls with the precision (zt_cut_class); the rewrite goes on e, so
 * every other node reads as it did -- at the exact point the evaluation
 * differs elsewhere too (Sqrt[-q] picks up real-part noise that moves ArcTan
 * across its cut on the imaginary axis).  An outer base is classified on its
 * own unsnapped subtree.  *amb is set when a ZT_CUT_AMBIGUOUS base was met. */
static Expr* zt_snap_cuts(const Expr* e, bool* amb, ZtCutMemo* memo) {
    if (!e || e->type != EXPR_FUNCTION) return NULL;
    size_t n = e->data.function.arg_count;
    Expr** args = NULL;
    for (size_t i = 0; i < n; i++) {
        Expr* a = zt_snap_cuts(e->data.function.args[i], amb, memo);
        if (!a) continue;
        if (!args) {
            args = malloc(sizeof(Expr*) * n);
            for (size_t j = 0; j < n; j++) args[j] = NULL;
        }
        args[i] = a;
    }
    int axis = ZT_AXIS_REAL;
    bool neg = false;
    const Expr* b = zt_cut_base(e, &axis, &neg);
    int c = b ? zt_cut_class_memo(memo, b, axis, neg) : ZT_CUT_NONE;
    if (c == ZT_CUT_AMBIGUOUS) *amb = true;
    if (!args && c != ZT_CUT_REAL) return NULL;
    Expr** out = malloc(sizeof(Expr*) * n);
    for (size_t i = 0; i < n; i++)
        out[i] = (args && args[i]) ? args[i] : expr_copy((Expr*)e->data.function.args[i]);
    free(args);
    if (c == ZT_CUT_REAL) {
        /* b -> Re[b] onto the real axis, b -> I Im[b] onto the imaginary one */
        Expr** rb = malloc(sizeof(Expr*));
        rb[0] = out[0];
        Expr* proj = expr_new_function(expr_new_symbol(axis == ZT_AXIS_REAL ? SYM_Re : SYM_Im), rb, 1);
        free(rb);
        if (axis == ZT_AXIS_IMAG) {
            Expr** tm = malloc(2 * sizeof(Expr*));
            tm[0] = expr_new_symbol(SYM_I);
            tm[1] = proj;
            proj = expr_new_function(expr_new_symbol(SYM_Times), tm, 2);
            free(tm);
        }
        out[0] = proj;
    }
    Expr* r = expr_new_function(expr_copy(e->data.function.head), out, n);
    free(out);
    return r;
}
#endif


static ZeroTestResult zt_point_verdict(const Expr* sub, bool screen, bool* out_overflow) {
#ifdef USE_MPFR
    bool cplx = false, cut = false;
    zt_cut_scan(sub, &cplx, &cut);
    if (cplx && cut) {
        /* the cut class of a radicand is read on the EXACT point (zt_cut_class):
         * a machine-real coordinate stays a machine number under N, so the
         * 200-bit reading of the radicand would carry machine noise (2^-53,
         * not 2^-190) and the cut would go unseen */
        bool amb = false;
        ZtCutMemo memo = { NULL, NULL, NULL, 0, 0 };
        Expr* snapped = zt_snap_cuts(sub, &amb, &memo);
        free((void*)memo.keys); free(memo.hash); free(memo.cls);
        ZeroTestResult r = zt_point_verdict_raw(snapped ? snapped : sub, screen, out_overflow);
        if (snapped) expr_free(snapped);
        /* a non-zero reading through an unresolvable cut is no evidence:
         * re-draw, like an out-of-range coordinate */
        if (amb && r == ZERO_TEST_FALSE && out_overflow) {
            *out_overflow = true;
            return ZERO_TEST_UNKNOWN;
        }
        return r;
    }
#endif
    return zt_point_verdict_raw(sub, screen, out_overflow);
}

static ZeroTestResult zt_point_verdict_raw(const Expr* sub, bool screen, bool* out_overflow) {
    ZeroTestResult r = decide_structural(sub);
    if (r == ZERO_TEST_UNKNOWN) {
        if (screen) {
            r = screen_point(sub, out_overflow);
            /* a point flagged for re-draw (overflow / unresolvable cancellation)
             * goes back to the sampler; only an unreduced one climbs the ladder */
            if (r == ZERO_TEST_UNKNOWN && !(out_overflow && *out_overflow))
                r = decide_numeric(sub, out_overflow);
        } else {
            r = decide_numeric(sub, out_overflow);
        }
        r = zt_range_guard(sub, r, out_overflow);
    }
    return r;
}

/* One Stage-3 trial: draw a fresh value for every free symbol, substitute it
 * into `e`, and return that point's verdict.
 *
 * Substitution is structural (no evaluation): the Mathilda evaluator would
 * eagerly numericalize, collapsing the top-level Plus into a single Complex
 * residue and discarding the operand magnitudes decide_numeric relies on for
 * its cancellation threshold. The structural shape (Plus / Times / Sin / ...)
 * is preserved through substitute_symbols and numericalized per rung.
 *
 *   - screen == true : machine precision only (screen_point). Cheap; rejects
 *     points that are OBVIOUSLY non-zero at this point. If machine precision
 *     cannot reduce the point at all (UNKNOWN), fall back to the full ladder so
 *     the point is still classified rather than silently passing the screen.
 *   - screen == false: climb the full precision ladder (decide_numeric) to
 *     reject cancellation-hidden small non-zeros. */
static ZeroTestResult sz_trial(const Expr* e, const char** syms,
                               const SampleSpec* specs, size_t nsyms,
                               bool screen, int num_bits, bool* out_overflow,
                               const Expr** conform_facts, size_t nconform,
                               bool* out_skip) {
    if (out_overflow) *out_overflow = false;
    if (out_skip) *out_skip = false;
    Expr** vals = malloc(sizeof(Expr*) * nsyms);

    /* Draw an assignment. When coupling facts are present (nconform > 0),
     * REJECT and re-draw any assignment outside the assumed region so only
     * conforming points are ever tested — this is what lets the per-symbol
     * sampler honour a cross-variable constraint such as x > y. When
     * nconform == 0 this draws exactly once, consuming the RNG stream
     * byte-for-byte as before (no behavioural change for non-coupling inputs). */
    int tries = 0;
    for (;;) {
        for (size_t i = 0; i < nsyms; ++i) {
            g_zt_sym_index = (int)i;
            vals[i] = sample_random_value_spec(&specs[i], num_bits);
        }
        if (nconform == 0 ||
            assignment_conforms(conform_facts, nconform, syms, vals, nsyms))
            break;
        for (size_t i = 0; i < nsyms; ++i) expr_free(vals[i]);
        if (++tries >= ZT_CONFORM_MAX_TRIES) {
            free(vals);
            if (out_skip) *out_skip = true;   /* region unreachable: skip point */
            return ZERO_TEST_UNKNOWN;
        }
    }

    /* The point is the sampler's, not the user's: a diagnostic raised while
     * evaluating the expression there (Greater::nord from a real-only
     * comparison at a complex point, a 1/0 at a pole the draw happened to
     * hit) is sampling noise.  It is neither printed nor seen by an enclosing
     * Check[] -- otherwise Check[Integrate[...], fired] fires on the
     * integrator's own verification. */
    unsigned long fired0 = mth_msg_fired_count();
    mth_msg_suppress_push();
    Expr* sub = substitute_symbols(e, syms, vals, nsyms);

    ZeroTestResult r = ZERO_TEST_UNKNOWN;
    if (sub) {
        r = zt_point_verdict(sub, screen, out_overflow);
        expr_free(sub);
    }
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired0);

    for (size_t i = 0; i < nsyms; ++i) expr_free(vals[i]);
    free(vals);
    return r;
}

/* Salt mixed into the structural-hash seed so the sample distribution can be
 * re-tuned later (bump the salt) without colliding with any cached behaviour. */
#define ZT_SEED_SALT 0x5A3D9E1Bull

/* True if `op` denotes a single symbol's real value or its Re/Im channel: a
 * bare symbol, or Re[sym] / Im[sym] with sym a bare symbol. These are exactly
 * the operands extract_spec can fold into a per-symbol SampleSpec. */
static bool is_single_symbol_operand(const Expr* op) {
    if (!op) return false;
    if (op->type == EXPR_SYMBOL) return true;
    if (op->type == EXPR_FUNCTION && op->data.function.head &&
        op->data.function.head->type == EXPR_SYMBOL &&
        (op->data.function.head->data.symbol.name == SYM_Re ||
         op->data.function.head->data.symbol.name == SYM_Im) &&
        op->data.function.arg_count == 1 &&
        op->data.function.args[0] &&
        op->data.function.args[0]->type == EXPR_SYMBOL)
        return true;
    return false;
}

/* A ctx fact under which a sampler FALSE stays SOUND. The per-symbol sampler
 * (extract_spec) can only draw from single-variable regions, so it silently
 * ignores any fact that couples variables or constrains a compound. When such
 * a fact is present, an unconstrained draw may land at a point the assumptions
 * EXCLUDE, and a "found a non-zero point" FALSE is then unsound (this is the
 * a==b / a-b==0 bug: the sampler drew independent a,b, saw a-b!=0, and wrongly
 * returned FALSE). A fact keeps FALSE sound iff it is:
 *   - True / an opaque symbol            (no restriction),
 *   - Unequal[...]                       (excludes only a measure-zero set),
 *   - Element[single-symbol, Dom], or Element[_, Reals/Rationals/Algebraics/
 *     Complexes]                         (folded, or never excludes a draw),
 *   - a binary relation (>,>=,<,<=,==) with a single-symbol channel on one
 *     side and a numeric literal on the other  (folded into the channel), or
 *   - Inequality[num, op, single-symbol, op, num]  (folded).
 * Everything else — a coupling equality, an Equal/relation on a compound, a
 * discrete-domain membership of a compound, Or/Implies/Not/Xor — restricts the
 * space in a way the sampler cannot honour. TRUE is unaffected: an expression
 * that samples zero everywhere is zero on any sub-region too. */
static bool fact_keeps_false_sound(const Expr* f) {
    if (!f) return true;
    if (f->type != EXPR_FUNCTION || !f->data.function.head ||
        f->data.function.head->type != EXPR_SYMBOL) return true;
    const char* h = f->data.function.head->data.symbol.name;
    size_t argc = f->data.function.arg_count;

    if (h == SYM_Unequal) return true;

    if (h == SYM_Element && argc == 2) {
        const Expr* x = f->data.function.args[0];
        const Expr* d = f->data.function.args[1];
        if (is_single_symbol_operand(x)) return true;
        if (d && d->type == EXPR_SYMBOL) {
            const char* dn = d->data.symbol.name;
            if (dn == SYM_Reals || dn == SYM_Rationals ||
                dn == SYM_Algebraics || dn == SYM_Complexes)
                return true;   /* dense in the sampled space: never excludes */
        }
        return false;          /* Element[compound, discrete] restricts */
    }

    /* A single-symbol inequality (x > 0, a < s < b) is folded into the per-symbol
     * SampleSpec, so FALSE is sound. A COUPLING inequality (a > b) is NOT folded,
     * but it is not downgraded here either: decide_schwartz_zippel_core
     * rejection-samples it into its feasible region (conform_facts), so the draws
     * lie INSIDE the region and FALSE stays sound. (The earlier rationale — "an
     * inequality is full-measure, so identically-zero = zero-everywhere" — was
     * WRONG for a piecewise head like Max[x,y], which is a different function off
     * the region; the sampler must actually be confined to the region, which it
     * now is.) Only EQUALITY drops to a measure-zero variety the sampler cannot
     * hit, so a coupling equality is downgraded below. */
    if ((h == SYM_Greater || h == SYM_GreaterEqual || h == SYM_Less ||
         h == SYM_LessEqual) && argc == 2) return true;
    if (h == SYM_Inequality) return true;

    /* Equality restricts to a lower-dimensional variety where an expression can
     * be identically zero yet generically non-zero (a-b on a==b). Trust FALSE
     * only when extract_spec pins and samples the exact point: a single-symbol
     * channel == numeric literal. A coupling/compound equality is downgraded. */
    if (h == SYM_Equal && argc == 2) {
        const Expr* a = f->data.function.args[0];
        const Expr* b = f->data.function.args[1];
        double d;
        if (is_single_symbol_operand(a) && bound_to_double(b, &d)) return true;
        if (is_single_symbol_operand(b) && bound_to_double(a, &d)) return true;
        return false;          /* a==b, a-b==0, f[..]==g[..] restrict to a variety */
    }

    return false;              /* Or / Implies / Not / Xor / ... downgrade */
}

/* True if `e` contains any free symbol present in `set`. */
static bool expr_shares_symbol(const Expr* e, const SymPtrSet* set) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return sps_contains(set, e->data.symbol.name);
    if (e->type == EXPR_FUNCTION) {
        if (expr_shares_symbol(e->data.function.head, set)) return true;
        for (size_t i = 0; i < e->data.function.arg_count; ++i)
            if (expr_shares_symbol(e->data.function.args[i], set)) return true;
    }
    return false;
}

/* A TimeConstrained deadline (or an interrupt) has passed: the sampler stops
 * between trials and answers UNKNOWN, which the aborting evaluator discards.
 * The caller's evaluate() calls already return Abort[] by then, but the
 * sampler discards those and pays each trial's C work (exactifying the point,
 * numericalizing the residue) regardless -- up to ~2000 screen points of it.
 * Running on past the deadline for TimeConstrained's 50 ms grace makes the
 * backstop longjmp out from under every frame in between, whose cleanup never
 * runs: each Module local of an enclosing .m method (the ParallelMixed probes
 * of FunctionExpand's hrep search) then stayed interned for the session, a
 * different number per run since where the CPU budget lands varies.  So poll,
 * record the timeout without jumping (tc_note_deadline) and return. */
static bool zt_out_of_time(void) {
    if (!tc_deadline_passed()) return false;
    tc_note_deadline();
    return true;
}

/* Run one Stage-3 trial through the overflow-shell ladder. If the drawn point
 * numericalizes OUT OF RANGE (a symbol-dependent exponent drove E/Gamma/… past
 * the IEEE/MPFR range to +/-Inf, or two independently-overflowing subterms gave a
 * NaN — evaluate_rung sets *overflow), re-draw the SAME trial from a successively
 * smaller |value| shell so the point falls back into range and becomes
 * informative. Returns the first DECISIVE (FALSE/TRUE) or non-overflow UNKNOWN
 * (genuine symbolic residue / Indeterminate — left to the caller to abort on,
 * exactly as before this fix) verdict; if EVERY shell was re-drawable, returns
 * UNKNOWN with *overflow == true so the caller can SKIP the uninformative point
 * instead of aborting the whole test. Re-drawn points are the IEEE-overflow class
 * AND a numeric-function-head magnitude decline (residue_is_numeric_decline, e.g.
 * N[PolyLog[2, z]] for large |z| — #4); a genuinely symbolic residue (undefined head) is NOT
 * re-drawn, so the sampler's behaviour (and its draw stream) on inputs that are
 * neither out-of-range nor declined is byte-for-byte unchanged. */
static ZeroTestResult sz_trial_shelled(const Expr* e, const char** syms,
                                       const SampleSpec* specs, size_t nsyms,
                                       bool screen, bool* overflow,
                                       const Expr** conform_facts, size_t nconform,
                                       bool* skip) {
    ZeroTestResult r = ZERO_TEST_UNKNOWN;
    for (int s = 0; s < ZT_OVERFLOW_SHELL_LEN; ++s) {
        *overflow = false;
        if (skip) *skip = false;
        g_zt_redraw_ok = s + 1 < ZT_OVERFLOW_SHELL_LEN;
        r = sz_trial(e, syms, specs, nsyms, screen,
                     ZT_OVERFLOW_SHELL_BITS[s], overflow,
                     conform_facts, nconform, skip);
        if (skip && *skip) return r;   /* region unreachable: smaller shells can't help */
        if (!(r == ZERO_TEST_UNKNOWN && *overflow)) { g_zt_redraw_ok = false; return r; }
    }
    g_zt_redraw_ok = false;
    return r;   /* all shells overflowed: UNKNOWN, *overflow == true */
}

/* ------------------------------------------------------------------
 * Verdict memo for the sampled decisions (issue #210).
 *
 * A sampled verdict is a deterministic function of its inputs -- the points are
 * seeded from expr_hash(e) -- so a repeated question can be answered from a
 * memo instead of re-drawing and re-evaluating every point (Rubi's EqQ asks the
 * same zero test many times per integral; the reference implementation answers
 * a repeat from its system cache).
 *
 * WHAT A VERDICT READS, and how each input is covered:
 *   - e itself: the key is expr_hash(e), confirmed by expr_eq.
 *   - the assumption facts (ctx): hashed into the key, confirmed fact by fact
 *     (count, order and the inconsistent flag included).
 *   - the symbol table: which symbols are free (collect_free skips a symbol
 *     with an OwnValue) and how every point evaluates (DownValues, UpValues,
 *     attributes, $Assumptions, $MaxExtraPrecision and every other setting the
 *     numeric code reads through a symbol).  Every such change bumps the
 *     evaluator's clock (eval_clock_get: Set/SetDelayed, Clear, attributes,
 *     Block's swap and restore), so an entry is valid only under the clock it
 *     was stored at.  This is the conservative choice: a loop that rebinds an
 *     iterator, or a Module local, also invalidates it -- a missed hit costs a
 *     re-decision, a stale hit would be a wrong answer.
 *   - the sampler's own schedule globals (g_zt_sign_pattern, ..., redraw_ok):
 *     the memo is used only when they hold their idle values, i.e. not for a
 *     decision nested inside another one's point evaluation.
 *   - C flags that change how a point evaluates without a clock bump
 *     (Integrate's no-special / no-hypergeometric modes, DSolve's inert
 *     linear-factor mode, the numeric boundary probe's underflow deferral): the
 *     memo is bypassed while any is set.
 *   - a TimeConstrained / MemoryConstrained / Abort that cut the decision
 *     short, or a message that escaped it: such a verdict is not stored (only
 *     a clean, complete TRUE or FALSE is).
 * MATHILDA_PZQ_NO_MEMO=1 turns the memo off, for diffing verdicts.
 * ------------------------------------------------------------------ */
/* Declared in calculus/integrate.h and calculus/dsolve_common.h, which this
 * file does not otherwise need. */
extern int g_integrate_no_special;
extern int g_integrate_no_hypergeometric;
extern int g_linfac_inert_active;

#define ZT_MEMO_SIZE 256                      /* power of two */
typedef struct {
    uint64_t       key;                       /* expr_hash(e) mixed with the facts' hashes */
    uint64_t       clock;                     /* eval_clock_get() the verdict holds under */
    Expr*          e;                         /* owned (refcount) copy; NULL = empty slot */
    Expr**         facts;                     /* owned copies of ctx->facts */
    size_t         nfacts;
    bool           inconsistent;
    ZeroTestResult verdict;
} ZtMemoEntry;
static ZtMemoEntry g_zt_memo[ZT_MEMO_SIZE];
static uint64_t g_zt_memo_hits = 0, g_zt_memo_misses = 0;
static int g_zt_memo_state = -1;              /* -1 unread, 0 off, 1 on */

static bool zt_memo_enabled(void) {
    if (g_zt_memo_state < 0) {
        const char* s = getenv("MATHILDA_PZQ_NO_MEMO");
        g_zt_memo_state = (s && *s && *s != '0') ? 0 : 1;
    }
    return g_zt_memo_state == 1;
}

/* True when nothing outside (e, ctx, symbol table) can steer this decision. */
static bool zt_memo_context_clean(void) {
    return zt_memo_enabled() &&
           g_zt_sign_pattern == -1 && g_zt_sign_bits == 30 &&
           g_zt_cplx_real == -1 && g_zt_cplx_band == -1 &&
           g_zt_cplx_re_band == -1 && g_zt_cplx_im_band == -1 &&
           !g_zt_redraw_ok &&
           g_integrate_no_special == 0 && g_integrate_no_hypergeometric == 0 &&
           g_linfac_inert_active == 0 && !numeric_unfl_deferred() &&
           !tc_deadline_passed() && !eval_abort_raised();
}

static uint64_t zt_memo_key(const Expr* e, const AssumeCtx* ctx) {
    uint64_t k = expr_hash(e);
    if (ctx) {
        k ^= 0x632BE59BD9B4E019ULL * ((uint64_t)ctx->count + 1);
        for (size_t i = 0; i < ctx->count; ++i)
            k = (k ^ expr_hash(ctx->facts[i])) * 0x100000001B3ULL;
        if (ctx->inconsistent) k ^= 0x9E3779B97F4A7C15ULL;
    }
    return k;
}

static ZtMemoEntry* zt_memo_slot(uint64_t key) {
    return &g_zt_memo[(key * 0x9E3779B97F4A7C15ULL) >> 56 & (ZT_MEMO_SIZE - 1)];
}

static bool zt_memo_lookup(uint64_t key, const Expr* e, const AssumeCtx* ctx,
                           ZeroTestResult* out) {
    ZtMemoEntry* m = zt_memo_slot(key);
    size_t nf = ctx ? ctx->count : 0;
    if (!m->e || m->key != key || m->clock != eval_clock_get() || m->nfacts != nf ||
        m->inconsistent != (ctx ? ctx->inconsistent : false))
        return false;
    if (!expr_eq(m->e, e)) return false;
    for (size_t i = 0; i < nf; ++i)
        if (!expr_eq(m->facts[i], ctx->facts[i])) return false;
    *out = m->verdict;
    return true;
}

/* Build the entry's owned copies first, then install them with plain stores
 * and release the displaced ones (frees are never a TimeConstrained safe
 * point), so a timeout jump cannot leave a slot half-written. */
static void zt_memo_store(uint64_t key, uint64_t clock, const Expr* e,
                          const AssumeCtx* ctx, ZeroTestResult verdict) {
    size_t nf = ctx ? ctx->count : 0;
    Expr** facts = NULL;
    if (nf) {
        facts = malloc(sizeof(Expr*) * nf);
        if (!facts) return;
        for (size_t i = 0; i < nf; ++i) facts[i] = expr_copy(ctx->facts[i]);
    }
    Expr* ec = expr_copy((Expr*)e);
    ZtMemoEntry* m = zt_memo_slot(key);
    Expr* old_e = m->e;
    Expr** old_facts = m->facts;
    size_t old_nf = m->nfacts;
    m->e = ec;
    m->facts = facts;
    m->nfacts = nf;
    m->inconsistent = ctx ? ctx->inconsistent : false;
    m->key = key;
    m->clock = clock;
    m->verdict = verdict;
    if (old_e) expr_free(old_e);
    for (size_t i = 0; i < old_nf; ++i) expr_free(old_facts[i]);
    free(old_facts);
}

static ZeroTestResult decide_schwartz_zippel_run(const Expr* e, const AssumeCtx* ctx);

/* Shared engine for the plain and assumption-aware samplers, behind the
 * verdict memo above. */
static ZeroTestResult decide_schwartz_zippel_core(const Expr* e, const AssumeCtx* ctx) {
    if (!zt_memo_context_clean()) return decide_schwartz_zippel_run(e, ctx);
    uint64_t key = zt_memo_key(e, ctx);
    ZeroTestResult r;
    if (zt_memo_lookup(key, e, ctx, &r)) { g_zt_memo_hits++; return r; }
    g_zt_memo_misses++;
    uint64_t clock0 = eval_clock_get();
    unsigned long fired0 = mth_msg_fired_count();
    r = decide_schwartz_zippel_run(e, ctx);
    /* Store only a complete, clean decision: decisive, under an unchanged
     * symbol table, not cut short by a constraint or abort, and silent (a
     * memo hit emits nothing, so a decision that messaged must re-run). */
    if (r != ZERO_TEST_UNKNOWN && eval_clock_get() == clock0 &&
        mth_msg_fired_count() == fired0 && zt_memo_context_clean())
        zt_memo_store(key, clock0, e, ctx, r);
    return r;
}

/* Hits and misses of the sampled-verdict memo; for tests and profiling. */
void zero_test_memo_stats(uint64_t* hits, uint64_t* misses) {
    if (hits) *hits = g_zt_memo_hits;
    if (misses) *misses = g_zt_memo_misses;
}

/* The sampler proper.  A per-symbol SampleSpec restricts each draw to the
 * assumed region (ctx); a symbol no fact mentions is drawn over the whole
 * complex plane. */
static ZeroTestResult decide_schwartz_zippel_run(const Expr* e, const AssumeCtx* ctx) {
    SymPtrSet syms; sps_init(&syms);
    collect_free(e, &syms);
    if (syms.count == 0) {
        sps_free(&syms);
        return ZERO_TEST_UNKNOWN;
    }

    /* The domain of a free symbol.  With no assumption about it, a symbol is a
     * generic COMPLEX number: PossibleZeroQ[e] asks whether e vanishes
     * identically as a function over C, and a principal-branch expression is
     * only piecewise analytic, so a zero on the real line proves nothing off
     * it -- (x^4)^(1/4) - Sqrt[x^2] and Log[E^x] - x vanish at every real x
     * and not at x = 1/2 + I and x = 4 I; Conjugate[x] - x is the
     * non-holomorphic case of the same.  The complex draw (sample_random_value_spec, SDOM_CPLX) puts
     * half of the screen on the real line and half at banded points of every
     * quadrant, so a failure on a real-axis cut or on one side of an
     * off-axis cut is reached as well.  An assumption fact about the symbol
     * (Element[x, Reals], x > 0, Re[x] > 0, Element[x, Integers], ...) sets
     * its domain; a caller whose contract is the real line says so with
     * Element[x, Reals] (zero_test_decide_real). */
    SampleSpec* specs = malloc(sizeof(SampleSpec) * syms.count);
    if (!specs) { sps_free(&syms); return ZERO_TEST_UNKNOWN; }
    for (size_t i = 0; i < syms.count; ++i) {
        specs[i] = extract_spec(ctx, syms.items[i]);
        if (!specs[i].mentioned) {
            specs[i].domain = SDOM_CPLX;
            channel_init(&specs[i].im);
        }
    }

    /* Classify every ctx fact touching e's symbols into one of three handlings,
     * because the per-symbol SampleSpec can only express single-variable regions:
     *
     *  (a) A fact that restricts to a MEASURE-ZERO set the sampler cannot hit
     *      (a==b, a-b==0, Element[a+b,Integers], Or[...]) — !fact_keeps_false_sound.
     *      A "found a non-zero point" FALSE is then unsound, so we downgrade
     *      FALSE -> UNKNOWN (false_untrusted). TRUE stays valid.
     *
     *  (b) A DENSE relation that COUPLES >= 2 of e's free symbols (x > y, the
     *      half-space the per-symbol spec drops) and is fully groundable by the
     *      draw — collected into conform_facts[]. The draw is rejection-sampled
     *      into {fact holds} (sz_trial), so the points actually lie INSIDE the
     *      assumed region and a FALSE is sound again. This is the fix for the
     *      Max[x,y]-x under x>y class, where the old "inequalities keep FALSE
     *      sound" shortcut was WRONG: a piecewise head is a different function
     *      off the region, so sampling the whole space mis-reported it non-zero.
     *
     *  (c) A coupling dense relation that references a symbol NOT in e (cannot be
     *      grounded by the draw, e.g. x > w with w absent from e): we cannot
     *      rejection-sample it, so fall back to the sound downgrade (a).
     *
     * A single-symbol-vs-literal inequality (x > 0, a < s < b) shares < 2 of e's
     * symbols, is already folded into the SampleSpec by extract_spec, and is left
     * untouched here — so conform_facts stays empty and the draw stream is
     * byte-for-byte unchanged for every non-coupling input. */
    bool false_untrusted = false;
    const Expr** conform_facts = NULL;
    size_t nconform = 0;
    if (ctx && ctx->count) {
        conform_facts = malloc(sizeof(Expr*) * ctx->count);
        for (size_t i = 0; i < ctx->count; ++i) {
            const Expr* f = ctx->facts[i];
            if (!expr_shares_symbol(f, &syms)) continue;
            if (!fact_keeps_false_sound(f)) { false_untrusted = true; continue; }  /* (a) */
            if (f->type == EXPR_FUNCTION && f->data.function.head &&
                f->data.function.head->type == EXPR_SYMBOL &&
                is_dense_relation_head(f->data.function.head->data.symbol.name)) {
                SymPtrSet fv; sps_init(&fv);
                collect_relation_vars(f, &fv);
                size_t shared = 0; bool grounded = true;
                for (size_t k = 0; k < fv.count; ++k) {
                    if (sps_contains(&syms, fv.items[k])) shared++;
                    else grounded = false;
                }
                sps_free(&fv);
                if (shared >= 2) {
                    if (grounded && conform_facts) conform_facts[nconform++] = f;  /* (b) */
                    else false_untrusted = true;                                   /* (c) */
                }
            }
        }
    }

    /* Seed the draw stream deterministically from the input's structural hash
     * so the verdict is a pure function of the input (no run-to-run flakiness).
     * The push/pop pair leaves the user's RandomInteger/SeedRandom stream
     * exactly as it was. */
    random_push_seed(expr_hash(e) ^ ZT_SEED_SALT);

    ZeroTestResult verdict = ZERO_TEST_TRUE;

    /* Phase A — screen: many cheap machine-precision points catch
     * branch-dependent non-zeros. A single decisively non-zero point settles
     * the whole test. A RE-DRAWABLE point (an out-of-range numeric coordinate, or
     * a numeric-function-head magnitude decline such as N[PolyLog[2, z]], |z| large) carries
     * no information: it is re-drawn from a smaller shell and, failing that,
     * SKIPPED — never allowed to abort the test (which would collapse to a wrong
     * True). Only a genuinely symbolic residue / Indeterminate UNKNOWN aborts. */
    int screen_informative = 0;
    /* More free symbols, more conditions a failing region can hide behind: an
     * antiderivative wrong only where a > 0, b > 0 and x^2 < Min[a, b] is hit by
     * ~2.5% of independent draws, and 24 points missed it about half the time.
     * The screen is machine precision only, so it scales with the symbol count
     * (24 per symbol, at most 96 points). */
    int screen_n = ZT_SCREEN_SAMPLES * (syms.count > 1 ? (int)syms.count : 1);
    if (screen_n > 4 * ZT_SCREEN_SAMPLES) screen_n = 4 * ZT_SCREEN_SAMPLES;
    /* Complex domain (the antiderivative verifiers ask for validity for all
     * complex x): a failure confined to a real-axis cut lives on the real slice
     * of ONE orthant of the symbols -- an answer of ParallelMixedTower for
     * (x^4 - a b)/((d x^4 - (a d + b d - c) x^2 + a b d) Sqrt[x^2 - a] Sqrt[x^2 - b])
     * is -f on parts of x^2 < a when a, b, c, d > 0: 2 orthants of 32, ~15% of
     * their real points, so ~1 real draw per orthant missed it 3 times in 4.
     * Each orthant is visited ZT_CPLX_ORTHANT_VISITS times, every other visit
     * with the complex-domain symbols real; the real visits cycle the 4
     * magnitude bands of g_zt_cplx_band and the complex visits the 16 band
     * pairs of (Re, Im) (g_zt_cplx_re_band / _im_band), so 32 visits cover
     * each pair once.  The screen is machine precision (~0.5 ms a point).
     *
     * That full stratification (up to 7 symbols, 2048 points) is what an
     * explicit Element[x, Complexes] buys.  A symbol that is complex only by
     * default -- no assumption mentions it, the case of every internal zero
     * test -- stratifies the orthants of at most ZT_CPLX_DEFAULT_SIGN_BITS
     * symbols (at most 128 screen points, against the real-only screen's 96)
     * and draws the signs of the others at random: both halves of the plane,
     * real and complex, still meet every magnitude band. */
    int cplx_bits = -1;
    bool cplx_explicit = false;
    for (size_t i = 0; i < syms.count; ++i)
        if (specs[i].domain == SDOM_CPLX) {
            cplx_bits = 0;
            if (specs[i].mentioned) cplx_explicit = true;
        }
    if (cplx_bits >= 0) {
        int cap = cplx_explicit ? 7 : ZT_CPLX_DEFAULT_SIGN_BITS;
        cplx_bits = (int)syms.count < cap ? (int)syms.count : cap;
    }
    if (cplx_bits >= 0) {
        int n_cplx = ZT_CPLX_ORTHANT_VISITS << cplx_bits;
        if (n_cplx > ZT_CPLX_SCREEN_MAX) n_cplx = ZT_CPLX_SCREEN_MAX;
        if (n_cplx > screen_n) screen_n = n_cplx;
    }
    int saved_pattern = g_zt_sign_pattern;
    int saved_sign_bits = g_zt_sign_bits;
    int saved_cplx_real = g_zt_cplx_real;
    /* the trial bits above cplx_bits schedule the real/complex visit and its
     * bands, so they must not double as the signs of further symbols */
    if (cplx_bits >= 0) g_zt_sign_bits = cplx_bits;
    for (int trial = 0; trial < screen_n; ++trial) {
        bool overflow = false, skip = false;
        if (zt_out_of_time()) { verdict = ZERO_TEST_UNKNOWN; goto done; }
        g_zt_sign_pattern = trial;      /* orthant stratification (see zt_negative_draw) */
        if (cplx_bits >= 0) {
            g_zt_cplx_real = ((trial >> cplx_bits) & 1) == 0;
            g_zt_cplx_band = g_zt_cplx_real ? (trial >> (cplx_bits + 1)) & 3 : -1;
            g_zt_cplx_re_band = g_zt_cplx_real ? -1 : (trial >> (cplx_bits + 1)) & 3;
            g_zt_cplx_im_band = g_zt_cplx_real ? -1 : (trial >> (cplx_bits + 3)) & 3;
        }
        ZeroTestResult r = sz_trial_shelled(e, syms.items, specs, syms.count, true,
                                            &overflow, conform_facts, nconform, &skip);
        if (skip) continue;                               /* off-region unreachable: skip */
        if (r == ZERO_TEST_FALSE)   { verdict = false_untrusted ? ZERO_TEST_UNKNOWN : ZERO_TEST_FALSE; goto done; }
        if (r == ZERO_TEST_UNKNOWN) {
            if (overflow) continue;                       /* uninformative: skip */
            verdict = ZERO_TEST_UNKNOWN; goto done;       /* residue: cannot decide */
        }
        ++screen_informative;                             /* TRUE: informative zero-ish point */
    }
    g_zt_sign_pattern = saved_pattern;   /* confirm phase: random signs */
    g_zt_sign_bits = saved_sign_bits;
    g_zt_cplx_real = saved_cplx_real;
    g_zt_cplx_band = -1;
    g_zt_cplx_re_band = g_zt_cplx_im_band = -1;
    /* Every screen point overflowed out of range — no informative evidence at
     * all — so the identity cannot be affirmed: return UNKNOWN honestly. */
    if (screen_informative == 0) { verdict = ZERO_TEST_UNKNOWN; goto done; }

    /* Phase B — confirm: every screened point looked zero. Climb the full
     * ladder on a few fresh points to reject cancellation-hidden small
     * non-zeros before declaring a genuine identity. Overflow points are again
     * re-drawn / skipped; if all confirm points overflow, the screen phase has
     * already established the finite points are zero-ish, so verdict stays TRUE
     * (mirrors the MPFR-unavailable fallback in decide_numeric). */
    for (int trial = 0; trial < ZT_CONFIRM_SAMPLES; ++trial) {
        bool overflow = false, skip = false;
        if (zt_out_of_time()) { verdict = ZERO_TEST_UNKNOWN; goto done; }
        ZeroTestResult r = sz_trial_shelled(e, syms.items, specs, syms.count, false,
                                            &overflow, conform_facts, nconform, &skip);
        if (skip) continue;                               /* off-region unreachable: skip */
        /* the same downgrade as the screen: a point off a measure-zero assumed
         * set (a == b) proves nothing, so a FALSE found HERE is just as untrusted.
         * Without it PossibleZeroQ[(a - b) 10^-30 + Sin[x]^2 + Cos[x]^2 - 1, a == b]
         * passed the machine screen (the 10^-30 is below its noise floor) and the
         * full-precision confirm point reported False for an expression that is
         * zero wherever the assumption holds. */
        if (r == ZERO_TEST_FALSE)   { verdict = false_untrusted ? ZERO_TEST_UNKNOWN : ZERO_TEST_FALSE; goto done; }
        if (r == ZERO_TEST_UNKNOWN) {
            if (overflow) continue;                       /* uninformative: skip */
            verdict = ZERO_TEST_UNKNOWN; goto done;       /* residue: cannot decide */
        }
    }

done:
    g_zt_sign_pattern = saved_pattern;
    g_zt_sign_bits = saved_sign_bits;
    g_zt_cplx_real = saved_cplx_real;
    g_zt_cplx_band = -1;
    g_zt_cplx_re_band = g_zt_cplx_im_band = -1;
    random_pop_seed();
    free(specs);
    free((void*)conform_facts);
    sps_free(&syms);
    return verdict;
}

static ZeroTestResult decide_schwartz_zippel(const Expr* e) {
    return decide_schwartz_zippel_core(e, NULL);
}

static ZeroTestResult decide_schwartz_zippel_assuming(const Expr* e, const AssumeCtx* ctx) {
    return decide_schwartz_zippel_core(e, ctx);
}

/* ------------------------------------------------------------------ */
/*  Public entry points                                               */
/* ------------------------------------------------------------------ */

/* The staged decision procedure proper.  Operates on an expression already
 * put through zt_normalize_exp_kernels by the public entry point below. */
/* ------------------------------------------------------------------
 * Profiling (MATHILDA_PZQ_PROFILE=<file>).
 *
 * Every OUTERMOST zero-test decision -- the PossibleZeroQ builtin and every
 * internal caller (Simplify, Solve, Integrate, DSolve, ...) reach the engine
 * through zero_test_decide / zero_test_decide_assuming -- appends one
 * tab-separated line to <file>:
 *
 *   entry  caller  leaves  microseconds  verdict  stage  [expr]
 *
 * entry is "decide" or "assuming"; caller is the builtin whose evaluation is
 * running (eval_dispatch_head); stage is the last stage of the outermost call
 * that ran (structural, nonzero_cert, rational, trigexp, numeric, sample,
 * sample_algconst, sample_symexp, distribution); verdict is T, F or U.  With
 * MATHILDA_PZQ_PROFILE_EXPR=1 the input follows in InputForm (inputs above
 * 20000 leaves are written as "-"), so a captured corpus can be replayed;
 * MATHILDA_PZQ_PROFILE_EXPR_MIN_US=<n> writes it only for calls of at least
 * n microseconds (the slow tail), keeping a full-suite capture small.
 * Lines are written with O_APPEND semantics and flushed, so concurrent test
 * processes may share one file.  Off (one cached getenv) costs nothing.
 * ------------------------------------------------------------------ */
enum {
    ZT_ST_NONE = 0, ZT_ST_STRUCTURAL, ZT_ST_DISTRIBUTION, ZT_ST_NONZERO_CERT,
    ZT_ST_SAMPLE_ALGCONST, ZT_ST_SAMPLE_SYMEXP, ZT_ST_RATIONAL, ZT_ST_TRIGEXP,
    ZT_ST_NUMERIC, ZT_ST_SAMPLE, ZT_ST_ASSUMING
};
static const char* const zt_stage_names[] = {
    "none", "structural", "distribution", "nonzero_cert", "sample_algconst",
    "sample_symexp", "rational", "trigexp", "numeric", "sample", "assuming"
};
static int zt_prof_state = -1;     /* -1 unread, 0 off, 1 on */
static int zt_prof_expr = 0;
static double zt_prof_expr_min_us = 0.0;
static FILE* zt_prof_file = NULL;
static int zt_prof_depth = 0;      /* registered with tc_register_unwind_counter */
static int zt_prof_stage = ZT_ST_NONE;

/* Only the outermost decision's stages are recorded. */
#define ZT_STAGE(s) do { if (zt_prof_depth == 1) zt_prof_stage = (s); } while (0)

static bool zt_prof_on(void) {
    if (zt_prof_state < 0) {
        const char* path = getenv("MATHILDA_PZQ_PROFILE");
        zt_prof_state = 0;
        if (path && *path) {
            zt_prof_file = fopen(path, "a");
            if (zt_prof_file) {
                setvbuf(zt_prof_file, NULL, _IOLBF, 0);
                zt_prof_state = 1;
                const char* ex = getenv("MATHILDA_PZQ_PROFILE_EXPR");
                zt_prof_expr = ex && *ex && *ex != '0';
                const char* mn = getenv("MATHILDA_PZQ_PROFILE_EXPR_MIN_US");
                if (mn && *mn) zt_prof_expr_min_us = atof(mn);
            }
        }
    }
    return zt_prof_state == 1;
}

static void zt_prof_record(const char* entry, const Expr* e, double secs, ZeroTestResult r) {
    int64_t leaves = leaf_count_internal((Expr*)e, true);
    const char* caller = eval_dispatch_head();
    char* s = NULL;
    if (zt_prof_expr && leaves <= 20000 && secs * 1e6 >= zt_prof_expr_min_us) {
        s = expr_to_string_inputform_display((Expr*)e);
        if (s) for (char* q = s; *q; q++) if (*q == '\n' || *q == '\t' || *q == '\r') *q = ' ';
    }
    fprintf(zt_prof_file, "%s\t%s\t%lld\t%.1f\t%c\t%s%s%s\n",
            entry, caller ? caller : "-", (long long)leaves, secs * 1e6,
            r == ZERO_TEST_TRUE ? 'T' : r == ZERO_TEST_FALSE ? 'F' : 'U',
            zt_stage_names[zt_prof_stage], zt_prof_expr ? "\t" : "",
            zt_prof_expr ? (s ? s : "-") : "");
    free(s);
}

static ZeroTestResult zt_decide_unprofiled(const Expr* e);
static ZeroTestResult zt_decide_assuming_unprofiled(const Expr* e, const struct AssumeCtx* ctx);

ZeroTestResult zero_test_decide(const Expr* e) {
    if (!zt_prof_on() || zt_prof_depth > 0) {
        if (zt_prof_state == 1) zt_prof_depth++;
        ZeroTestResult r = zt_decide_unprofiled(e);
        if (zt_prof_state == 1) zt_prof_depth--;
        return r;
    }
    zt_prof_depth = 1;
    zt_prof_stage = ZT_ST_NONE;
    double t0 = mth_mono_seconds();
    ZeroTestResult r = zt_decide_unprofiled(e);
    double dt = mth_mono_seconds() - t0;
    zt_prof_depth = 0;
    zt_prof_record("decide", e, dt, r);
    return r;
}

ZeroTestResult zero_test_decide_assuming(const Expr* e, const struct AssumeCtx* ctx) {
    if (!zt_prof_on() || zt_prof_depth > 0) {
        if (zt_prof_state == 1) zt_prof_depth++;
        ZeroTestResult r = zt_decide_assuming_unprofiled(e, ctx);
        if (zt_prof_state == 1) zt_prof_depth--;
        return r;
    }
    zt_prof_depth = 1;
    zt_prof_stage = ZT_ST_ASSUMING;
    double t0 = mth_mono_seconds();
    ZeroTestResult r = zt_decide_assuming_unprofiled(e, ctx);
    double dt = mth_mono_seconds() - t0;
    zt_prof_depth = 0;
    zt_prof_record("assuming", e, dt, r);
    return r;
}

static ZeroTestResult zt_decide_core(const Expr* e) {
    ZeroTestResult r;

    ZT_STAGE(ZT_ST_STRUCTURAL);
    r = decide_structural(e);
    if (r != ZERO_TEST_UNKNOWN) return r;

    /* Stage 0a: a generalized function (DiracDelta / its derivatives /
     * HeavisideTheta).  Pointwise sampling cannot decide one -- a delta vanishes
     * at every sample, and Theta does not evaluate at a complex one -- so it is
     * decided as a distribution: sifted delta coefficients and the regular piece
     * on each interval between breakpoints, each by this zero test
     * (zero_test_distrib.c).  An unsupported shape falls through. */
    if (zt_has_distribution(e)) {
        ZT_STAGE(ZT_ST_DISTRIBUTION);
        r = zt_decide_distribution(e, zero_test_decide);
        if (r != ZERO_TEST_UNKNOWN) return r;
    }

    /* Stage 0b: a structural non-zero certificate (c * E^f and the like).  Sound
     * and unconditional, and it must run BEFORE the algebraic/symbolic-exponent
     * guards below, which route straight to Schwartz–Zippel — the sampler cannot
     * see these, since a symbol-dependent exponent overflows/underflows E at its
     * moderate range so every point reads as 0/Inf (e.g. -E^(-a x)). */
    ZT_STAGE(ZT_ST_NONZERO_CERT);
    if (provably_nonzero(e)) return ZERO_TEST_FALSE;

    /* Phase 2 (SIMPLIFY_IMPROVEMENT_PLAN): when the expression mixes free
     * symbols with an algebraic-number constant (radical / root of unity),
     * skip the Stage-1 Together ∘ Cancel — over an extension Q(α) it blows
     * up super-polynomially (cyclotomic constants are the worst case).  Go
     * straight to numeric Schwartz–Zippel sampling, which decides true
     * identities without any symbolic combination.  This loses no decision
     * power: Stage 1's only trustworthy verdict is TRUE, and the sampler
     * reaches the same TRUE for genuine identities (and FALSE for genuine
     * non-zeros), so the public PossibleZeroQ result is unchanged — only
     * the non-terminating symbolic path is avoided. */
    /* Stage 0c: visibly non-zero as a function of the free symbols (a sum of
     * distinct monomials, a sum with an isolated variable, products and powers
     * of these): one walk, before any guard routes to sampling. */
    ZT_STAGE(ZT_ST_RATIONAL);
    if (zt_visibly_nonzero_rational(e, 0)) return ZERO_TEST_FALSE;

    if (has_free_symbols(e) && expr_has_algebraic_constant(e)) {
        ZT_STAGE(ZT_ST_SAMPLE_ALGCONST);
        return decide_schwartz_zippel(e);
    }
    /* Symbolic-exponent guard (mirrors the algebraic-constant one): a x^(1-c)
     * power sends Stage-1 Together ∘ Cancel non-terminating; sample instead. */
    if (has_free_symbols(e) && expr_has_symbolic_exponent(e)) {
        ZT_STAGE(ZT_ST_SAMPLE_SYMEXP);
        return decide_schwartz_zippel(e);
    }

    ZT_STAGE(ZT_ST_RATIONAL);
    r = decide_rational(e);
    /* Trust TRUE always; trust FALSE only for the rigorous pure-rational path
     * (decide_rational returns FALSE exclusively when is_pure_rational_function
     * holds, where the Q-normalization is exact and complete). */
    if (r != ZERO_TEST_UNKNOWN) return r;

    /* Exact trig/exp kernel zero-test.  A rational function of a single kernel
     * t = E^(i x) (Sin[k x], Cos[k x], Sec[k x], …, with opaque Log/Sqrt terms
     * and parameters as independent generators) is decided by EXACT rational
     * point-evaluation on a Nullstellensatz grid — a symbolic decision, no
     * numeric sampling.  decide_rational leaves these UNKNOWN because it treats
     * every transcendental as an opaque indeterminate; this stage closes the
     * Sec^n/Csc^n and symbolic-parameter diff-back identities exactly and fast.
     * Declines (UNKNOWN → fall through) on non-single-kernel forms. */
    {
        ZT_STAGE(ZT_ST_TRIGEXP);
        TrigExpZeroResult tz = trigexp_rational_is_zero(e);
        if (tz == TRIGEXP_ZERO_TRUE)  return ZERO_TEST_TRUE;
        if (tz == TRIGEXP_ZERO_FALSE) return ZERO_TEST_FALSE;
    }

    if (!has_free_symbols(e)) {
        /* Closed-form: no re-draw is possible, so overflow is not tracked here.
         * A symbol-free overflow (e.g. E^10000) is a genuine huge value that the
         * pole path / lenient ladder already handle. */
        ZT_STAGE(ZT_ST_NUMERIC);
        r = decide_numeric(e, NULL);
        if (r != ZERO_TEST_UNKNOWN) return r;
        return ZERO_TEST_UNKNOWN;
    }

    ZT_STAGE(ZT_ST_SAMPLE);
    return decide_schwartz_zippel(e);
}

/* ------------------------------------------------------------------ *
 *  Elliptic-integral atoms: a sufficient pre-test                     *
 *                                                                     *
 *  The derivative of a Legendre-form antiderivative c(x) F(phi(x)|m)  *
 *  carries F itself only through c'(x) F, and for a correct answer    *
 *  those terms cancel identically: the residual D[r, x] - f is        *
 *  A + B1 F + B2 Pi + ... with every B_i == 0.  Sampling it pays for   *
 *  every elliptic call at every point, and a machine EllipticPi whose  *
 *  characteristic term 1 - n Sin[phi]^2 lies on the negative real      *
 *  axis (x in (-1, 3) for 1/((x - 3) Sqrt[1 + x^3])) is outside the    *
 *  domain where Carlson's duplication is valid, so Arb integrates      *
 *  numerically: ~120 ms a call at 53 bits, ten calls a point (five     *
 *  copies, each read for the value and again for the operand scale).  *
 *  PossibleZeroQ of that one residual took 8 s.                        *
 *                                                                     *
 *  So each distinct maximal elliptic call that depends on a free       *
 *  symbol is first replaced by a fresh symbol t_i, and the test is run *
 *  on e' = e[t_i] with every t_i ranging over the COMPLEX plane (the   *
 *  atoms' values are complex numbers, and an e' that vanished for real *
 *  t only would say nothing about them).  e is e' evaluated at         *
 *  t_i = the atoms, so e' == 0 implies e == 0: a TRUE settles it.      *
 *  Anything else -- FALSE, UNKNOWN -- proves nothing about e (the      *
 *  atoms may satisfy a relation e' does not know), and the ordinary    *
 *  test runs on e exactly as before.  The pre-test can therefore only  *
 *  turn a verdict into TRUE when e' is identically zero; every FALSE   *
 *  is still the ordinary test's.                                       *
 * ------------------------------------------------------------------ */
typedef struct { Expr** from; Expr** to; size_t n, cap; } ZtEllAtoms;

static bool zt_is_elliptic_call(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.arg_count == 0) return false;
    const Expr* h = e->data.function.head;
    if (!h || h->type != EXPR_SYMBOL) return false;
    const char* n = h->data.symbol.name;
    return n == SYM_EllipticF || n == SYM_EllipticE || n == SYM_EllipticPi || n == SYM_EllipticK;
}

/* Does e contain an elliptic call anywhere? */
static bool zt_mentions_elliptic(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (zt_is_elliptic_call(e)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; ++i)
        if (zt_mentions_elliptic(e->data.function.args[i])) return true;
    return false;
}

static bool zt_has_symbol_named(const Expr* e, const char* name) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == name;
    if (e->type != EXPR_FUNCTION) return false;
    if (zt_has_symbol_named(e->data.function.head, name)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; ++i)
        if (zt_has_symbol_named(e->data.function.args[i], name)) return true;
    return false;
}

/* Owned copy of `e` with every maximal elliptic call that has a free symbol
 * replaced by its atom symbol (structurally equal calls share one); NULL when
 * there is none.  `root` is the whole input: a fresh name must not occur in it
 * (an outer pre-test's atom is a free symbol of an inner question). */
static Expr* zt_abstract_elliptic(const Expr* e, const Expr* root, ZtEllAtoms* at) {
    if (!e || e->type != EXPR_FUNCTION) return NULL;
    if (zt_is_elliptic_call(e) && has_free_symbols(e)) {
        for (size_t i = 0; i < at->n; i++)
            if (expr_eq(at->from[i], (Expr*)e)) return expr_copy(at->to[i]);
        if (at->n == at->cap) {
            at->cap = at->cap ? at->cap * 2 : 4;
            at->from = (Expr**)realloc(at->from, at->cap * sizeof(Expr*));
            at->to = (Expr**)realloc(at->to, at->cap * sizeof(Expr*));
        }
        const char* nm = NULL;
        for (size_t k = at->n + 1;; k++) {
            char buf[64];
            snprintf(buf, sizeof buf, "PossibleZeroQ`Private`ellatom%zu", k);
            nm = intern_symbol(buf);
            if (!zt_has_symbol_named(root, nm)) break;
        }
        at->from[at->n] = expr_copy((Expr*)e);
        at->to[at->n] = expr_new_symbol(nm);
        at->n++;
        return expr_copy(at->to[at->n - 1]);
    }
    size_t n = e->data.function.arg_count;
    Expr** args = NULL;
    for (size_t i = 0; i < n; i++) {
        Expr* r = zt_abstract_elliptic(e->data.function.args[i], root, at);
        if (r && !args) {
            args = (Expr**)malloc(sizeof(Expr*) * n);
            for (size_t j = 0; j < i; j++) args[j] = expr_copy(e->data.function.args[j]);
        }
        if (args) args[i] = r ? r : expr_copy((Expr*)e->data.function.args[i]);
    }
    if (!args) return NULL;
    Expr* out = expr_new_function(expr_copy(e->data.function.head), args, n);
    free(args);
    return out;
}

/* True when e' (the elliptic atoms of e abstracted, see above) is decided
 * identically zero under ctx (NULL: none) with every atom complex. */
static bool zt_elliptic_pretest(const Expr* e, const struct AssumeCtx* ctx) {
    if (!zt_mentions_elliptic(e)) return false;
    if (ctx) {
        if (ctx->inconsistent) return false;
        /* a fact about an atom would not constrain its fresh symbol */
        for (size_t i = 0; i < ctx->count; ++i)
            if (zt_mentions_elliptic(ctx->facts[i])) return false;
    }
    ZtEllAtoms at = { NULL, NULL, 0, 0 };
    Expr* ea = zt_abstract_elliptic(e, e, &at);
    bool ok = false;
    if (ea) {
        size_t base = ctx ? ctx->count : 0;
        AssumeCtx* c2 = (AssumeCtx*)calloc(1, sizeof(AssumeCtx));
        if (c2) {
            c2->capacity = base + at.n;
            c2->facts = (Expr**)malloc(sizeof(Expr*) * c2->capacity);
            if (c2->facts) {
                for (size_t i = 0; i < base; ++i) c2->facts[c2->count++] = expr_copy(ctx->facts[i]);
                for (size_t i = 0; i < at.n; ++i) {
                    Expr* el[2] = { expr_copy(at.to[i]), expr_new_symbol(SYM_Complexes) };
                    c2->facts[c2->count++] = expr_new_function(expr_new_symbol(SYM_Element), el, 2);
                }
                ok = zero_test_decide_assuming(ea, c2) == ZERO_TEST_TRUE;
            }
            assume_ctx_free(c2);
        }
        expr_free(ea);
    }
    for (size_t i = 0; i < at.n; i++) { expr_free(at.from[i]); expr_free(at.to[i]); }
    free(at.from);
    free(at.to);
    return ok;
}

/* Public entry.  Apply the exponential-combining normalisation (Stage 0.5),
 * then run the staged decision procedure on the normalised expression.  The
 * normalisation is value-preserving, so the verdict is unchanged; it only spares
 * the numeric ladder the tiny*huge cancellation of a same-base exponential
 * product split across summands. */
/* ------------------------------------------------------------------ *
 *  Zero-based powers as independent quantities.                       *
 *                                                                     *
 *  0^p with a non-numeric exponent is 0, ComplexInfinity or            *
 *  Indeterminate as Re p is positive, negative or zero: constant on    *
 *  each half-plane, so it is not analytic in the symbols of p, and     *
 *  sampling them proves nothing.  The sampler drew points with         *
 *  Re(1 - a) > 0, read 0^(1 - a) as 0 at every one, and                *
 *  PossibleZeroQ[0^(1 - a)] was True -- so Simplify[0^(1 - a)/(a - 1)] *
 *  dropped the term and gave 0.  Each distinct zero-based power is     *
 *  therefore replaced by a fresh symbol before deciding, the reading   *
 *  the rational-function engines give it (arithmetic.h,                *
 *  expr_is_zero_base_power): 0^(1 - a) - 0^(1 - a) is still zero, and  *
 *  0^(1 - a) alone is not.                                             *
 * ------------------------------------------------------------------ */

typedef struct { Expr** from; Expr** to; size_t n, cap; } ZtZeroPowers;

/* Owned copy of `e` with every zero-based power replaced; NULL if none. */
static Expr* zt_abstract_zero_powers_rec(const Expr* e, ZtZeroPowers* t) {
    if (e->type != EXPR_FUNCTION) return NULL;
    if (expr_is_zero_base_power(e)) {
        for (size_t i = 0; i < t->n; i++)
            if (expr_eq(t->from[i], (Expr*)e)) return expr_copy(t->to[i]);
        if (t->n == t->cap) {
            t->cap = t->cap ? 2 * t->cap : 4;
            t->from = (Expr**)realloc(t->from, t->cap * sizeof(Expr*));
            t->to = (Expr**)realloc(t->to, t->cap * sizeof(Expr*));
        }
        char name[64];
        snprintf(name, sizeof name, "ZeroTest`Private`zeropower%zu", t->n + 1);
        t->from[t->n] = expr_copy((Expr*)e);
        t->to[t->n] = expr_new_symbol(intern_symbol(name));
        t->n++;
        return expr_copy(t->to[t->n - 1]);
    }
    size_t n = e->data.function.arg_count;
    Expr** args = NULL;
    for (size_t i = 0; i < n; i++) {
        Expr* r = zt_abstract_zero_powers_rec(e->data.function.args[i], t);
        if (r && !args) {
            args = (Expr**)malloc(sizeof(Expr*) * n);
            for (size_t j = 0; j < i; j++) args[j] = expr_copy(e->data.function.args[j]);
        }
        if (args) args[i] = r ? r : expr_copy((Expr*)e->data.function.args[i]);
    }
    if (!args) return NULL;
    Expr* out = expr_new_function(expr_copy(e->data.function.head), args, n);
    free(args);
    return out;
}

static Expr* zt_abstract_zero_powers(const Expr* e) {
    ZtZeroPowers t = { NULL, NULL, 0, 0 };
    Expr* r = zt_abstract_zero_powers_rec(e, &t);
    for (size_t i = 0; i < t.n; i++) { expr_free(t.from[i]); expr_free(t.to[i]); }
    free(t.from);
    free(t.to);
    return r ? eval_and_free(r) : NULL;
}

static ZeroTestResult zt_decide_unprofiled(const Expr* e) {
    Expr* zp = zt_abstract_zero_powers(e);
    if (zp) {
        ZeroTestResult rz = zero_test_decide(zp);
        expr_free(zp);
        return rz;
    }
    if (zt_elliptic_pretest(e, NULL)) return ZERO_TEST_TRUE;
    Expr* norm = zt_normalize_exp_kernels(e);
    ZeroTestResult r = zt_decide_core(norm ? norm : e);
    if (norm) expr_free(norm);
    return r;
}

/* The assumption-aware staged procedure proper (ctx is guaranteed non-empty and
 * the input already normalised by the public entry below). */
static ZeroTestResult zt_decide_assuming_core(const Expr* e, const struct AssumeCtx* ctx) {
    /* A structurally decided literal (0, a non-zero constant, Complex[0,0], …)
     * is unconditional, so its verdict holds under any assumption. */
    ZeroTestResult r = decide_structural(e);
    if (r != ZERO_TEST_UNKNOWN) return r;

    /* Stage 0b: unconditional non-zero certificate.  E^z has no zeros for any z,
     * so c * E^f is non-zero for every value the symbols may take — the FALSE is
     * sound even with assumptions in scope, and it must precede the guards that
     * route to constrained sampling (which cannot see these). */
    if (provably_nonzero(e)) return ZERO_TEST_FALSE;

    /* Algebraic-constant guard (mirrors zero_test_decide): a Sqrt / rational
     * power over free symbols must skip Together ∘ Cancel and go straight to
     * constrained sampling. */
    if (has_free_symbols(e) && expr_has_algebraic_constant(e))
        return decide_schwartz_zippel_assuming(e, ctx);
    if (has_free_symbols(e) && expr_has_symbolic_exponent(e))
        return decide_schwartz_zippel_assuming(e, ctx);

    /* Trust ONLY the TRUE verdict from the unconditional exact stages. An
     * unconditional FALSE can be wrong under an assumption — trigexp proves
     * Exp[2 Pi I k] - 1 nonzero as a function of a continuous k, yet it is
     * identically zero for integer k. So the exact stages may fast-path a
     * genuine identity to TRUE, but constrained sampling is the SOLE arbiter
     * of FALSE (and UNKNOWN) once assumptions are in play. */
    if (decide_rational(e) == ZERO_TEST_TRUE) return ZERO_TEST_TRUE;
    if (trigexp_rational_is_zero(e) == TRIGEXP_ZERO_TRUE) return ZERO_TEST_TRUE;

    if (has_free_symbols(e))
        return decide_schwartz_zippel_assuming(e, ctx);

    /* Closed-form constant: assumptions are irrelevant to a definite number.
     * No re-draw is possible for a symbol-free input, so overflow is not tracked. */
    return decide_numeric(e, NULL);
}

/* Public entry (assumption-aware).  Same exponential-combining normalisation as
 * zero_test_decide, then the assumption-aware staged procedure. */
static ZeroTestResult zt_decide_assuming_unprofiled(const Expr* e, const struct AssumeCtx* ctx) {
    /* No usable assumptions → the legacy path, byte-for-byte. */
    if (!ctx || ctx->count == 0) return zero_test_decide(e);
    {
        Expr* zp = zt_abstract_zero_powers(e);
        if (zp) {
            ZeroTestResult rz = zero_test_decide_assuming(zp, ctx);
            expr_free(zp);
            return rz;
        }
    }
    if (zt_elliptic_pretest(e, ctx)) return ZERO_TEST_TRUE;
    Expr* norm = zt_normalize_exp_kernels(e);
    ZeroTestResult r = zt_decide_assuming_core(norm ? norm : e, ctx);
    if (norm) expr_free(norm);
    return r;
}

/* The zero test over the REAL line: every free symbol of `e` is taken to be a
 * real number (Element[{x, y, ...}, Reals]), the contract of a caller that
 * only ever asks about real values -- a residual of ComplexExpand'ed real and
 * imaginary parts, a real-variable region.  zero_test_decide itself asks
 * about generic complex values. */
ZeroTestResult zero_test_decide_real(const Expr* e) {
    SymPtrSet syms; sps_init(&syms);
    collect_free(e, &syms);
    if (syms.count == 0) { sps_free(&syms); return zero_test_decide(e); }
    Expr** xs = malloc(sizeof(Expr*) * syms.count);
    if (!xs) { sps_free(&syms); return ZERO_TEST_UNKNOWN; }
    for (size_t i = 0; i < syms.count; ++i) xs[i] = expr_new_symbol(syms.items[i]);
    Expr* el[2] = { expr_new_function(expr_new_symbol(SYM_List), xs, syms.count),
                    expr_new_symbol(SYM_Reals) };
    free(xs);
    sps_free(&syms);
    Expr* fact = expr_new_function(expr_new_symbol(SYM_Element), el, 2);
    AssumeCtx* ctx = assume_ctx_from_expr(fact);
    expr_free(fact);
    ZeroTestResult r = ctx ? zero_test_decide_assuming(e, ctx) : ZERO_TEST_UNKNOWN;
    assume_ctx_free(ctx);
    return r;
}

/* Read the $Assumptions OwnValue WITHOUT evaluating it (mirrors the reader in
 * simp_builtins.c): evaluating would make Element recurse through the very
 * OwnValue we are reading. Returns an owned copy, or True if unset. */
static Expr* pzq_read_dollar_assumptions(void) {
    Rule* r = symtab_get_own_values("$Assumptions");
    if (!r || !r->replacement) return expr_new_symbol(SYM_True);
    return expr_copy(r->replacement);
}

/* And-combine two owned assumption expressions and evaluate (canonicalises
 * And[True, x] -> x, flattens nested And). Both inputs are consumed. */
static Expr* pzq_combine_with_and(Expr* a, Expr* b) {
    Expr* args[2] = { a, b };
    Expr* call = expr_new_function(expr_new_symbol(SYM_And), args, 2);
    Expr* out = evaluate(call);
    expr_free(call);
    return out;
}

/* True when the effective assumption carries no usable facts (literal True or
 * an empty context). */
static bool assumption_is_trivial(const Expr* a) {
    return !a || (a->type == EXPR_SYMBOL && a->data.symbol.name == SYM_True);
}

/* Collapse a ZeroTestResult to the PossibleZeroQ public boolean: only a
 * proven/strongly-believed non-zero is False; UNKNOWN collapses to True, the
 * documented "assume zero when uncertain" behaviour. */
static Expr* pzq_bool(ZeroTestResult r) {
    return expr_new_symbol(r == ZERO_TEST_FALSE ? SYM_False : SYM_True);
}

/* ------------------------------------------------------------------ *
 *  Opaque atoms for the PossibleZeroQ builtin.                        *
 *                                                                     *
 *  The sampler substitutes numbers for symbols only, so an inert call  *
 *  -- f[a], C[1], a package's Pair[Momentum[p], Momentum[q]] -- stays  *
 *  symbolic at every point, the test ends UNKNOWN, and the builtin     *
 *  reported True: PossibleZeroQ[f[a]] was True and FeynCalc accepted a *
 *  momentum shift that changes a propagator.  The reference treats     *
 *  such a call as an independent quantity, so the builtin abstracts    *
 *  each distinct maximal one to a fresh symbol (equal calls share it,  *
 *  so f[a] - f[a] stays True) and samples that.  A call is opaque when *
 *  its head is not a symbol (Derivative[1][f][x]) or names neither a   *
 *  builtin nor a NumericFunction.  Only the builtin does this:         *
 *  zero_test_decide's internal callers read UNKNOWN as UNKNOWN.        *
 * ------------------------------------------------------------------ */

typedef struct { Expr** from; Expr** to; size_t n, cap; } PzqAtoms;

/* ---- malformed Root / RootSum objects -------------------------------------
 * Root and RootSum are builtins, so they are not opaque by the head test
 * below -- the sampler is trusted to numericalise them.  It can only do that
 * for a well-formed object: Root[p &, k] with p a polynomial in #1 of degree
 * d >= 1 and an integer index 1 <= k <= d; RootSum[p, f] with such a p.  A
 * malformed one stays symbolic at every sample point, the decision ends
 * UNKNOWN, and the builtin answered True:
 *   Root[-1 - s + s^3 &, 1] - 1          (no slot: the constant function, so
 *                                         no roots -- s is a free symbol)
 *   Root[pkg`tidyProducts[#^3 - # - 1] &, 1]   (the slot under a foreign head)
 *   Root[#^3 - # - 1 &, 7]               (index out of range)
 * each read as zero, and Trager answers carrying such objects passed the
 * D[F, x] - f verifier.  A malformed object denotes no number the sampler
 * can reach, so it is an independent quantity: an opaque atom (equal
 * objects still share one atom, so r - r stays True).
 *
 * Well-formedness is read off the HELD body structurally -- the slot may
 * occur only under Plus, Times and non-negative integer Powers, exactly the
 * shape Root's numerics accept -- and the degree by Exponent, which is safe
 * to evaluate once that shape is confirmed.  A coefficient free of the slot
 * may be anything (a parameter a, Sqrt[2], ...): a parametric Root is
 * well-formed and sampled through its parameters. */

/* Does `e` mention the symbol `t`? */
static bool pzq_mentions_sym(const Expr* e, const char* t) {
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == t;
    if (e->type != EXPR_FUNCTION) return false;
    if (pzq_mentions_sym(e->data.function.head, t)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (pzq_mentions_sym(e->data.function.args[i], t)) return true;
    return false;
}

/* Is `e` polynomial in the symbol `t` by shape: t occurs only under Plus,
 * Times and Power[base, n] with n a non-negative machine integer? */
static bool pzq_poly_shape(const Expr* e, const char* t) {
    if (!pzq_mentions_sym(e, t)) return true;               /* a coefficient */
    if (e->type == EXPR_SYMBOL) return true;                /* t itself */
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL)
        return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h == SYM_Plus || h == SYM_Times) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!pzq_poly_shape(e->data.function.args[i], t)) return false;
        return true;
    }
    if (h == SYM_Power && e->data.function.arg_count == 2) {
        const Expr* n = e->data.function.args[1];
        return n->type == EXPR_INTEGER && n->data.integer >= 0 &&
               pzq_poly_shape(e->data.function.args[0], t);
    }
    return false;
}

/* Owned copy of `e` with Slot[1] replaced by `t`, not descending into a
 * nested slot-form Function (its slots are its own). */
static Expr* pzq_slot_to_sym(const Expr* e, const Expr* t) {
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Slot &&
        e->data.function.arg_count == 1 &&
        e->data.function.args[0]->type == EXPR_INTEGER &&
        e->data.function.args[0]->data.integer == 1)
        return expr_copy((Expr*)t);
    if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Function &&
        e->data.function.arg_count == 1)
        return expr_copy((Expr*)e);
    size_t n = e->data.function.arg_count;
    Expr** a = (Expr**)malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = pzq_slot_to_sym(e->data.function.args[i], t);
    Expr* out = expr_new_function(pzq_slot_to_sym(h, t), a, n);
    free(a);
    return out;
}

/* Degree in its root variable of the polynomial pure function `fn` --
 * p(#1) & or Function[v, p(v)] / Function[{v}, p(v)] -- or 0 when `fn` is
 * not one (a non-Function, a slot under a foreign head, a constant). */
static int64_t pzq_root_poly_degree(const Expr* fn, bool slot_form_only) {
    if (fn->type != EXPR_FUNCTION || fn->data.function.head->type != EXPR_SYMBOL ||
        fn->data.function.head->data.symbol.name != SYM_Function)
        return 0;
    Expr* body;
    const char* t;
    if (fn->data.function.arg_count == 1) {
        t = intern_symbol("PossibleZeroQ`Private`rootvar");
        Expr* ts = expr_new_symbol(t);
        body = pzq_slot_to_sym(fn->data.function.args[0], ts);
        expr_free(ts);
    } else if (!slot_form_only && fn->data.function.arg_count == 2) {
        const Expr* p = fn->data.function.args[0];
        if (p->type == EXPR_FUNCTION && p->data.function.head->type == EXPR_SYMBOL &&
            p->data.function.head->data.symbol.name == SYM_List &&
            p->data.function.arg_count == 1)
            p = p->data.function.args[0];
        if (p->type != EXPR_SYMBOL) return 0;
        t = p->data.symbol.name;
        body = expr_copy(fn->data.function.args[1]);
    } else {
        return 0;
    }
    int64_t d = 0;
    if (pzq_mentions_sym(body, t) && pzq_poly_shape(body, t)) {
        Expr* dg = eval_and_free(expr_new_function(expr_new_symbol(SYM_Exponent),
                       (Expr*[]){ expr_copy(body), expr_new_symbol(t) }, 2));
        if (dg && dg->type == EXPR_INTEGER && dg->data.integer >= 1) d = dg->data.integer;
        if (dg) expr_free(dg);
    }
    expr_free(body);
    return d;
}

/* Is `e` a Root (polynomial form) or RootSum the sampler cannot evaluate? */
static bool pzq_root_malformed(const Expr* e) {
    const char* nm = e->data.function.head->data.symbol.name;
    size_t n = e->data.function.arg_count;
    if (nm == SYM_RootSum)
        return n != 2 || pzq_root_poly_degree(e->data.function.args[0], false) < 1;
    /* Root: the transcendental form Root[{f, x0}] has its own reader. */
    if (n == 1) return false;
    /* Root's numerics read only Root[p(#1) &, k] -- builtin_root rewrites a
     * named Function to that slot form -- so anything else, the three-argument
     * Root[p &, k, 0] included, is never sampled and must be an atom. */
    if (n != 2) return true;
    int64_t d = pzq_root_poly_degree(e->data.function.args[0], true);
    const Expr* k = e->data.function.args[1];
    return d < 1 || k->type != EXPR_INTEGER || k->data.integer < 1 || k->data.integer > d;
}

static bool pzq_opaque_call(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type != EXPR_SYMBOL) return true;
    const char* nm = h->data.symbol.name;
    if (nm == SYM_Complex || nm == SYM_Rational) return false;
    if (nm == SYM_Root || nm == SYM_RootSum) return pzq_root_malformed(e);
    /* A List is a container, not a quantity: its elements are abstracted (or
     * sampled) one by one.  Read as opaque, the clause list of a Piecewise --
     * D[Floor[g]] is Piecewise[{{0, g > Floor[g]}}, Indeterminate] -- became one
     * scalar atom, so every sample built Piecewise[0.838] and printed
     * Piecewise::pairs out of a PossibleZeroQ the user never called. */
    if (nm == SYM_List) return false;
    SymbolDef* d = symtab_lookup(nm);
    if (!d) return true;
    return d->builtin_func == NULL && !(d->attributes & ATTR_NUMERICFUNCTION);
}

static ZeroTestResult pzq_decide_abstracted(const Expr* e);

/* Do two opaque calls denote the SAME quantity?  An inert f is still a
 * function: f[a] == f[b] whenever a == b, so the atom key is the head plus the
 * VALUES of the arguments, not their spelling.  Keyed on spelling alone,
 * PossibleZeroQ[f[2 (x + 1)] - f[2 x + 2]] was False, and so was the residual
 * of every characteristic invariant whose Leibniz derivative re-spells the
 * argument (f[c + a x + b y] against f[c + b (a x/b + y)], the PDE corpus's
 * pde-804).  Same head, same arity, and each argument pair proved equal by the
 * same abstracted decision procedure; structural equality is the fast path. */
static bool pzq_same_atom(const Expr* a, const Expr* b) {
    if (expr_eq((Expr*)a, (Expr*)b)) return true;
    if (a->type != EXPR_FUNCTION || b->type != EXPR_FUNCTION) return false;
    size_t n = a->data.function.arg_count;
    if (n == 0 || n != b->data.function.arg_count) return false;
    if (!expr_eq(a->data.function.head, b->data.function.head)) return false;
    for (size_t i = 0; i < n; i++) {
        const Expr* ai = a->data.function.args[i];
        const Expr* bi = b->data.function.args[i];
        if (expr_eq((Expr*)ai, (Expr*)bi)) continue;
        Expr* diff = eval_and_free(expr_new_function(expr_new_symbol(SYM_Subtract),
                         (Expr*[]){ expr_copy((Expr*)ai), expr_copy((Expr*)bi) }, 2));
        ZeroTestResult r = pzq_decide_abstracted(diff);
        expr_free(diff);
        if (r != ZERO_TEST_TRUE) return false;
    }
    return true;
}

/* Does `e` contain an opaque call (a pure function's slots and its Function
 * head are not calls)? */
static bool pzq_has_opaque(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL && (h->data.symbol.name == SYM_Slot ||
                                   h->data.symbol.name == SYM_SlotSequence))
        return false;
    bool is_function = h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Function;
    if (!is_function && pzq_opaque_call(e)) return true;
    if (pzq_has_opaque(h)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (pzq_has_opaque(e->data.function.args[i])) return true;
    return false;
}

/* RootSum[p, fn] written out as fn[Root[p, 1]] + ... + fn[Root[p, d]]
 * (evaluated), d = deg p; NULL when p's degree is not a positive integer.
 * Borrows e. */
static Expr* pzq_expand_rootsum(const Expr* e) {
    const Expr* p = e->data.function.args[0];
    const Expr* fn = e->data.function.args[1];
    Expr* s = expr_new_symbol(intern_symbol("PossibleZeroQ`Private`rootvar"));
    Expr* ps = expr_new_function(expr_copy((Expr*)p), (Expr*[]){ expr_copy(s) }, 1);
    Expr* dg = eval_and_free(expr_new_function(expr_new_symbol(SYM_Exponent),
                                               (Expr*[]){ ps, s }, 2));
    int64_t d = (dg && dg->type == EXPR_INTEGER) ? dg->data.integer : 0;
    if (dg) expr_free(dg);
    if (d < 1) return NULL;
    Expr** terms = (Expr**)malloc(sizeof(Expr*) * (size_t)d);
    for (int64_t k = 0; k < d; k++) {
        Expr* root = expr_new_function(expr_new_symbol(SYM_Root),
            (Expr*[]){ expr_copy((Expr*)p), expr_new_integer(k + 1) }, 2);
        terms[k] = expr_new_function(expr_copy((Expr*)fn), (Expr*[]){ root }, 1);
    }
    Expr* sum = expr_new_function(expr_new_symbol(SYM_Plus), terms, (size_t)d);
    free(terms);
    return eval_and_free(sum);
}

/* Owned copy of `e` with every opaque call replaced; NULL if none. */
static Expr* pzq_abstract(const Expr* e, PzqAtoms* at) {
    if (e->type != EXPR_FUNCTION) return NULL;
    /* A RootSum whose summand carries an opaque call: the call's argument
     * runs over the roots, so no single atom stands for it (f[#] in
     * RootSum[1 + #^2 &, f[#] &] is f[I] at one root and f[-I] at the other).
     * Kept whole, the sampler could not evaluate the RootSum, the decision
     * was UNKNOWN, and PossibleZeroQ answered True for
     * RootSum[1 + #^2 &, f[#] &] - 3 -- so a verifier accepted a "partial
     * fraction" antiderivative of f[x]/(1 + x^2) that treated f as constant.
     * Written out over its roots, each f[Root[p, k]] is an ordinary opaque
     * call, abstracted like any other. */
    if (e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_RootSum &&
        e->data.function.arg_count == 2 &&
        pzq_has_opaque(e->data.function.args[1])) {
        Expr* ex = pzq_expand_rootsum(e);
        if (ex) {
            Expr* r = pzq_abstract(ex, at);
            if (!r) return ex;
            expr_free(ex);
            return r;
        }
    }
    /* A pure function is code, not an independent quantity: Function has no
     * builtin (the evaluator applies it), so it read as opaque and
     * RootSum[1/256 + #^4 &, Log[1 + 64 v^(1/4) #] # &] lost its v.  Kept
     * whole, body included (its slots are not variables either). */
    if (e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Function)
        return NULL;
    if (pzq_opaque_call(e)) {
        for (size_t i = 0; i < at->n; i++)
            if (pzq_same_atom(at->from[i], e)) return expr_copy(at->to[i]);
        if (at->n == at->cap) {
            at->cap = at->cap ? at->cap * 2 : 8;
            at->from = (Expr**)realloc(at->from, at->cap * sizeof(Expr*));
            at->to = (Expr**)realloc(at->to, at->cap * sizeof(Expr*));
        }
        char name[64];
        snprintf(name, sizeof name, "PossibleZeroQ`Private`atom%zu", at->n + 1);
        at->from[at->n] = expr_copy((Expr*)e);
        at->to[at->n] = expr_new_symbol(intern_symbol(name));
        at->n++;
        return expr_copy(at->to[at->n - 1]);
    }
    size_t n = e->data.function.arg_count;
    Expr** args = NULL;
    for (size_t i = 0; i < n; i++) {
        Expr* r = pzq_abstract(e->data.function.args[i], at);
        if (r && !args) {
            args = (Expr**)malloc(sizeof(Expr*) * n);
            for (size_t j = 0; j < i; j++) args[j] = expr_copy(e->data.function.args[j]);
        }
        if (args) args[i] = r ? r : expr_copy((Expr*)e->data.function.args[i]);
    }
    if (!args) return NULL;
    Expr* out = expr_new_function(expr_copy(e->data.function.head), args, n);
    free(args);
    return out;
}

static void pzq_atoms_free(PzqAtoms* at) {
    for (size_t i = 0; i < at->n; i++) { expr_free(at->from[i]); expr_free(at->to[i]); }
    free(at->from);
    free(at->to);
}

/* ---- inert integrals are linear ---------------------------------------------
 * An inert definite integral Inactive[Integrate][g, {K, lo, hi}] is an opaque
 * call, so it is abstracted to an independent atom -- but integrals over the
 * SAME range are not independent: they are one linear functional.  The Leibniz
 * derivative of a characteristic quadrature (DSolve, n-variable PDEs) produces
 * exactly such sums, D[I, x] + 2 D[I, y] = f[x] E^.. + Inactive[Integrate][-2 K
 * E^.., L] + Inactive[Integrate][2 K E^.., L], which is zero by linearity;
 * abstracted term by term it read as atom1 - atom2 + ... and PossibleZeroQ
 * answered False.  So, before abstraction, the terms c_i I_i of every sum whose
 * integrals share their iterator {K, lo, hi} (and whose c_i are free of K) are
 * merged into the single integral of sum c_i g_i, which is dropped when its
 * integrand is decided zero. */
static bool pzq_inert_integral(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.arg_count != 2) return false;
    const Expr* h = e->data.function.head;
    if (h->type != EXPR_FUNCTION || h->data.function.arg_count != 1
        || h->data.function.head->type != EXPR_SYMBOL
        || h->data.function.head->data.symbol.name != SYM_Inactive
        || h->data.function.args[0]->type != EXPR_SYMBOL
        || h->data.function.args[0]->data.symbol.name != SYM_Integrate) return false;
    const Expr* it = e->data.function.args[1];
    if (!(it->type == EXPR_FUNCTION && it->data.function.head->type == EXPR_SYMBOL
          && it->data.function.head->data.symbol.name == SYM_List
          && it->data.function.arg_count == 3)) return false;
    const Expr* K = it->data.function.args[0];     /* K, or an indexed K[1] */
    return K->type == EXPR_SYMBOL
        || (K->type == EXPR_FUNCTION && K->data.function.head->type == EXPR_SYMBOL);
}

/* The name that identifies an inert integral's dummy (K, or the head of K[1]). */
static const char* pzq_inert_dummy(const Expr* I) {
    const Expr* K = I->data.function.args[1]->data.function.args[0];
    return K->type == EXPR_SYMBOL ? K->data.symbol.name
                                  : K->data.function.head->data.symbol.name;
}

/* Does e mention the dummy s FREELY?  Inside another inert integral over the
 * same dummy, s is bound (E^-Inactive[Integrate][g(K[1]), L] as the coefficient
 * of a second integral over L is free of the second one's K[1]). */
static bool pzq_mentions(const Expr* e, const char* s) {
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == s;
    if (e->type != EXPR_FUNCTION) return false;
    if (pzq_inert_integral(e) && pzq_inert_dummy(e) == s)
        return pzq_mentions(e->data.function.args[1]->data.function.args[1], s)
            || pzq_mentions(e->data.function.args[1]->data.function.args[2], s);
    if (pzq_mentions(e->data.function.head, s)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (pzq_mentions(e->data.function.args[i], s)) return true;
    return false;
}

/* term == c * I with I the only inert integral factor and c free of I's dummy:
 * the index of I among term's factors (-1 for term == I itself), or -2. */
static int pzq_inert_factor(const Expr* term) {
    if (pzq_inert_integral(term)) return -1;
    if (term->type != EXPR_FUNCTION || term->data.function.head->type != EXPR_SYMBOL
        || term->data.function.head->data.symbol.name != SYM_Times) return -2;
    int at = -2;
    for (size_t i = 0; i < term->data.function.arg_count; i++)
        if (pzq_inert_integral(term->data.function.args[i])) {
            if (at != -2) return -2;
            at = (int)i;
        }
    if (at < 0) return -2;
    const Expr* I = term->data.function.args[at];
    const char* K = pzq_inert_dummy(I);
    for (size_t i = 0; i < term->data.function.arg_count; i++)
        if ((int)i != at && pzq_mentions(term->data.function.args[i], K)) return -2;
    return at;
}

/* c of term == c * I (owned; 1 for a bare I). */
static Expr* pzq_inert_coef(const Expr* term, int at) {
    if (at < 0) return expr_new_integer(1);
    size_t n = term->data.function.arg_count;
    Expr** cs = (Expr**)malloc(sizeof(Expr*) * n);
    size_t m = 0;
    for (size_t i = 0; i < n; i++)
        if ((int)i != at) cs[m++] = expr_copy(term->data.function.args[i]);
    Expr* c = m == 1 ? cs[0] : expr_new_function(expr_new_symbol(SYM_Times), cs, m);
    free(cs);
    return c;
}

/* Merge one Plus node's inert integrals (args already merged); owned result or
 * NULL when nothing combined. */
static Expr* pzq_merge_plus(const Expr* e) {
    size_t n = e->data.function.arg_count;
    int* fac = (int*)malloc(sizeof(int) * n);
    bool* used = (bool*)calloc(n, sizeof(bool));
    size_t ninert = 0;
    for (size_t i = 0; i < n; i++) {
        fac[i] = pzq_inert_factor(e->data.function.args[i]);
        if (fac[i] != -2) ninert++;
    }
    Expr* out = NULL;
    if (ninert >= 2) {
        Expr** terms = (Expr**)malloc(sizeof(Expr*) * n);
        size_t nt = 0;
        bool changed = false;
        for (size_t i = 0; i < n; i++) {
            if (used[i]) continue;
            const Expr* ti = e->data.function.args[i];
            if (fac[i] == -2) { terms[nt++] = expr_copy((Expr*)ti); continue; }
            const Expr* Ii = fac[i] < 0 ? ti : ti->data.function.args[fac[i]];
            const Expr* Li = Ii->data.function.args[1];
            Expr** parts = (Expr**)malloc(sizeof(Expr*) * n);
            size_t np = 0;
            for (size_t j = i; j < n; j++) {
                if (used[j] || fac[j] == -2) continue;
                const Expr* tj = e->data.function.args[j];
                const Expr* Ij = fac[j] < 0 ? tj : tj->data.function.args[fac[j]];
                if (j != i && !expr_eq((Expr*)Ij->data.function.args[1], (Expr*)Li)) continue;
                used[j] = true;
                parts[np++] = expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ pzq_inert_coef(tj, fac[j]),
                               expr_copy(Ij->data.function.args[0]) }, 2);
            }
            /* CANCEL-ONLY: the group is dropped when its merged integrand is
             * zero, and otherwise every term is kept as it was.  A merged
             * nonzero integral would be a NEW atom, unrelated to I1, I2 where
             * they appear elsewhere in the expression (inside an exponential:
             * E^(-I_f - I_h) beside E^(-I_f) E^(-I_h)), and the sampler then
             * reads an identically zero expression as nonzero -- a false
             * negative that scored two correct PDE answers FAIL (pde-1892,
             * pde-1897). */
            Expr* g = NULL;
            if (np >= 2) g = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), parts, np));
            else expr_free(parts[0]);
            if (g && pzq_decide_abstracted(g) == ZERO_TEST_TRUE) {
                changed = true;                      /* the group cancels */
            } else {
                for (size_t j = i; j < n; j++) {
                    if (fac[j] == -2 || !used[j]) continue;
                    const Expr* tj = e->data.function.args[j];
                    const Expr* Ij = fac[j] < 0 ? tj : tj->data.function.args[fac[j]];
                    if (j == i || expr_eq((Expr*)Ij->data.function.args[1], (Expr*)Li))
                        terms[nt++] = expr_copy((Expr*)tj);
                }
            }
            if (g) expr_free(g);
            free(parts);
        }
        if (changed)
            out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), terms, nt));
        else
            for (size_t k = 0; k < nt; k++) expr_free(terms[k]);
        free(terms);
    }
    free(fac); free(used);
    return out;
}

static bool pzq_has_inert_integral(const Expr* e);

/* c * (s1 + ... + sk) with some s_i holding an inert integral -> c s1 + ... +
 * c sk (evaluated): the integrals of a Leibniz derivative arrive inside such
 * products (a (Cos[..] + Inactive[Integrate][..])), out of the merge's reach.
 * Only that one product is distributed, not the whole expression.  NULL when
 * e is not such a product. */
static Expr* pzq_distribute_inert(const Expr* e) {
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL
        || e->data.function.head->data.symbol.name != SYM_Times) return NULL;
    size_t n = e->data.function.arg_count;
    int at = -1;
    for (size_t i = 0; i < n; i++) {
        const Expr* f = e->data.function.args[i];
        if (f->type == EXPR_FUNCTION && f->data.function.head->type == EXPR_SYMBOL
            && f->data.function.head->data.symbol.name == SYM_Plus
            && pzq_has_inert_integral(f)) { at = (int)i; break; }
    }
    if (at < 0) return NULL;
    const Expr* S = e->data.function.args[at];
    size_t k = S->data.function.arg_count;
    Expr** terms = (Expr**)malloc(sizeof(Expr*) * k);
    for (size_t j = 0; j < k; j++) {
        Expr** fs = (Expr**)malloc(sizeof(Expr*) * n);
        for (size_t i = 0; i < n; i++)
            fs[i] = expr_copy((int)i == at ? S->data.function.args[j] : e->data.function.args[i]);
        terms[j] = expr_new_function(expr_new_symbol(SYM_Times), fs, n);
        free(fs);
    }
    Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), terms, k));
    free(terms);
    return r;
}

/* Owned copy of e with the inert integrals of every sum merged; NULL if none. */
static Expr* pzq_merge_inert(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return NULL;
    size_t n = e->data.function.arg_count;
    Expr** args = NULL;
    for (size_t i = 0; i < n; i++) {
        Expr* r = pzq_merge_inert(e->data.function.args[i]);
        if (r && !args) {
            args = (Expr**)malloc(sizeof(Expr*) * n);
            for (size_t j = 0; j < i; j++) args[j] = expr_copy(e->data.function.args[j]);
        }
        if (args) args[i] = r ? r : expr_copy((Expr*)e->data.function.args[i]);
    }
    Expr* cur = NULL;
    if (args) {
        cur = eval_and_free(expr_new_function(expr_copy(e->data.function.head), args, n));
        free(args);
    }
    /* a product over a sum that holds an integral is itself a sum's worth of
     * integral terms: distribute it (bounded: each pass removes one level) */
    for (int pass = 0; pass < 8; pass++) {
        const Expr* node = cur ? cur : e;
        Expr* d = pzq_distribute_inert(node);
        if (!d && node->type == EXPR_FUNCTION && node->data.function.head->type == EXPR_SYMBOL
            && node->data.function.head->data.symbol.name == SYM_Plus) {
            size_t m = node->data.function.arg_count;
            Expr** ts = NULL;
            for (size_t i = 0; i < m; i++) {
                Expr* di = pzq_distribute_inert(node->data.function.args[i]);
                if (di && !ts) {
                    ts = (Expr**)malloc(sizeof(Expr*) * m);
                    for (size_t j = 0; j < i; j++) ts[j] = expr_copy(node->data.function.args[j]);
                }
                if (ts) ts[i] = di ? di : expr_copy(node->data.function.args[i]);
            }
            if (ts) {
                d = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), ts, m));
                free(ts);
            }
        }
        if (!d) break;
        if (cur) expr_free(cur);
        cur = d;
    }
    const Expr* node = cur ? cur : e;
    if (node->type == EXPR_FUNCTION && node->data.function.head->type == EXPR_SYMBOL
        && node->data.function.head->data.symbol.name == SYM_Plus) {
        Expr* m = pzq_merge_plus(node);
        if (m) { if (cur) expr_free(cur); cur = m; }
    }
    return cur;
}

/* Does e hold an inert integral anywhere? (the cheap gate for the merge) */
static bool pzq_has_inert_integral(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return false;
    if (pzq_inert_integral(e)) return true;
    if (pzq_has_inert_integral(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (pzq_has_inert_integral(e->data.function.args[i])) return true;
    return false;
}

/* zero_test_decide on `e` with its opaque calls abstracted to fresh symbols,
 * exactly as a top-level unconditional PossibleZeroQ call does. */
static ZeroTestResult pzq_decide_abstracted(const Expr* e) {
    Expr* merged = pzq_has_inert_integral(e) ? pzq_merge_inert(e) : NULL;
    if (merged) e = merged;
    PzqAtoms atoms = { NULL, NULL, 0, 0 };
    Expr* abstracted = pzq_abstract(e, &atoms);
    ZeroTestResult r = zero_test_decide(abstracted ? abstracted : e);
    if (abstracted) expr_free(abstracted);
    pzq_atoms_free(&atoms);
    if (merged) expr_free(merged);
    return r;
}

Expr* builtin_possible_zero_q(Expr* res) {
    if (!res || res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 1) return NULL;

    Expr* arg = res->data.function.args[0];
    if (arg->type == EXPR_LINKEDLIST) return ll_map_arg(res, 0);   /* as over a List */

    /* An equation, inequality or logical combination is not a quantity, so it
     * is never zero: PossibleZeroQ[a == b] was True, read as a - b (audit
     * PossibleZeroQ#3). */
    if (arg->type == EXPR_FUNCTION && arg->data.function.head->type == EXPR_SYMBOL) {
        const char* h = arg->data.function.head->data.symbol.name;
        if (h == SYM_Equal || h == SYM_Unequal || h == SYM_Less || h == SYM_LessEqual ||
            h == SYM_Greater || h == SYM_GreaterEqual || h == SYM_Inequality ||
            h == SYM_SameQ || h == SYM_UnsameQ || h == SYM_And || h == SYM_Or ||
            h == SYM_Not)
            return expr_new_symbol(SYM_False);
    }

    /* Manual threading over the FIRST argument only (PossibleZeroQ is no longer
     * ATTR_LISTABLE, so the assumption argument is never mis-threaded): a list
     * first argument maps element-wise while every option/assumption argument
     * is broadcast unchanged. */
    if (arg->type == EXPR_FUNCTION && arg->data.function.head &&
        arg->data.function.head->type == EXPR_SYMBOL &&
        arg->data.function.head->data.symbol.name == SYM_List) {
        size_t n = arg->data.function.arg_count;
        Expr** out = malloc(sizeof(Expr*) * (n > 0 ? n : 1));
        for (size_t i = 0; i < n; ++i) {
            /* Rebuild PossibleZeroQ[elem, <rest>] and evaluate so each element
             * re-enters this builtin with the same options. */
            Expr** call_args = malloc(sizeof(Expr*) * argc);
            call_args[0] = expr_copy(arg->data.function.args[i]);
            for (size_t j = 1; j < argc; ++j)
                call_args[j] = expr_copy(res->data.function.args[j]);
            Expr* call = expr_new_function(expr_new_symbol(SYM_PossibleZeroQ),
                                           call_args, argc);
            free(call_args);
            out[i] = evaluate(call);
            expr_free(call);
        }
        Expr* list = expr_new_function(expr_new_symbol(SYM_List), out, n);
        free(out);
        return list;
    }

    /* Parse the trailing arguments: a Rule[Assumptions, X] option (which
     * overrides $Assumptions) and/or a single positional assumption (which is
     * And-combined with $Assumptions). */
    Expr* opt_assumptions = NULL;
    Expr* positional_assum = NULL;
    for (size_t i = 1; i < argc; ++i) {
        Expr* a = res->data.function.args[i];
        if (is_rule_with_lhs(a, "Assumptions")) {
            opt_assumptions = a->data.function.args[1];
        } else if (positional_assum == NULL) {
            positional_assum = a;
        } else {
            /* A second positional argument is neither the assumption nor an
             * option: ::nonopt and unevaluated (audit PossibleZeroQ#5). */
            char* as = expr_to_string(a);
            char* rs = expr_to_string(res);
            mth_message("PossibleZeroQ", "nonopt",
                        "Options expected (instead of %s) beyond position %d in %s. "
                        "An option must be a rule or a list of rules.",
                        as ? as : "", (int)i, rs ? rs : "");
            free(as);
            free(rs);
            return NULL;
        }
    }

    /* Effective assumption: option overrides; else positional && $Assumptions;
     * else $Assumptions. A list assumption is normalised to a conjunction by
     * assume_ctx_from_expr / And evaluation. */
    Expr* effective;
    if (opt_assumptions) {
        if (positional_assum) {
            effective = pzq_combine_with_and(expr_copy(positional_assum),
                                             expr_copy(opt_assumptions));
        } else {
            /* evaluate() borrows its argument (does an internal copy and never
             * frees it), so the copy must be freed here or it leaks. */
            Expr* oc = expr_copy(opt_assumptions);
            effective = evaluate(oc);
            expr_free(oc);
        }
    } else {
        Expr* dollar = pzq_read_dollar_assumptions();
        if (positional_assum)
            effective = pzq_combine_with_and(expr_copy(positional_assum), dollar);
        else
            effective = dollar;
    }

    /* A generalized function is decided as a distribution BEFORE the opaque-
     * call abstraction below, which would otherwise turn DiracDelta[t - a] and
     * HeavisideTheta[t - a] into free symbols and sample them as numbers.  Its
     * scalar sub-questions (sifted coefficients, interval pieces) go through the
     * same abstract-then-decide path as a top-level call.  Unconditional only:
     * under assumptions the constrained sampler stays the arbiter. */
    if (assumption_is_trivial(effective) && zt_has_distribution(arg)) {
        ZeroTestResult rd = zt_decide_distribution(arg, pzq_decide_abstracted);
        if (rd != ZERO_TEST_UNKNOWN) {
            expr_free(effective);
            return pzq_bool(rd);
        }
    }

    /* Opaque calls become fresh symbols, in the expression and in the
     * assumptions alike (f[a] > 0 must still constrain the atom). */
    Expr* merged = pzq_has_inert_integral(arg) ? pzq_merge_inert(arg) : NULL;
    if (merged) arg = merged;
    PzqAtoms atoms = { NULL, NULL, 0, 0 };
    Expr* abstracted = pzq_abstract(arg, &atoms);
    Expr* target = abstracted ? abstracted : arg;
    if (abstracted && effective) {
        Expr* ea = pzq_abstract(effective, &atoms);
        if (ea) { expr_free(effective); effective = ea; }
    }

    ZeroTestResult r;
    if (assumption_is_trivial(effective)) {
        r = zero_test_decide(target);              /* legacy path, no ctx */
    } else {
        AssumeCtx* ctx = assume_ctx_from_expr(effective);
        r = zero_test_decide_assuming(target, ctx);
        assume_ctx_free(ctx);                      /* safe no-op if ctx == NULL */
    }
    expr_free(effective);
    if (abstracted) expr_free(abstracted);
    pzq_atoms_free(&atoms);
    if (merged) expr_free(merged);
    return pzq_bool(r);
}

void zero_test_init(void) {
    tc_register_unwind_counter(&zt_prof_depth);
    symtab_add_builtin("PossibleZeroQ", builtin_possible_zero_q);
    SymbolDef* def = symtab_get_def("PossibleZeroQ");
    /* NOT ATTR_LISTABLE: the first argument is threaded manually inside the
     * builtin so a positional list assumption is treated as one conjunction
     * rather than mis-threaded against the expression list. */
    if (def) def->attributes |= ATTR_PROTECTED;
}
