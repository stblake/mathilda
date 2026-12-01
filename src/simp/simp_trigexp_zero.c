/*
 * simp_trigexp_zero.c — see simp_trigexp_zero.h.
 *
 * ALGORITHM (exact, fast, no numeric sampling)
 * --------------------------------------------
 * An expression that is a rational function of a single trig/exp kernel
 * t = E^(i x) (times possibly some opaque transcendental subterms and free
 * parameters, which enter as independent generators) is decided to be
 * identically 0 by EXACT polynomial identity testing: evaluate it at a tensor
 * grid of distinct RATIONAL points whose size exceeds the numerator degree in
 * every generator. A polynomial of degree ≤ d_v in generator v that vanishes
 * on d_v+1 distinct values per axis is identically zero (combinatorial
 * Nullstellensatz) — so a pole-free grid of all-zero evaluations is a PROOF.
 *
 * Generators (each an independent grid axis):
 *   • the kernel t = E^(i x): every Sin[k x], Cos[k x], Sec[k x], …, E^(k i x)
 *     is replaced by its EXACT value at t = t0 (a rational):
 *        Cos[k x] = (t0^k + t0^-k)/2       E^(k i x) = t0^k
 *        Sin[k x] = (t0^k - t0^-k)/(2 i)   Sec/Csc/Tan/Cot accordingly
 *   • opaque subterms that depend on x but are not kernels (Log[...], Sqrt[...],
 *     …) — a Risch diff-back D[G]-f keeps Log terms from the product rule that
 *     cancel only when treated as independent transcendentals, exactly as
 *     Together treats them. Each is substituted by a fresh independent rational.
 *   • free parameters (symbols other than x) — coefficients like a, b.
 *
 * Evaluation is done on the ORIGINAL compact expression (a diff-back is only a
 * few hundred leaves), collapsing each point to an exact (Gaussian) rational in
 * sub-millisecond time — we never build the exponentially-larger TrigToExp form
 * nor call the generic (seconds-slow) Together. Points are rational, so there is
 * no floating-point sampling and no branch-cut hazard: an algebraic decision.
 *
 * Soundness of declining: treating opaque subterms as independent can only make
 * the test MORE conservative (an identity holding via a transcendental relation
 * among the opaques may read as non-zero → we decline, never a false zero).
 *
 * Reused by the Simplify fast path `transform_trigexp_vanish`
 * (src/simp/simp_builtins.c) and by `decide_trigexp_rational` (src/zero_test.c).
 */
#include "simp_trigexp_zero.h"
#include "simp_internal.h"

#include "eval.h"
#include "arithmetic.h"   /* arith_warnings_mute_push */
#include "expr.h"
#include "sym_names.h"

#include <stdlib.h>
#include <string.h>

/* Guardrails: decline rather than grind on pathological sizes. */
#define TEZ_MAX_AXIS_DEGREE 2000  /* per-generator numerator-degree cap        */
#define TEZ_MAX_GRID_POINTS 1500  /* total tensor-grid evaluation cap (~1-2 s) */
#define TEZ_MAX_AXES        8     /* kernel + opaque generators + params       */
#define TEZ_POLE_RETRIES    8     /* grid-offset retries when a pole is hit    */
#define TEZ_TRIGTOEXP_CAP   512   /* max complexity for the TrigToExp fallback */

/* ------------------------------------------------------------------ */
/*  small constructors / predicates                                   */
/* ------------------------------------------------------------------ */

static Expr* mk_sym(const char* s) { return expr_new_symbol(s); }
static Expr* mk_int(int64_t n)     { return expr_new_integer(n); }
static Expr* make_rational_half(void) {
    return expr_new_function(expr_new_symbol(SYM_Rational), (Expr*[]){ expr_new_integer(1), expr_new_integer(2) }, 2);
}

static Expr* mk_fn1(const char* h, Expr* a) {
    Expr* args[1] = { a };
    return expr_new_function(mk_sym(h), args, 1);
}

static Expr* mk_fn2(const char* h, Expr* a, Expr* b) {
    Expr* args[2] = { a, b };
    return expr_new_function(mk_sym(h), args, 2);
}

static bool sym_is(const Expr* e, const char* name) {
    return e && e->type == EXPR_SYMBOL &&
           (e->data.symbol.name == name ||
            strcmp(e->data.symbol.name, name) == 0);
}

static bool is_known_const(const Expr* e) {
    return sym_is(e, SYM_Pi) || sym_is(e, SYM_E) || sym_is(e, SYM_I) ||
           sym_is(e, "EulerGamma") || sym_is(e, "Degree") ||
           sym_is(e, "GoldenRatio") || sym_is(e, "Catalan") ||
           sym_is(e, "Infinity") || sym_is(e, "Indeterminate") ||
           sym_is(e, "ComplexInfinity");
}

static bool contains_named_symbol(const Expr* e, const char* name) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return sym_is(e, name);
    if (e->type == EXPR_FUNCTION) {
        if (contains_named_symbol(e->data.function.head, name)) return true;
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (contains_named_symbol(e->data.function.args[i], name)) return true;
    }
    return false;
}

/* ------------------------------------------------------------------ */
/*  kernel classification                                             */
/* ------------------------------------------------------------------ */

/* Circular kernels use t = E^(I x); the hyperbolic set (…H) and the real
 * exponential K_EXPR use t = E^(x).  A single expression is either circular or
 * hyperbolic — never both on one t axis (decide_with_var picks the mode). */
typedef enum {
    K_SIN, K_COS, K_TAN, K_COT, K_SEC, K_CSC, K_EXP,        /* circular, t=E^(I x) */
    K_SINH, K_COSH, K_TANH, K_COTH, K_SECH, K_CSCH, K_EXPR  /* hyperbolic, t=E^(x) */
} KernelKind;

/* Evaluate q = num / (mul * var); Integer when q is a genuine integer. */
static Expr* ratio_over_var(const Expr* num, const Expr* var, const char* mul) {
    Expr* denom = mul ? mk_fn2(SYM_Times, mk_sym(mul), expr_copy((Expr*)var))
                      : expr_copy((Expr*)var);
    Expr* prod = mk_fn2(SYM_Times, expr_copy((Expr*)num),
                        mk_fn2(SYM_Power, denom, mk_int(-1)));
    return eval_and_free(prod);
}

/* If `e` is a supported single trig/exp kernel of `var` in the requested mode,
 * set *kind and the integer multiple *m and return true.  When `hyp` is false
 * the circular kernels are recognised (Sin/Cos/…, and E^(k I var), kernel
 * t = E^(I var)); when true the hyperbolic set is recognised (Sinh/Cosh/…, and
 * the REAL exponential E^(k var), kernel t = E^(var)).  The mode split keeps
 * the two kernel families off a single t axis — an expression that mixes them
 * declines (see decide_with_var). */
static bool classify_kernel(const Expr* e, const Expr* var,
                            KernelKind* kind, long* m, bool hyp) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    size_t n = e->data.function.arg_count;
    if (!h || h->type != EXPR_SYMBOL) return false;
    const char* hn = h->data.symbol.name;

    const Expr* exponent = NULL;
    if (sym_is(h, SYM_Exp) && n == 1) exponent = e->data.function.args[0];
    else if (sym_is(h, SYM_Power) && n == 2 &&
             sym_is(e->data.function.args[0], SYM_E))
        exponent = e->data.function.args[1];
    if (exponent) {
        /* circular: exponent = k I var; hyperbolic: exponent = k var. */
        Expr* q = ratio_over_var(exponent, var, hyp ? NULL : SYM_I);
        bool okint = q && q->type == EXPR_INTEGER && q->data.integer != 0;
        if (okint) { *kind = hyp ? K_EXPR : K_EXP; *m = q->data.integer; }
        if (q) expr_free(q);
        return okint;
    }

    KernelKind k;
    if (!hyp) {
        if (sym_is(h, SYM_Sin))          k = K_SIN;
        else if (sym_is(h, SYM_Cos))     k = K_COS;
        else if (hn == SYM_Tan) k = K_TAN;
        else if (hn == SYM_Cot) k = K_COT;
        else if (hn == SYM_Sec) k = K_SEC;
        else if (hn == SYM_Csc) k = K_CSC;
        else return false;
    } else {
        if (hn == SYM_Sinh)      k = K_SINH;
        else if (hn == SYM_Cosh) k = K_COSH;
        else if (hn == SYM_Tanh) k = K_TANH;
        else if (hn == SYM_Coth) k = K_COTH;
        else if (hn == SYM_Sech) k = K_SECH;
        else if (hn == SYM_Csch) k = K_CSCH;
        else return false;
    }
    if (n != 1) return false;
    Expr* q = ratio_over_var(e->data.function.args[0], var, NULL);
    bool okint = q && q->type == EXPR_INTEGER && q->data.integer != 0;
    if (okint) { *kind = k; *m = q->data.integer; }
    if (q) expr_free(q);
    return okint;
}

/* ------------------------------------------------------------------ */
/*  generator collection                                              */
/* ------------------------------------------------------------------ */

typedef struct { Expr* node; KernelKind kind; long m; } Kernel;
typedef struct { Kernel* items; size_t count, cap; } KernelSet;

/* Non-kernel independent generators: opaque x-dependent subterms and, appended
 * later, the free-parameter symbols. Each becomes one grid axis. */
typedef struct { Expr** items; size_t count, cap; } AtomSet;

static void kset_add(KernelSet* ks, const Expr* e, KernelKind kind, long m) {
    for (size_t i = 0; i < ks->count; i++)
        if (expr_eq(ks->items[i].node, e)) return;
    if (ks->count == ks->cap) {
        ks->cap = ks->cap ? ks->cap * 2 : 8;
        ks->items = realloc(ks->items, ks->cap * sizeof(Kernel));
    }
    ks->items[ks->count].node = expr_copy((Expr*)e);
    ks->items[ks->count].kind = kind;
    ks->items[ks->count].m    = m;
    ks->count++;
}
static void kset_free(KernelSet* ks) {
    for (size_t i = 0; i < ks->count; i++) expr_free(ks->items[i].node);
    free(ks->items);
}

static void aset_add(AtomSet* as, Expr* owned) {
    for (size_t i = 0; i < as->count; i++)
        if (expr_eq(as->items[i], owned)) { expr_free(owned); return; }
    if (as->count == as->cap) {
        as->cap = as->cap ? as->cap * 2 : 8;
        as->items = realloc(as->items, as->cap * sizeof(Expr*));
    }
    as->items[as->count++] = owned;
}
static void aset_free(AtomSet* as) {
    for (size_t i = 0; i < as->count; i++) expr_free(as->items[i]);
    free(as->items);
}

/* True iff `e` is a trig/hyperbolic/exponential term of `var` whose argument is
 * a RATIONAL, NON-integer multiple of `var` (a half-/third-angle such as
 * Tanh[x/2], Sin[x/3], E^(x/2)) that classify_kernel could not capture on the
 * integer-power t axis.  Such a term is algebraically DEPENDENT on the captured
 * integer-multiple kernels (all are powers of a common E^(x/M)); treating it as
 * an independent opaque generator would be unsound (a spurious nonzero point →
 * wrong FALSE).  The grid declines on it instead — the numeric sampler then
 * decides the identity.  A NON-commensurate argument (x^2, Log[x], …) is a
 * genuinely independent transcendental and remains an opaque generator. */
static bool kernel_like_commensurate(const Expr* e, const Expr* var, bool hyp) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (!h || h->type != EXPR_SYMBOL) return false;
    size_t n = e->data.function.arg_count;
    const Expr* arg = NULL; const char* mul = NULL;
    if (sym_is(h, SYM_Exp) && n == 1) { arg = e->data.function.args[0]; mul = hyp ? NULL : SYM_I; }
    else if (sym_is(h, SYM_Power) && n == 2 && sym_is(e->data.function.args[0], SYM_E)) {
        arg = e->data.function.args[1]; mul = hyp ? NULL : SYM_I;
    } else {
        const char* nm = h->data.symbol.name;
        bool trig = sym_is(h, SYM_Sin) || sym_is(h, SYM_Cos) ||
            nm == SYM_Tan  || nm == SYM_Cot  ||
            nm == SYM_Sec  || nm == SYM_Csc  ||
            nm == SYM_Sinh || nm == SYM_Cosh ||
            nm == SYM_Tanh || nm == SYM_Coth ||
            nm == SYM_Sech || nm == SYM_Csch;
        if (!trig || n != 1) return false;
        arg = e->data.function.args[0];
    }
    Expr* q = ratio_over_var(arg, var, mul);
    bool comm = q && q->type == EXPR_FUNCTION &&
                sym_is(q->data.function.head, SYM_Rational);
    if (q) expr_free(q);
    return comm;
}

/* Walk `e`, recording trig/exp kernels and opaque x-dependent generators.
 * *supported becomes false on a bare `var` (non-kernel polynomial dependence)
 * or any structure that cannot be treated as a rational function of the
 * generators. `vn` is the kernel-variable name. */
static void collect(const Expr* e, const Expr* var, const char* vn,
                    KernelSet* ks, AtomSet* opaque, bool* supported, bool hyp) {
    if (!e || !*supported) return;

    KernelKind kind; long m;
    if (classify_kernel(e, var, &kind, &m, hyp)) { kset_add(ks, e, kind, m); return; }

    if (e->type == EXPR_SYMBOL) {
        if (sym_is(e, vn)) *supported = false;   /* bare var, not in a kernel */
        return;                                  /* param/const → coefficient */
    }
    if (e->type != EXPR_FUNCTION) return;        /* number */

    const Expr* h = e->data.function.head;
    size_t n = e->data.function.arg_count;

    if (sym_is(h, SYM_Plus) || sym_is(h, SYM_Times)) {
        for (size_t i = 0; i < n; i++)
            collect(e->data.function.args[i], var, vn, ks, opaque, supported, hyp);
        return;
    }
    if (sym_is(h, SYM_Power) && n == 2 &&
        e->data.function.args[1]->type == EXPR_INTEGER) {
        collect(e->data.function.args[0], var, vn, ks, opaque, supported, hyp);
        return;
    }
    /* A commensurate non-integer kernel (Tanh[x/2] alongside Cosh[x]) is a
     * DEPENDENT kernel the integer-power t axis cannot represent — decline
     * rather than mis-treat it as an independent opaque (which would give a
     * spurious FALSE). */
    if (kernel_like_commensurate(e, var, hyp)) { *supported = false; return; }
    /* Any other head. If it involves the variable it is an opaque independent
     * generator (Log[...], Sqrt[...], non-integer power, unknown f[...]); if
     * not, it is a constant coefficient. */
    if (contains_named_symbol(e, vn)) aset_add(opaque, expr_copy((Expr*)e));
}

/* ------------------------------------------------------------------ */
/*  degree bounds (numerator degree in one generator axis)            */
/* ------------------------------------------------------------------ */

typedef struct { long n, d; bool ok; } Deg;

/* Numerator/denominator degree bounds of `e` in one axis.
 * axis == -1 → the kernel t; kernels contribute per head/|m|, atoms are t-free.
 * axis >= 0  → atoms[axis]; that atom has degree 1, kernels and other atoms 0. */
static Deg poly_deg(const Expr* e, const Expr* var,
                    Expr** atoms, size_t natoms, long axis, bool hyp) {
    Deg r = { 0, 0, true };
    if (!e) return r;

    KernelKind kind; long m;
    if (classify_kernel(e, var, &kind, &m, hyp)) {
        if (axis != -1) return r;                /* kernel is t-only */
        long a = m < 0 ? -m : m;
        switch (kind) {
            case K_COS:  case K_SIN:
            case K_COSH: case K_SINH: r.n = 2 * a; r.d = a;         return r;
            case K_SEC:  case K_CSC:
            case K_SECH: case K_CSCH: r.n = a;     r.d = 2 * a;     return r;
            case K_TAN:  case K_COT:
            case K_TANH: case K_COTH: r.n = 3 * a; r.d = 3 * a;     return r;
            case K_EXP:  case K_EXPR: r.n = m > 0 ? m : 0; r.d = m < 0 ? -m : 0; return r;
        }
    }
    for (size_t i = 0; i < natoms; i++)
        if (expr_eq(e, atoms[i])) { if (axis == (long)i) r.n = 1; return r; }

    if (e->type != EXPR_FUNCTION) return r;      /* number / const / param */
    const Expr* h = e->data.function.head;
    size_t n = e->data.function.arg_count;

    if (sym_is(h, SYM_Plus)) {
        long sumd = 0;
        Deg* cs = malloc(n * sizeof(Deg));
        for (size_t i = 0; i < n; i++) {
            cs[i] = poly_deg(e->data.function.args[i], var, atoms, natoms, axis, hyp);
            if (!cs[i].ok) { r.ok = false; free(cs); return r; }
            sumd += cs[i].d;
        }
        long best = 0;
        for (size_t i = 0; i < n; i++) {
            long cand = cs[i].n + (sumd - cs[i].d);
            if (cand > best) best = cand;
        }
        r.n = best; r.d = sumd; free(cs); return r;
    }
    if (sym_is(h, SYM_Times)) {
        for (size_t i = 0; i < n; i++) {
            Deg c = poly_deg(e->data.function.args[i], var, atoms, natoms, axis, hyp);
            if (!c.ok) { r.ok = false; return r; }
            r.n += c.n; r.d += c.d;
        }
        return r;
    }
    if (sym_is(h, SYM_Power) && n == 2 &&
        e->data.function.args[1]->type == EXPR_INTEGER) {
        long p = e->data.function.args[1]->data.integer;
        Deg base = poly_deg(e->data.function.args[0], var, atoms, natoms, axis, hyp);
        if (!base.ok) { r.ok = false; return r; }
        long ap = p < 0 ? -p : p;
        if (p >= 0) { r.n = ap * base.n; r.d = ap * base.d; }
        else        { r.n = ap * base.d; r.d = ap * base.n; }
        return r;
    }
    /* Any other head that is free of the kernel variable is a constant
     * coefficient — degree 0 in every axis — regardless of its head.  This
     * covers explicit Gaussian-rational literals `Complex[a, b]` (an I-laden
     * diff-back D[G]-f carries them directly), `Sqrt[2]`, `Pi`, etc.  collect()
     * already treats every var-free subterm as a constant; without the same
     * treatment here, poly_deg trips its unbounded-head fallback on the
     * `Complex[...]` coefficients and the whole exact test declines (the
     * Csc[x]^3 / I-laden rational-trig diff-back). `r` is still {0, 0, ok}. */
    if (var && var->type == EXPR_SYMBOL &&
        !contains_named_symbol(e, var->data.symbol.name)) return r;
    r.ok = false;                                /* genuinely unbounded head */
    return r;
}

/* ------------------------------------------------------------------ */
/*  exact kernel value at t = t0                                      */
/* ------------------------------------------------------------------ */

static Expr* pw(long t0, long m) { return mk_fn2(SYM_Power, mk_int(t0), mk_int(m)); }

static Expr* kernel_value(KernelKind kind, long m, long t0) {
    Expr* I = mk_sym(SYM_I);
    switch (kind) {
        case K_EXP:
            expr_free(I); return pw(t0, m);
        case K_COS:
            expr_free(I);
            return mk_fn2(SYM_Times, mk_fn2(SYM_Power, mk_int(2), mk_int(-1)),
                          mk_fn2(SYM_Plus, pw(t0, m), pw(t0, -m)));
        case K_SIN:
            return mk_fn2(SYM_Times,
                mk_fn2(SYM_Power, mk_fn2(SYM_Times, mk_int(2), I), mk_int(-1)),
                mk_fn2(SYM_Plus, pw(t0, m), mk_fn2(SYM_Times, mk_int(-1), pw(t0, -m))));
        case K_SEC:
            expr_free(I);
            return mk_fn2(SYM_Times, mk_int(2),
                mk_fn2(SYM_Power, mk_fn2(SYM_Plus, pw(t0, m), pw(t0, -m)), mk_int(-1)));
        case K_CSC:
            return mk_fn2(SYM_Times, mk_fn2(SYM_Times, mk_int(2), I),
                mk_fn2(SYM_Power,
                    mk_fn2(SYM_Plus, pw(t0, m), mk_fn2(SYM_Times, mk_int(-1), pw(t0, -m))),
                    mk_int(-1)));
        case K_TAN:
            return mk_fn2(SYM_Times, mk_fn2(SYM_Power, I, mk_int(-1)),
                mk_fn2(SYM_Times,
                    mk_fn2(SYM_Plus, pw(t0, m), mk_fn2(SYM_Times, mk_int(-1), pw(t0, -m))),
                    mk_fn2(SYM_Power, mk_fn2(SYM_Plus, pw(t0, m), pw(t0, -m)), mk_int(-1))));
        case K_COT:
            return mk_fn2(SYM_Times, I,
                mk_fn2(SYM_Times, mk_fn2(SYM_Plus, pw(t0, m), pw(t0, -m)),
                    mk_fn2(SYM_Power,
                        mk_fn2(SYM_Plus, pw(t0, m), mk_fn2(SYM_Times, mk_int(-1), pw(t0, -m))),
                        mk_int(-1))));
        /* Hyperbolic kernels, t = E^(x): I-free analogues of the circular
         * forms.  Cosh[k x] = (t^k + t^-k)/2, Sinh[k x] = (t^k - t^-k)/2,
         * Sech = 2/(t^k+t^-k), Csch = 2/(t^k-t^-k), Tanh = (t^k-t^-k)/(t^k+t^-k),
         * Coth = (t^k+t^-k)/(t^k-t^-k).  E^(k x) = t^k. */
        case K_EXPR:
            expr_free(I); return pw(t0, m);
        case K_COSH:
            expr_free(I);
            return mk_fn2(SYM_Times, mk_fn2(SYM_Power, mk_int(2), mk_int(-1)),
                          mk_fn2(SYM_Plus, pw(t0, m), pw(t0, -m)));
        case K_SINH:
            expr_free(I);
            return mk_fn2(SYM_Times, mk_fn2(SYM_Power, mk_int(2), mk_int(-1)),
                mk_fn2(SYM_Plus, pw(t0, m), mk_fn2(SYM_Times, mk_int(-1), pw(t0, -m))));
        case K_SECH:
            expr_free(I);
            return mk_fn2(SYM_Times, mk_int(2),
                mk_fn2(SYM_Power, mk_fn2(SYM_Plus, pw(t0, m), pw(t0, -m)), mk_int(-1)));
        case K_CSCH:
            expr_free(I);
            return mk_fn2(SYM_Times, mk_int(2),
                mk_fn2(SYM_Power,
                    mk_fn2(SYM_Plus, pw(t0, m), mk_fn2(SYM_Times, mk_int(-1), pw(t0, -m))),
                    mk_int(-1)));
        case K_TANH:
            expr_free(I);
            return mk_fn2(SYM_Times,
                mk_fn2(SYM_Plus, pw(t0, m), mk_fn2(SYM_Times, mk_int(-1), pw(t0, -m))),
                mk_fn2(SYM_Power, mk_fn2(SYM_Plus, pw(t0, m), pw(t0, -m)), mk_int(-1)));
        case K_COTH:
            expr_free(I);
            return mk_fn2(SYM_Times, mk_fn2(SYM_Plus, pw(t0, m), pw(t0, -m)),
                mk_fn2(SYM_Power,
                    mk_fn2(SYM_Plus, pw(t0, m), mk_fn2(SYM_Times, mk_int(-1), pw(t0, -m))),
                    mk_int(-1)));
    }
    expr_free(I);
    return mk_int(0);
}

/* ------------------------------------------------------------------ */
/*  point evaluation                                                  */
/* ------------------------------------------------------------------ */

static bool num_is_zero(const Expr* e) {
    if (!e) return false;
    switch (e->type) {
        case EXPR_INTEGER: return e->data.integer == 0;
        case EXPR_REAL:    return e->data.real == 0.0;
        case EXPR_BIGINT:  return mpz_sgn(e->data.bigint) == 0;
        default: break;
    }
    if (e->type == EXPR_FUNCTION && e->data.function.arg_count == 2 &&
        sym_is(e->data.function.head, SYM_Rational))
        return num_is_zero(e->data.function.args[0]);
    if (e->type == EXPR_FUNCTION && e->data.function.arg_count == 2 &&
        sym_is(e->data.function.head, SYM_Complex))
        return num_is_zero(e->data.function.args[0]) &&
               num_is_zero(e->data.function.args[1]);
    return false;
}

typedef enum { PT_ZERO, PT_NONZERO, PT_POLE, PT_UNDECIDED } PointResult;

static PointResult classify_point(const Expr* e) {
    if (!e) return PT_UNDECIDED;
    if (sym_is(e, "ComplexInfinity") || sym_is(e, "Indeterminate")) return PT_POLE;
    if (e->type == EXPR_FUNCTION &&
        (sym_is(e->data.function.head, "DirectedInfinity") ||
         sym_is(e->data.function.head, "Infinity")))
        return PT_POLE;
    if (num_is_zero(e)) return PT_ZERO;
    if (expr_is_numeric_like(e)) return PT_NONZERO;
    return PT_UNDECIDED;
}

/* Evaluate `df` with kernels → value at t0 and each atom → its axis value. */
static PointResult eval_point(const Expr* df, const KernelSet* ks, long t0,
                              Expr** atoms, const long* avals, size_t natoms) {
    size_t nrules = ks->count + natoms;
    Expr** rules = malloc(nrules * sizeof(Expr*));
    for (size_t i = 0; i < ks->count; i++)
        rules[i] = mk_fn2(SYM_Rule, expr_copy(ks->items[i].node),
                          kernel_value(ks->items[i].kind, ks->items[i].m, t0));
    for (size_t j = 0; j < natoms; j++)
        rules[ks->count + j] = mk_fn2(SYM_Rule, expr_copy(atoms[j]), mk_int(avals[j]));

    Expr* rulelist = expr_new_function(mk_sym(SYM_List), rules, nrules);
    free(rules);
    /* A grid point is an exact value of the kernels, and it can be a pole of
     * df (Tan at t0 = I, a denominator vanishing at a root of unity): that is
     * PT_POLE, an expected outcome of the probe, so its 1/0 is muted -- it is
     * neither shown nor counted by Check[] (PossibleZeroQ[10/(-17 + 8 Cos[2 x])
     * + 10/(9 Cos[x]^2 + 25 Sin[x]^2)] printed Power::infy and
     * Infinity::indet). */
    arith_warnings_mute_push();
    Expr* val = eval_and_free(mk_fn2(SYM_ReplaceAll, expr_copy((Expr*)df), rulelist));
    PointResult r = classify_point(val);
    /* Algebraic-extension residue.  When the antiderivative carries a radical
     * coefficient (e.g. the Q(Sqrt[3]) partial-fraction constants in the
     * 1/(2 + Cosh[x]) diff-back), the substituted point is an exact numeric
     * constant in Q(alpha) that the cheap classifier leaves UNDECIDED (a
     * Sqrt in a denominator is not obviously zero).  Together rationalises it
     * over the extension exactly, so a genuine zero certifies as PT_ZERO; a
     * genuine nonzero stays nonzero — still sound.  Only fires on the rare
     * undecided point (plain rational points are decided above), so the extra
     * Together is cost-free in the common case. */
    if (r == PT_UNDECIDED && val) {
        Expr* tg = eval_and_free(mk_fn1("Together", expr_copy(val)));
        PointResult r2 = classify_point(tg);
        if (r2 != PT_UNDECIDED) r = r2;
        if (tg) expr_free(tg);
    }
    arith_warnings_mute_pop();
    if (val) expr_free(val);
    return r;
}

/* ------------------------------------------------------------------ */
/*  tensor-grid certification                                         */
/* ------------------------------------------------------------------ */

static bool grid_next(long* idx, const long* deg, size_t nv) {
    for (size_t v = 0; v < nv; v++) {
        if (idx[v] < deg[v]) { idx[v]++; return true; }
        idx[v] = 0;
    }
    return false;
}

/* Append distinct free-parameter symbols (not the kernel var, not constants)
 * as further Atom axes; aset_add dedups against opaque generators. */
static void gather_params(const Expr* e, const char* vn, AtomSet* atoms) {
    if (!e) return;
    if (e->type == EXPR_SYMBOL) {
        if (!sym_is(e, vn) && !is_known_const(e))
            aset_add(atoms, expr_copy((Expr*)e));
        return;
    }
    if (e->type == EXPR_FUNCTION)
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            gather_params(e->data.function.args[i], vn, atoms);
}

/* Scan `e` for the presence of circular vs hyperbolic kernels of `var`, so the
 * caller can pick a single kernel mode.  A Sin/Cos/…/E^(k I var) node marks
 * circular; a Sinh/Cosh/…/E^(k var) (real exponent) node marks hyperbolic.
 * The two families need different kernels (t = E^(I var) vs t = E^(var)), so an
 * expression carrying both is declined rather than forced onto one t axis. */
static void scan_modes(const Expr* e, const Expr* var,
                       bool* has_circ, bool* has_hyp) {
    if (!e || e->type != EXPR_FUNCTION) return;
    KernelKind k; long m;
    if (classify_kernel(e, var, &k, &m, false)) { *has_circ = true; return; }
    if (classify_kernel(e, var, &k, &m, true))  { *has_hyp  = true; return; }
    scan_modes(e->data.function.head, var, has_circ, has_hyp);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        scan_modes(e->data.function.args[i], var, has_circ, has_hyp);
}

static TrigExpZeroResult decide_with_var_mode(const Expr* e, const Expr* var,
                                              bool hyp) {
    const char* vn = var->data.symbol.name;

    KernelSet ks = {0};
    AtomSet atoms = {0};                          /* opaque generators, then params */
    bool supported = true;
    collect(e, var, vn, &ks, &atoms, &supported, hyp);
    if (!supported || ks.count == 0) { kset_free(&ks); aset_free(&atoms); return TRIGEXP_ZERO_UNKNOWN; }

    /* The opaque x-dependent generators are treated as independent axes, which
     * is sound for a TRUE (an identity in independent generators survives any
     * specialisation) but NOT for a FALSE: they may be algebraically dependent
     * on each other or on the kernel -- E^(t/2) and E^((-1/2 - I) t) next to
     * Cos[t] (E^(t/2) (E^((-1/2-I) t) + E^((-1/2+I) t)) - 2 Cos[t] == 0 was
     * reported non-zero, DSolve corpus 2.2.12-1118), or Sqrt[Cos[t]], algebraic
     * over the kernel field.  With any opaque present a non-zero grid point
     * proves nothing; the numeric sampler decides instead. */
    size_t n_opaque = atoms.count;

    /* Append free-parameter symbols (symbols other than the kernel variable)
     * as further independent axes; aset_add dedups against the opaques. */
    gather_params(e, vn, &atoms);

    size_t naxes = 1 + atoms.count;               /* axis 0 = t, then atoms */
    if (naxes > TEZ_MAX_AXES) { kset_free(&ks); aset_free(&atoms); return TRIGEXP_ZERO_UNKNOWN; }

    long* deg = malloc(naxes * sizeof(long));
    Deg dt = poly_deg(e, var, atoms.items, atoms.count, -1, hyp);
    if (!dt.ok || dt.n > TEZ_MAX_AXIS_DEGREE) {
        free(deg); kset_free(&ks); aset_free(&atoms); return TRIGEXP_ZERO_UNKNOWN;
    }
    deg[0] = dt.n;
    for (size_t j = 0; j < atoms.count; j++) {
        Deg da = poly_deg(e, var, atoms.items, atoms.count, (long)j, hyp);
        if (!da.ok || da.n > TEZ_MAX_AXIS_DEGREE) {
            free(deg); kset_free(&ks); aset_free(&atoms); return TRIGEXP_ZERO_UNKNOWN;
        }
        deg[j + 1] = da.n;
    }

    double grid = 1.0;
    for (size_t v = 0; v < naxes; v++) grid *= (double)(deg[v] + 1);
    if (grid > (double)TEZ_MAX_GRID_POINTS) {
        free(deg); kset_free(&ks); aset_free(&atoms); return TRIGEXP_ZERO_UNKNOWN;
    }

    TrigExpZeroResult verdict = TRIGEXP_ZERO_UNKNOWN;
    for (int attempt = 0; attempt < TEZ_POLE_RETRIES; attempt++) {
        long base = 2 + attempt;
        long* idx = calloc(naxes, sizeof(long));
        long* avals = atoms.count ? malloc(atoms.count * sizeof(long)) : NULL;
        bool pole = false, undecided = false, nonzero = false;
        do {
            long t0 = base + idx[0];
            for (size_t j = 0; j < atoms.count; j++)
                avals[j] = base + idx[j + 1] + (long)(2 * j);   /* distinct axes */
            PointResult pr = eval_point(e, &ks, t0, atoms.items, avals, atoms.count);
            if (pr == PT_POLE)      { pole = true; break; }
            if (pr == PT_UNDECIDED) { undecided = true; break; }
            if (pr == PT_NONZERO)   { nonzero = true; break; }
        } while (grid_next(idx, deg, naxes));
        free(idx); free(avals);

        if (nonzero)   { verdict = n_opaque ? TRIGEXP_ZERO_UNKNOWN : TRIGEXP_ZERO_FALSE; break; }
        if (undecided) { verdict = TRIGEXP_ZERO_UNKNOWN; break; }
        if (pole)      continue;
        verdict = TRIGEXP_ZERO_TRUE;
        break;
    }

    free(deg); kset_free(&ks); aset_free(&atoms);
    return verdict;
}

/* Pick the kernel mode (circular t = E^(I var) or hyperbolic t = E^(var)) from
 * which kernel family is present, then run the grid certification in that mode.
 * An expression carrying BOTH families would need two independent kernels; it
 * is declined (UNKNOWN) rather than risk collapsing them onto one t axis. */
static TrigExpZeroResult decide_with_var(const Expr* e, const Expr* var) {
    bool has_circ = false, has_hyp = false;
    scan_modes(e, var, &has_circ, &has_hyp);
    if (has_circ && has_hyp) return TRIGEXP_ZERO_UNKNOWN;
    return decide_with_var_mode(e, var, has_hyp);
}

/* ------------------------------------------------------------------ */
/*  kernel-variable detection + public entry points                   */
/* ------------------------------------------------------------------ */

typedef struct { char** names; size_t count, cap; } NameSet;
static void nset_add(NameSet* s, const char* name) {
    for (size_t i = 0; i < s->count; i++) if (strcmp(s->names[i], name) == 0) return;
    if (s->count == s->cap) { s->cap = s->cap ? s->cap * 2 : 4;
        s->names = realloc(s->names, s->cap * sizeof(char*)); }
    s->names[s->count++] = mathilda_strdup(name);
}
static void nset_free(NameSet* s) {
    for (size_t i = 0; i < s->count; i++) free(s->names[i]);
    free(s->names);
}
static void collect_leaf_syms(const Expr* e, NameSet* s) {
    if (!e) return;
    if (e->type == EXPR_SYMBOL) { if (!is_known_const(e)) nset_add(s, e->data.symbol.name); return; }
    if (e->type == EXPR_FUNCTION)
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            collect_leaf_syms(e->data.function.args[i], s);
}
/* Kernel-variable candidates: free symbols inside a trig/hyp arg or exp exponent. */
static void collect_kernel_vars(const Expr* e, NameSet* s) {
    if (!e || e->type != EXPR_FUNCTION) return;
    const Expr* h = e->data.function.head;
    size_t n = e->data.function.arg_count;
    bool trig = h && h->type == EXPR_SYMBOL &&
        (sym_is(h, SYM_Sin) || sym_is(h, SYM_Cos) ||
         h->data.symbol.name == SYM_Tan || h->data.symbol.name == SYM_Cot ||
         h->data.symbol.name == SYM_Sec || h->data.symbol.name == SYM_Csc ||
         h->data.symbol.name == SYM_Sinh || h->data.symbol.name == SYM_Cosh ||
         h->data.symbol.name == SYM_Tanh || h->data.symbol.name == SYM_Coth ||
         h->data.symbol.name == SYM_Sech || h->data.symbol.name == SYM_Csch);
    if (trig && n == 1) collect_leaf_syms(e->data.function.args[0], s);
    else if (sym_is(h, SYM_Exp) && n == 1) collect_leaf_syms(e->data.function.args[0], s);
    else if (sym_is(h, SYM_Power) && n == 2 && sym_is(e->data.function.args[0], SYM_E))
        collect_leaf_syms(e->data.function.args[1], s);
    for (size_t i = 0; i < n; i++) collect_kernel_vars(e->data.function.args[i], s);
}

static TrigExpZeroResult decide_core(const Expr* e) {
    NameSet kv = {0};
    collect_kernel_vars(e, &kv);
    TrigExpZeroResult r = TRIGEXP_ZERO_UNKNOWN;
    if (kv.count == 1) {
        Expr* var = mk_sym(kv.names[0]);
        r = decide_with_var(e, var);
        expr_free(var);
    }
    nset_free(&kv);
    return r;
}

/* ------------------------------------------------------------------ */
/*  constant (root-of-unity) phase angle-expansion                    */
/* ------------------------------------------------------------------ */

/* classify_kernel only accepts an INTEGER multiple of the kernel variable, so a
 * trig/hyperbolic head with an AFFINE argument — a circular head at k x + c Pi
 * (Tan[x + Pi/3], Tan[Pi/2 - x]) or a hyperbolic head at k x + i c Pi
 * (Tanh[x + I Pi], Tanh[I Pi/2 - x], the Tanh triple-sum) — is treated as an
 * opaque independent generator and the grid declines, even on a true identity.
 * As a fallback (only when the direct test declined) we rewrite each such head
 * via its angle-addition formula, keeping the k x part as the kernel and leaving
 * the constant trig/hyperbolic of the phase as exact coefficients: Sin[c Pi] /
 * Cos[c Pi] (circular) and Cosh[i c Pi] = Cos[c Pi], Sinh[i c Pi] = i Sin[c Pi]
 * (hyperbolic) all fold to Q(zeta) / i Q(zeta) algebraic numbers the grid's
 * point evaluator decides via its Together residue path.  The rewrite is an
 * exact identity, so it can only turn a declined case into a decided
 * TRUE/FALSE -- never a false zero. */

static Expr* ph_sin(Expr* a) { return mk_fn1(SYM_Sin, a); }
static Expr* ph_cos(Expr* a) { return mk_fn1(SYM_Cos, a); }

/* Sin[A + C] = Sin[A] Cos[C] + Cos[A] Sin[C] (A, C borrowed). */
static Expr* addf_sin(const Expr* A, const Expr* C) {
    return mk_fn2(SYM_Plus,
        mk_fn2(SYM_Times, ph_sin(expr_copy((Expr*)A)), ph_cos(expr_copy((Expr*)C))),
        mk_fn2(SYM_Times, ph_cos(expr_copy((Expr*)A)), ph_sin(expr_copy((Expr*)C))));
}
/* Cos[A + C] = Cos[A] Cos[C] - Sin[A] Sin[C]. */
static Expr* addf_cos(const Expr* A, const Expr* C) {
    return mk_fn2(SYM_Plus,
        mk_fn2(SYM_Times, ph_cos(expr_copy((Expr*)A)), ph_cos(expr_copy((Expr*)C))),
        mk_fn2(SYM_Times, mk_int(-1),
            mk_fn2(SYM_Times, ph_sin(expr_copy((Expr*)A)), ph_sin(expr_copy((Expr*)C)))));
}

/* Hyperbolic analogues (note the + sign in the Cosh addition formula). For a
 * constant phase C = i c Pi the evaluator folds Cosh[C] -> Cos[c Pi] and
 * Sinh[C] -> i Sin[c Pi], exact Q(zeta) / i*Q(zeta) coefficients. */
static Expr* ph_sinh(Expr* a) { return mk_fn1("Sinh", a); }
static Expr* ph_cosh(Expr* a) { return mk_fn1("Cosh", a); }

/* Sinh[A + C] = Sinh[A] Cosh[C] + Cosh[A] Sinh[C] (A, C borrowed). */
static Expr* addf_sinh(const Expr* A, const Expr* C) {
    return mk_fn2(SYM_Plus,
        mk_fn2(SYM_Times, ph_sinh(expr_copy((Expr*)A)), ph_cosh(expr_copy((Expr*)C))),
        mk_fn2(SYM_Times, ph_cosh(expr_copy((Expr*)A)), ph_sinh(expr_copy((Expr*)C))));
}
/* Cosh[A + C] = Cosh[A] Cosh[C] + Sinh[A] Sinh[C]. */
static Expr* addf_cosh(const Expr* A, const Expr* C) {
    return mk_fn2(SYM_Plus,
        mk_fn2(SYM_Times, ph_cosh(expr_copy((Expr*)A)), ph_cosh(expr_copy((Expr*)C))),
        mk_fn2(SYM_Times, ph_sinh(expr_copy((Expr*)A)), ph_sinh(expr_copy((Expr*)C))));
}

static Expr* make_plus(Expr** terms, size_t n) {
    if (n == 0) return mk_int(0);
    if (n == 1) return terms[0];
    return expr_new_function(mk_sym(SYM_Plus), terms, n);
}

/* Is C/divisor a nonzero rational (Integer or Rational)? divisor is Pi for a
 * circular phase, i Pi for a hyperbolic phase. */
static bool is_rational_multiple_of(const Expr* C, const char* vn, Expr* divisor) {
    if (!C || contains_named_symbol(C, vn)) { expr_free(divisor); return false; }
    Expr* q = eval_and_free(mk_fn2(SYM_Times, expr_copy((Expr*)C),
                                   mk_fn2(SYM_Power, divisor, mk_int(-1))));
    bool ok = q && ((q->type == EXPR_INTEGER && q->data.integer != 0) ||
                    (q->type == EXPR_FUNCTION && q->data.function.arg_count == 2 &&
                     sym_is(q->data.function.head, SYM_Rational)));
    if (q) expr_free(q);
    return ok;
}
/* C a nonzero var-free rational multiple of Pi (circular constant phase). */
static bool is_pi_rational_const(const Expr* C, const char* vn) {
    return is_rational_multiple_of(C, vn, mk_sym(SYM_Pi));
}
/* C a nonzero var-free rational multiple of i Pi (hyperbolic constant phase:
 * Cosh[C] and Sinh[C] then fold to exact Cos / i Sin of a rational angle). */
static bool is_i_pi_rational_const(const Expr* C, const char* vn) {
    return is_rational_multiple_of(C, vn,
        mk_fn2(SYM_Times, mk_fn2(SYM_Complex, mk_int(0), mk_int(1)), mk_sym(SYM_Pi)));
}

/* Split `arg` = Plus[...] into var-dependent A and var-free C (both owned),
 * returning true when both parts are nonempty.  The caller validates C per head
 * family (rational multiple of Pi for circular, of i Pi for hyperbolic). */
static bool split_affine_phase(const Expr* arg, const char* vn, Expr** A, Expr** C) {
    if (!arg || arg->type != EXPR_FUNCTION ||
        !sym_is(arg->data.function.head, SYM_Plus)) return false;
    size_t n = arg->data.function.arg_count;
    Expr** at = malloc(n * sizeof(Expr*));
    Expr** ct = malloc(n * sizeof(Expr*));
    size_t na = 0, nc = 0;
    for (size_t i = 0; i < n; i++) {
        const Expr* term = arg->data.function.args[i];
        if (contains_named_symbol(term, vn)) at[na++] = expr_copy((Expr*)term);
        else                                 ct[nc++] = expr_copy((Expr*)term);
    }
    if (na == 0 || nc == 0) {
        for (size_t i = 0; i < na; i++) expr_free(at[i]);
        for (size_t i = 0; i < nc; i++) expr_free(ct[i]);
        free(at); free(ct);
        return false;
    }
    *A = make_plus(at, na);
    *C = make_plus(ct, nc);
    free(at); free(ct);
    return true;
}

typedef Expr* (*AddFormula)(const Expr*, const Expr*);

static Expr* expand_pi_phase(const Expr* e, const char* vn) {
    if (!e) return NULL;
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    const Expr* h = e->data.function.head;
    size_t n = e->data.function.arg_count;
    if (h && h->type == EXPR_SYMBOL && n == 1) {
        const char* hn = h->data.symbol.name;
        bool is_circ = sym_is(h, SYM_Sin) || sym_is(h, SYM_Cos) ||
            hn == SYM_Tan || hn == SYM_Cot ||
            hn == SYM_Sec || hn == SYM_Csc;
        bool is_hyp = hn == SYM_Sinh || hn == SYM_Cosh ||
            hn == SYM_Tanh || hn == SYM_Coth ||
            hn == SYM_Sech || hn == SYM_Csch;
        if (is_circ || is_hyp) {
            Expr* A = NULL; Expr* C = NULL;
            /* A multiple of a sum (Sin[2 (Pi/2 + x)], Cot[x - 2 (2 x - 3/2 Pi)])
             * hides its constant phase inside a Times: expand the argument
             * first, or the head stays an opaque generator independent of
             * Sin[2 x] and the relaxed test proves a true identity NONZERO. */
            const Expr* arg = e->data.function.args[0];
            Expr* argx = NULL;
            if (arg->type == EXPR_FUNCTION && (sym_is(arg->data.function.head, SYM_Times) ||
                                               sym_is(arg->data.function.head, SYM_Plus)))
                argx = eval_and_free(mk_fn1("Expand", expr_copy((Expr*)arg)));
            bool split = split_affine_phase(argx ? argx : arg, vn, &A, &C);
            if (argx) expr_free(argx);
            if (split) {
                bool ok = (is_circ && is_pi_rational_const(C, vn)) ||
                          (is_hyp && is_i_pi_rational_const(C, vn));
                if (ok) {
                    AddFormula sinf = is_circ ? addf_sin : addf_sinh;  /* sin-like */
                    AddFormula cosf = is_circ ? addf_cos : addf_cosh;  /* cos-like */
                    Expr* out = NULL;
                    if (sym_is(h, SYM_Sin) || hn == SYM_Sinh)
                        out = sinf(A, C);
                    else if (sym_is(h, SYM_Cos) || hn == SYM_Cosh)
                        out = cosf(A, C);
                    else if (hn == SYM_Tan || hn == SYM_Tanh)
                        out = mk_fn2(SYM_Times, sinf(A, C),
                                     mk_fn2(SYM_Power, cosf(A, C), mk_int(-1)));
                    else if (hn == SYM_Cot || hn == SYM_Coth)
                        out = mk_fn2(SYM_Times, cosf(A, C),
                                     mk_fn2(SYM_Power, sinf(A, C), mk_int(-1)));
                    else if (hn == SYM_Sec || hn == SYM_Sech)
                        out = mk_fn2(SYM_Power, cosf(A, C), mk_int(-1));
                    else /* Csc / Csch */
                        out = mk_fn2(SYM_Power, sinf(A, C), mk_int(-1));
                    expr_free(A); expr_free(C);
                    return out;   /* A = k x stays a kernel; do not recurse */
                }
                expr_free(A); expr_free(C);
            }
        }
    }
    Expr* nh = expand_pi_phase(h, vn);
    Expr** na = n ? malloc(n * sizeof(Expr*)) : NULL;
    for (size_t i = 0; i < n; i++)
        na[i] = expand_pi_phase(e->data.function.args[i], vn);
    Expr* out = expr_new_function(nh, na, n);
    if (na) free(na);
    return out;
}

/* ------------------------------------------------------------------ */
/*  constant shift of the kernel variable                              */
/* ------------------------------------------------------------------ */

/* Is `h` a circular / hyperbolic head the kernels are read from? */
static bool is_trig_head(const Expr* h) {
    if (!h || h->type != EXPR_SYMBOL) return false;
    const char* hn = h->data.symbol.name;
    return sym_is(h, SYM_Sin) || sym_is(h, SYM_Cos) || hn == SYM_Tan || hn == SYM_Cot ||
           hn == SYM_Sec || hn == SYM_Csc || hn == SYM_Sinh || hn == SYM_Cosh ||
           hn == SYM_Tanh || hn == SYM_Coth || hn == SYM_Sech || hn == SYM_Csch;
}

/* The shift s with arg = k (x + s): arg affine in the variable, k a nonzero
 * rational, the constant part not a rational multiple of Pi (or of I Pi), which
 * expand_pi_phase takes.  NULL when arg is not of that shape. */
static Expr* affine_shift(const Expr* arg, const char* vn) {
    Expr* argx = eval_and_free(mk_fn1("Expand", expr_copy((Expr*)arg)));
    Expr* A = NULL; Expr* C = NULL;
    Expr* s = NULL;
    if (argx && split_affine_phase(argx, vn, &A, &C)) {
        Expr* k = ratio_over_var(A, mk_sym(vn), NULL);
        bool krat = k && ((k->type == EXPR_INTEGER && k->data.integer != 0) ||
                          (k->type == EXPR_FUNCTION && k->data.function.arg_count == 2 &&
                           sym_is(k->data.function.head, SYM_Rational)));
        if (krat && !is_pi_rational_const(C, vn) && !is_i_pi_rational_const(C, vn))
            s = eval_and_free(mk_fn2(SYM_Times, expr_copy(C), mk_fn2(SYM_Power, expr_copy(k), mk_int(-1))));
        if (k) expr_free(k);
        expr_free(A); expr_free(C);
    }
    if (argx) expr_free(argx);
    return s;
}

/* The shift of the first kernel (trig / hyperbolic head, or E^arg) whose
 * argument is k (x + s) with s a constant expand_pi_phase cannot take. */
static Expr* find_kernel_shift(const Expr* e, const char* vn) {
    if (!e || e->type != EXPR_FUNCTION) return NULL;
    const Expr* h = e->data.function.head;
    size_t n = e->data.function.arg_count;
    const Expr* arg = NULL;
    if (is_trig_head(h) && n == 1) arg = e->data.function.args[0];
    else if (sym_is(h, SYM_Power) && n == 2 && sym_is(e->data.function.args[0], SYM_E))
        arg = e->data.function.args[1];
    if (arg && contains_named_symbol(arg, vn)) {
        Expr* s = affine_shift(arg, vn);
        if (s) return s;
    }
    for (size_t i = 0; i < n; i++) {
        Expr* s = find_kernel_shift(e->data.function.args[i], vn);
        if (s) return s;
    }
    return NULL;
}

/* A kernel at a constant shift that is not a rational angle (Tan[1 + x],
 * Sec[1 + x] -- the tower answers of benchmark 267's cM/cA families) is an
 * opaque generator to the grid, which then declines.  x -> x - s is a
 * bijective change of variable, so the input vanishes identically exactly when
 * the shifted one does; after it the shifted kernels are integer multiples of
 * x.  Only a proof (TRUE) is taken from the shifted form: kernels at other
 * shifts stay opaque there, and a relaxed FALSE is not a proof of nonzero. */
/* Is the argument of every trig / hyperbolic head of e that holds the variable
 * k x, plus at most a rational multiple of Pi (I Pi for a hyperbolic head), k a
 * nonzero rational?  The shape the trig-rational stage reads: a kernel inside a
 * kernel's argument (Cosh[x Tanh[1 + x]]) or a second shift is not. */
static bool rational_coeff(const Expr* k) {
    return k && ((k->type == EXPR_INTEGER && k->data.integer != 0) ||
                 (k->type == EXPR_FUNCTION && k->data.function.arg_count == 2 &&
                  sym_is(k->data.function.head, SYM_Rational)));
}

static bool kernel_arg_clean(const Expr* arg, const char* vn, bool hyp) {
    Expr* argx = eval_and_free(mk_fn1("Expand", expr_copy((Expr*)arg)));
    if (!argx) return false;
    Expr* A = NULL; Expr* C = NULL;
    bool ok;
    if (split_affine_phase(argx, vn, &A, &C)) {
        Expr* k = ratio_over_var(A, mk_sym(vn), NULL);
        ok = rational_coeff(k) &&
             (hyp ? is_i_pi_rational_const(C, vn) : is_pi_rational_const(C, vn));
        if (k) expr_free(k);
        expr_free(A); expr_free(C);
    } else {
        Expr* k = ratio_over_var(argx, mk_sym(vn), NULL);
        ok = rational_coeff(k);
        if (k) expr_free(k);
    }
    expr_free(argx);
    return ok;
}

static bool kernels_all_clean(const Expr* e, const char* vn) {
    if (!e || e->type != EXPR_FUNCTION) return true;
    const Expr* h = e->data.function.head;
    size_t n = e->data.function.arg_count;
    const Expr* arg = NULL;
    bool hyp = false;
    if (is_trig_head(h) && n == 1) {
        arg = e->data.function.args[0];
        const char* hn = h->data.symbol.name;
        hyp = hn == SYM_Sinh || hn == SYM_Cosh || hn == SYM_Tanh || hn == SYM_Coth ||
              hn == SYM_Sech || hn == SYM_Csch;
    }
    /* an exponential is read whatever its exponent (an opaque atom to the
     * trig-rational stage when not affine), so only trig / hyperbolic heads
     * are checked */
    if (arg && contains_named_symbol(arg, vn)) return kernel_arg_clean(arg, vn, hyp);
    for (size_t i = 0; i < n; i++)
        if (!kernels_all_clean(e->data.function.args[i], vn)) return false;
    return true;
}

/* ------------------------------------------------------------------ */
/*  constant phases as indeterminates                                  */
/* ------------------------------------------------------------------ */

/* After the shift, kernels at another constant phase c (Sec[1 + x] beside
 * Tan[x], from Tan[1 + x] beside Sec[2 + x]) are still opaque.  Every such c
 * that is rational is an integer multiple m of the gcd c0 of them all, and the
 * angle-addition formula writes the kernel over Sin/Cos of k x with the
 * coefficients Cos[m c0] = (W^m + W^-m)/2, Sin[m c0] = (W^m - W^-m)/(2 I) for
 * W = E^(I c0) -- and a constant E^(I m c0) (in a coefficient or an exponent)
 * is W^m.  Hyperbolic phases go over V = E^c0 the same way.  W, V are fresh
 * symbols: an identity in them holds at W = E^(I c0), V = E^c0, so a 0 is a
 * proof; and E^(I c0), E^c0 are algebraically independent transcendentals
 * (Lindemann-Weierstrass, c0 a nonzero rational), so nothing is lost. */
#define PH_MAX 64
typedef struct { Expr* q[PH_MAX]; size_t n; bool bad; } PhaseSet;

static bool is_ratnum(const Expr* e) {
    return e && (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT ||
                 (e->type == EXPR_FUNCTION && sym_is(e->data.function.head, SYM_Rational)));
}

static void ph_add(PhaseSet* P, Expr* q) {           /* takes q */
    if (q->type == EXPR_INTEGER && q->data.integer == 0) { expr_free(q); return; }
    if (!is_ratnum(q) || P->n == PH_MAX) { P->bad = true; expr_free(q); return; }
    P->q[P->n++] = q;
}

/* The real and imaginary parts of a constant, when both are rational. */
static bool const_re_im(const Expr* c, Expr** re, Expr** im) {
    *re = eval_and_free(mk_fn1("Re", expr_copy((Expr*)c)));
    *im = eval_and_free(mk_fn1("Im", expr_copy((Expr*)c)));
    if (is_ratnum(*re) && is_ratnum(*im)) return true;
    if (*re) expr_free(*re);
    if (*im) expr_free(*im);
    *re = *im = NULL;
    return false;
}

/* Split arg (expanded) into its variable part A (NULL when none) and constant C
 * (NULL when none). */
static void split_arg(const Expr* arg, const char* vn, Expr** A, Expr** C) {
    *A = *C = NULL;
    Expr* argx = eval_and_free(mk_fn1("Expand", expr_copy((Expr*)arg)));
    if (!argx) return;
    if (!split_affine_phase(argx, vn, A, C)) {
        if (contains_named_symbol(argx, vn)) *A = expr_copy(argx);
        else *C = expr_copy(argx);
    }
    expr_free(argx);
}

static void ph_collect(const Expr* e, const char* vn, PhaseSet* circ, PhaseSet* hyp) {
    if (!e || e->type != EXPR_FUNCTION || circ->bad || hyp->bad) return;
    const Expr* h = e->data.function.head;
    size_t n = e->data.function.arg_count;
    if (is_trig_head(h) && n == 1 && contains_named_symbol(e->data.function.args[0], vn)) {
        const char* hn = h->data.symbol.name;
        bool hy = hn == SYM_Sinh || hn == SYM_Cosh || hn == SYM_Tanh || hn == SYM_Coth ||
                  hn == SYM_Sech || hn == SYM_Csch;
        Expr* A; Expr* C;
        split_arg(e->data.function.args[0], vn, &A, &C);
        if (C && !(hy ? is_i_pi_rational_const(C, vn) : is_pi_rational_const(C, vn)))
            ph_add(hy ? hyp : circ, expr_copy(C));
        if (A) expr_free(A);
        if (C) expr_free(C);
        return;
    }
    if (sym_is(h, SYM_Power) && n == 2 && sym_is(e->data.function.args[0], SYM_E)) {
        Expr* A; Expr* C;
        split_arg(e->data.function.args[1], vn, &A, &C);
        if (C) {
            Expr* re; Expr* im;
            if (const_re_im(C, &re, &im)) { expr_free(re); ph_add(circ, im); }
            else if (A) circ->bad = true;            /* E^(Pi x + Sqrt[2]): not ours */
            expr_free(C);
        }
        if (A) { ph_collect(A, vn, circ, hyp); expr_free(A); }
        return;
    }
    for (size_t i = 0; i < n; i++) ph_collect(e->data.function.args[i], vn, circ, hyp);
}

/* gcd of nonzero rationals: gcd(numerators) / lcm(denominators) */
static Expr* ph_gcd(const PhaseSet* P) {
    if (P->n == 0) return NULL;
    Expr* g = eval_and_free(mk_fn1("Abs", expr_copy(P->q[0])));
    for (size_t i = 1; i < P->n; i++) {
        Expr* a = eval_and_free(mk_fn1("Abs", expr_copy(P->q[i])));
        Expr* gn = eval_and_free(mk_fn2("GCD", mk_fn1("Numerator", expr_copy(g)), mk_fn1("Numerator", expr_copy(a))));
        Expr* ld = eval_and_free(mk_fn2("LCM", mk_fn1("Denominator", expr_copy(g)), mk_fn1("Denominator", a)));
        expr_free(g);
        g = eval_and_free(mk_fn2(SYM_Times, gn, mk_fn2(SYM_Power, ld, mk_int(-1))));
    }
    return g;
}

/* W^m for the integer m = c / c0 */
static Expr* ph_pow(const char* w, const Expr* c, const Expr* c0) {
    Expr* m = eval_and_free(mk_fn2(SYM_Times, expr_copy((Expr*)c), mk_fn2(SYM_Power, expr_copy((Expr*)c0), mk_int(-1))));
    return mk_fn2(SYM_Power, mk_sym(w), m);
}

static Expr* ph_rewrite(const Expr* e, const char* vn, const Expr* gc, const Expr* gh,
                        const char* W, const char* V) {
    if (!e || e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    const Expr* h = e->data.function.head;
    size_t n = e->data.function.arg_count;
    if (is_trig_head(h) && n == 1 && contains_named_symbol(e->data.function.args[0], vn)) {
        const char* hn = h->data.symbol.name;
        bool hy = hn == SYM_Sinh || hn == SYM_Cosh || hn == SYM_Tanh || hn == SYM_Coth ||
                  hn == SYM_Sech || hn == SYM_Csch;
        Expr* A; Expr* C;
        split_arg(e->data.function.args[0], vn, &A, &C);
        if (A && C && !(hy ? is_i_pi_rational_const(C, vn) : is_pi_rational_const(C, vn))) {
            const Expr* g0 = hy ? gh : gc;
            Expr* wp = ph_pow(hy ? V : W, C, g0);              /* W^m */
            Expr* wm = mk_fn2(SYM_Power, expr_copy(wp), mk_int(-1));
            /* cos-like (W^m + W^-m)/2; sin-like (W^m - W^-m)/2, over I for circular */
            Expr* cc = mk_fn2(SYM_Times, make_rational_half(), mk_fn2(SYM_Plus, expr_copy(wp), expr_copy(wm)));
            Expr* sc = mk_fn2(SYM_Times, make_rational_half(),
                              mk_fn2(SYM_Plus, wp, mk_fn2(SYM_Times, mk_int(-1), wm)));
            if (!hy) sc = mk_fn2(SYM_Times, mk_fn2(SYM_Complex, mk_int(0), mk_int(-1)), sc);
            Expr* sA = mk_fn1(hy ? "Sinh" : SYM_Sin, expr_copy(A));
            Expr* cA = mk_fn1(hy ? "Cosh" : SYM_Cos, expr_copy(A));
            /* sin(A + C) = sA cc + cA sc;  cos(A + C) = cA cc -+ sA sc */
            Expr* S = mk_fn2(SYM_Plus, mk_fn2(SYM_Times, expr_copy(sA), expr_copy(cc)),
                                       mk_fn2(SYM_Times, expr_copy(cA), expr_copy(sc)));
            Expr* K = mk_fn2(SYM_Plus, mk_fn2(SYM_Times, cA, cc),
                             mk_fn2(SYM_Times, mk_int(hy ? 1 : -1), mk_fn2(SYM_Times, sA, sc)));
            Expr* out;
            if (sym_is(h, SYM_Sin) || hn == SYM_Sinh) { out = S; expr_free(K); }
            else if (sym_is(h, SYM_Cos) || hn == SYM_Cosh) { out = K; expr_free(S); }
            else if (hn == SYM_Tan || hn == SYM_Tanh) out = mk_fn2(SYM_Times, S, mk_fn2(SYM_Power, K, mk_int(-1)));
            else if (hn == SYM_Cot || hn == SYM_Coth) out = mk_fn2(SYM_Times, K, mk_fn2(SYM_Power, S, mk_int(-1)));
            else if (hn == SYM_Sec || hn == SYM_Sech) { out = mk_fn2(SYM_Power, K, mk_int(-1)); expr_free(S); }
            else { out = mk_fn2(SYM_Power, S, mk_int(-1)); expr_free(K); }
            expr_free(A); expr_free(C);
            return out;
        }
        if (A) expr_free(A);
        if (C) expr_free(C);
        return expr_copy((Expr*)e);
    }
    if (sym_is(h, SYM_Power) && n == 2 && sym_is(e->data.function.args[0], SYM_E) && gc) {
        Expr* A; Expr* C;
        split_arg(e->data.function.args[1], vn, &A, &C);
        Expr* re = NULL; Expr* im = NULL;
        if (C && const_re_im(C, &re, &im) && !(im->type == EXPR_INTEGER && im->data.integer == 0)) {
            Expr* rest = A ? mk_fn2(SYM_Plus, ph_rewrite(A, vn, gc, gh, W, V), re) : re;
            Expr* out = mk_fn2(SYM_Times, mk_fn2(SYM_Power, mk_sym(SYM_E), rest), ph_pow(W, im, gc));
            expr_free(im);
            if (A) expr_free(A);
            expr_free(C);
            return out;
        }
        if (re) expr_free(re);
        if (im) expr_free(im);
        if (A) expr_free(A);
        if (C) expr_free(C);
    }
    Expr** a = malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = ph_rewrite(e->data.function.args[i], vn, gc, gh, W, V);
    Expr* out = expr_new_function(expr_copy((Expr*)h), a, n);
    free(a);
    return out;
}

/* sh with its remaining rational constant phases over W = E^(I c0), V = E^c0
 * (evaluated), or NULL when there is none or one is not rational. */
static Expr* phases_as_indeterminates(const Expr* sh, const char* vn) {
    PhaseSet circ = { {0}, 0, false }, hyp = { {0}, 0, false };
    ph_collect(sh, vn, &circ, &hyp);
    Expr* out = NULL;
    if (!circ.bad && !hyp.bad && (circ.n || hyp.n)) {
        Expr* gc = ph_gcd(&circ);
        Expr* gh = ph_gcd(&hyp);
        out = eval_and_free(ph_rewrite(sh, vn, gc, gh, "Simplify`Private`phaseW", "Simplify`Private`phaseV"));
        if (gc) expr_free(gc);
        if (gh) expr_free(gh);
    }
    for (size_t i = 0; i < circ.n; i++) expr_free(circ.q[i]);
    for (size_t i = 0; i < hyp.n; i++) expr_free(hyp.q[i]);
    return out;
}

/* e at x -> x - s (evaluated), NULL when no kernel has such a shift or the
 * shift changes nothing; *back (optional) gets the inverse rule x -> x + s. */
static Expr* shift_by_kernel(const Expr* e, const char* vn, Expr** back) {
    if (back) *back = NULL;
    Expr* s = find_kernel_shift(e, vn);
    if (!s) return NULL;
    Expr* inv = back ? mk_fn2(SYM_Rule, mk_sym(vn), mk_fn2(SYM_Plus, mk_sym(vn), expr_copy(s))) : NULL;
    Expr* rule = mk_fn2(SYM_Rule, mk_sym(vn),
                        mk_fn2(SYM_Plus, mk_sym(vn), mk_fn2(SYM_Times, mk_int(-1), s)));
    Expr* sh = eval_and_free(mk_fn2(SYM_ReplaceAll, expr_copy((Expr*)e), rule));
    if (sh && expr_eq(sh, (Expr*)e)) { expr_free(sh); sh = NULL; }
    if (sh && back) *back = inv;
    else if (inv) expr_free(inv);
    return sh;
}

Expr* trigexp_kernel_shifted(const Expr* e, Expr** back) {
    if (back) *back = NULL;
    if (!e || e->type != EXPR_FUNCTION) return NULL;
    NameSet kv = {0};
    collect_kernel_vars(e, &kv);
    Expr* sh = kv.count == 1 ? shift_by_kernel(e, kv.names[0], back) : NULL;
    /* only a shift that leaves every kernel readable: otherwise the deciders
     * see opaque kernels after it as before, and the work is wasted (0.1 s ->
     * 0.9 s on a residual with Cosh[x Tanh[1 + x]]) */
    if (sh) {
        /* Kernels at a second constant phase (Sec[1 + x] beside Tan[x], or
         * E^(-I + I x)): the phases as indeterminates.  No inverse map then --
         * the form is over W, V -- so only for a caller that takes the 0. */
        bool clean = kernels_all_clean(sh, kv.names[0]);
        Expr* ph = back ? NULL : phases_as_indeterminates(sh, kv.names[0]);
        if (ph && kernels_all_clean(ph, kv.names[0])) {
            expr_free(sh);
            sh = ph;
        } else {
            if (ph) expr_free(ph);
            if (!clean) {
                expr_free(sh); sh = NULL;
                if (back && *back) { expr_free(*back); *back = NULL; }
            }
        }
    }
    nset_free(&kv);
    return sh;
}

static TrigExpZeroResult decide_shifted(const Expr* e, const char* vn) {
    Expr* sh = shift_by_kernel(e, vn, NULL);
    if (!sh) return TRIGEXP_ZERO_UNKNOWN;
    TrigExpZeroResult r = TRIGEXP_ZERO_UNKNOWN;
    if (sh->type == EXPR_INTEGER && sh->data.integer == 0) r = TRIGEXP_ZERO_TRUE;
    else {
        r = decide_core(sh);
        if (r != TRIGEXP_ZERO_TRUE) {
            Expr* ex0 = expand_pi_phase(sh, vn);
            Expr* ex = ex0 ? eval_and_free(ex0) : NULL;
            if (ex && ex->type == EXPR_INTEGER && ex->data.integer == 0) r = TRIGEXP_ZERO_TRUE;
            else if (ex && !expr_eq(ex, sh)) r = decide_core(ex);
            if (ex) expr_free(ex);
        }
        if (r != TRIGEXP_ZERO_TRUE) r = TRIGEXP_ZERO_UNKNOWN;
    }
    expr_free(sh);
    return r;
}

TrigExpZeroResult trigexp_rational_is_zero(const Expr* e) {
    if (!e) return TRIGEXP_ZERO_UNKNOWN;
    TrigExpZeroResult r = decide_core(e);
    /* An AFFINE-argument circular trig head (Tan[x + Pi/3], Sin[Pi/3 - x], ...)
     * is treated by decide_core as an INDEPENDENT opaque generator, so the
     * relaxed problem can read nonzero and return a SPURIOUS FALSE on an input
     * that is in fact identically zero — and callers (zero_test.c:2100) trust
     * FALSE as definitive.  When the constant-phase expansion rewrites the form
     * (an exact identity: expanded == e), its verdict over the proper kernels
     * is authoritative, so adopt it whenever the direct test was not already a
     * proven TRUE.  Unchanged on inputs with no constant phase (expansion is a
     * no-op, expr_eq holds, r kept). */
    if (r != TRIGEXP_ZERO_TRUE) {
        NameSet kv = {0};
        collect_kernel_vars(e, &kv);
        if (kv.count == 1) {
            Expr* ex0 = expand_pi_phase(e, kv.names[0]);
            if (ex0) {
                Expr* ex = eval_and_free(ex0);   /* fold Sin[Pi/3]->Sqrt[3]/2 etc. */
                if (ex) {
                    /* The exact-identity expansion may collapse all the way to
                     * literal 0 under evaluation (e.g. Tan[Pi/2-x] -> Cos/Sin ->
                     * Cot, cancelling Cot[x]); that is itself a proof.  Otherwise
                     * decide over the now-integer-multiple kernels. */
                    if (ex->type == EXPR_INTEGER && ex->data.integer == 0)
                        r = TRIGEXP_ZERO_TRUE;
                    else if (!expr_eq(ex, e))
                        r = decide_core(ex);
                    expr_free(ex);
                }
            }
        }
        nset_free(&kv);
    }
    if (r != TRIGEXP_ZERO_TRUE) {
        NameSet kv = {0};
        collect_kernel_vars(e, &kv);
        if (kv.count == 1 && decide_shifted(e, kv.names[0]) == TRIGEXP_ZERO_TRUE)
            r = TRIGEXP_ZERO_TRUE;
        nset_free(&kv);
    }
    return r;
}

/* Exact TrigToExp-collapse fallback.  The rigorous grid test declines
 * (UNKNOWN) on two shapes that arise in Risch antiderivative diff-backs:
 * bare polynomial dependence on the kernel variable (the `x` coefficient in
 * `x E^x Sin[x]` is not a rational function of the exponential kernel) and
 * mixed real+imaginary exponential kernels (E^((1+I)x) = E^x · E^(I x)) it
 * treats as independent opaque generators.  Exponentialising is exact:
 * TrigToExp rewrites every trig/exp head to powers of E, after which the
 * evaluator's automatic E^a · E^b -> E^(a+b) merge and like-term collapse
 * reduce a genuine identity to a literal 0.  This pays a single TrigToExp +
 * evaluate — NO Together, NO common-denominator build, NO grid — so its cost
 * is bounded by the input size; a non-collapsing form yields a nonzero result
 * just as cheaply and declines.  A literal integer 0 is a proof. */
static bool trigtoexp_collapses_to_zero(const Expr* e) {
    Expr* z = eval_and_free(mk_fn1(SYM_TrigToExp, expr_copy((Expr*)e)));
    bool zero = z && z->type == EXPR_INTEGER && z->data.integer == 0;
    if (z) expr_free(z);
    return zero;
}

Expr* transform_trigexp_vanish(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return NULL;
    if (!sym_is(e->data.function.head, SYM_Plus)) return NULL;
    if (!contains_trig_or_hyperbolic(e) && !contains_exp_form(e)) return NULL;
    TrigExpZeroResult r = trigexp_rational_is_zero(e);
    if (r == TRIGEXP_ZERO_TRUE) return mk_int(0);
    /* Only when the rigorous test DECLINED (never when it proved nonzero,
     * which would waste a TrigToExp).  Complexity-gated so a large
     * non-collapsing input bails without building an oversized exp form. */
    if (r == TRIGEXP_ZERO_UNKNOWN &&
        simp_default_complexity(e) <= TEZ_TRIGTOEXP_CAP &&
        trigtoexp_collapses_to_zero(e))
        return mk_int(0);
    return NULL;
}
