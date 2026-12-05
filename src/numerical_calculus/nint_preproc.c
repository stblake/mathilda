/*
 * nint_preproc.c -- NIntegrate: symbolic preprocessing: kernel detection, singular points, Exclusions, phase substitution, interpolant kinks.
 *
 * Part of the NIntegrate implementation (see nint.c and nint_internal.h).
 */

#include "nint_internal.h"

/* ------------------------------------------------------------------ *
 *  Levin collocation: kernel detection + driver                       *
 * ------------------------------------------------------------------ */

/* ------------------------------------------------------------------ *
 *  Integrands that cannot oscillate                                   *
 * ------------------------------------------------------------------ *
 *
 * The oscillatory-endpoint probe (nint_finite.c) samples ~23 points toward
 * each endpoint of every finite range; for most integrands it can be decided
 * from the expression that there is nothing to find.  A real exp-log
 * function -- built from the variable, real numbers and real constants by
 * +, *, powers, Exp and Log -- belongs to a Hardy field: next to any point it
 * is eventually monotone and of one sign, so it cannot change sign
 * infinitely often there.  Complex values enter only as constant phases
 * (a negative base to a fractional constant power, Log of a negative value),
 * which leave the real and imaginary parts exp-log functions too, as long
 * as such a phase never reaches an exponent: Exp[I/x] and x^(1/x) at x < 0,
 * (-x)^x, Exp[Log[x]/x] would all oscillate.  So:
 *
 *   - in "exponent position" (the argument of Exp, or a variable exponent)
 *     only real-valued pieces are allowed: numbers, real constants, the
 *     variable, +, *, integer powers, Exp, Abs, and b^e with b a positive
 *     number or E and e real;
 *   - elsewhere Log, Sqrt and constant real powers are allowed as well;
 *   - a variable exponent needs a positive constant base (x^x is refused).
 *
 * Anything else -- a trigonometric, Bessel, Airy or special function, a
 * complex number, another symbol (a parameter or a user function, which may
 * stand for anything), an inner NIntegrate -- keeps the probe. */
static bool ni_real_constant(const char* n) {
    return n == SYM_Pi || n == SYM_E || n == SYM_EulerGamma || n == SYM_Catalan
        || n == SYM_GoldenRatio || n == SYM_Degree;
}

static bool ni_real_number(const Expr* e) {
    switch (e->type) {
    case EXPR_INTEGER: case EXPR_REAL: case EXPR_BIGINT:
#ifdef USE_MPFR
    case EXPR_MPFR:
#endif
        return true;
    case EXPR_FUNCTION:
        return e->data.function.head->type == EXPR_SYMBOL
            && e->data.function.head->data.symbol.name == SYM_Rational
            && e->data.function.arg_count == 2
            && e->data.function.args[0]->type == EXPR_INTEGER
            && e->data.function.args[1]->type == EXPR_INTEGER;
    default:
        return false;
    }
}

/* A positive real constant base (a positive number, E, Pi, GoldenRatio). */
static bool ni_positive_base(const Expr* b) {
    if (b->type == EXPR_SYMBOL)
        return b->data.symbol.name == SYM_E || b->data.symbol.name == SYM_Pi
            || b->data.symbol.name == SYM_GoldenRatio;
    if (b->type == EXPR_INTEGER) return b->data.integer > 0;
    if (b->type == EXPR_REAL) return b->data.real > 0.0;
    if (ni_real_number(b) && b->type == EXPR_FUNCTION)        /* Rational */
        return (b->data.function.args[0]->data.integer > 0)
            == (b->data.function.args[1]->data.integer > 0);
    return false;
}

static bool ni_nonosc(const Expr* e, const char* var, bool expo) {
    if (!e) return false;
    if (ni_real_number(e)) return true;
    if (e->type == EXPR_SYMBOL)
        return e->data.symbol.name == var || ni_real_constant(e->data.symbol.name);
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL)
        return false;
    const char* h = e->data.function.head->data.symbol.name;
    size_t n = e->data.function.arg_count;
    Expr* const* A = e->data.function.args;
    if (h == SYM_Plus || h == SYM_Times) {
        for (size_t i = 0; i < n; i++)
            if (!ni_nonosc(A[i], var, expo)) return false;
        return true;
    }
    if (h == SYM_Exp && n == 1) return ni_nonosc(A[0], var, true);
    if (h == SYM_Abs && n == 1) return ni_nonosc(A[0], var, false);
    if ((h == SYM_Log || h == SYM_Sqrt) && n == 1)
        return !expo && ni_nonosc(A[0], var, false);
    if (h == SYM_Power && n == 2) {
        if (A[1]->type == EXPR_INTEGER) return ni_nonosc(A[0], var, expo);
        if (ni_mentions(A[1], var))
            return ni_positive_base(A[0]) && ni_nonosc(A[1], var, true);
        return !expo && ni_nonosc(A[1], var, true) && ni_nonosc(A[0], var, false);
    }
    return false;
}

bool ni_body_nonoscillatory(const Expr* body, const char* var) {
    return ni_nonosc(body, var, false);
}

/* True when the symbol `name` (an interned name: a SYM_* pointer, or the
 * name of a symbol node) occurs anywhere in e, head positions included.  The
 * one symbol walker of NIntegrate (it replaced three copies). */
bool ni_mentions(const Expr* e, const char* name) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == name;
    if (e->type != EXPR_FUNCTION) return false;
    if (ni_mentions(e->data.function.head, name)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (ni_mentions(e->data.function.args[i], name)) return true;
    return false;
}

static bool levin_is_sym(const Expr* e, const char* name) {
    return e && e->type == EXPR_SYMBOL && strcmp(e->data.symbol.name, name) == 0;
}
bool levin_is_head(const Expr* e, const char* head) {
    return e && e->type == EXPR_FUNCTION
        && levin_is_sym(e->data.function.head, head);
}

/* Extract the real phase h from an exponent of the form I·h (the argument of
 * Exp[...] or the exponent of Power[E, ...]).  Returns an owned phase Expr, or
 * NULL when the exponent is not a pure-imaginary multiple of an I-free factor
 * (a real part would make the kernel decay/grow, not oscillate). */
static Expr* levin_phase_from_exponent(const Expr* z) {
    if (!levin_is_head(z, SYM_Times)) return NULL;   /* need I·h */
    size_t n = z->data.function.arg_count;
    int icount = 0;
    for (size_t i = 0; i < n; i++)
        if (levin_is_sym(z->data.function.args[i], SYM_I)) icount++;
    if (icount != 1) return NULL;
    Expr** rest = malloc(sizeof(Expr*) * n);
    if (!rest) return NULL;
    size_t r = 0;
    for (size_t i = 0; i < n; i++) {
        Expr* f = z->data.function.args[i];
        if (levin_is_sym(f, SYM_I)) continue;
        if (ni_mentions(f, SYM_I)) {   /* I nested in another factor */
            for (size_t k = 0; k < r; k++) expr_free(rest[k]);
            free(rest); return NULL;
        }
        rest[r++] = expr_copy(f);
    }
    Expr* h;
    if (r == 0)      { free(rest); return NULL; }    /* exponent was just I */
    else if (r == 1) { h = rest[0]; free(rest); }
    else             { h = expr_new_function(expr_new_symbol(SYM_Times), rest, r);
                       free(rest); }
    return h;
}

/* Recognise one oscillatory factor: Cos[h], Sin[h], Exp[I·h] or Power[E, I·h].
 * On success sets *k and returns the owned phase *g. */
static bool levin_match_osc_factor(const Expr* f, LevinKernel* k, Expr** g) {
    if (levin_is_head(f, SYM_Cos) && f->data.function.arg_count == 1) {
        *k = LEVIN_KERNEL_COS; *g = expr_copy(f->data.function.args[0]); return true;
    }
    if (levin_is_head(f, SYM_Sin) && f->data.function.arg_count == 1) {
        *k = LEVIN_KERNEL_SIN; *g = expr_copy(f->data.function.args[0]); return true;
    }
    if (levin_is_head(f, SYM_Exp) && f->data.function.arg_count == 1) {
        Expr* h = levin_phase_from_exponent(f->data.function.args[0]);
        if (!h) return false;
        *k = LEVIN_KERNEL_EXP; *g = h; return true;
    }
    if (levin_is_head(f, SYM_Power) && f->data.function.arg_count == 2
        && levin_is_sym(f->data.function.args[0], SYM_E)) {
        Expr* h = levin_phase_from_exponent(f->data.function.args[1]);
        if (!h) return false;
        *k = LEVIN_KERNEL_EXP; *g = h; return true;
    }
    return false;
}

/* Decompose `body` into amp·{cos g | sin g | e^{ig}} with exactly one
 * oscillatory factor whose phase contains `var`.  On success returns owned
 * *g_out (phase) and *amp_out (amplitude, literal 1 if none).  Returns false —
 * leaving outputs untouched — when no/multiple oscillatory factors are present
 * or the phase is constant in `var`. */
bool levin_detect_kernel(const Expr* body, const char* var,
                                LevinKernel* kind, Expr** g_out, Expr** amp_out) {
    Expr* const single[1] = { (Expr*)body };
    Expr* const* fs;
    size_t nf;
    if (levin_is_head(body, SYM_Times)) {
        fs = body->data.function.args;
        nf = body->data.function.arg_count;
    } else { fs = single; nf = 1; }

    /* The oscillatory factor must oscillate in *this* axis: its phase contains
     * `var`.  A trig/exp factor whose phase is free of `var` (a constant, or an
     * oscillation in another integration variable, as in a separable product
     * Sin[1/x] Cos[1000 y]) is part of the amplitude for this axis. */
    int osc_idx = -1;
    LevinKernel k = LEVIN_KERNEL_EXP;
    Expr* g = NULL;
    for (size_t i = 0; i < nf; i++) {
        LevinKernel kk; Expr* gg = NULL;
        if (levin_match_osc_factor(fs[i], &kk, &gg)) {
            if (!ni_mentions(gg, var)) { expr_free(gg); continue; }  /* amplitude */
            if (osc_idx >= 0) { expr_free(gg); expr_free(g); return false; }
            osc_idx = (int)i; k = kk; g = gg;
        }
    }
    if (osc_idx < 0) return false;

    /* amp = product of the non-oscillatory factors (or the literal 1). */
    Expr* amp;
    if (nf == 1) {
        amp = expr_new_integer(1);
    } else {
        Expr** rest = malloc(sizeof(Expr*) * (nf - 1));
        size_t r = 0;
        for (size_t i = 0; i < nf; i++)
            if ((int)i != osc_idx) rest[r++] = expr_copy(fs[i]);
        amp = (r == 1) ? rest[0]
                       : expr_new_function(expr_new_symbol(SYM_Times), rest, r);
        free(rest);
    }
    *kind = k; *g_out = g; *amp_out = amp;
    return true;
}

/* g' = D[g, var], evaluated symbolically.  Returns owned g' or NULL when the
 * derivative cannot be taken in closed form (an unevaluated D/Derivative head
 * survives), so the caller can fall back. */
Expr* levin_phase_derivative(const Expr* g, const char* var) {
    Expr** dargs = malloc(sizeof(Expr*) * 2);
    if (!dargs) return NULL;
    dargs[0] = expr_copy((Expr*)g);
    dargs[1] = expr_new_symbol(var);
    Expr* dcall = expr_new_function(expr_new_symbol(SYM_D), dargs, 2);
    free(dargs);
    /* The derivative must be taken with `var` FREE.  In the Automatic cascade a
     * prior quadrature rule may have left `var` bound to its last sample value,
     * which would collapse D[g, var] to 0 (or worse).  Detach any current
     * binding for the duration of the symbolic differentiation, then restore it
     * (the per-node samplers rebind it themselves). */
    int vtok = mth_bind_push_name(var, 0);   /* unwind-safe detach */
    eval_clock_bump();
    Expr* gp = eval_and_free(dcall);
    mth_bind_pop(vtok);
    eval_clock_bump();
    if (!gp) return NULL;
    if (ni_mentions(gp, SYM_D) || ni_mentions(gp, SYM_Derivative)) {
        expr_free(gp); return NULL;
    }
    return gp;
}

/* Recognise a well-aligned Fourier-type integrand F(x) = amp(x)·{sin|cos}(ω x)
 * whose oscillation has frequency ω (a positive real constant) and zero phase
 * offset, so the Ooura–Mori DE nodes land on the oscillation's zeros kπ/ω (sine)
 * or (k+½)π/ω (cosine).  On success sets *kind and *omega.  Anything else — a
 * complex exponential kernel, a non-constant or offset phase, a non-numeric
 * frequency — returns false so the caller uses the general (slower) method. */
bool ni_fourier_detect(const Expr* body, const char* var,
                              OscDeKind* kind, double* omega) {
    LevinKernel k; Expr* g = NULL; Expr* amp = NULL;
    /* The held integrand is unevaluated, so its product is nested
     * (Times[Times[x,Sin[x]],Power[…]]); flatten a copy so the single-level
     * factor scan in levin_detect_kernel sees the trig factor. */
    /* expr_copy only shares the node, and eval_flatten_args rewrites the args
     * of whatever node it is given whatever its head: on Exp[-x^2] it turned
     * the shared integrand into Power[E, -1, x^2] = E^((-1)^(x^2)), so every
     * WorkingPrecision half-line integral sampled after this probe evaluated
     * a different function (Exp[-x] on [0, oo) gave 4.6e619).  Flatten only a
     * Times, and only a private top-level node. */
    Expr* fb = expr_copy((Expr*)body);
    if (levin_is_head(fb, SYM_Times)) {
        fb = expr_unshare(fb);
        eval_flatten_args(fb, SYM_Times);
    }
    bool ok = levin_detect_kernel(fb, var, &k, &g, &amp);
    expr_free(fb);
    if (!ok) return false;
    /* The rule's nodes sit on the zeros of the one kernel, which presumes an
     * amplitude that does not oscillate itself: BesselJ[0, x] Cos[x/2] (two
     * frequencies) ground through every level, 26 s at 30 digits, before
     * failing.  Such an integrand is a sum of phase groups for the contour
     * rotation instead. */
    bool amp_osc = amp && nc_has_phase(amp, var);
    expr_free(amp);
    if (amp_osc) { expr_free(g); return false; }
    if (k != LEVIN_KERNEL_SIN && k != LEVIN_KERNEL_COS) { expr_free(g); return false; }

    /* ω = d g / d var must be a nonzero real constant (linear phase). */
    Expr* gp = levin_phase_derivative(g, var);
    if (!gp || ni_mentions(gp, var)) { expr_free(g); expr_free(gp); return false; }
    double w;
    bool okw = ni_to_double_real(gp, &w);
    expr_free(gp);
    if (!okw || !(w != 0.0)) { expr_free(g); return false; }

    /* Phase offset g|_{var=0} must vanish (mod π handling is out of scope; a
     * misaligned phase falls back rather than risk a wrong "converged" answer). */
    Expr* rargs[2] = { expr_new_symbol(var), expr_new_integer(0) };
    Expr* rule = expr_new_function(expr_new_symbol(SYM_Rule), rargs, 2);
    Expr* raargs[2] = { expr_copy(g), rule };
    Expr* g0 = eval_and_free(
        expr_new_function(expr_new_symbol(SYM_ReplaceAll), raargs, 2));
    expr_free(g);
    double off;
    bool oko = g0 && ni_to_double_real(g0, &off);
    expr_free(g0);
    if (!oko || fabs(off) > 1e-9) return false;

    *omega = fabs(w);
    *kind = (k == LEVIN_KERNEL_SIN) ? OSCDE_SIN : OSCDE_COS;
    return true;
}

/* Semi-infinite range via exp-sinh.  `a` is the half-line lower limit in the
 * sampling variable; reflect=true binds the integrand variable to -u (mapping a
 * (-∞, b] range onto [-b, ∞)); the overall result is multiplied by `sign`. */
/* NI_SING_MAX_DEGREE: in nint_internal.h */
/* Structural helpers shared by the MPFR contour rotation below and the
 * machine piecewise-linear splitting further down, so outside USE_MPFR. */
bool ni_free_of_var(const Expr* e, const char* var) { return !ni_mentions(e, var); }

/* Degree of u as a polynomial in var with numeric coefficients, read off the
 * tree (sums, products, non-negative integer powers, numbers and the numeric
 * constants), or -1 when u is not one.  A structural test, so the singular
 * point scans cost no evaluation unless a root is actually sought. */
int ni_numeric_poly_degree(const Expr* u, const char* var) {
    if (!u) return -1;
    switch (u->type) {
    case EXPR_INTEGER: case EXPR_REAL: case EXPR_BIGINT:
#ifdef USE_MPFR
    case EXPR_MPFR:
#endif
        return 0;
    case EXPR_SYMBOL: {
        const char* n = u->data.symbol.name;
        if (n == var) return 1;
        return (n == SYM_Pi || n == SYM_E || n == SYM_I || n == SYM_EulerGamma
                || n == SYM_Catalan || n == SYM_GoldenRatio || n == SYM_Degree) ? 0 : -1;
    }
    case EXPR_FUNCTION: break;
    default: return -1;
    }
    const Expr* hd = u->data.function.head;
    if (hd->type != EXPR_SYMBOL) return -1;
    const char* h = hd->data.symbol.name;
    size_t n = u->data.function.arg_count;
    if (h == SYM_Rational || h == SYM_Complex) return 0;
    if (h == SYM_Plus || h == SYM_Times) {
        int d = 0;
        for (size_t i = 0; i < n; i++) {
            int di = ni_numeric_poly_degree(u->data.function.args[i], var);
            if (di < 0) return -1;
            d = (h == SYM_Plus) ? (di > d ? di : d) : d + di;
            if (d > 4 * NI_SING_MAX_DEGREE) return -1;
        }
        return d;
    }
    if (h == SYM_Power && n == 2) {
        const Expr* b = u->data.function.args[0];
        const Expr* e = u->data.function.args[1];
        if (ni_free_of_var(b, var) && ni_free_of_var(e, var))
            return (ni_numeric_poly_degree(b, var) == 0 && ni_numeric_poly_degree(e, var) == 0)
                   ? 0 : -1;                        /* a numeric constant, e.g. 2^(1/3) */
        if (e->type != EXPR_INTEGER || e->data.integer < 0 || e->data.integer > NI_SING_MAX_DEGREE)
            return -1;
        int db = ni_numeric_poly_degree(b, var);
        return db < 0 ? -1 : db * (int)e->data.integer;
    }
    if (ni_free_of_var(u, var)) {
        /* Sqrt[2] is Power; anything else free of var must be a numeric function
         * of numeric constants (Log[2], Sin[1]) */
        for (size_t i = 0; i < n; i++)
            if (ni_numeric_poly_degree(u->data.function.args[i], var) != 0) return -1;
        return 0;
    }
    return -1;
}

/* Route a single {x, xmin, xmax} integral by the kinds of its bounds. */
#ifdef USE_MPFR

/* The integrand with every exact numeric constant that is a factor of a
 * product or a term of a sum depending on `var` replaced by its value at the
 * working precision, once, instead of at every sample.  At a sample the
 * other operand of such a Times or Plus is an MPFR number, so contagion
 * would numericalize the constant at that same precision anyway; doing it
 * per sample re-ran it every time.  (99/100 E^(I t))^-10000, a contour
 * integral's Cauchy weight, evaluates to (100/99)^10000 E^(-10000 I t), and
 * the 66000-bit rational cost 2 ms a sample -- a gcd to scan it and a long
 * division to round it -- over the 32769 samples of a trapezoidal rule.
 * Only numeric, non-atomic or Rational / big constants are replaced (a small
 * integer coefficient is left as it is: exponents and arguments are never
 * touched, since only Times and Plus operands are), and nothing under a
 * holding head is entered.  Returns a new reference (the input itself when
 * nothing changes). */
Expr* ni_prenumericalize(Expr* e, const char* var, NumericSpec spec) {
    if (!e || e->type != EXPR_FUNCTION || !ni_mentions(e, var)) return expr_copy(e);
    Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL) {
        uint32_t at = symtab_get_def(h->data.symbol.name)->attributes;
        if (at & (ATTR_HOLDALL | ATTR_HOLDFIRST | ATTR_HOLDREST | ATTR_HOLDALLCOMPLETE))
            return expr_copy(e);
    }
    bool arith = h->type == EXPR_SYMBOL &&
                 (h->data.symbol.name == SYM_Times || h->data.symbol.name == SYM_Plus);
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    bool changed = false;
    for (size_t i = 0; i < n; i++) {
        Expr* x = e->data.function.args[i];
        Expr* y = NULL;
        if (arith && !ni_mentions(x, var) && x->type != EXPR_INTEGER &&
            x->type != EXPR_REAL && x->type != EXPR_MPFR &&
            expr_is_numeric_quantity(x)) {
            CommonInexactInfo xi = common_scan_inexact(x);
            if (!xi.has_inexact) {
                y = numericalize(x, spec);
                if (y && !(y->type == EXPR_MPFR || is_complex(y, NULL, NULL))) {
                    expr_free(y);
                    y = NULL;
                }
            }
        }
        if (!y) y = ni_prenumericalize(x, var, spec);
        if (y != x) changed = true;
        a[i] = y;
    }
    if (!changed) {
        for (size_t i = 0; i < n; i++) expr_free(a[i]);
        free(a);
        return expr_copy(e);
    }
    Expr* out = expr_new_function(expr_copy(h), a, n);
    free(a);
    return out;
}
#endif

/* Append a real exclusion point in (a,b) to pts[]. */
static void ni_add_point(double v, double a, double b, double* pts, int* n, int maxn) {
    if (!(v > a && v < b)) return;
    for (int i = 0; i < *n; i++) if (fabs(pts[i] - v) < 1e-12 * (1.0 + fabs(v))) return;
    if (*n < maxn) pts[(*n)++] = v;
}

/* Extract real singular points of an Exclusions specification lying in (a,b):
 * a number, a List of numbers, or an equation lhs==rhs solved for `var`. */
void ni_extract_points(Expr* excl, const char* var, double a, double b,
                              double* pts, int* n, int maxn) {
    if (!excl) return;
    double v;
    if (ni_to_double_real(excl, &v)) { ni_add_point(v, a, b, pts, n, maxn); return; }
    if (excl->type == EXPR_FUNCTION && excl->data.function.head->type == EXPR_SYMBOL) {
        const char* h = excl->data.function.head->data.symbol.name;
        if (h == SYM_List) {
            for (size_t i = 0; i < excl->data.function.arg_count; i++)
                ni_extract_points(excl->data.function.args[i], var, a, b, pts, n, maxn);
            return;
        }
        if (h == SYM_Equal) {
            /* Solve[lhs == rhs, var] and collect numeric roots in (a,b). */
            Expr** sv = malloc(2 * sizeof(Expr*));
            sv[0] = expr_copy(excl);
            sv[1] = expr_new_symbol(var);
            Expr* sol = eval_and_free(expr_new_function(expr_new_symbol(SYM_Solve), sv, 2));
            free(sv);
            if (sol && sol->type == EXPR_FUNCTION
                && sol->data.function.head->type == EXPR_SYMBOL
                && sol->data.function.head->data.symbol.name == SYM_List) {
                for (size_t i = 0; i < sol->data.function.arg_count; i++) {
                    Expr* rule_set = sol->data.function.args[i];  /* {var -> val} */
                    if (rule_set->type != EXPR_FUNCTION) continue;
                    for (size_t j = 0; j < rule_set->data.function.arg_count; j++) {
                        Expr* r = rule_set->data.function.args[j];
                        if (r->type == EXPR_FUNCTION && r->data.function.head->type == EXPR_SYMBOL
                            && r->data.function.head->data.symbol.name == SYM_Rule
                            && r->data.function.arg_count == 2) {
                            Expr* val = numericalize(r->data.function.args[1], numeric_machine_spec());
                            double rv;
                            if (val && ni_to_double_real(val, &rv)) ni_add_point(rv, a, b, pts, n, maxn);
                            expr_free(val);
                        }
                    }
                }
            }
            expr_free(sol);
            return;
        }
    }
}

int ni_dbl_cmp(const void* x, const void* y) {
    double dx = *(const double*)x, dy = *(const double*)y;
    return (dx < dy) ? -1 : (dx > dy) ? 1 : 0;
}

/* ------------------------------------------------------------------ *
 *  Interior points of non-analyticity at WorkingPrecision             *
 * ------------------------------------------------------------------ *
 *
 * Every arbitrary-precision rule here converges geometrically only for an
 * integrand analytic inside the interval; tanh-sinh and Clenshaw-Curtis absorb
 * singularities at the ENDPOINTS, not inside.  Log[Abs[x^2 - 2]] on [0, 4] has
 * a logarithmic singularity at Sqrt[2], so at 30 digits every rule stalled near
 * 5 correct digits and NIntegrate returned 3.6013587 for 3.6013302 (after 7 s
 * of levels); split at Sqrt[2], the same rules take 5 ms.  (The machine path
 * finds such a point by adaptive bisection, which the doubled cost of each
 * MPFR panel does not allow.)
 *
 * The points are read off the integrand: Log[u], Abs[u] and u^p (p not a
 * non-negative integer: poles, roots, fractional powers) are non-analytic
 * where u = 0, so for each such u that is a polynomial in the variable with
 * numeric coefficients, its real roots inside (a, b) become breakpoints.  The
 * roots are kept exact (Sqrt[2], Root objects), so the MPFR endpoint of each
 * piece is the singular point to the working precision (ni_endpoint_mpfr). */
/* NI_SING_MAX: in nint_internal.h */

#ifdef USE_MPFR


/* What ni_sing_collect looks for. */
/* NI_SING_ANALYTIC: in nint_internal.h */
/* NI_SING_PIECEWISE: in nint_internal.h */

static void ni_sing_add(const Expr* u, const char* var, Expr** us, int* nu) {
    if (!u || ni_free_of_var(u, var) || *nu >= NI_SING_MAX) return;
    for (int i = 0; i < *nu; i++) if (expr_eq(us[i], (Expr*)u)) return;
    us[(*nu)++] = expr_copy((Expr*)u);
}

/* u + c (c a small rational p/q), evaluated, added as a breakpoint argument. */
static void ni_sing_add_shift(const Expr* u, long p, long q, const char* var,
                              Expr** us, int* nu) {
    Expr* c = (q == 1) ? expr_new_integer(p)
                       : expr_new_function(expr_new_symbol(SYM_Rational),
                             (Expr*[]){ expr_new_integer(p), expr_new_integer(q) }, 2);
    Expr* sum = expr_new_function(expr_new_symbol(SYM_Plus),
                                  (Expr*[]){ expr_copy((Expr*)u), c }, 2);
    Expr* ev = evaluate(sum);
    expr_free(sum);
    ni_sing_add(ev, var, us, nu);
    if (ev) expr_free(ev);
}

/* l - r of an ordering relation (a jump of Boole / a Piecewise condition). */
static void ni_sing_add_diff(const Expr* l, const Expr* r, const char* var,
                             Expr** us, int* nu) {
    Expr* d = expr_new_function(expr_new_symbol(SYM_Plus),
        (Expr*[]){ expr_copy((Expr*)l),
                   expr_new_function(expr_new_symbol(SYM_Times),
                       (Expr*[]){ expr_new_integer(-1), expr_copy((Expr*)r) }, 2) }, 2);
    Expr* ev = evaluate(d);
    expr_free(d);
    ni_sing_add(ev, var, us, nu);
    if (ev) expr_free(ev);
}

/* The boundary arguments of the relations inside a condition. */
static void ni_sing_cond(const Expr* c, const char* var, Expr** us, int* nu) {
    if (!c || c->type != EXPR_FUNCTION || c->data.function.head->type != EXPR_SYMBOL) return;
    const char* h = c->data.function.head->data.symbol.name;
    size_t n = c->data.function.arg_count;
    if ((h == SYM_Less || h == SYM_LessEqual || h == SYM_Greater ||
         h == SYM_GreaterEqual) && n >= 2) {
        for (size_t i = 0; i + 1 < n; i++)
            ni_sing_add_diff(c->data.function.args[i], c->data.function.args[i + 1], var, us, nu);
        return;
    }
    if (h == SYM_Inequality && n >= 3 && n % 2 == 1) {
        for (size_t i = 0; i + 2 < n; i += 2)
            ni_sing_add_diff(c->data.function.args[i], c->data.function.args[i + 2], var, us, nu);
        return;
    }
    if (h == SYM_And || h == SYM_Or || h == SYM_Not)
        for (size_t i = 0; i < n; i++) ni_sing_cond(c->data.function.args[i], var, us, nu);
}

/* The arguments u whose real zeros are the integrand's points of
 * non-analyticity.  NI_SING_ANALYTIC: Log[u], Abs[u] and u^p (p not a
 * non-negative integer).  NI_SING_PIECEWISE: the kinks and jumps of the
 * piecewise heads -- Abs, Sign, Ramp, UnitStep and HeavisideTheta at u = 0,
 * UnitBox / HeavisidePi at u = -+1/2, UnitTriangle / HeavisideLambda at
 * u = 0, -+1, Clip at its bounds, Max / Min where two arguments cross, and the
 * relations of a Boole or Piecewise condition.  An adaptive rule only finds
 * such a point by bisecting towards it, and its error estimate (scaled for an
 * analytic integrand) under-reports across it; split exactly there instead,
 * and every piece is analytic. */
static void ni_sing_collect(const Expr* e, const char* var, Expr** us, int* nu, int mode) {
    if (!e || e->type != EXPR_FUNCTION || *nu >= NI_SING_MAX) return;
    const Expr* hd = e->data.function.head;
    size_t n = e->data.function.arg_count;
    Expr** A = e->data.function.args;
    if (hd->type == EXPR_SYMBOL) {
        const char* h = hd->data.symbol.name;
        if ((mode & NI_SING_ANALYTIC) && (h == SYM_Log || h == SYM_Abs) && n == 1)
            ni_sing_add(A[0], var, us, nu);
        else if ((mode & NI_SING_ANALYTIC) && h == SYM_Power && n == 2) {
            const Expr* p = A[1];
            bool nonneg_int = (p->type == EXPR_INTEGER && p->data.integer >= 0);
            double pd;
            if (!nonneg_int && ni_free_of_var(p, var) && ni_to_double_real((Expr*)p, &pd))
                ni_sing_add(A[0], var, us, nu);
        }
        if (mode & NI_SING_PIECEWISE) {
            if ((h == SYM_Abs || h == SYM_Sign || h == SYM_Ramp) && n == 1)
                ni_sing_add(A[0], var, us, nu);
            else if (h == SYM_UnitStep || h == SYM_HeavisideTheta)
                for (size_t i = 0; i < n; i++) ni_sing_add(A[i], var, us, nu);
            else if (h == SYM_UnitBox || h == SYM_HeavisidePi)
                for (size_t i = 0; i < n; i++) {
                    ni_sing_add_shift(A[i], 1, 2, var, us, nu);
                    ni_sing_add_shift(A[i], -1, 2, var, us, nu);
                }
            else if (h == SYM_UnitTriangle || h == SYM_HeavisideLambda)
                for (size_t i = 0; i < n; i++) {
                    ni_sing_add(A[i], var, us, nu);
                    ni_sing_add_shift(A[i], 1, 1, var, us, nu);
                    ni_sing_add_shift(A[i], -1, 1, var, us, nu);
                }
            else if (h == SYM_Clip && n == 1) {
                ni_sing_add_shift(A[0], 1, 1, var, us, nu);
                ni_sing_add_shift(A[0], -1, 1, var, us, nu);
            } else if (h == SYM_Clip && n >= 2 && A[1]->type == EXPR_FUNCTION &&
                       A[1]->data.function.head->type == EXPR_SYMBOL &&
                       A[1]->data.function.head->data.symbol.name == SYM_List &&
                       A[1]->data.function.arg_count == 2) {
                ni_sing_add_diff(A[0], A[1]->data.function.args[0], var, us, nu);
                ni_sing_add_diff(A[0], A[1]->data.function.args[1], var, us, nu);
            } else if ((h == SYM_Max || h == SYM_Min) && n >= 2 && n <= 4) {
                for (size_t i = 0; i < n; i++)
                    for (size_t j = i + 1; j < n; j++)
                        ni_sing_add_diff(A[i], A[j], var, us, nu);
            } else if (h == SYM_Boole && n == 1) {
                ni_sing_cond(A[0], var, us, nu);
            } else if (h == SYM_Piecewise && n >= 1 && A[0]->type == EXPR_FUNCTION) {
                const Expr* L = A[0];
                for (size_t i = 0; i < L->data.function.arg_count; i++) {
                    const Expr* pr = L->data.function.args[i];
                    if (pr->type == EXPR_FUNCTION && pr->data.function.arg_count == 2)
                        ni_sing_cond(pr->data.function.args[1], var, us, nu);
                }
            }
        }
    }
    ni_sing_collect(hd, var, us, nu, mode);
    for (size_t i = 0; i < n; i++) ni_sing_collect(A[i], var, us, nu, mode);
}

/* Screen before the exact Solve: false only when the linear or quadratic u
 * certainly has no real root in [a, b] (the common 1/(c + x^2), Log[x - c]
 * with c outside), read off its coefficients from three machine values; any
 * doubt, or a higher degree, answers true. */
static bool ni_poly_may_vanish_on(Expr* u, const char* var, int deg, double a, double b) {
    if (deg > 2) return true;
    double v[3];
    const double xs[3] = { 0.0, 1.0, -1.0 };
    for (int i = 0; i < 3; i++) {
        Expr* r = ni_ev(SYM_ReplaceAll, (Expr*[]){ expr_copy(u),
                        expr_new_function(expr_new_symbol(SYM_Rule),
                                          (Expr*[]){ expr_new_symbol(var),
                                                     expr_new_integer((int64_t)xs[i]) }, 2) },
                        2, var);
        Expr* num = r ? numericalize(r, numeric_machine_spec()) : NULL;
        expr_free(r);
        bool ok = num && ni_to_double_real(num, &v[i]) && isfinite(v[i]);
        expr_free(num);
        if (!ok) return true;                 /* complex coefficients etc. */
    }
    double c0 = v[0], c1 = 0.5 * (v[1] - v[2]), c2 = 0.5 * (v[1] + v[2]) - v[0];
    double scale = fabs(c0) + fabs(c1) + fabs(c2);
    if (!(scale > 0.0)) return true;
    double tol = 1e-8 * (1.0 + fabs(a) + fabs(b));
    if (deg == 1 || fabs(c2) <= 1e-12 * scale) {
        if (fabs(c1) <= 1e-12 * scale) return true;
        double r = -c0 / c1;
        return r >= a - tol && r <= b + tol;
    }
    double disc = c1 * c1 - 4.0 * c2 * c0;
    if (disc < -1e-8 * (c1 * c1 + fabs(4.0 * c2 * c0))) return false;   /* complex pair */
    double sq = sqrt(disc > 0.0 ? disc : 0.0);
    double r1 = (-c1 - sq) / (2.0 * c2), r2 = (-c1 + sq) / (2.0 * c2);
    return (r1 >= a - tol && r1 <= b + tol) || (r2 >= a - tol && r2 <= b + tol);
}

/* Exact real roots in (a, b) of the polynomial factors of the integrand's
 * singular arguments, sorted, appended to roots[] (owned) with their doubles. */
int ni_interior_singular_points(Expr* body, const char* var, double a, double b,
                                       Expr** roots, double* vals, int maxn, int mode) {
    Expr* us[NI_SING_MAX];
    int nu = 0, nr = 0;
    ni_sing_collect(body, var, us, &nu, mode);
    for (int i = 0; i < nu; i++) {
        Expr* u = us[i];
        /* numeric coefficients only: the roots must be numbers */
        int deg = ni_numeric_poly_degree(u, var);
        if (deg < 1 || deg > NI_SING_MAX_DEGREE) continue;
        if (!ni_poly_may_vanish_on(u, var, deg, a, b)) continue;
        Expr* eq = expr_new_function(expr_new_symbol(SYM_Equal),
                                     (Expr*[]){ expr_copy(u), expr_new_integer(0) }, 2);
        Expr* sol = ni_ev(SYM_Solve, (Expr*[]){ eq, expr_new_symbol(var),
                                                expr_new_symbol(SYM_Reals) }, 3, var);
        if (sol && sol->type == EXPR_FUNCTION && sol->data.function.head->type == EXPR_SYMBOL
            && sol->data.function.head->data.symbol.name == SYM_List) {
            for (size_t j = 0; j < sol->data.function.arg_count && nr < maxn; j++) {
                Expr* rs = sol->data.function.args[j];
                if (rs->type != EXPR_FUNCTION || rs->data.function.arg_count != 1) continue;
                Expr* r = rs->data.function.args[0];
                if (r->type != EXPR_FUNCTION || r->data.function.arg_count != 2
                    || r->data.function.head->type != EXPR_SYMBOL
                    || r->data.function.head->data.symbol.name != SYM_Rule)
                    continue;
                Expr* val = r->data.function.args[1];
                /* the double of the correctly rounded value: ni_endpoint_mpfr
                 * matches the piece endpoint to its exact node by this double */
                NumericSpec sp; sp.mode = NUMERIC_MODE_MPFR; sp.bits = 160;
                Expr* num = numericalize(val, sp);
                double rv = NAN;
                bool in = false;
                if (num) {
                    mpfr_t re, im;
                    mpfr_inits2(160, re, im, (mpfr_ptr)0);
                    bool inexact;
                    if (get_approx_mpfr(num, re, im, &inexact) && mpfr_zero_p(im)
                        && mpfr_number_p(re)) {
                        rv = mpfr_get_d(re, MPFR_RNDN);
                        in = rv > a + 1e-12 * (b - a) && rv < b - 1e-12 * (b - a);
                    }
                    mpfr_clears(re, im, (mpfr_ptr)0);
                }
                expr_free(num);
                for (int k = 0; in && k < nr; k++)
                    if (fabs(vals[k] - rv) <= 1e-14 * (1.0 + fabs(rv))) in = false;
                if (!in) continue;
                /* insertion sort by value */
                int k = nr;
                while (k > 0 && vals[k - 1] > rv) {
                    vals[k] = vals[k - 1]; roots[k] = roots[k - 1]; k--;
                }
                vals[k] = rv; roots[k] = expr_copy(val);
                nr++;
            }
        }
        expr_free(sol);
    }
    for (int i = 0; i < nu; i++) expr_free(us[i]);
    return nr;
}
#endif /* USE_MPFR */


/* ------------------------------------------------------------------ *
 *  Phase substitution for a power-law phase                           *
 * ------------------------------------------------------------------ *
 *
 * An integrand A(x) K(c x^n), K = Sin or Cos, oscillates ever faster toward
 * an endpoint -- at x = 0 for n < 0 (Sin[1/x] on [0, 1]: infinitely many
 * oscillations; the adaptive rule reported 0.504166 "converged" for
 * 0.5040671) or at infinity for n > 1 (Sin[x^3] on [0, oo): the lobes shrink
 * like k^(-2/3), each a full panel at WorkingPrecision -> 40, which never
 * finished).  In the phase t = c x^n the oscillation is uniform:
 *     int A(x) K(c x^n) dx = int_{t0}^oo A((t/c)^(1/n)) (t/c)^(1/n)/(|n| t) K(t) dt,
 * a semi-infinite Fourier integral with frequency 1, which the half-line
 * Fourier rules (Ooura-Mori at WorkingPrecision, between the zeros at machine
 * precision) resolve.  t0 = 0 (n > 0 on [0, oo)) or c b^n (n < 0 on [0, b]);
 * for t0 > 0, K(t0 + s) is expanded into Cos[s] and Sin[s] so each part keeps
 * the aligned phase those rules need.  Returns the evaluated sum, or NULL
 * when the integrand or range is not of this form. */

/* evaluate f[args...] (args consumed) with `var` detached from any binding */
Expr* ni_ev(const char* head, Expr** args, size_t n, const char* var) {
    Expr* call = expr_new_function(expr_new_symbol(head), args, n);
    int vtok = mth_bind_push_name(var, 0);
    eval_clock_bump();
    Expr* r = eval_and_free(call);
    mth_bind_pop(vtok);
    eval_clock_bump();
    return r;
}
Expr* ni_ev2(const char* head, Expr* a, Expr* b, const char* var) {
    Expr* args[2] = { a, b };
    return ni_ev(head, args, 2, var);
}
static Expr* ni_ev1(const char* head, Expr* a, const char* var) {
    Expr* args[1] = { a };
    return ni_ev(head, args, 1, var);
}

Expr* ni_try_phase_substitution(Expr* body, const char* var, Expr* amin,
                                       Expr* amax, Expr* const* opts, size_t nopts) {
    LevinKernel k; Expr* g = NULL; Expr* amp = NULL;
    Expr* fb = expr_copy(body);
    if (levin_is_head(fb, SYM_Times)) {
        fb = expr_unshare(fb);
        eval_flatten_args(fb, SYM_Times);
    }
    bool ok = levin_detect_kernel(fb, var, &k, &g, &amp);
    expr_free(fb);
    if (!ok) return NULL;
    if (k != LEVIN_KERNEL_SIN && k != LEVIN_KERNEL_COS) { expr_free(g); expr_free(amp); return NULL; }
    Expr* out = NULL;
    /* n = x g'/g must be a number, c = g/x^n a positive number */
    Expr* gp = levin_phase_derivative(g, var);
    Expr* nE = gp ? ni_ev1(SYM_Together,
                           ni_ev2(SYM_Times, expr_new_symbol(var),
                                  ni_ev2(SYM_Times, gp, ni_ev2(SYM_Power, expr_copy(g),
                                                              expr_new_integer(-1), var), var),
                                  var), var) : NULL;
    double nd = 0.0, cd = 0.0, ad = 0.0, bd = 0.0;
    bool b_inf = false;
    Expr* cE = NULL;
    if (!nE || ni_mentions(nE, var) || !ni_to_double_real(nE, &nd) || nd == 0.0 || nd == 1.0)
        goto done;
    cE = ni_ev1(SYM_Together, ni_ev2(SYM_Times, expr_copy(g),
                ni_ev2(SYM_Power, expr_new_symbol(var),
                       ni_ev2(SYM_Times, expr_new_integer(-1), expr_copy(nE), var), var), var), var);
    if (!cE || ni_mentions(cE, var)) goto done;
    {
        Expr* cN = numericalize(cE, numeric_machine_spec());
        bool okc = cN && ni_to_double_real(cN, &cd);
        expr_free(cN);
        if (!okc || !(cd != 0.0)) goto done;
    }
    {
        Expr* aN = ni_num_endpoint(amin);
        bool oka = aN && ni_to_double_real(aN, &ad);
        expr_free(aN);
        double _Complex dir;
        if (ni_infinity_dir(amax, &dir) && creal(dir) > 0 && cimag(dir) == 0) b_inf = true;
        else {
            Expr* bN = ni_num_endpoint(amax);
            bool okb = bN && ni_to_double_real(bN, &bd);
            expr_free(bN);
            if (!okb) goto done;
        }
        if (!oka || ad != 0.0) goto done;
        if (nd > 1.0 && !b_inf) goto done;            /* phase grows toward oo */
        if (nd < 0.0 && (b_inf || !(bd > 0.0))) goto done;   /* toward x = 0 */
        if (nd > 0.0 && nd < 1.0) goto done;
    }
    {
        /* sign of c: K(-t) = -Sin t / Cos t */
        double ksign = 1.0;
        if (cd < 0.0) {
            cE = ni_ev2(SYM_Times, expr_new_integer(-1), cE, var);
            if (k == LEVIN_KERNEL_SIN) ksign = -1.0;
        }
        /* x(t) = (t/c)^(1/n);  A(x(t)) x(t)/(|n| t) */
        Expr* xt = ni_ev2(SYM_Power, ni_ev2(SYM_Times, expr_new_symbol(var),
                          ni_ev2(SYM_Power, expr_copy(cE), expr_new_integer(-1), var), var),
                          ni_ev2(SYM_Power, expr_copy(nE), expr_new_integer(-1), var), var);
        Expr* rule = ni_ev2(SYM_Rule, expr_new_symbol(var), expr_copy(xt), var);
        Expr* ampt = ni_ev2(SYM_ReplaceAll, expr_copy(amp), rule, var);
        Expr* jac = ni_ev2(SYM_Times, xt,
                           ni_ev2(SYM_Power, ni_ev2(SYM_Times,
                                  ni_ev1(SYM_Abs, expr_copy(nE), var), expr_new_symbol(var), var),
                                  expr_new_integer(-1), var), var);
        Expr* B = ni_ev2(SYM_Times, ampt, jac, var);       /* B(t) */
        /* t0: c b^n for n < 0.  For n > 1 the substitution would create an
         * algebraic singularity t^(1/n - 1) at t = 0 where the original is
         * smooth (Sin[x^3] ~ x^3), so the first lobe x in [0, (Pi/c)^(1/n)] is
         * integrated as it stands and the phase variable starts at t0 = Pi. */
        Expr* head_part = NULL;
        Expr* t0 = (nd > 0.0) ? expr_new_symbol(SYM_Pi)
                 : ni_ev2(SYM_Times, expr_copy(cE), ni_ev2(SYM_Power, expr_copy(amax),
                                                           expr_copy(nE), var), var);
        if (nd > 0.0) {
            Expr* x1 = ni_ev2(SYM_Power, ni_ev2(SYM_Times, expr_new_symbol(SYM_Pi),
                              ni_ev2(SYM_Power, expr_copy(cE), expr_new_integer(-1), var), var),
                              ni_ev2(SYM_Power, expr_copy(nE), expr_new_integer(-1), var), var);
            Expr** args = malloc((2 + nopts) * sizeof(Expr*));
            args[0] = expr_copy(body);
            Expr* sp[3] = { expr_new_symbol(var), expr_new_integer(0), x1 };
            args[1] = expr_new_function(expr_new_symbol(SYM_List), sp, 3);
            for (size_t j = 0; j < nopts; j++) args[2 + j] = expr_copy(opts[j]);
            Expr* call = expr_new_function(expr_new_symbol(SYM_NIntegrate), args, 2 + nopts);
            free(args);
            head_part = eval_and_free(call);
            if (!head_part || levin_is_head(head_part, SYM_NIntegrate)) {
                expr_free(head_part); expr_free(t0); expr_free(B);
                goto done;
            }
        }
        double t0d = 0.0;
        { Expr* tN = numericalize(expr_copy(t0), numeric_machine_spec());
          ni_to_double_real(tN, &t0d); expr_free(tN); }
        /* parts: (coefficient, kernel head) over s in [0, oo), B(t0 + s) */
        Expr* Bs = B;
        if (t0d != 0.0) {
            Expr* r2 = ni_ev2(SYM_Rule, expr_new_symbol(var),
                              ni_ev2(SYM_Plus, expr_copy(t0), expr_new_symbol(var), var), var);
            Bs = ni_ev2(SYM_ReplaceAll, B, r2, var);
        }
        const char* kh = (k == LEVIN_KERNEL_SIN) ? SYM_Sin : SYM_Cos;
        Expr* coef[2]; const char* kern[2]; int nparts;
        if (t0d == 0.0) {
            coef[0] = expr_new_integer(1); kern[0] = kh; nparts = 1;
        } else if (k == LEVIN_KERNEL_SIN) {     /* Sin[t0+s] = Sin t0 Cos s + Cos t0 Sin s */
            coef[0] = ni_ev1(SYM_Sin, expr_copy(t0), var); kern[0] = SYM_Cos;
            coef[1] = ni_ev1(SYM_Cos, expr_copy(t0), var); kern[1] = SYM_Sin; nparts = 2;
        } else {                                /* Cos[t0+s] = Cos t0 Cos s - Sin t0 Sin s */
            coef[0] = ni_ev1(SYM_Cos, expr_copy(t0), var); kern[0] = SYM_Cos;
            coef[1] = ni_ev2(SYM_Times, expr_new_integer(-1),
                             ni_ev1(SYM_Sin, expr_copy(t0), var), var); kern[1] = SYM_Sin; nparts = 2;
        }
        Expr* total = NULL;
        bool good = true;
        for (int i = 0; i < nparts; i++) {
            /* an exactly vanishing coefficient (Sin[t0] for the lobe start
             * t0 = Pi) needs no integral: half the work for every n > 1 */
            if (coef[i]->type == EXPR_INTEGER && coef[i]->data.integer == 0) continue;
            Expr* integrand = ni_ev2(SYM_Times, expr_copy(Bs),
                                     ni_ev1(kern[i], expr_new_symbol(var), var), var);
            Expr** args = malloc((2 + nopts) * sizeof(Expr*));
            args[0] = integrand;
            Expr* sp[3] = { expr_new_symbol(var), expr_new_integer(0), expr_new_symbol(SYM_Infinity) };
            args[1] = expr_new_function(expr_new_symbol(SYM_List), sp, 3);
            for (size_t j = 0; j < nopts; j++) args[2 + j] = expr_copy(opts[j]);
            Expr* call = expr_new_function(expr_new_symbol(SYM_NIntegrate), args, 2 + nopts);
            free(args);
            Expr* r = eval_and_free(call);
            if (!r || levin_is_head(r, SYM_NIntegrate)) { expr_free(r); good = false; }
            else {
                Expr* term = ni_ev2(SYM_Times, coef[i], r, var);
                coef[i] = NULL;
                total = total ? ni_ev2(SYM_Plus, total, term, var) : term;
            }
            if (!good) break;
        }
        for (int i = 0; i < nparts; i++) expr_free(coef[i]);
        expr_free(Bs);
        expr_free(t0);
        if (good && total) {
            out = (ksign < 0) ? ni_ev2(SYM_Times, expr_new_integer(-1), total, var) : total;
            total = NULL;
            if (head_part) { out = ni_ev2(SYM_Plus, head_part, out, var); head_part = NULL; }
        }
        expr_free(total);
        expr_free(head_part);
    }
done:
    expr_free(cE);
    expr_free(nE);
    expr_free(g);
    expr_free(amp);
    return out;
}

/* ------------------------------------------------------------------ *
 *  Breakpoints of piecewise-linear interpolants (machine path)        *
 * ------------------------------------------------------------------ *
 *
 * An InterpolatingFunction of InterpolationOrder 1 (or 0) is piecewise
 * linear (constant) between its grid points, with a kink (step) at every one
 * of them.  A Daubechies WaveletPhi[w, x] is such an interpolant -- the
 * cascade on the grid of spacing 2^-MaxRecursion, 769 kinks on [0, 3] for
 * DaubechiesWavelet[2] -- and an adaptive rule over the whole support then
 * meets a kink inside nearly every panel.  Its error estimate, the difference
 * of two rules both wrong by O(h^2) times the slope jump and scaled for an
 * analytic integrand, under-reports by orders of magnitude: NIntegrate gave
 * 0.999874 with an estimated error of 1.2e-7 where the integral is exactly 1.
 * Split at the grid points instead: each piece is then a polynomial of the
 * interpolant's order and the first rule on it exact.  The interpolant's
 * argument must be linear in the variable with numeric coefficients; the
 * breakpoints strictly inside (a, b), ascending and distinct, are returned
 * (malloc'd, count in *nout), or NULL when there are none, one cannot be
 * placed, or there are more than NI_PW_MAX.  A higher-order interpolant is
 * smooth to its order between the grid points and needs no splitting. */
#define NI_PW_MAX 16384

/* The grid of an applied 1-D InterpolatingFunction[...][u] of order <= 1
 * into g[0..max); its count, or 0 when e is not one (or too large). */
static int ni_pw_grid(const Expr* e, double* g, int max) {
    const Expr* f = e->data.function.head;
    if (e->data.function.arg_count != 1 || f->type != EXPR_FUNCTION
        || f->data.function.head->type != EXPR_SYMBOL
        || f->data.function.head->data.symbol.name != SYM_InterpolatingFunction)
        return 0;
    Expr* ord = eval_and_free(expr_new_function(expr_copy((Expr*)f),
                                  (Expr*[]){ expr_new_string("InterpolationOrder") }, 1));
    bool low = ord && ord->type == EXPR_FUNCTION && ord->data.function.arg_count == 1
        && ord->data.function.args[0]->type == EXPR_INTEGER
        && ord->data.function.args[0]->data.integer <= 1;
    expr_free(ord);
    if (!low) return 0;
    Expr* co = eval_and_free(expr_new_function(expr_copy((Expr*)f),
                                 (Expr*[]){ expr_new_string("Coordinates") }, 1));
    int n = 0;
    if (co && co->type == EXPR_FUNCTION && co->data.function.arg_count == 1
        && co->data.function.args[0]->type == EXPR_FUNCTION) {
        const Expr* xs = co->data.function.args[0];
        size_t m = xs->data.function.arg_count;
        if (m <= (size_t)max) {
            for (size_t i = 0; i < m; i++) {
                if (!ni_to_double_real(xs->data.function.args[i], &g[n])) { n = 0; break; }
                n++;
            }
        }
    }
    expr_free(co);
    return n;
}

static void ni_pw_collect(const Expr* e, const char* var, double a, double b,
                          double* out, int* n, bool* over, double* ubuf) {
    if (!e || e->type != EXPR_FUNCTION || *over) return;
    int nu = ni_pw_grid(e, ubuf, NI_PW_MAX);
    if (nu > 0 && !ni_free_of_var(e->data.function.args[0], var)) {
        Expr* u = e->data.function.args[0];
        double c[2];
        bool ok = ni_numeric_poly_degree(u, var) == 1;
        for (int i = 0; i < 2 && ok; i++) {        /* u at var = 0, 1 */
            Expr* r = ni_ev2(SYM_ReplaceAll, expr_copy(u),
                             expr_new_function(expr_new_symbol(SYM_Rule),
                                 (Expr*[]){ expr_new_symbol(var), expr_new_integer(i) }, 2),
                             var);
            Expr* num = r ? numericalize(r, numeric_machine_spec()) : NULL;
            expr_free(r);
            ok = num && ni_to_double_real(num, &c[i]) && isfinite(c[i]);
            expr_free(num);
        }
        double alpha = ok ? c[1] - c[0] : 0.0;
        if (!(alpha != 0.0)) { *over = true; return; }   /* cannot place them */
        for (int k = 0; k < nu; k++) {
            double x = (ubuf[k] - c[0]) / alpha;
            if (!(x > a && x < b)) continue;
            if (*n >= NI_PW_MAX) { *over = true; return; }
            out[(*n)++] = x;
        }
        return;      /* (a linear argument has no breakpoints of its own) */
    }
    ni_pw_collect(e->data.function.head, var, a, b, out, n, over, ubuf);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        ni_pw_collect(e->data.function.args[i], var, a, b, out, n, over, ubuf);
}

/* Does e apply an InterpolatingFunction anywhere (the only source of the
 * breakpoints below)?  A cheap screen, so the common integrand allocates
 * nothing: the two NI_PW_MAX buffers were 256 KB per call. */
static bool ni_pw_has_interpolant(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* f = e->data.function.head;
    if (f->type == EXPR_FUNCTION && f->data.function.head->type == EXPR_SYMBOL
        && f->data.function.head->data.symbol.name == SYM_InterpolatingFunction)
        return true;
    if (ni_pw_has_interpolant(f)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (ni_pw_has_interpolant(e->data.function.args[i])) return true;
    return false;
}

double* ni_piecewise_breakpoints(Expr* body, const char* var, double a, double b,
                                        int* nout) {
    *nout = 0;
    if (!ni_pw_has_interpolant(body)) return NULL;
    double* out = malloc(sizeof(double) * NI_PW_MAX);
    double* ubuf = malloc(sizeof(double) * NI_PW_MAX);
    int n = 0;
    bool over = false;
    ni_pw_collect(body, var, a, b, out, &n, &over, ubuf);
    free(ubuf);
    if (over || n == 0) { free(out); return NULL; }
    qsort(out, (size_t)n, sizeof(double), ni_dbl_cmp);
    int w = 0;
    for (int i = 0; i < n; i++)
        if (w == 0 || out[i] > out[w - 1]) out[w++] = out[i];
    *nout = w;
    return out;
}

/* Symbolic processing must not make the integrand costlier to sample than the
 * integrand as written.  Evaluating it with the variables unbound can expand
 * a compact closed form into a huge one: LaguerreL[1000, r E^(I phi)] becomes
 * its degree-1000 polynomial in E^(I phi), which costs a thousand terms per
 * sample and, worse, cancels catastrophically (|L_1000| ~ 1e1018 against
 * terms of 1e2500 at r = 3940), where the held form is evaluated pointwise by
 * the stable three-term recurrence.  So when the evaluated integrand is many
 * times larger than the held one, the held one is kept -- provided it has a
 * numeric value with the variables bound to interior points of their ranges
 * (it would not if, say, it were a held D[f[x], x], which only means something
 * symbolically).  The probe is silent: its messages, if any, are muted and
 * kept out of Check[]. */
#define NI_SWELL_RATIO  16
#define NI_SWELL_MIN    256
bool ni_symbolic_swell(Expr* held, Expr* evald) {
    int64_t lh = leaf_count_internal(held, true);
    int64_t le = leaf_count_internal(evald, true);
    return le > NI_SWELL_MIN && le > NI_SWELL_RATIO * lh;
}

bool ni_held_body_numeric(Expr* body, Expr** specs, size_t nspecs) {
    if (nspecs == 0 || nspecs > NI_MAX_VARS) return false;
    NiBind binds[NI_MAX_VARS]; size_t nb = 0;
    bool ok = true;
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    for (size_t i = 0; i < nspecs && ok; i++) {
        Expr* sp = specs[i];
        if (sp->type != EXPR_FUNCTION || sp->data.function.arg_count < 3 ||
            sp->data.function.args[0]->type != EXPR_SYMBOL) { ok = false; break; }
        Expr* lo = ni_num_endpoint(sp->data.function.args[1]);
        Expr* hi = ni_num_endpoint(sp->data.function.args[2]);
        NiBound bl, bh;
        bl.kind = bh.kind = NI_B_BAD;
        if (lo) ni_classify(lo, &bl);
        if (hi) ni_classify(hi, &bh);
        expr_free(lo); expr_free(hi);
        /* an interior point: the golden section of a finite range, one unit
         * inside a half line, near the origin on the whole line */
        double _Complex pt;
        bool lf = (bl.kind == NI_B_FIN || bl.kind == NI_B_CPLX);
        bool hf = (bh.kind == NI_B_FIN || bh.kind == NI_B_CPLX);
        if (lf && hf)                                   pt = bl.z + 0.3819660112501051 * (bh.z - bl.z);
        else if (lf && bh.kind == NI_B_PINF)            pt = bl.z + 0.6180339887498949;
        else if (hf && bl.kind == NI_B_NINF)            pt = bh.z - 0.6180339887498949;
        else if (bl.kind == NI_B_NINF && bh.kind == NI_B_PINF) pt = 0.3819660112501051;
        else { ok = false; break; }
        ni_bind_snapshot(&binds[nb], sp->data.function.args[0]->data.symbol.name);
        nb++;
        ni_bind_set(&binds[nb - 1], ni_from_complex_d(pt));
    }
    if (ok) {
        /* every variable is bound; the context binding only names one of them,
         * so evaluate the body directly at the bound values */
        eval_clock_bump();
        Expr* raw = ni_sample_eval(body);
        Expr* num = raw ? numericalize(raw, numeric_machine_spec()) : NULL;
        if (raw) expr_free(raw);
        double _Complex v;
        ok = num && (ni_to_complex(num, &v) || ni_beyond_double(num));
        if (num) expr_free(num);
    }
    /* the binding frames are a stack: pop innermost first */
    while (nb > 0) ni_bind_restore(&binds[--nb]);
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    return ok;
}
