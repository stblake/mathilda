/* plotrange_asymptotic.c -- the behaviour of f(x) as x -> +-Infinity, as a
 * feature: Plot`EstimatePlotRange`AsymptoticBehavior[f, x], and the machinery
 * the other estimators read it through (HorizontalAsymptotes, the oblique
 * asymptotes of the Plot window, the explicit-graph asymptotes of ContourPlot,
 * the asymptotes of a ParametricPlot curve as t -> +-Infinity).
 *
 * One side at a time (pr_asymptotic):
 *
 *  1. The ladder: f at side * 10^k, k = 4 .. 12, in machine arithmetic, else
 *     with 40-digit arguments (an overflow is a magnitude, not a hole).  Most
 *     of the ladder not real: the domain ends before infinity ("Undefined").
 *  2. Oscillation: a Sin/Cos/Tan/Cot/Sec/Csc (or a wave) whose argument grows
 *     without bound out there, confirmed by f not being monotone over four
 *     local periods of that argument.
 *  3. The symbolic route (Mathilda's own Limit, each call under
 *     TimeConstrained and the estimator's budget, quiet): L = lim f; when
 *     infinite, a = lim f/x, b = lim f - a x (an oblique asymptote), else the
 *     growth order p = lim Log|f|/Log|x| (polynomial), lim f/Log|x|
 *     (logarithmic), or no finite order (exponential).  Skipped for a body
 *     held because it calls a conditional definition, or one Solve must not
 *     see (Piecewise, Floor, ...).
 *  4. The numeric route when the symbolic one declines: the ladder settles
 *     (a constant), or the growth per decade settles to p (polynomial; p = 1
 *     with a settling offset is a line; p = 0 with equal steps a logarithm),
 *     or keeps rising (exponential).
 *
 * Design: docs/design/plot_range_estimation.md §15. */

#include "plotrange.h"
#include "plotrange_internal.h"
#include "sampling.h"
#include "plot_common.h"
#include "assoc.h"
#include "symtab.h"
#include <gmp.h>
#ifdef USE_MPFR
#include <mpfr.h>
#endif
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define PA_LADDER_LO   4
#define PA_LADDER_N    9        /* 10^4 .. 10^12 */
#define PA_LADDER_SKEW 1.0731   /* the rungs are 1.0731 10^k + 0.37 */
#define PA_LIMIT_SECS  0.15     /* each Limit, scaled by MATHILDA_TC_SCALE */
#define PA_MAX_WAVES   8

static const char* const pa_kind_name[PA_N] = {
    "Unknown", "Constant", "Linear", "Polynomial", "Exponential", "Logarithmic",
    "Oscillatory", "OscillatoryUnbounded", "Undefined"
};

const char* pr_asym_kind_name(int kind) {
    return (kind >= 0 && kind < PA_N) ? pa_kind_name[kind] : "Unknown";
}

void pr_asym_free(PrAsym* a) {
    expr_free(a->leading);
    expr_free(a->line);
    expr_free(a->envelope);
    a->leading = NULL;
    a->line = NULL;
    a->envelope = NULL;
}

/* ------------------------------------------------------------------ */
/* 40-digit values with their magnitude as a logarithm                  */
/* ------------------------------------------------------------------ */

/* log10 |e| and the sign of a real number expression; false when e is not
 * one.  MPFR values keep their exponent (E^x at 10^12 is 10^(4.3 10^11)). */
static bool pa_real_log(const Expr* e, int* sg, double* lg) {
    switch (e->type) {
    case EXPR_INTEGER:
        *sg = (e->data.integer > 0) - (e->data.integer < 0);
        *lg = *sg ? log10(fabs((double)e->data.integer)) : -INFINITY;
        return true;
    case EXPR_REAL:
        if (!isfinite(e->data.real)) return false;
        *sg = (e->data.real > 0) - (e->data.real < 0);
        *lg = *sg ? log10(fabs(e->data.real)) : -INFINITY;
        return true;
    case EXPR_BIGINT: {
        long ex;
        double m = mpz_get_d_2exp(&ex, e->data.bigint);
        *sg = mpz_sgn(e->data.bigint);
        *lg = *sg ? log10(fabs(m)) + (double)ex * 0.30102999566398120 : -INFINITY;
        return true;
    }
#ifdef USE_MPFR
    case EXPR_MPFR: {
        if (!mpfr_number_p(e->data.mpfr)) return false;
        *sg = mpfr_sgn(e->data.mpfr);
        if (!*sg) { *lg = -INFINITY; return true; }
        long ex;
        double m = mpfr_get_d_2exp(&ex, e->data.mpfr, MPFR_RNDN);
        *lg = log10(fabs(m)) + (double)ex * 0.30102999566398120;
        return true;
    }
#endif
    default:
        break;
    }
    double d;
    if (head_name(e) == SYM_Rational && expr_to_real_double(e, &d) && isfinite(d)) {
        *sg = (d > 0) - (d < 0);
        *lg = *sg ? log10(fabs(d)) : -INFINITY;
        return true;
    }
    return false;
}

/* f at x with a 40-digit argument: PR_HP_REAL (sign, log10 magnitude),
 * PR_HP_NONREAL, or PR_HP_UNKNOWN (no number, or the probe budget spent). */
static int pa_hp(PrScope* s, const Expr* e, double x, int* sg, double* lg) {
    if (!e || pr_hp_budget <= 0 || pr_expired(s)) return PR_HP_UNKNOWN;
    pr_hp_budget--;
    for (size_t i = 0; i < s->nvar; i++) {
        Expr* c = mk2(SYM_SetPrecision, expr_new_real(i == 0 ? x : 0.0), expr_new_integer(PR_HP_DIGITS));
        Expr* v = evaluate(c);
        expr_free(c);
        iter_bind(s->vars[i], v);
        expr_free(v);
    }
    Expr* r = evaluate((Expr*)e);
    int cls = PR_HP_UNKNOWN;
    if (pa_real_log(r, sg, lg)) cls = PR_HP_REAL;
    else if (head_name(r) == SYM_Complex && r->data.function.arg_count == 2) {
        int sr, si;
        double lr, li;
        if (pa_real_log(r->data.function.args[0], &sr, &lr)
            && pa_real_log(r->data.function.args[1], &si, &li)) {
            if (si == 0 || (sr != 0 && li <= lr - 30)) { cls = PR_HP_REAL; *sg = sr; *lg = lr; }
            else cls = PR_HP_NONREAL;
        }
    }
    expr_free(r);
    pr_unbind(s);
    return cls;
}

/* ------------------------------------------------------------------ */
/* The ladder                                                           */
/* ------------------------------------------------------------------ */

typedef struct {
    double x[PA_LADDER_N];
    int    cls[PA_LADDER_N];   /* PR_HP_* */
    int    sg[PA_LADDER_N];
    double lg[PA_LADDER_N];    /* log10 |f| */
    double v[PA_LADDER_N];     /* the machine value (NAN when out of range) */
    int    nreal;
} PaLadder;

static void pa_ladder(PrScope* s, const PrFn* f, int side, PaLadder* L) {
    L->nreal = 0;
    for (int k = 0; k < PA_LADDER_N; k++) {
        /* off the integers: Zeta vanishes at every negative even one */
        double x = side * (PA_LADDER_SKEW * pow(10.0, PA_LADDER_LO + k) + 0.37), y;
        L->x[k] = x;
        L->v[k] = NAN;
        if (prfn_at(s, f, x, &y) && fabs(y) < 1e250) {
            L->cls[k] = PR_HP_REAL;
            L->sg[k] = sgn(y);
            L->lg[k] = y != 0 ? log10(fabs(y)) : -INFINITY;
            L->v[k] = y;
        } else {
            L->cls[k] = pa_hp(s, f->body, x, &L->sg[k], &L->lg[k]);
            if (L->cls[k] == PR_HP_REAL && L->lg[k] < 300) L->v[k] = L->sg[k] * pow(10.0, L->lg[k]);
        }
        if (L->cls[k] == PR_HP_REAL) L->nreal++;
        if (pr_debug()) fprintf(stderr, "[asym] ladder %g: class %d sign %d lg %g\n", x, L->cls[k], L->sg[k], L->lg[k]);
    }
}

/* ------------------------------------------------------------------ */
/* Oscillation                                                          */
/* ------------------------------------------------------------------ */

static bool pa_wave_head(const char* h) {
    return h == SYM_Sin || h == SYM_Cos || h == SYM_Tan || h == SYM_Cot || h == SYM_Sec
        || h == SYM_Csc || h == SYM_SawtoothWave || h == SYM_SquareWave || h == SYM_TriangleWave;
}

static void pa_collect_waves(const Expr* e, const Expr* var, const Expr** out, int* n) {
    if (!e || e->type != EXPR_FUNCTION || *n >= PA_MAX_WAVES) return;
    const char* h = head_name(e);
    if (h && pa_wave_head(h) && e->data.function.arg_count == 1 && mentions(e->data.function.args[0], var))
        out[(*n)++] = e->data.function.args[0];
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        pa_collect_waves(e->data.function.args[i], var, out, n);
}

/* The local period, near side * T, of the fastest wave of g whose argument
 * grows without bound toward side * Infinity (it passes at least one more
 * turn between 10^4 and 10^12, and |u| increases); 0 when none. */
static double pa_wave_period(PrScope* s, const Expr* g, int side, double T) {
    const Expr* us[PA_MAX_WAVES];
    int n = 0;
    pa_collect_waves(g, s->vars[0], us, &n);
    double best = 0;
    for (int i = 0; i < n; i++) {
        double u4 = pr_value_at(s, us[i], 0, side * 1e4, 0), u8 = pr_value_at(s, us[i], 0, side * 1e8, 0);
        double u12 = pr_value_at(s, us[i], 0, side * 1e12, 0);
        if (!isfinite(u4) || !isfinite(u8) || !isfinite(u12)) continue;
        if (!(fabs(u12) > fabs(u8) && fabs(u8) > fabs(u4) && fabs(u12) - fabs(u4) > 2 * M_PI)) continue;
        double h = 1e-4 * T;
        double ua = pr_value_at(s, us[i], 0, side * (T - h), 0), ub = pr_value_at(s, us[i], 0, side * (T + h), 0);
        if (!isfinite(ua) || !isfinite(ub) || ua == ub) continue;
        double P = 2 * M_PI / fabs((ub - ua) / (2 * h));
        if (best == 0 || P < best) best = P;
    }
    return best;
}

/* f over four local periods P from side * T: its range, its largest |f|,
 * and whether it turns (not monotone); false when not all defined. */
static bool pa_band(PrScope* s, const PrFn* f, int side, double T, double P, double* range,
                    double* amax, bool* turns) {
    enum { M = 96 };
    double y[M + 1], lo = INFINITY, hi = -INFINITY;
    *amax = 0;
    for (int i = 0; i <= M; i++) {
        double x = side * (T + 4 * P * i / M);
        if (!prfn_at(s, f, x, &y[i])) return false;
        lo = fmin(lo, y[i]);
        hi = fmax(hi, y[i]);
        *amax = fmax(*amax, fabs(y[i]));
    }
    *range = hi - lo;
    if (!(*amax > 1e-280)) return false;     /* underflowed to 0: says nothing */
    /* the turns of f less its chord: x + Sin[x] never decreases, but it
     * oscillates about its trend */
    double y0 = y[0], yM = y[M];
    for (int i = 0; i <= M; i++) y[i] -= y0 + (yM - y0) * i / M;
    int changes = 0, dir = 0;
    for (int i = 1; i <= M; i++) {
        double d = y[i] - y[i - 1];
        if (fabs(d) <= 1e-12 * (*amax)) continue;
        int dd = d > 0 ? 1 : -1;
        if (dir && dd != dir) changes++;
        dir = dd;
    }
    *turns = changes >= 2;
    return true;
}

/* ------------------------------------------------------------------ */
/* The symbolic route                                                   */
/* ------------------------------------------------------------------ */

enum { PL_NONE, PL_FINITE, PL_PINF, PL_NINF };

/* A Limit answer read as a finite real (with its machine value), +-Infinity,
 * or neither (Indeterminate, an Interval, complex, unevaluated). */
static int pa_read_limit(PrScope* s, const Expr* r, double* d) {
    if (!r) return PL_NONE;
    if (sym_is(r, SYM_Infinity)) return PL_PINF;
    if (head_name(r) == SYM_DirectedInfinity && r->data.function.arg_count == 1) {
        const Expr* a = r->data.function.args[0];
        if (a->type == EXPR_INTEGER && a->data.integer == 1) return PL_PINF;
        if (a->type == EXPR_INTEGER && a->data.integer == -1) return PL_NINF;
        return PL_NONE;
    }
    if (head_name(r) == SYM_Times && r->data.function.arg_count == 2) {
        /* -Infinity as Times[-1, Infinity] */
        double c;
        int k1 = pa_read_limit(s, r->data.function.args[1], &c);
        if ((k1 == PL_PINF || k1 == PL_NINF) && expr_to_real_double(r->data.function.args[0], &c) && c != 0)
            return (c > 0) == (k1 == PL_PINF) ? PL_PINF : PL_NINF;
    }
    if (head_name(r) == SYM_Limit || pr_mentions_any(s, r)) return PL_NONE;
    Expr* n = pr_eval(s, mk1(SYM_N, expr_copy((Expr*)r)));
    bool ok = expr_to_real_double(n, d) && isfinite(*d)
        && (n->type == EXPR_REAL || n->type == EXPR_INTEGER || head_name(n) == SYM_Rational
#ifdef USE_MPFR
            || n->type == EXPR_MPFR
#endif
            );
    expr_free(n);
    return ok ? PL_FINITE : PL_NONE;
}

/* side * Infinity */
static Expr* pa_infinity(int side) {
    return mk1(SYM_DirectedInfinity, expr_new_integer(side));
}

/* Limit[e, x -> side Infinity] (e owned), guarded; NULL on a timeout. */
static Expr* pa_limit(PrScope* s, Expr* e, int side) {
    Expr* call = mk2(SYM_Limit, e, mk2(SYM_Rule, expr_copy(s->vars[0]), pa_infinity(side)));
    return pr_guarded(s, call, PA_LIMIT_SECS);
}

/* x, or -x toward -Infinity: positive out there. */
static Expr* pa_abs_var(PrScope* s, int side) {
    return side > 0 ? expr_copy(s->vars[0]) : mk2(SYM_Times, expr_new_integer(-1), expr_copy(s->vars[0]));
}

static Expr* pa_div(Expr* a, Expr* b) {
    return mk2(SYM_Times, a, mk2(SYM_Power, b, expr_new_integer(-1)));
}

/* The leading term of an unbounded g that has no clean c x^p form: the
 * summand t of a Plus with lim t/g == 1 (E^x + x -> E^x), or g itself when
 * it is not a sum (x E^x); NULL when no summand dominates alone. */
static Expr* pa_dominant_term(PrScope* s, const Expr* g, int side) {
    if (head_name(g) != SYM_Plus) return expr_copy((Expr*)g);
    for (size_t i = 0; i < g->data.function.arg_count && !pr_expired(s); i++) {
        const Expr* t = g->data.function.args[i];
        if (!mentions(t, s->vars[0])) continue;
        Expr* r = pa_limit(s, pa_div(expr_copy((Expr*)t), expr_copy((Expr*)g)), side);
        bool one = r && r->type == EXPR_INTEGER && r->data.integer == 1;
        expr_free(r);
        if (one) return expr_copy((Expr*)t);
    }
    return NULL;
}

/* The line a x + b as the symbolic route writes it, N[a x + b]: a
 * coefficient within 1e-9 of an integer is that integer first (the numeric
 * 0.9999999999 x + 1e-12 is x, as Limit's would be). */
static Expr* pa_snap_num(double v) {
    double r = floor(v + 0.5);
    if (fabs(v - r) <= 1e-9 * fmax(1.0, fabs(v)) && fabs(r) < 1e15) return expr_new_integer((int64_t)r);
    return expr_new_real(v);
}

static Expr* pa_line_expr(PrScope* s, double a, double b) {
    if (a == 0) return expr_new_real(b);
    return pr_eval(s, mk1(SYM_N, mk2(SYM_Plus, mk2(SYM_Times, pa_snap_num(a), expr_copy(s->vars[0])),
                                     pa_snap_num(b))));
}

/* The symbolic classification of an unbounded side; false when a Limit
 * declines before the kind is known. */
static bool pa_symbolic_unbounded(PrScope* s, const Expr* g, int side, PrAsym* out) {
    Expr* x = s->vars[0];
    double a, b, p, q;
    Expr* ra = pa_limit(s, pa_div(expr_copy((Expr*)g), expr_copy(x)), side);
    int ka = pa_read_limit(s, ra, &a);
    if (ka == PL_FINITE && a != 0) {
        /* linear growth: an oblique asymptote when g - a x settles */
        Expr* rb = pa_limit(s, mk2(SYM_Plus, expr_copy((Expr*)g),
                                   mk2(SYM_Times, mk1(SYM_Minus, expr_copy(ra)), expr_copy(x))), side);
        int kb = pa_read_limit(s, rb, &b);
        out->kind = PA_LINEAR;
        out->leading = pr_eval(s, mk2(SYM_Times, expr_copy(ra), expr_copy(x)));
        if (kb == PL_FINITE) {
            out->has_line = true;
            out->a = a;
            out->b = b;
            out->line = pr_eval(s, mk1(SYM_N, mk2(SYM_Plus, mk2(SYM_Times, expr_copy(ra), expr_copy(x)),
                                                  expr_copy(rb))));
        }
        expr_free(rb);
        expr_free(ra);
        return true;
    }
    if (ka == PL_FINITE) {
        /* sublinear: a logarithm, or a power below 1 */
        expr_free(ra);
        Expr* lx = mk1(SYM_Log, pa_abs_var(s, side));
        Expr* rq = pa_limit(s, pa_div(expr_copy((Expr*)g), expr_copy(lx)), side);
        int kq = pa_read_limit(s, rq, &q);
        if (kq == PL_FINITE) {
            out->kind = PA_LOGARITHMIC;
            if (q != 0) out->leading = pr_eval(s, mk2(SYM_Times, expr_copy(rq), expr_copy(lx)));
            else out->leading = NULL;    /* slower than a logarithm (Log[Log[x]]) */
            out->power = 0;
            expr_free(rq);
            expr_free(lx);
            return true;
        }
        expr_free(rq);
        expr_free(lx);
    } else if (ka != PL_PINF && ka != PL_NINF) {
        expr_free(ra);
        return false;
    } else {
        expr_free(ra);
    }
    /* the growth order p = lim Log|g| / Log|x| */
    Expr* ord = pa_div(mk1(SYM_Log, mk1(SYM_Abs, expr_copy((Expr*)g))), mk1(SYM_Log, pa_abs_var(s, side)));
    Expr* rp = pa_limit(s, ord, side);
    int kp = pa_read_limit(s, rp, &p);
    if (kp == PL_FINITE && p > 0) {
        out->kind = PA_POLYNOMIAL;
        out->power = p;
        /* the coefficient c = lim g / |x|^p: leading c |x|^p (x^p toward
         * +Infinity, or for an integer p) */
        bool intp = rp->type == EXPR_INTEGER;
        Expr* base = (side > 0 || intp) ? expr_copy(x) : pa_abs_var(s, side);
        Expr* xp = mk2(SYM_Power, base, expr_copy(rp));
        double c;
        Expr* rc = pa_limit(s, pa_div(expr_copy((Expr*)g), expr_copy(xp)), side);
        if (pa_read_limit(s, rc, &c) == PL_FINITE && c != 0)
            out->leading = pr_eval(s, mk2(SYM_Times, expr_copy(rc), expr_copy(xp)));
        else
            out->leading = pa_dominant_term(s, g, side);
        expr_free(rc);
        expr_free(xp);
        expr_free(rp);
        return true;
    }
    if (kp == PL_PINF) {
        out->kind = PA_EXPONENTIAL;
        out->leading = pa_dominant_term(s, g, side);
        expr_free(rp);
        return true;
    }
    expr_free(rp);
    return false;
}

/* ------------------------------------------------------------------ */
/* The numeric route                                                    */
/* ------------------------------------------------------------------ */

/* Classify from the ladder alone (every point real). */
static void pa_numeric(PrScope* s, const PrFn* f, const PaLadder* L, PrAsym* out) {
    (void)f;
    /* the rungs read: the real prefix of the ladder (past it the values have
     * left even the 40-digit range: Gamma at 10^8) */
    int n = 0;
    while (n < PA_LADDER_N && L->cls[n] == PR_HP_REAL) n++;
    if (n < 4) return;
    /* settled: the last step under 5% of the whole drift (the estimator's
     * limit test), and not a steady climb by equal factors */
    bool finite = true;
    for (int k = 0; k < n; k++) if (!isfinite(L->v[k])) finite = false;
    if (finite) {
        double drift = fabs(L->v[0] - L->v[n - 1]), step = fabs(L->v[n - 2] - L->v[n - 1]);
        bool grows = true;
        for (int k = 1; k < n; k++) if (!(fabs(L->v[k]) > fabs(L->v[k - 1]) * (1 + 1e-9))) grows = false;
        if ((step <= 0.05 * drift || step <= 1e-12 * fabs(L->v[n - 1])) && (!grows || fabs(L->v[n - 1]) < 1e3)) {
            double c = L->v[n - 1];
            if (fabs(c) < 1e-9) c = 0.0;
            out->kind = PA_CONSTANT;
            out->has_line = true;
            out->a = 0;
            out->b = c;
            out->line = expr_new_real(c);
            out->leading = expr_new_real(c);
            return;
        }
    }
    /* the growth per decade of |f| */
    double pk[PA_LADDER_N];
    for (int k = 0; k + 1 < n; k++) pk[k] = L->lg[k + 1] - L->lg[k];
    double p1 = pk[n - 2], p0 = pk[n - 3];
    bool same_sign = true;
    for (int k = n - 4; k < n; k++) if (L->sg[k] != L->sg[n - 1]) same_sign = false;
    if (!same_sign) return;                       /* Unknown */
    if (p1 > 3 && p1 > 1.5 * p0) { out->kind = PA_EXPONENTIAL; return; }
    if (!(fabs(p1 - p0) <= 0.02 * fmax(1.0, fabs(p1)))) return;
    if (fabs(p1) <= 0.02) {
        /* no power: equal steps of f per decade are a logarithm */
        if (finite) {
            double d1 = L->v[n - 1] - L->v[n - 2], d0 = L->v[n - 2] - L->v[n - 3];
            if (d1 != 0 && fabs(d1 - d0) <= 0.05 * fabs(d1)) { out->kind = PA_LOGARITHMIC; out->power = 0; }
        }
        return;
    }
    if (p1 < 0) return;                           /* settles toward 0: caught above */
    if (fabs(p1 - 1) <= 0.02 && finite) {
        /* linear: the slope from the last two rungs, the offset settling */
        double a = (L->v[n - 1] - L->v[n - 2]) / (L->x[n - 1] - L->x[n - 2]);
        double b1 = L->v[n - 1] - a * L->x[n - 1], b0 = L->v[n - 2] - a * L->x[n - 2];
        double b2 = L->v[n - 3] - a * L->x[n - 3];
        out->kind = PA_LINEAR;
        out->power = 1;
        if (fabs(b1 - b0) <= 1e-3 * (1 + fabs(b1)) && fabs(b0 - b2) <= 1e-2 * (1 + fabs(b0))) {
            out->has_line = true;
            out->a = a;
            out->b = fabs(b1) < 1e-9 ? 0.0 : b1;
            out->line = pa_line_expr(s, out->a, out->b);
        }
        return;
    }
    out->kind = PA_POLYNOMIAL;
    out->power = p1;
}

/* ------------------------------------------------------------------ */
/* One side                                                             */
/* ------------------------------------------------------------------ */

void pr_asymptotic(PrScope* s, const Expr* g, const PrFn* f, int side, PrAsym* out) {
    memset(out, 0, sizeof *out);
    out->kind = PA_UNKNOWN;
    out->oscillates = -1;
    out->power = NAN;
    Expr* x = s->vars[0];
    if (!mentions(g, x)) {
        double c;
        out->kind = PA_CONSTANT;
        out->oscillates = 0;
        out->leading = expr_copy((Expr*)g);
        if (prfn_at(s, f, 0.0, &c)) {
            out->has_line = true;
            out->b = c;
            out->line = expr_new_real(c);
        }
        return;
    }
    PaLadder L;
    pa_ladder(s, f, side, &L);
    int nonreal = 0;
    for (int k = 0; k < PA_LADDER_N; k++) if (L.cls[k] == PR_HP_NONREAL) nonreal++;
    if (L.nreal < 5 && nonreal > 0) {
        /* not real out there: complex at 40 digits (Log[x], Sqrt[1 - x^2]) */
        out->kind = PA_UNDEFINED;
        return;
    }
    /* oscillation: a wave whose argument grows without bound, and f turning
     * over four of its local periods near 10^3 */
    double P = pa_wave_period(s, g, side, 1e3);
    bool turns = false, band1 = false, band2 = false;
    double r1 = 0, m1 = 0, r2 = 0, m2 = 0;
    if (P > 0) {
        band1 = pa_band(s, f, side, 1e3, P, &r1, &m1, &turns);
        double P2 = pa_wave_period(s, g, side, 1e6);
        bool t2 = false;
        if (P2 > 0) band2 = pa_band(s, f, side, 1e6, P2, &r2, &m2, &t2);
        if (!band1) turns = t2;
        out->oscillates = (turns || (!band1 && !band2)) ? 1 : 0;
        if (pr_debug())
            fprintf(stderr, "[asym] wave period %g: bands %d %d (range %g %g, max %g %g), turns %d\n", P, band1,
                    band2, r1, r2, m1, m2, turns);
    } else {
        out->oscillates = 0;
    }
    /* the symbolic route */
    bool sym_ok = pr_solvable(g) && !pr_has_conditional_defs(g, 0);
    if (sym_ok) {
        double d;
        Expr* r = pa_limit(s, expr_copy((Expr*)g), side);
        int k = pa_read_limit(s, r, &d);
        if (pr_debug()) {
            char* t = r ? expr_to_string(r) : NULL;
            fprintf(stderr, "[asym] side %d: Limit -> %s (kind %d), oscillates %d\n", side, t ? t : "(null)", k,
                    out->oscillates);
            free(t);
        }
        if (k == PL_FINITE) {
            out->kind = PA_CONSTANT;
            out->leading = pr_eval(s, expr_copy(r));
            out->has_line = true;
            out->a = 0;
            out->b = fabs(d) < 1e-300 ? 0.0 : d;
            out->line = expr_new_real(out->b);
            expr_free(r);
            return;
        }
        expr_free(r);
        /* unbounded: the growth (x + Sin[x] is linear growth with an
         * oscillation, no asymptote), else an unbounded oscillation */
        if ((k == PL_PINF || k == PL_NINF) && pa_symbolic_unbounded(s, g, side, out)) return;
        if ((k == PL_PINF || k == PL_NINF) && out->oscillates == 1) {
            pr_asym_free(out);
            out->has_line = false;
            out->kind = PA_OSC_UNBOUNDED;
            return;
        }
        /* (the kind is still Unknown; a partly filled answer is discarded) */
        pr_asym_free(out);
        out->kind = PA_UNKNOWN;
        out->has_line = false;
        out->power = NAN;
    }
    /* the numeric route */
    if (out->oscillates == 1) {
        /* bounded, decaying or growing, from the two bands (else the ladder) */
        int n = PA_LADDER_N, idx[PA_LADDER_N], nr = 0;
        for (int k = 0; k < n; k++) if (L.cls[k] == PR_HP_REAL) idx[nr++] = k;
        /* the largest |f| among the nearest and the farthest real rungs */
        double far = -INFINITY, near = -INFINITY;
        for (int k = 0; k < 2 && k < nr; k++) near = fmax(near, L.lg[idx[k]]);
        for (int k = nr - 2; k < nr; k++) if (k >= 0) far = fmax(far, L.lg[idx[k]]);
        if (band1 && band2) {
            if (m2 > 2 * m1 && m2 > 1e-300) out->kind = PA_OSC_UNBOUNDED;
            else if (r2 < 0.1 * r1) {
                double c = nr ? L.v[idx[nr - 1]] : NAN;
                if (!isfinite(c)) c = 0;
                if (fabs(c) < 1e-9) c = 0.0;
                out->kind = PA_CONSTANT;
                out->has_line = true;
                out->b = c;
                out->line = expr_new_real(c);
            } else out->kind = PA_OSCILLATORY;
        } else if (far > near + 1) out->kind = PA_OSC_UNBOUNDED;
        else out->kind = PA_OSCILLATORY;
        return;
    }
    pa_numeric(s, f, &L, out);
}

/* ------------------------------------------------------------------ */
/* The routine                                                          */
/* ------------------------------------------------------------------ */

static Expr* pa_rule(const char* key, Expr* val) {
    return mk2(SYM_Rule, expr_new_string(key), val);
}

static Expr* pa_missing(const char* why) {
    return mk1(SYM_Missing, expr_new_string(why));
}

/* One side's description as an Association. */
Expr* pr_asym_expr(const PrAsym* a) {
    Expr* rules[5];
    size_t n = 0;
    rules[n++] = pa_rule("Kind", expr_new_string(pr_asym_kind_name(a->kind)));
    rules[n++] = pa_rule("Leading", a->leading ? expr_copy(a->leading) : pa_missing("Unknown"));
    rules[n++] = pa_rule("Asymptote", a->has_line && a->line ? expr_copy(a->line) : expr_new_symbol(SYM_None));
    Expr* osc;
    if (a->kind == PA_UNDEFINED) osc = pa_missing("NotApplicable");
    else if (a->oscillates < 0) osc = pa_missing("Unknown");
    else osc = expr_new_symbol(a->oscillates ? SYM_True : SYM_False);
    rules[n++] = pa_rule("Oscillates", osc);
    /* a damped or growing oscillation: its envelope */
    if (a->damped) rules[n++] = pa_rule("Envelope", a->envelope ? expr_copy(a->envelope) : pa_missing("Unknown"));
    Expr* out = assoc_from_rules(rules, n);
    for (size_t i = 0; i < n; i++) expr_free(rules[i]);
    return out;
}

/* An oscillating side that decays to its limit or grows without bound is
 * read as a damped / growing oscillation (pr_damped): the envelope joins the
 * description, and a growing one's leading term is its envelope
 * (E^(-x/10) Sin[x] toward -Infinity: E^(-x/10)). */
static void pr_asym_damped(PrScope* s, const Expr* g, const PrFn* f, int side, PrAsym* a) {
    if (a->oscillates != 1 || (a->kind != PA_CONSTANT && a->kind != PA_OSC_UNBOUNDED)) return;
    PrDamped d;
    pr_damped(s, g, f, side, &d);
    if (d.found && d.growth == (a->kind == PA_OSC_UNBOUNDED)) {
        a->damped = true;
        a->envelope = d.envelope;
        d.envelope = NULL;
        if (a->kind == PA_OSC_UNBOUNDED && !a->leading && a->envelope) a->leading = expr_copy(a->envelope);
    }
    pr_damped_free(&d);
}

/* <|"-Infinity" -> desc, "Infinity" -> desc|> for g in the scope's variable. */
Expr* pr_asym_both(PrScope* s, const Expr* g) {
    PrFn f;
    prfn_init(&f, s, (Expr*)g);
    Expr* rules[2];
    for (int i = 0; i < 2; i++) {
        PrAsym a;
        pr_asymptotic(s, g, &f, i == 0 ? -1 : 1, &a);
        pr_asym_damped(s, g, &f, i == 0 ? -1 : 1, &a);
        rules[i] = pa_rule(i == 0 ? "-Infinity" : "Infinity", pr_asym_expr(&a));
        pr_asym_free(&a);
    }
    prfn_free(&f);
    Expr* out = assoc_from_rules(rules, 2);
    expr_free(rules[0]);
    expr_free(rules[1]);
    return out;
}

/* HorizontalAsymptotes reads the same answer: the limit of a Constant side
 * as a machine real, else why there is none. */
Expr* pr_asym_horizontal(const PrAsym* a) {
    switch (a->kind) {
    case PA_CONSTANT:
        return expr_new_real(a->has_line ? a->b : NAN);
    case PA_UNDEFINED:
        return pa_missing("Undefined");
    case PA_LINEAR: case PA_POLYNOMIAL: case PA_EXPONENTIAL: case PA_LOGARITHMIC:
        return pa_missing("Unbounded");
    case PA_OSCILLATORY: case PA_OSC_UNBOUNDED:
        return pa_missing("Oscillating");
    default:
        return pa_missing("Unknown");
    }
}

/* ------------------------------------------------------------------ */
/* Damped and growing oscillation                                       */
/* ------------------------------------------------------------------ */

static const char* const pd_kind_name[PD_N] = { "Exponential", "Gaussian", "Algebraic", "Other" };

void pr_damped_free(PrDamped* d) {
    expr_free(d->envelope);
    d->envelope = NULL;
}

/* ln |e| at x: machine, else a 40-digit probe (E^(-x^2) at 10^5 is
 * 10^(-4.3 10^9), a magnitude MPFR keeps); false when not a non-zero real. */
static bool pd_lnabs(PrScope* s, const Expr* e, double x, double* ln) {
    double v = pr_value_at(s, e, 0, x, 0.0);
    if (isfinite(v) && fabs(v) > 1e-280 && fabs(v) < 1e280) { *ln = log(fabs(v)); return true; }
    int sg;
    double lg;
    if (pa_hp(s, e, x, &sg, &lg) != PR_HP_REAL || sg == 0 || !isfinite(lg)) return false;
    *ln = lg * 2.302585092994046;
    return true;
}

/* The kind of a monotone envelope from ln|env| at |t| = u[0 .. n-1]
 * (increasing): the rate of each model -- d ln/d u (Exponential),
 * d ln/d u^2 (Gaussian), d ln/d ln u (Algebraic) -- over consecutive pairs,
 * a model fitting when its last two rates agree within 1% (E^(-x) (1 + x)
 * is exponential: -0.9974 and -0.9997 past 100).  False when the
 * envelope is not monotone or does not move (a constant envelope is no
 * damping). */
static bool pd_classify_ladder(const double* u, const double* L, int n, PrDamped* d) {
    if (n < 4) return false;
    double total = L[n - 1] - L[0];
    if (!(fabs(total) > 1e-6 * (1 + fabs(L[0])))) return false;
    for (int k = 1; k < n; k++)
        if ((L[k] - L[k - 1]) * total <= 0) return false;      /* not monotone */
    d->growth = total > 0;
    for (int m = 0; m < 3; m++) {
        double r[8];
        for (int k = 1; k < n && k < 8; k++) {
            double a = u[k - 1], b = u[k];
            double du = m == 0 ? b - a : m == 1 ? b * b - a * a : log(b) - log(a);
            r[k - 1] = (L[k] - L[k - 1]) / du;
        }
        int nr = n - 1;
        double last = r[nr - 1];
        bool ok = last != 0;
        for (int k = nr - 2; ok && k < nr; k++)
            if (k >= 0 && !(fabs(r[k] - last) <= 0.01 * fabs(last))) ok = false;
        if (ok) { d->kind = m; d->rate = fabs(last); return true; }
    }
    d->kind = PD_OTHER;
    d->rate = NAN;
    return true;
}

/* The symbolic route: g as (additive constants aside) a product of an
 * envelope (the factors that are not periodic, no wave inside) and periodic
 * factors with a common period.  The envelope is read along side * 10^k,
 * k = 1 .. 4 (E^(-x^2) at 10^5 is past even MPFR's exponent range). */
static bool pd_symbolic(PrScope* s, const Expr* g, int side, PrDamped* d) {
    Expr* x = s->vars[0];
    const Expr* e = g;
    if (head_name(e) == SYM_Plus) {
        const Expr* only = NULL;
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            const Expr* t = e->data.function.args[i];
            if (!mentions(t, x)) continue;
            if (only) return false;
            only = t;
        }
        if (!only) return false;
        e = only;
    }
    size_t nf = head_name(e) == SYM_Times ? e->data.function.arg_count : 1;
    Expr* const* fs = head_name(e) == SYM_Times ? e->data.function.args : (Expr* const*)&e;
    Expr** per = malloc(sizeof(Expr*) * nf);
    Expr** env = malloc(sizeof(Expr*) * nf);
    size_t np = 0, ne = 0;
    bool ok = true;
    for (size_t i = 0; i < nf && ok; i++) {
        const Expr* t = fs[i];
        if (!mentions(t, x)) continue;
        const Expr* us[PA_MAX_WAVES];
        int nw = 0;
        pa_collect_waves(t, x, us, &nw);
        bool quasi = false;
        double P = nw ? pr_period_q(s, t, 0, &quasi) : 0;
        if (P > 0 && !quasi) per[np++] = expr_copy((Expr*)t);
        else if (nw == 0) env[ne++] = expr_copy((Expr*)t);
        else ok = false;                       /* a wave that is not periodic */
    }
    Expr* pe = NULL;
    Expr* ee = NULL;
    if (ok && np > 0 && ne > 0) {
        pe = expr_new_function(expr_new_symbol(SYM_Times), per, np);
        ee = expr_new_function(expr_new_symbol(SYM_Times), env, ne);
        np = ne = 0;
    }
    for (size_t i = 0; i < np; i++) expr_free(per[i]);
    for (size_t i = 0; i < ne; i++) expr_free(env[i]);
    free(per);
    free(env);
    if (!pe) return false;
    Expr* pv = pr_eval(s, pe);
    bool quasi = false;
    double P = pr_period_q(s, pv, 0, &quasi);
    expr_free(pv);
    if (!(P > 0) || quasi) { expr_free(ee); return false; }
    Expr* ev = pr_eval(s, ee);
    double u[4], L[4];
    int n = 0;
    for (int k = 1; k <= 4; k++) {
        double t = PA_LADDER_SKEW * pow(10.0, k) + 0.37;
        if (!pd_lnabs(s, ev, side * t, &L[n])) break;
        u[n++] = t;
    }
    if (n < 4 || !pd_classify_ladder(u, L, n, d)) { expr_free(ev); return false; }
    d->period = P;
    d->envelope = ev;
    d->center = NAN;
    if (d->kind == PD_GAUSSIAN) {
        /* the centre b/(2c) of ln env = -c x^2 + b x + ..., from x = -1, 0, 1 */
        double l0, lm, lp;
        if (pd_lnabs(s, ev, 0.0, &l0) && pd_lnabs(s, ev, -1.0, &lm) && pd_lnabs(s, ev, 1.0, &lp)) {
            double c = -(lp + lm - 2 * l0) / 2, b = (lp - lm) / 2;
            if (c > 0) d->center = b / (2 * c);
        }
    }
    return true;
}

/* Least-squares slope of y against x. */
static double pd_slope(const double* x, const double* y, int n) {
    double mx = 0, my = 0, sxx = 0, sxy = 0;
    for (int i = 0; i < n; i++) { mx += x[i]; my += y[i]; }
    mx /= n;
    my /= n;
    for (int i = 0; i < n; i++) { sxx += (x[i] - mx) * (x[i] - mx); sxy += (x[i] - mx) * (y[i] - my); }
    return sxx > 0 ? sxy / sxx : NAN;
}

/* The numeric route: f sampled along its tail toward side (24 samples per
 * local period of the fastest wave, at most 4000, stopping where the swing
 * underflows below 1e-250 or overflows past 1e250); the half-swings
 * |y_k - y_(k+1)|/2 between successive extrema (parabola-refined) are the
 * envelope, free of any offset.  Their log over the later two thirds is fitted
 * against |t|, t^2 and ln|t| on two halves: the model whose slopes agree within
 * 5% is the kind.  The pseudo-period is twice the mean extremum spacing. */
static bool pd_numeric(PrScope* s, const Expr* g, const PrFn* f, int side, PrDamped* d) {
    double Pw = pa_wave_period(s, g, side, 100.0), Pw2 = pa_wave_period(s, g, side, 1000.0);
    if (!(Pw > 0) || !(fabs(Pw2 - Pw) <= 1e-6 * Pw)) return false;    /* no steady wave */
    enum { NS = 4000, NE = 600 };
    double h = Pw / 24;
    double* y = malloc(sizeof(double) * NS);
    int n = 0, quiet = 0;
    for (int i = 0; i < NS; i++) {
        double t = side * (Pw + h * i), v;
        if (!prfn_at(s, f, t, &v) || !isfinite(v) || fabs(v) > 1e250) break;
        y[n++] = v;
        quiet = fabs(v) < 1e-250 ? quiet + 1 : 0;
        if (quiet > 24) break;
        if ((i & 255) == 0 && pr_expired(s)) break;
    }
    double te[NE], ye[NE];
    int ne = 0;
    for (int i = 1; i + 1 < n && ne < NE; i++) {
        double a = y[i - 1], b = y[i], c = y[i + 1];
        if (!((b > a && b >= c) || (b < a && b <= c))) continue;
        double den = a - 2 * b + c, off = den != 0 ? 0.5 * (a - c) / den : 0;
        if (fabs(off) > 1) off = 0;
        te[ne] = Pw + h * (i + off);
        ye[ne] = b - 0.25 * (a - c) * off;
        ne++;
    }
    free(y);
    if (ne < 16) return false;
    /* the half-swings, alternating extrema required */
    double u[NE], la[NE];
    int na = 0;
    for (int k = 0; k + 1 < ne; k++) {
        double sw = 0.5 * fabs(ye[k + 1] - ye[k]);
        if (!(sw > 1e-280)) break;
        u[na] = 0.5 * (te[k] + te[k + 1]);
        la[na] = log(sw);
        na++;
    }
    if (na < 15) return false;
    /* steady spacing: each local period (two extrema) within 5% of the mean */
    double per = 2 * (te[ne - 1] - te[0]) / (ne - 1);
    for (int k = 2; k < ne; k++)
        if (fabs((te[k] - te[k - 2]) - per) > 0.05 * per) return false;
    int a0 = na / 3, m = (na - a0) / 2;
    if (m < 5) return false;
    double total = la[na - 1] - la[a0];
    if (!(fabs(total) > 1.0)) return false;                 /* no real damping or growth */
    double best = INFINITY;
    int kind = PD_OTHER;
    double rate = NAN;
    for (int md = 0; md < 3; md++) {
        double xa[NE];
        for (int i = 0; i < na; i++) xa[i] = md == 0 ? u[i] : md == 1 ? u[i] * u[i] : log(u[i]);
        double sA = pd_slope(xa + a0, la + a0, m), sB = pd_slope(xa + a0 + m, la + a0 + m, na - a0 - m);
        if (!isfinite(sA) || !isfinite(sB) || sB == 0) continue;
        double rel = fabs(sA - sB) / fabs(sB);
        if (rel <= 0.05 && rel < best) { best = rel; kind = md; rate = fabs(sB); }
    }
    d->kind = kind;
    d->rate = rate;
    d->growth = total > 0;
    d->period = per;
    d->envelope = NULL;
    d->center = kind == PD_GAUSSIAN ? 0.0 : NAN;
    return true;
}

void pr_damped(PrScope* s, const Expr* g, const PrFn* f, int side, PrDamped* out) {
    memset(out, 0, sizeof *out);
    out->rate = out->center = NAN;
    const Expr* us[PA_MAX_WAVES];
    int nw = 0;
    pa_collect_waves(g, s->vars[0], us, &nw);
    if (nw == 0) return;                                    /* nothing oscillates */
    /* a few 40-digit probes of its own: the envelope's far rungs (E^x at
     * -10^3) need them even when the estimate has spent its allowance */
    if (pr_hp_budget < 24) pr_hp_budget = 24;
    if (pd_symbolic(s, g, side, out) || pd_numeric(s, g, f, side, out)) out->found = true;
    if (pr_debug() && out->found)
        fprintf(stderr, "[damped] side %d: period %g, kind %s, rate %g, %s\n", side, out->period,
                pd_kind_name[out->kind], out->rate, out->growth ? "growth" : "decay");
}

static Expr* pd_expr(const PrDamped* d) {
    if (!d->found) return expr_new_symbol(SYM_None);
    Expr* rules[5];
    rules[0] = pa_rule("PseudoPeriod", expr_new_real(d->period));
    rules[1] = pa_rule("Envelope", d->envelope ? expr_copy(d->envelope) : pa_missing("Unknown"));
    rules[2] = pa_rule("Kind", expr_new_string(pd_kind_name[d->kind]));
    rules[3] = pa_rule("Rate", isfinite(d->rate) ? expr_new_real(d->rate) : pa_missing("NotApplicable"));
    rules[4] = pa_rule("Direction", expr_new_string(d->growth ? "Growth" : "Decay"));
    Expr* out = assoc_from_rules(rules, 5);
    for (int i = 0; i < 5; i++) expr_free(rules[i]);
    return out;
}

Expr* pr_damped_both(PrScope* s, const Expr* g) {
    PrFn f;
    prfn_init(&f, s, (Expr*)g);
    Expr* rules[2];
    for (int i = 0; i < 2; i++) {
        PrDamped d;
        pr_hp_budget = PR_HP_MAX_PROBES;
        pr_damped(s, g, &f, i == 0 ? -1 : 1, &d);
        rules[i] = pa_rule(i == 0 ? "-Infinity" : "Infinity", pd_expr(&d));
        pr_damped_free(&d);
    }
    prfn_free(&f);
    Expr* out = assoc_from_rules(rules, 2);
    expr_free(rules[0]);
    expr_free(rules[1]);
    return out;
}

/* The peak of an envelope that decays on both sides, on [lo, hi] (401
 * samples, then a golden-section refinement); NAN when not found inside. */
static double pd_peak(PrScope* s, const Expr* env, double lo, double hi) {
    enum { M = 401 };
    double best = -INFINITY, xb = NAN;
    for (int i = 0; i < M; i++) {
        double t = lo + (hi - lo) * i / (M - 1), l;
        if (pd_lnabs(s, env, t, &l) && l > best) { best = l; xb = t; }
    }
    if (!isfinite(xb)) return NAN;
    double a = xb - (hi - lo) / (M - 1), b = xb + (hi - lo) / (M - 1);
    for (int it = 0; it < 40; it++) {
        double c = b - 0.618 * (b - a), e = a + 0.618 * (b - a), lc, le;
        if (!pd_lnabs(s, env, c, &lc) || !pd_lnabs(s, env, e, &le)) break;
        if (lc > le) b = e; else a = c;
    }
    return 0.5 * (a + b);
}

bool pr_damped_window(PrScope* s, const Expr* g, const PrFn* f, double* lo, double* hi) {
    PrDamped d[2];
    bool any = false;
    /* its own small allowance past a spent budget (a family of 400 features
     * can use it up): the reading is a few probes and two tail scans */
    double saved = s->deadline;
    if (s->deadline < pr_now() + 0.2 * s->scale) s->deadline = pr_now() + 0.2 * s->scale;
    for (int i = 0; i < 2; i++) {
        pr_damped(s, g, f, i == 0 ? -1 : 1, &d[i]);
        if (d[i].found && (d[i].kind == PD_EXPONENTIAL || d[i].kind == PD_GAUSSIAN) && d[i].rate > 0) any = true;
        else { pr_damped_free(&d[i]); d[i].found = false; }
    }
    if (!any) { s->deadline = saved; return false; }
    /* the anchor: the origin, joined with the envelope's peak (a Gaussian's
     * centre, the corner of E^(-Abs[x])) when it decays on both sides */
    double a0 = 0, b0 = 0;
    if (d[0].found && d[1].found && !d[0].growth && !d[1].growth) {
        double c = NAN;
        if (d[1].kind == PD_GAUSSIAN && isfinite(d[1].center)) c = d[1].center;
        else if (d[1].envelope) c = pd_peak(s, d[1].envelope, *lo, *hi);
        if (isfinite(c) && fabs(c) < 1e6) {
            if (fabs(c) < 1e-9 * (*hi - *lo)) c = 0;
            a0 = fmin(a0, c);
            b0 = fmax(b0, c);
        }
    }
    double w[2] = { *lo, *hi };
    for (int i = 0; i < 2; i++) {
        if (!d[i].found) continue;
        int side = i == 0 ? -1 : 1;
        double P = d[i].period, r = d[i].rate, from = side > 0 ? b0 : a0, ext;
        if (d[i].kind == PD_GAUSSIAN) {
            double c = isfinite(d[i].center) ? d[i].center : 0;
            ext = fmax(sqrt(log(20.0) / r), 0.5 * P);
            from = c;
        } else if (!d[i].growth) {
            ext = fmax(log(20.0) / r, 0.5 * P);
        } else {
            ext = fmin(0.5 / r, 2 * P);
        }
        w[i] = from + side * ext;
        if (pr_debug()) fprintf(stderr, "[damped] window side %d: %g (from %g)\n", side, w[i], from);
    }
    for (int i = 0; i < 2; i++) pr_damped_free(&d[i]);
    double l2 = fmin(w[0], a0), h2 = fmax(w[1], b0);
    bool ok = l2 < h2 && pr_finalize_1d(s, f, &l2, &h2, false);
    s->deadline = saved;
    if (!ok) return false;
    *lo = l2;
    *hi = h2;
    return true;
}

/* ------------------------------------------------------------------ */
/* The window: an oblique asymptote shown until the curve is close      */
/* ------------------------------------------------------------------ */

/* The vertical extent of f over [lo, hi] as Plot shows it: the robust range
 * of 201 samples (a pole's spike clipped, as plot_robust_yrange does for the
 * plotter), joined with the line's value at the end being widened (its
 * value at the other end, where it is no asymptote, says nothing). */
static double pa_vertical_extent(PrScope* s, const PrFn* f, double lo, double hi, double a, double b,
                                 double end) {
    enum { M = 201 };
    double ys[M];
    size_t n = 0;
    for (int i = 0; i < M; i++) {
        double y;
        if (prfn_at(s, f, lo + (hi - lo) * i / (M - 1), &y)) ys[n++] = y;
    }
    if (n < 20) return NAN;
    double ylo, yhi;
    plot_robust_yrange(ys, n, &ylo, &yhi);
    ylo = fmin(ylo, a * end + b);
    yhi = fmax(yhi, a * end + b);
    return yhi - ylo;
}

/* Is f within `band` of the line a x + b at x and at the points beyond it
 * (x * 1.25, x * 1.6, x * 2: the approach is monotone out there)? */
static bool pa_close(PrScope* s, const PrFn* f, double x, double a, double b, double band) {
    static const double fac[4] = { 1.0, 1.25, 1.6, 2.0 };
    for (int i = 0; i < 4; i++) {
        double t = x * fac[i], y;
        if (!prfn_at(s, f, t, &y) || !(fabs(y - (a * t + b)) <= band)) return false;
    }
    return true;
}

/* Is the curve close to its asymptote from E outward, with the window's
 * other end at `other`?  -1: cannot tell (stop). */
typedef int (*PaCloseFn)(PrScope* s, const void* ctx, double E, double other);

/* The nearest end E beyond `end` (toward side, within `cap`) from which the
 * curve stays close: grown by 15% of the window until close, then bisected
 * (the closeness is judged against the window ending at E, so it is
 * re-measured at every step).  The end is unchanged when the curve is close
 * already or not within the cap. */
static void pa_extend(PrScope* s, PaCloseFn close, const void* ctx, int side, double cap, double* lo,
                      double* hi) {
    double end = side > 0 ? *hi : *lo, other = side > 0 ? *lo : *hi;
    if (side * end <= 0) return;           /* the window does not reach that side */
    int c = close(s, ctx, end, other);
    if (c != 0) return;
    double inner = end, E = end;
    bool found = false;
    for (int it = 0; it < 40 && !pr_expired(s); it++) {
        E = inner + side * 0.15 * fabs(inner - other);
        if (fabs(E - end) > cap) return;   /* not reached within the cap */
        c = close(s, ctx, E, other);
        if (c < 0) return;
        if (c > 0) { found = true; break; }
        inner = E;
    }
    if (!found) return;
    for (int it = 0; it < 24 && !pr_expired(s); it++) {
        double m = 0.5 * (inner + E);
        c = close(s, ctx, m, other);
        if (c < 0) break;
        if (c > 0) E = m; else inner = m;
    }
    if (side > 0) *hi = E; else *lo = E;
}

typedef struct { const PrFn* f; double a, b; int side; } PaLineCtx;

static int pa_line_close(PrScope* s, const void* ctx, double E, double other) {
    const PaLineCtx* c = ctx;
    double V = pa_vertical_extent(s, c->f, c->side > 0 ? other : E, c->side > 0 ? E : other, c->a, c->b, E);
    if (!isfinite(V) || !(V > 0)) return -1;
    return pa_close(s, c->f, E, c->a, c->b, 0.05 * V) ? 1 : 0;
}

void pr_extend_to_line(PrScope* s, const PrFn* f, int side, double a, double b, double cap,
                       double* lo, double* hi) {
    PaLineCtx c = { f, a, b, side };
    pa_extend(s, pa_line_close, &c, side, cap, lo, hi);
}

/* ------------------------------------------------------------------ */
/* A parametric curve's asymptote as t -> side Infinity                 */
/* ------------------------------------------------------------------ */

static bool pa_unbounded_kind(int k) {
    return k == PA_LINEAR || k == PA_POLYNOMIAL || k == PA_EXPONENTIAL || k == PA_LOGARITHMIC;
}

bool pr_curve_asymptote(PrScope* s, const Expr* xc, const Expr* yc, int side, double line[3]) {
    if (!mentions(xc, s->vars[0]) && !mentions(yc, s->vars[0])) return false;
    PrFn fx, fy;
    prfn_init(&fx, s, (Expr*)xc);
    prfn_init(&fy, s, (Expr*)yc);
    PrAsym ax, ay;
    pr_asymptotic(s, xc, &fx, side, &ax);
    pr_asymptotic(s, yc, &fy, side, &ay);
    bool ok = false;
    if (ax.kind == PA_CONSTANT && ax.has_line && pa_unbounded_kind(ay.kind)) {
        line[0] = 1; line[1] = 0; line[2] = ax.b;            /* x == c */
        ok = true;
    } else if (ay.kind == PA_CONSTANT && ay.has_line && pa_unbounded_kind(ax.kind)) {
        line[0] = 0; line[1] = 1; line[2] = ay.b;            /* y == c */
        ok = true;
    } else if (pa_unbounded_kind(ax.kind) && pa_unbounded_kind(ay.kind)
               && pr_solvable(xc) && pr_solvable(yc)
               && !pr_has_conditional_defs(xc, 0) && !pr_has_conditional_defs(yc, 0)) {
        /* both unbounded: the slope m = lim y/x and the offset lim y - m x */
        double m, c;
        Expr* rm = pa_limit(s, pa_div(expr_copy((Expr*)yc), expr_copy((Expr*)xc)), side);
        if (pa_read_limit(s, rm, &m) == PL_FINITE) {
            Expr* rc = pa_limit(s, mk2(SYM_Plus, expr_copy((Expr*)yc),
                                       mk2(SYM_Times, mk1(SYM_Minus, expr_copy(rm)), expr_copy((Expr*)xc))), side);
            if (pa_read_limit(s, rc, &c) == PL_FINITE) {
                double nrm = hypot(m, 1.0);
                line[0] = -m / nrm; line[1] = 1 / nrm; line[2] = c / nrm;   /* y - m x == c */
                ok = true;
            }
            expr_free(rc);
        }
        expr_free(rm);
    }
    pr_asym_free(&ax);
    pr_asym_free(&ay);
    prfn_free(&fx);
    prfn_free(&fy);
    return ok;
}

/* The extent of the curve over [lo, hi] along the line (direction
 * (-ny, nx)): the robust range of the projections of 201 points (a pole's
 * spike clipped, as the plotters do).  The branch runs along the line, so
 * its distance from it is read against how far the picture reaches that
 * way -- for x y == 1 in its square window the two agree. */
static double pa_curve_extent(PrScope* s, const PrFn* fx, const PrFn* fy, double lo, double hi,
                              const double line[3]) {
    enum { M = 201 };
    double ps[M];
    size_t n = 0;
    for (int i = 0; i < M; i++) {
        double t = lo + (hi - lo) * i / (M - 1), x, y;
        if (prfn_at(s, fx, t, &x) && prfn_at(s, fy, t, &y)) ps[n++] = -line[1] * x + line[0] * y;
    }
    if (n < 20) return NAN;
    double a, b;
    plot_robust_yrange(ps, n, &a, &b);
    return b - a;
}

typedef struct { const PrFn* fx, *fy; const double* line; int side; } PaCurveCtx;

static int pa_curve_close(PrScope* s, const void* ctx, double E, double other) {
    const PaCurveCtx* c = ctx;
    double W = pa_curve_extent(s, c->fx, c->fy, c->side > 0 ? other : E, c->side > 0 ? E : other, c->line);
    if (!isfinite(W) || !(W > 0)) return -1;
    static const double fac[4] = { 1.0, 1.25, 1.6, 2.0 };
    for (int i = 0; i < 4; i++) {
        double t = E * fac[i], x, y;
        if (!prfn_at(s, c->fx, t, &x) || !prfn_at(s, c->fy, t, &y)
            || !(fabs(c->line[0] * x + c->line[1] * y - c->line[2]) <= 0.05 * W))
            return 0;
    }
    return 1;
}

void pr_extend_curve_to_line(PrScope* s, const PrFn* fx, const PrFn* fy, int side, const double line[3],
                             double cap, double* lo, double* hi) {
    PaCurveCtx c = { fx, fy, line, side };
    pa_extend(s, pa_curve_close, &c, side, cap, lo, hi);
}

/* ------------------------------------------------------------------ */
/* Builtin                                                              */
/* ------------------------------------------------------------------ */

static Expr* pa_one(PrScope* s, Expr* g, void* data) {
    (void)data;
    return pr_asym_both(s, g);
}

Expr* builtin_pr_asymptotic_behavior(Expr* res) {
    return pr_each_call("Plot`EstimatePlotRange`AsymptoticBehavior", res, pa_one);
}

static Expr* pd_one(PrScope* s, Expr* g, void* data) {
    (void)data;
    return pr_damped_both(s, g);
}

Expr* builtin_pr_damped_oscillation(Expr* res) {
    return pr_each_call("Plot`EstimatePlotRange`DampedOscillation", res, pd_one);
}
