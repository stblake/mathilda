/*
 * nsolve_bnp.c -- real solutions of elementary-function systems by interval
 * branch-and-prune with the Krawczyk operator.  See nsolve_bnp.h.
 *
 * Layout
 *   1. machine intervals with outward rounding and log-magnitudes (Iv)
 *   2. the tape: compilation of residuals and constraints from Expr, interval
 *      evaluation with forward-mode interval AD, point evaluation with
 *      gradient, and the first-order roundoff bound of a point evaluation
 *   3. small dense linear algebra (inverse, Newton)
 *   4. the Krawczyk test
 *   5. the search: survey for unbounded oscillation, branch-and-prune,
 *      clusters
 *   6. the driver: negative-base branches, cluster certification by
 *      derivatives (one variable) or deflation (several), output
 *
 * Rounding.  Every operation is computed in round-to-nearest and its bounds
 * are moved outward by one ulp (two for libm transcendental functions, whose
 * error is below one ulp on every supported platform).  That is portable C99
 * (nextafter).
 *
 * Tolerances.  None is relative to |x| or absolute.  A value is "zero within
 * roundoff" when |f(x)| <= KAPPA * E(x), E the first-order bound on the
 * rounding error of the evaluation of f at x (tp_eval_err); boxes are minimal
 * at a few ulps of their own coordinates; two roots are the same root when one
 * lies in the other's certified (Krawczyk) box; an extra equation of an
 * over-determined system holds at a root when its enclosure over the certified
 * box contains 0.  The one size threshold, SMALL_T, is the box width in the
 * compact coordinate t = asinh(x) below which an undecided box is handed to
 * the singular-root machinery (inflation, clusters): sqrt(eps), the accuracy
 * floor of a double root at unit scale of that coordinate.
 */
#include "nsolve_bnp.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "core.h"        /* tc_deadline_passed, tc_note_deadline */
#include "eval.h"
#include "expr.h"
#include "funcprog.h"    /* abort_protect_push/pop */
#include "memacct.h"     /* MemoryConstrained charging and polling */
#include "sym_names.h"
#include "sf_machine.h"       /* sf_machine_productlog: the scalar ProductLog kernel */
#include "sf_machine_plog.h"  /* sf_machine_productlog_k */
#ifdef USE_MPFR
#include <mpfr.h>
#endif

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#ifndef M_LN2
#define M_LN2 0.69314718055994530942
#endif
#ifndef M_E
#define M_E 2.71828182845904523536
#endif

/* ------------------------------------------------------------------ */
/*  Constants (each derived from the double format, none a budget)    */
/* ------------------------------------------------------------------ */

#define KAPPA      4.0                     /* safety factor on the roundoff bound   */
#define SMALL_T    1.4901161193847656e-08  /* sqrt(DBL_EPSILON) = 2^-26             */
#define NEWTON_MAX (4 * DBL_MANT_DIG)      /* a Newton run stops on no progress first */
#define DERIV_MAX  DBL_MANT_DIG            /* multiplicity beyond the mantissa: noise */
#define DEPTH_MAX  DBL_MANT_DIG            /* nested deflations, likewise           */
#define MIN_ULPS   4.0                     /* minimal box side, in ulps             */
#define INV_E      0.36787944117144233     /* 1/e, rounded to nearest               */
/* A circular function of an argument this large (2^54: its ulp is 4 > Pi)
 * aliases: consecutive doubles skip whole half-periods, so its roots cannot be
 * isolated in doubles however finite their number -- the oscillation is read
 * as unbounded (issue #318: E^x Sin[y] == 0 && x == y^2 has a root at every
 * y = k Pi up to |y| = Sqrt[DBL_MAX], 10^154 of them, which the search
 * enumerated one by one). */
#define OSC_ALIAS  18014398509481984.0     /* 2^(DBL_MANT_DIG + 1)                  */

/* ------------------------------------------------------------------ */
/*  1. Machine intervals                                              */
/* ------------------------------------------------------------------ */

/* An interval [lo, hi] with two sign certificates and a log-magnitude.
 *
 * `pos` says every value is > 0 and `neg` every value < 0, even when the bound
 * itself is 0: E^x on x <= -746 is [0, 0] in doubles but strictly positive, and
 * E^x + E^y there is no zero.  The certificates are set only by functions of
 * known sign and propagated by the sign rules of + - * /; any other operation
 * clears them (always sound).
 *
 * `lg` says [l0, l1] encloses log|v| (only with a sign certificate).  It is
 * computed when a value leaves the double range -- a bound overflows to
 * DBL_MAX / Inf, or underflows to a certified 0 -- and carries the information
 * the bounds lost: E^x on [1e3, 1e200] is [DBL_MAX, Inf] with log-magnitude
 * [1e3, 1e200], x^3 there has log-magnitude [20.7, 1381.6], so E^x - x^3 is
 * certified positive although both bounds are Inf. */
typedef struct { double lo, hi, l0, l1; bool pos, neg, lg; } Iv;

static const Iv IV_EMPTY = { INFINITY, -INFINITY, 0.0, 0.0, false, false, false };
static const Iv IV_ALL   = { -INFINITY, INFINITY, 0.0, 0.0, false, false, false };

static Iv ivx(double lo, double hi) { Iv r = IV_ALL; r.lo = lo; r.hi = hi; return r; }

static double dn(double x) { return nextafter(x, -INFINITY); }
static double up(double x) { return nextafter(x, INFINITY); }
static double dn2(double x) { return dn(dn(x)); }
static double up2(double x) { return up(up(x)); }

/* the gap from |x| to the next double away from 0 */
static double ulp_of(double x) {
    double a = fabs(x);
    if (a >= DBL_MAX) return a - nextafter(a, 0.0);
    return nextafter(a, INFINITY) - a;
}

static bool iv_is_empty(Iv a) { return a.lo > a.hi; }
/* strictly positive / negative, non-negative / non-positive */
static bool sp(Iv a) { return a.pos || a.lo > 0.0; }
static bool sn(Iv a) { return a.neg || a.hi < 0.0; }
static bool nn(Iv a) { return sp(a) || a.lo >= 0.0; }
static bool np(Iv a) { return sn(a) || a.hi <= 0.0; }
static bool iv_has0(Iv a) { return a.lo <= 0.0 && 0.0 <= a.hi && !a.pos && !a.neg; }
static bool iv_finite(Iv a) { return !iv_is_empty(a) && isfinite(a.lo) && isfinite(a.hi); }
static Iv with_sign(Iv r, bool pos, bool neg) {
    r.pos = pos; r.neg = neg;
    if (!pos && !neg) r.lg = false;
    if (pos && r.lo < 0.0) r.lo = 0.0;
    if (neg && r.hi > 0.0) r.hi = 0.0;
    return r;
}
static double iv_mid(Iv a) {
    if (a.lo == -INFINITY || a.hi == INFINITY) return 0.0;
    return 0.5 * a.lo + 0.5 * a.hi;
}
static double iv_wid(Iv a) { return a.hi - a.lo; }

/* Clamp overflowed bounds, widen NaN. */
static Iv iv_norm(double lo, double hi) {
    if (isnan(lo) || isnan(hi)) return IV_ALL;
    return ivx(lo == INFINITY ? DBL_MAX : lo, hi == -INFINITY ? -DBL_MAX : hi);
}

static Iv iv_pt(double x) { return ivx(x, x); }
static Iv iv_const(double x) {
    Iv r = iv_norm(dn2(x), up2(x));
    if (x > 0.0) { r.pos = true; if (r.lo < 0.0) r.lo = 0.0; }
    if (x < 0.0) { r.neg = true; if (r.hi > 0.0) r.hi = 0.0; }
    return r;
}

/* ---- log-magnitudes ---- */

/* A sign-definite value whose bounds left the double range. */
static bool extreme(Iv a) {
    if (!(sp(a) || sn(a))) return false;
    if (a.lg) return true;
    double big = fmax(fabs(a.lo), fabs(a.hi)), small = fmin(fabs(a.lo), fabs(a.hi));
    return big >= DBL_MAX || small == 0.0;
}

/* An enclosure of log|a|; false without a sign certificate. */
static bool logmag(Iv a, double* l0, double* l1) {
    if (a.lg) { *l0 = a.l0; *l1 = a.l1; return true; }
    double lo, hi;
    if (sp(a)) { lo = a.lo < 0.0 ? 0.0 : a.lo; hi = a.hi; }
    else if (sn(a)) { lo = a.hi > 0.0 ? 0.0 : -a.hi; hi = -a.lo; }
    else return false;
    /* an upper bound that overflowed is Inf (iv_norm clamps only the lower
     * one); DBL_MAX itself is an exact bound (the compactification's edge) */
    *l0 = lo <= 0.0 ? -INFINITY : dn2(log(lo));
    *l1 = hi == INFINITY ? INFINITY : up2(log(hi));
    return true;
}

/* r with the sign `pos` (else negative) and log-magnitude [l0, l1]; the
 * bounds are tightened by exp(l0), exp(l1) where those are finite. */
static Iv set_lg(Iv r, bool pos, double l0, double l1) {
    if (isnan(l0) || isnan(l1) || l0 > l1) return r;
    Iv s = r;
    s.lg = true; s.l0 = l0; s.l1 = l1;
    s.pos = pos; s.neg = !pos;
    double m0 = l0 == -INFINITY ? 0.0 : dn2(exp(l0));
    double m1 = l1 == INFINITY ? INFINITY : up2(exp(l1));
    if (m0 < 0.0) m0 = 0.0;
    if (pos) { s.lo = fmax(s.lo, m0); s.hi = fmin(s.hi, m1); if (s.lo < 0.0) s.lo = 0.0; }
    else     { s.hi = fmin(s.hi, -m0); s.lo = fmax(s.lo, -m1); if (s.hi > 0.0) s.hi = 0.0; }
    if (s.lo > s.hi) { s.lo = r.lo; s.hi = r.hi; }   /* rounding clash: keep the bounds */
    return s;
}

/* a lower bound of log(e^u - e^v), u > v */
static double logdiff_lower(double u, double v) {
    if (v == -INFINITY) return u;
    double e = up2(exp(up(v - u)));
    if (!(e < 1.0)) return -INFINITY;
    return dn(u + dn2(log1p(-e)));
}

static Iv add_lg(Iv r, Iv a, Iv b) {
    double a0, a1, b0, b1;
    bool ha = logmag(a, &a0, &a1), hb = logmag(b, &b0, &b1);
    if (ha != hb) {
        /* a signed value plus a bounded one of no sign (|u| <= M): the sign
         * and magnitude of the first survive while it outweighs M */
        Iv u = ha ? b : a, w = ha ? a : b;
        double w0 = ha ? a0 : b0, w1 = ha ? a1 : b1;
        if (!iv_finite(u)) return r;
        double M = fmax(fabs(u.lo), fabs(u.hi));
        double lm = M == 0.0 ? -INFINITY : up2(log(M));
        if (!(w0 > lm)) return r;
        double l1 = w1 == INFINITY ? INFINITY : up2(w1 + log1p(exp(up(lm - w1))));
        return set_lg(r, sp(w), logdiff_lower(w0, lm), l1);
    }
    if (!ha) return r;
    bool ap = sp(a), bp = sp(b);
    if (ap == bp) {
        double l1 = fmax(a1, b1);
        return set_lg(r, ap, fmax(a0, b0), l1 == INFINITY ? l1 : up2(l1 + M_LN2));
    }
    double p0 = ap ? a0 : b0, p1 = ap ? a1 : b1, q0 = ap ? b0 : a0, q1 = ap ? b1 : a1;
    if (p0 > q1) return set_lg(r, true, logdiff_lower(p0, q1), p1);
    if (q0 > p1) return set_lg(r, false, logdiff_lower(q0, p1), q1);
    return r;
}

/* ---- arithmetic ---- */

static Iv iv_add(Iv a, Iv b) {
    if (iv_is_empty(a) || iv_is_empty(b)) return IV_EMPTY;
    Iv r = iv_norm(dn(a.lo + b.lo), up(a.hi + b.hi));
    r = with_sign(r, (sp(a) && nn(b)) || (nn(a) && sp(b)), (sn(a) && np(b)) || (np(a) && sn(b)));
    if (extreme(a) || extreme(b) || extreme(r)) r = add_lg(r, a, b);
    return r;
}
static Iv iv_neg(Iv a) {
    if (iv_is_empty(a)) return IV_EMPTY;
    Iv r = a;
    r.lo = -a.hi; r.hi = -a.lo; r.pos = a.neg; r.neg = a.pos;
    return r;
}
static Iv iv_sub(Iv a, Iv b) { return iv_add(a, iv_neg(b)); }

/* a * b with 0 * Inf = 0 (the endpoint products of interval multiplication) */
static double mulx(double a, double b) { return (a == 0.0 || b == 0.0) ? 0.0 : a * b; }

static Iv iv_mul(Iv a, Iv b) {
    if (iv_is_empty(a) || iv_is_empty(b)) return IV_EMPTY;
    double p1 = mulx(a.lo, b.lo), p2 = mulx(a.lo, b.hi), p3 = mulx(a.hi, b.lo), p4 = mulx(a.hi, b.hi);
    double lo = fmin(fmin(p1, p2), fmin(p3, p4));
    double hi = fmax(fmax(p1, p2), fmax(p3, p4));
    Iv r = iv_norm(lo == 0.0 ? 0.0 : dn(lo), hi == 0.0 ? 0.0 : up(hi));
    bool pos = (sp(a) && sp(b)) || (sn(a) && sn(b)), neg = (sp(a) && sn(b)) || (sn(a) && sp(b));
    r = with_sign(r, pos, neg);
    if ((pos || neg) && (extreme(a) || extreme(b) || extreme(r))) {
        double a0, a1, b0, b1;
        if (logmag(a, &a0, &a1) && logmag(b, &b0, &b1))
            r = set_lg(r, pos, dn(a0 + b0), up(a1 + b1));
    }
    return r;
}

static Iv iv_recip(Iv b) {
    if (iv_is_empty(b)) return IV_EMPTY;
    Iv r;
    if (sp(b)) r = with_sign(iv_norm(b.hi >= DBL_MAX ? 0.0 : dn(1.0 / b.hi), b.lo <= 0.0 ? INFINITY : up(1.0 / b.lo)), true, false);
    else if (sn(b)) r = with_sign(iv_norm(b.hi >= 0.0 ? -INFINITY : dn(1.0 / b.hi), b.lo <= -DBL_MAX ? 0.0 : up(1.0 / b.lo)), false, true);
    else if (iv_has0(b)) {
        if (b.lo == 0.0 && b.hi > 0.0) return iv_norm(dn(1.0 / b.hi), INFINITY);
        if (b.hi == 0.0 && b.lo < 0.0) return iv_norm(-INFINITY, up(1.0 / b.lo));
        return IV_ALL;
    } else r = iv_norm(dn(1.0 / b.hi), up(1.0 / b.lo));
    if (extreme(b) || extreme(r)) {
        double b0, b1;
        if (logmag(b, &b0, &b1)) r = set_lg(r, sp(b), -b1, -b0);
    }
    return r;
}
static Iv iv_div(Iv a, Iv b) { return iv_mul(a, iv_recip(b)); }

static Iv iv_hull(Iv a, Iv b) {
    if (iv_is_empty(a)) return b;
    if (iv_is_empty(b)) return a;
    Iv r = ivx(fmin(a.lo, b.lo), fmax(a.hi, b.hi));
    r.pos = sp(a) && sp(b); r.neg = sn(a) && sn(b);
    if ((r.pos || r.neg) && a.lg && b.lg) { r.lg = true; r.l0 = fmin(a.l0, b.l0); r.l1 = fmax(a.l1, b.l1); }
    return r;
}
static Iv iv_meet(Iv a, Iv b) {
    Iv r = ivx(fmax(a.lo, b.lo), fmin(a.hi, b.hi));
    if (r.lo > r.hi) return IV_EMPTY;
    r.pos = a.pos || b.pos; r.neg = a.neg || b.neg;
    if (a.lg && b.lg) { r.lg = true; r.l0 = fmax(a.l0, b.l0); r.l1 = fmin(a.l1, b.l1); }
    else if (a.lg) { r.lg = true; r.l0 = a.l0; r.l1 = a.l1; }
    else if (b.lg) { r.lg = true; r.l0 = b.l0; r.l1 = b.l1; }
    if (r.lg && !(r.pos || r.neg)) r.lg = false;
    return r;
}

/* x^k, k a non-negative integer */
static double powk(double x, int k) { return k == 0 ? 1.0 : pow(x, (double)k); }

static Iv iv_powi(Iv a, int k) {
    if (iv_is_empty(a)) return IV_EMPTY;
    if (k == 0) return iv_const(1.0);
    if (k < 0) return iv_recip(iv_powi(a, -k));
    if (k == 1) return a;
    double pl = powk(a.lo, k), ph = powk(a.hi, k);
    Iv r;
    bool pos, neg;
    if (k % 2 == 1) { r = iv_norm(dn2(pl), up2(ph)); pos = sp(a); neg = sn(a); }
    else {
        pos = sp(a) || sn(a); neg = false;        /* an even power of a nonzero value */
        if (a.lo >= 0.0) r = iv_norm(dn2(pl), up2(ph));
        else if (a.hi <= 0.0) r = iv_norm(dn2(ph), up2(pl));
        else r = iv_norm(0.0, up2(fmax(pl, ph)));
    }
    r = with_sign(r, pos, neg);
    if ((pos || neg) && (extreme(a) || extreme(r))) {
        double a0, a1;
        if (logmag(a, &a0, &a1)) r = set_lg(r, pos, dn(k * a0), up(k * a1));
    }
    return r;
}

/* x^c for a real non-integer c: x >= 0 (the caller notes the clipping) */
static Iv iv_powr(Iv a, double c) {
    if (iv_is_empty(a) || a.hi < 0.0) return IV_EMPTY;
    double lo = a.lo < 0.0 ? 0.0 : a.lo;
    Iv r;
    if (c > 0.0) r = with_sign(iv_norm(lo == 0.0 ? 0.0 : dn2(pow(lo, c)), up2(pow(a.hi, c))), sp(a), false);
    else {
        if (a.hi == 0.0) return IV_EMPTY;
        r = with_sign(iv_norm(dn2(pow(a.hi, c)), lo == 0.0 ? INFINITY : up2(pow(lo, c))), true, false);
    }
    if (sp(a) && (extreme(a) || extreme(r))) {
        double a0, a1;
        if (logmag(a, &a0, &a1)) r = set_lg(r, true, c > 0 ? dn(c * a0) : dn(c * a1), c > 0 ? up(c * a1) : up(c * a0));
    }
    return r;
}

/* b^x for a constant b > 0 */
static Iv iv_powb(Iv a, double b) {
    if (iv_is_empty(a)) return IV_EMPTY;
    if (b == 1.0) return iv_const(1.0);
    double p1 = pow(b, a.lo), p2 = pow(b, a.hi);
    double lo = dn2(fmin(p1, p2)), hi = up2(fmax(p1, p2));
    Iv r = with_sign(iv_norm(lo < 0.0 ? 0.0 : lo, hi), true, false);
    double lb = log(b);
    double t1 = a.lo * lb, t2 = a.hi * lb;
    if (fmax(fabs(t1), fabs(t2)) > 700.0) {
        double l0 = fmin(t1, t2), l1 = fmax(t1, t2);
        double w = 4.0 * DBL_EPSILON * fmax(fabs(l0), fabs(l1));   /* rounding of x log b */
        r = set_lg(r, true, l0 - w, l1 + w);
    }
    return r;
}

static Iv iv_exp(Iv a) {
    if (iv_is_empty(a)) return IV_EMPTY;
    double lo = dn2(exp(a.lo));
    Iv r = with_sign(iv_norm(lo < 0.0 ? 0.0 : lo, up2(exp(a.hi))), true, false);
    /* outside [-700, 700] the bounds lose what the argument still knows */
    if (a.hi > 700.0 || a.lo < -700.0) r = set_lg(r, true, a.lo, a.hi);
    return r;
}
static Iv iv_log(Iv a) {
    if (iv_is_empty(a) || a.hi <= 0.0) return IV_EMPTY;
    Iv r = iv_norm(a.lo <= 0.0 ? -INFINITY : dn2(log(a.lo)), up2(log(a.hi)));
    if (sp(a) && extreme(a)) {
        double a0, a1;
        if (logmag(a, &a0, &a1)) r = iv_meet(r, ivx(a0, a1));
    }
    return r;
}
static Iv iv_sqrt(Iv a) {
    if (iv_is_empty(a) || a.hi < 0.0) return IV_EMPTY;
    double lo = a.lo <= 0.0 ? 0.0 : dn(sqrt(a.lo));
    Iv r = with_sign(iv_norm(lo < 0.0 ? 0.0 : lo, up(sqrt(a.hi))), sp(a), false);
    if (sp(a) && extreme(a)) {
        double a0, a1;
        if (logmag(a, &a0, &a1)) r = set_lg(r, true, dn(0.5 * a0), up(0.5 * a1));
    }
    return r;
}

/* ---- circular functions, sharp at every scale ----
 *
 * On a piece narrower than Pi the derivative cos has at most one zero, so an
 * interior extremum of sin exists exactly when cos changes sign between the
 * endpoints.  libm sin and cos are faithful for every double argument and no
 * double is a zero of either, so the computed signs are the true ones: the
 * enclosure is sharp to the rounding of the endpoint values however large
 * the argument (no argument-reduction threshold). */
static Iv sin_piece(double lo, double hi) {
    double s1 = sin(lo), s2 = sin(hi), c1 = cos(lo), c2 = cos(hi);
    double l = dn2(fmin(s1, s2)), h = up2(fmax(s1, s2));
    /* strict: an extremum AT an end is already its end value (sin 0 = 0
     * exactly would otherwise give cos [0, 0] = [-1, 1]) */
    if (c1 > 0.0 && c2 < 0.0) h = 1.0;
    if (c1 < 0.0 && c2 > 0.0) l = -1.0;
    return ivx(fmax(l, -1.0), fmin(h, 1.0));
}
static Iv cos_piece(double lo, double hi) {
    double c1 = cos(lo), c2 = cos(hi), s1 = sin(lo), s2 = sin(hi);
    double l = dn2(fmin(c1, c2)), h = up2(fmax(c1, c2));
    if (s1 < 0.0 && s2 > 0.0) h = 1.0;        /* -sin goes from + to -: a maximum */
    if (s1 > 0.0 && s2 < 0.0) l = -1.0;
    return ivx(fmax(l, -1.0), fmin(h, 1.0));
}
static Iv iv_trig(Iv a, bool is_sin) {
    if (iv_is_empty(a)) return IV_EMPTY;
    if (!iv_finite(a) || !(iv_wid(a) < 2.0 * M_PI)) return ivx(-1.0, 1.0);
    if (iv_wid(a) < M_PI) return is_sin ? sin_piece(a.lo, a.hi) : cos_piece(a.lo, a.hi);
    double m = iv_mid(a);
    return is_sin ? iv_hull(sin_piece(a.lo, m), sin_piece(m, a.hi))
                  : iv_hull(cos_piece(a.lo, m), cos_piece(m, a.hi));
}
static Iv iv_sin(Iv a) { return iv_trig(a, true); }
static Iv iv_cos(Iv a) { return iv_trig(a, false); }
static Iv iv_tan(Iv a) {
    if (iv_is_empty(a)) return IV_EMPTY;
    if (!iv_finite(a) || !(iv_wid(a) < M_PI)) return IV_ALL;
    double c1 = cos(a.lo), c2 = cos(a.hi);
    if (!(c1 * c2 > 0.0)) return IV_ALL;              /* a pole inside */
    return iv_norm(dn2(tan(a.lo)), up2(tan(a.hi)));
}
static Iv iv_atan(Iv a) {
    if (iv_is_empty(a)) return IV_EMPTY;
    return with_sign(iv_norm(dn2(atan(a.lo)), up2(atan(a.hi))), sp(a), sn(a));
}
static Iv iv_asin(Iv a) {
    if (iv_is_empty(a) || a.hi < -1.0 || a.lo > 1.0) return IV_EMPTY;
    return iv_norm(dn2(asin(fmax(a.lo, -1.0))), up2(asin(fmin(a.hi, 1.0))));
}
static Iv iv_acos(Iv a) {
    if (iv_is_empty(a) || a.hi < -1.0 || a.lo > 1.0) return IV_EMPTY;
    return iv_norm(dn2(acos(fmin(a.hi, 1.0))), up2(acos(fmax(a.lo, -1.0))));
}

/* ---- hyperbolic and inverse hyperbolic functions ---- */

static Iv iv_sinh(Iv a) {
    if (iv_is_empty(a)) return IV_EMPTY;
    Iv r = with_sign(iv_norm(dn2(sinh(a.lo)), up2(sinh(a.hi))), sp(a), sn(a));
    if (r.hi >= DBL_MAX && sp(a)) {           /* sinh x = e^x (1 - e^-2x) / 2 */
        double l0 = a.lo - M_LN2 + log1p(-exp(-2.0 * a.lo));
        r = set_lg(r, true, dn2(l0), up(a.hi - M_LN2) );
    } else if (r.lo <= -DBL_MAX && sn(a)) {
        double l0 = -a.hi - M_LN2 + log1p(-exp(2.0 * a.hi));
        r = set_lg(r, false, dn2(l0), up(-a.lo - M_LN2));
    }
    return r;
}
static Iv iv_cosh(Iv a) {
    if (iv_is_empty(a)) return IV_EMPTY;
    double c1 = cosh(a.lo), c2 = cosh(a.hi);
    double hi = up2(fmax(c1, c2));
    double lo = (a.lo <= 0.0 && a.hi >= 0.0) ? 1.0 : dn2(fmin(c1, c2));
    Iv r = with_sign(iv_norm(lo < 1.0 ? 1.0 : lo, hi), true, false);
    if (r.hi >= DBL_MAX) {                   /* e^|x| / 2 <= cosh x <= e^|x| */
        double m = (a.lo <= 0.0 && a.hi >= 0.0) ? 0.0 : fmin(fabs(a.lo), fabs(a.hi));
        double M = fmax(fabs(a.lo), fabs(a.hi));
        r = set_lg(r, true, fmax(0.0, dn(m - M_LN2)), M);
    }
    return r;
}
static Iv iv_tanh(Iv a) {
    if (iv_is_empty(a)) return IV_EMPTY;
    Iv r = iv_norm(dn2(tanh(a.lo)), up2(tanh(a.hi)));
    r.lo = fmax(r.lo, -1.0); r.hi = fmin(r.hi, 1.0);
    return with_sign(r, sp(a), sn(a));
}
static Iv iv_asinh(Iv a) {
    if (iv_is_empty(a)) return IV_EMPTY;
    return with_sign(iv_norm(dn2(asinh(a.lo)), up2(asinh(a.hi))), sp(a), sn(a));
}
static Iv iv_acosh(Iv a) {                    /* domain [1, Inf) */
    if (iv_is_empty(a) || a.hi < 1.0) return IV_EMPTY;
    double lo = a.lo <= 1.0 ? 0.0 : dn2(acosh(a.lo));
    return iv_norm(lo < 0.0 ? 0.0 : lo, up2(acosh(a.hi)));
}
static Iv iv_atanh(Iv a) {                    /* domain (-1, 1) */
    if (iv_is_empty(a) || a.hi <= -1.0 || a.lo >= 1.0) return IV_EMPTY;
    double lo = a.lo <= -1.0 ? -INFINITY : dn2(atanh(a.lo));
    double hi = a.hi >= 1.0 ? INFINITY : up2(atanh(a.hi));
    return with_sign(iv_norm(lo, hi), sp(a), sn(a));
}
static Iv iv_abs(Iv a) {
    if (iv_is_empty(a)) return IV_EMPTY;
    if (a.lo >= 0.0) return a;
    if (a.hi <= 0.0) return iv_neg(a);
    Iv r = ivx(0.0, fmax(-a.lo, a.hi));
    r.pos = sp(a) || sn(a);
    return r;
}
/* sign(x) as the derivative of Abs */
static Iv iv_sign(Iv a) {
    if (a.lo > 0.0) return iv_pt(1.0);
    if (a.hi < 0.0) return iv_pt(-1.0);
    return ivx(-1.0, 1.0);
}

/* ---- odd real roots: sign(x) |x|^c, c = 1/n with n odd (CubeRoot, Surd) ---- */
static double rtodd(double x, double c) {
    if (c == 1.0 / 3.0) return cbrt(x);
    return x < 0.0 ? -pow(-x, c) : pow(x, c);
}
static Iv iv_rtodd(Iv a, double c) {
    if (iv_is_empty(a)) return IV_EMPTY;
    double lo = a.lo == -INFINITY ? -INFINITY : rtodd(a.lo, c);
    double hi = a.hi == INFINITY ? INFINITY : rtodd(a.hi, c);
    return with_sign(iv_norm(dn2(lo), up2(hi)), sp(a), sn(a));
}

/* ---- ProductLog (Lambert W), branches 0 and -1 ----
 *
 * W0 increases from -1 on [-1/e, Inf), W-1 decreases from -1 on [-1/e, 0).
 * The point value is found by Halley's method (W e^W = x) near the branch
 * point and Newton on W + log|W| = log|x| away from it (no overflow at any
 * x); its error, a few ulps away from the branch point and sqrt-amplified
 * near it (W' is infinite there), is covered by the widening in iv_w. */
static double lambert_w(double x, int branch) {
    if (isnan(x)) return NAN;
    if (x == 0.0 && branch == 0) return 0.0;
    {
        /* the machine kernel of ProductLog itself, so the search agrees with
         * the scalar evaluation; the iteration below is its fallback */
        double w, wi = 0.0;
        if (branch == 0 && sf_machine_productlog(x, &w) && isfinite(w)) return w;
        if (branch == -1 && sf_machine_productlog_k(-1.0, x, 0.0, &w, &wi) && wi == 0.0 && isfinite(w)) return w;
    }
    double p2 = 2.0 * (M_E * x + 1.0);           /* (W + 1)^2 ~ p2 near -1/e */
    if (p2 <= 0.0) return -1.0;
    double w;
    double p = sqrt(p2);
    bool far;
    if (branch == 0) {
        far = x > M_E;
        if (p < 0.5) w = -1.0 + p - p2 / 3.0 + 11.0 / 72.0 * p2 * p;
        else if (!far) w = log1p(x) * (1.0 - log1p(log1p(x)) / (2.0 + log1p(x)));
        else { double l1 = log(x), l2 = log(l1); w = l1 - l2 + l2 / l1; }
    } else {
        if (!(x < 0.0)) return NAN;
        far = x > -0.25 * INV_E;
        if (!far) w = -1.0 - p - p2 / 3.0 - 11.0 / 72.0 * p2 * p;
        else { double l1 = log(-x), l2 = log(-l1); w = l1 - l2 + l2 / l1; }
    }
    for (int it = 0; it < NEWTON_MAX; it++) {
        double wn;
        if (far) {                                /* g(w) = w + log|w| - log|x| */
            double g = w + log(fabs(w)) - log(fabs(x));
            wn = w - g / (1.0 + 1.0 / w);
        } else {
            double e = exp(w), f = w * e - x;
            double d = e * (w + 1.0);
            if (d == 0.0) break;
            wn = w - f / (d - (w + 2.0) * f / (2.0 * w + 2.0));
        }
        if (!isfinite(wn)) break;
        if (fabs(wn - w) <= 2.0 * ulp_of(w)) { w = wn; break; }
        w = wn;
    }
    return w;
}
static double w_err(double x, double w) {
    /* a few ulps, plus the branch-point amplification sqrt(dx) of a rounding
     * dx of e x + 1 */
    double d = 16.0 * ulp_of(w) + 16.0 * DBL_EPSILON;
    if (1.0 + w < 0.0625 && 1.0 + w > -0.0625)
        d += 4.0 * sqrt(8.0 * DBL_EPSILON * (fabs(M_E * x) + 1.0));
    return d;
}
static Iv iv_w(Iv a, int branch) {
    if (iv_is_empty(a)) return IV_EMPTY;
    double lo = fmax(a.lo, -INV_E), hi = a.hi;
    if (branch == 0) {
        if (hi < -INV_E) return IV_EMPTY;
        double wl = lambert_w(lo, 0), wh = hi >= DBL_MAX ? INFINITY : lambert_w(hi, 0);
        double rl = fmax(-1.0, wl - w_err(lo, wl)), rh = wh == INFINITY ? INFINITY : wh + w_err(hi, wh);
        return with_sign(iv_norm(rl, rh), lo > 0.0, hi < 0.0);
    }
    if (hi < -INV_E || lo >= 0.0) return IV_EMPTY;
    hi = fmin(hi, -DBL_MIN);
    double wl = lambert_w(lo, -1), wh = lambert_w(hi, -1);     /* wl >= wh */
    double rh = fmin(-1.0, wl + w_err(lo, wl)), rl = wh - w_err(hi, wh);
    return with_sign(iv_norm(rl, rh), false, true);
}

/* ------------------------------------------------------------------ */
/*  2. The tape                                                       */
/* ------------------------------------------------------------------ */

typedef enum {
    OP_CONST, OP_VAR, OP_ADD, OP_SUB, OP_MUL, OP_DIV, OP_NEG,
    OP_POWI, OP_POWR, OP_RTODD, OP_POWB, OP_EXP, OP_LOG, OP_SQRT,
    OP_SIN, OP_COS, OP_TAN, OP_ATAN, OP_ASIN, OP_ACOS,
    OP_SINH, OP_COSH, OP_TANH, OP_ASINH, OP_ACOSH, OP_ATANH,
    OP_ABS, OP_W0, OP_WM1
} Op;

typedef struct {
    Op     op;
    int    a, b;        /* operand nodes */
    int    k;           /* OP_VAR: variable; OP_POWI: exponent */
    double c;           /* OP_CONST: value; OP_POWR / OP_RTODD: exponent; OP_POWB: base */
    Iv     cv;          /* OP_CONST: enclosure */
} Node;

typedef struct {
    Node*  nd;
    int    nn, cap;
    int*   out;         /* output node per residual (m) */
    int*   cout;        /* output node per constraint (nq) */
    bool*  cstrict;     /* constraint is g > 0 (else g >= 0) */
    int    m, n, nq;
    /* compilation */
    Expr* const* vars;
    const Expr** key;   /* CSE: compiled subexpression (borrowed) */
    uint64_t* kh;
    int*   knode;
    int    nk, kcap;
    bool   fail;
} Tape;

static int tp_push(Tape* T, Op op, int a, int b, int k, double c) {
    if (T->fail) return 0;
    if (T->nn == T->cap) {
        T->cap = T->cap ? 2 * T->cap : 64;
        T->nd = realloc(T->nd, (size_t)T->cap * sizeof(Node));
    }
    Node* x = &T->nd[T->nn];
    x->op = op; x->a = a; x->b = b; x->k = k; x->c = c;
    x->cv = op == OP_CONST ? iv_const(c) : IV_ALL;
    return T->nn++;
}

/* A constant: exact (a point) when the double is its value -- an integer up
 * to 2^53, a machine real, 1 -- and otherwise (a rational, Pi) widened by the
 * rounding of N[]: x - 10^9 must vanish at x = 10^9 exactly. */
static int tp_const_x(Tape* T, double c, bool exact) {
    if (!isfinite(c)) { T->fail = true; return 0; }
    int k = tp_push(T, OP_CONST, -1, -1, 0, c);
    if (!T->fail && exact) {
        Iv p = iv_pt(c);
        if (c > 0.0) p.pos = true;
        if (c < 0.0) p.neg = true;
        T->nd[k].cv = p;
    }
    return k;
}
static int tp_const(Tape* T, double c) { return tp_const_x(T, c, true); }

static int tp_var_index(const Tape* T, const Expr* e) {
    if (e->type == EXPR_FUNCTION) return -1;
    for (int i = 0; i < T->n; i++) if (expr_eq(T->vars[i], (Expr*)e)) return i;
    return -1;
}

static bool free_of_vars(Expr* const* vars, int n, const Expr* e) {
    for (int i = 0; i < n; i++) if (expr_eq(vars[i], (Expr*)e)) return false;
    if (e->type != EXPR_FUNCTION) return true;
    if (!free_of_vars(vars, n, e->data.function.head)) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!free_of_vars(vars, n, e->data.function.args[i])) return false;
    return true;
}
static bool tp_free_of_vars(const Tape* T, const Expr* e) { return free_of_vars(T->vars, T->n, e); }

/* The machine value of a variable-free real expression; false otherwise. */
static bool numeric_value(const Expr* e, double* v) {
    if (e->type == EXPR_INTEGER) { *v = (double)e->data.integer; return true; }
    if (e->type == EXPR_REAL) { *v = e->data.real; return isfinite(*v); }
    Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_N), (Expr*[]){ expr_copy((Expr*)e) }, 1));
    bool ok = false;
    if (r) {
        if (r->type == EXPR_REAL) { *v = r->data.real; ok = true; }
        else if (r->type == EXPR_INTEGER) { *v = (double)r->data.integer; ok = true; }
#ifdef USE_MPFR
        else if (r->type == EXPR_MPFR) { *v = mpfr_get_d(r->data.mpfr, MPFR_RNDN); ok = true; }
#endif
        expr_free(r);
    }
    return ok && isfinite(*v);
}

static int tp_compile(Tape* T, const Expr* e);

static int tp_unary(Tape* T, Op op, const Expr* a) {
    int x = tp_compile(T, a);
    return tp_push(T, op, x, -1, 0, 0.0);
}
static int tp_unary_c(Tape* T, Op op, const Expr* a, double c) {
    int x = tp_compile(T, a);
    return tp_push(T, op, x, -1, 0, c);
}
static int tp_recip_of(Tape* T, Op op, const Expr* a) {   /* 1/op(a) */
    int x = tp_unary(T, op, a);
    return tp_push(T, OP_DIV, tp_const(T, 1.0), x, 0, 0.0);
}
static int tp_of_recip(Tape* T, Op op, const Expr* a) {   /* op(1/a) */
    int x = tp_compile(T, a);
    int r = tp_push(T, OP_DIV, tp_const(T, 1.0), x, 0, 0.0);
    return tp_push(T, op, r, -1, 0, 0.0);
}

static bool small_int_value(const Expr* e, int64_t lim, int64_t* k) {
    if (e->type == EXPR_INTEGER && e->data.integer >= -lim && e->data.integer <= lim) {
        *k = e->data.integer; return true;
    }
    return false;
}

static int tp_compile_uncached(Tape* T, const Expr* e) {
    int vi = tp_var_index(T, e);
    if (vi >= 0) return tp_push(T, OP_VAR, -1, -1, vi, 0.0);
    if (tp_free_of_vars(T, e)) {
        double v;
        if (!numeric_value(e, &v)) { T->fail = true; return 0; }
        bool exact = e->type == EXPR_REAL ||
            (e->type == EXPR_INTEGER && e->data.integer <= (INT64_C(1) << 53) && e->data.integer >= -(INT64_C(1) << 53));
        return tp_const_x(T, v, exact);
    }
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) { T->fail = true; return 0; }
    const char* h = e->data.function.head->data.symbol.name;
    size_t na = e->data.function.arg_count;
    Expr* const* a = e->data.function.args;
    if (h == SYM_Plus || h == SYM_Times) {
        if (na == 0) { T->fail = true; return 0; }
        int acc = tp_compile(T, a[0]);
        for (size_t i = 1; i < na && !T->fail; i++) {
            int x = tp_compile(T, a[i]);
            acc = tp_push(T, h == SYM_Plus ? OP_ADD : OP_MUL, acc, x, 0, 0.0);
        }
        return acc;
    }
    if (h == SYM_Power && na == 2) {
        const Expr* b = a[0];
        const Expr* x = a[1];
        if (b->type == EXPR_SYMBOL && b->data.symbol.name == SYM_E) return tp_unary(T, OP_EXP, x);
        if (tp_free_of_vars(T, x)) {
            int64_t k;
            /* an integer exponent is an int on the tape (any larger one is
             * declined: no real root search reaches such a degree) */
            if (small_int_value(x, INT32_MAX / 2, &k)) {
                int bb = tp_compile(T, b);
                return tp_push(T, OP_POWI, bb, -1, (int)k, 0.0);
            }
            double c;
            if (!numeric_value(x, &c)) { T->fail = true; return 0; }
            int bb = tp_compile(T, b);
            if (c == floor(c)) {
                if (!(fabs(c) <= (double)(INT32_MAX / 2))) { T->fail = true; return 0; }
                return tp_push(T, OP_POWI, bb, -1, (int)c, 0.0);
            }
            if (c == 0.5) return tp_push(T, OP_SQRT, bb, -1, 0, 0.0);
            /* a rational power of a negative number is complex (principal
             * value): x^c is real for x >= 0 only */
            return tp_push(T, OP_POWR, bb, -1, 0, c);
        }
        if (tp_free_of_vars(T, b)) {
            double vb;
            if (!numeric_value(b, &vb) || !(vb > 0.0)) { T->fail = true; return 0; }
            /* b^x by pow, not E^(x Log[b]): exact where pow is (2^3 = 8) */
            return tp_unary_c(T, OP_POWB, x, vb);
        }
        /* b^x = E^(x Log[b]) on b > 0; the driver adds the b < 0 branches */
        int lb = tp_unary(T, OP_LOG, b);
        int xx = tp_compile(T, x);
        return tp_push(T, OP_EXP, tp_push(T, OP_MUL, xx, lb, 0, 0.0), -1, 0, 0.0);
    }
    if (na == 1) {
        if (h == SYM_Log) return tp_unary(T, OP_LOG, a[0]);
        if (h == SYM_Exp) return tp_unary(T, OP_EXP, a[0]);
        if (h == SYM_Sqrt) return tp_unary(T, OP_SQRT, a[0]);
        if (h == SYM_Sin) return tp_unary(T, OP_SIN, a[0]);
        if (h == SYM_Cos) return tp_unary(T, OP_COS, a[0]);
        if (h == SYM_Tan) return tp_unary(T, OP_TAN, a[0]);
        if (h == SYM_Cot) return tp_recip_of(T, OP_TAN, a[0]);
        if (h == SYM_Sec) return tp_recip_of(T, OP_COS, a[0]);
        if (h == SYM_Csc) return tp_recip_of(T, OP_SIN, a[0]);
        if (h == SYM_ArcTan) return tp_unary(T, OP_ATAN, a[0]);
        if (h == SYM_ArcSin) return tp_unary(T, OP_ASIN, a[0]);
        if (h == SYM_ArcCos) return tp_unary(T, OP_ACOS, a[0]);
        if (h == SYM_ArcCot) return tp_of_recip(T, OP_ATAN, a[0]);    /* ArcTan[1/x] */
        if (h == SYM_ArcSec) return tp_of_recip(T, OP_ACOS, a[0]);
        if (h == SYM_ArcCsc) return tp_of_recip(T, OP_ASIN, a[0]);
        if (h == SYM_Sinh) return tp_unary(T, OP_SINH, a[0]);
        if (h == SYM_Cosh) return tp_unary(T, OP_COSH, a[0]);
        if (h == SYM_Tanh) return tp_unary(T, OP_TANH, a[0]);
        if (h == SYM_Coth) return tp_recip_of(T, OP_TANH, a[0]);
        if (h == SYM_Sech) return tp_recip_of(T, OP_COSH, a[0]);
        if (h == SYM_Csch) return tp_recip_of(T, OP_SINH, a[0]);
        if (h == SYM_ArcSinh) return tp_unary(T, OP_ASINH, a[0]);
        if (h == SYM_ArcCosh) return tp_unary(T, OP_ACOSH, a[0]);
        if (h == SYM_ArcTanh) return tp_unary(T, OP_ATANH, a[0]);
        if (h == SYM_ArcCoth) return tp_of_recip(T, OP_ATANH, a[0]);
        if (h == SYM_ArcSech) return tp_of_recip(T, OP_ACOSH, a[0]);
        if (h == SYM_ArcCsch) return tp_of_recip(T, OP_ASINH, a[0]);
        if (h == SYM_Abs) return tp_unary(T, OP_ABS, a[0]);
        if (h == SYM_ProductLog) return tp_unary(T, OP_W0, a[0]);
        if (h == SYM_CubeRoot) return tp_unary_c(T, OP_RTODD, a[0], 1.0 / 3.0);
    }
    if (na == 2) {
        int64_t k;
        if (h == SYM_Log) {                       /* Log[b, x] = Log[x]/Log[b] */
            int lx = tp_unary(T, OP_LOG, a[1]);
            int lb = tp_unary(T, OP_LOG, a[0]);
            return tp_push(T, OP_DIV, lx, lb, 0, 0.0);
        }
        if (h == SYM_ProductLog && small_int_value(a[0], 1, &k)) {
            if (k == 0) return tp_unary(T, OP_W0, a[1]);
            if (k == -1) return tp_unary(T, OP_WM1, a[1]);
        }
        if (h == SYM_Surd && small_int_value(a[1], INT32_MAX / 2, &k) && k >= 2) {
            if (k % 2 == 1) return tp_unary_c(T, OP_RTODD, a[0], 1.0 / (double)k);
            return tp_unary_c(T, OP_POWR, a[0], 1.0 / (double)k);
        }
    }
    T->fail = true;
    return 0;
}

static int tp_compile(Tape* T, const Expr* e) {
    if (T->fail) return 0;
    uint64_t h = expr_hash(e);
    for (int i = 0; i < T->nk; i++)
        if (T->kh[i] == h && expr_eq((Expr*)T->key[i], (Expr*)e)) return T->knode[i];
    int r = tp_compile_uncached(T, e);
    if (T->fail) return 0;
    if (T->nk == T->kcap) {
        T->kcap = T->kcap ? 2 * T->kcap : 64;
        T->key = realloc(T->key, (size_t)T->kcap * sizeof(Expr*));
        T->kh = realloc(T->kh, (size_t)T->kcap * sizeof(uint64_t));
        T->knode = realloc(T->knode, (size_t)T->kcap * sizeof(int));
    }
    T->key[T->nk] = e; T->kh[T->nk] = h; T->knode[T->nk] = r; T->nk++;
    return r;
}

static void tp_free(Tape* T) {
    free(T->nd); free(T->out); free(T->cout); free(T->cstrict);
    free(T->key); free(T->kh); free(T->knode);
    memset(T, 0, sizeof *T);
}

/* Compile residuals and constraints in `vars`.  False on a head the tape does
 * not read.  Borrowed Exprs (they must outlive the compilation only). */
static bool tp_build(Tape* T, Expr* const* res, int m, Expr* const* vars, int n,
                     Expr* const* ineq, const bool* strict, int nq) {
    memset(T, 0, sizeof *T);
    T->vars = vars; T->n = n; T->m = m; T->nq = nq;
    T->out = malloc((size_t)(m ? m : 1) * sizeof(int));
    T->cout = malloc((size_t)(nq ? nq : 1) * sizeof(int));
    T->cstrict = malloc((size_t)(nq ? nq : 1) * sizeof(bool));
    for (int i = 0; i < m && !T->fail; i++) T->out[i] = tp_compile(T, res[i]);
    for (int k = 0; k < nq && !T->fail; k++) {
        T->cout[k] = tp_compile(T, ineq[k]);
        T->cstrict[k] = strict ? strict[k] : false;
    }
    /* the CSE keys borrow the Exprs: drop them with the compilation */
    free(T->key); free(T->kh); free(T->knode);
    T->key = NULL; T->kh = NULL; T->knode = NULL; T->nk = T->kcap = 0;
    return !T->fail;
}

/* What an interval pass learned beyond the enclosures. */
typedef struct {
    bool clipped;   /* an argument left a function's real domain: no Krawczyk  */
    bool osc;       /* a circular function's argument reaches +-Infinity, or
                       magnitudes where it aliases (OSC_ALIAS)                 */
    bool alias;     /* ... and lies wholly at such magnitudes: no sub-box can
                       resolve it, so the box is as good as unsplittable       */
} EvalInfo;

/* Interval evaluation over `box`, with the gradient when `g` is non-NULL.
 * v[nn], g[nn * n] are scratch arrays.  With `at_infinity`, a side at
 * +-DBL_MAX (the boundary of the compactified line) is read as +-Infinity:
 * the pass that asks whether an argument is unbounded. */
static void tp_eval_iv(const Tape* T, const Iv* box, Iv* v, Iv* g, EvalInfo* info, bool at_infinity) {
    int n = T->n;
    EvalInfo inf = { false, false, false };
    for (int i = 0; i < T->nn; i++) {
        const Node* x = &T->nd[i];
        Iv A = x->a >= 0 ? v[x->a] : IV_EMPTY;
        Iv B = x->b >= 0 ? v[x->b] : IV_EMPTY;
        Iv* gi = g ? g + (size_t)i * n : NULL;
        Iv* ga = (g && x->a >= 0) ? g + (size_t)x->a * n : NULL;
        Iv* gb = (g && x->b >= 0) ? g + (size_t)x->b * n : NULL;
        Iv r, d = IV_EMPTY;       /* d: derivative of a unary op w.r.t. its operand */
        bool unary = true;
        switch (x->op) {
        case OP_CONST:
            r = x->cv; unary = false;
            if (gi) for (int j = 0; j < n; j++) gi[j] = iv_pt(0.0);
            break;
        case OP_VAR:
            r = box[x->k]; unary = false;
            r.lg = false;
            if (at_infinity) {
                if (r.hi >= DBL_MAX) r.hi = INFINITY;
                if (r.lo <= -DBL_MAX) r.lo = -INFINITY;
            }
            if (gi) for (int j = 0; j < n; j++) gi[j] = iv_pt(j == x->k ? 1.0 : 0.0);
            break;
        case OP_ADD:
            r = iv_add(A, B); unary = false;
            if (gi) for (int j = 0; j < n; j++) gi[j] = iv_add(ga[j], gb[j]);
            break;
        case OP_SUB:
            r = iv_sub(A, B); unary = false;
            if (gi) for (int j = 0; j < n; j++) gi[j] = iv_sub(ga[j], gb[j]);
            break;
        case OP_MUL:
            r = iv_mul(A, B); unary = false;
            if (gi) for (int j = 0; j < n; j++) gi[j] = iv_add(iv_mul(A, gb[j]), iv_mul(B, ga[j]));
            break;
        case OP_DIV:
            r = iv_div(A, B); unary = false;
            if (gi) {
                Iv rb = iv_recip(B);
                for (int j = 0; j < n; j++) gi[j] = iv_mul(iv_sub(ga[j], iv_mul(r, gb[j])), rb);
            }
            break;
        case OP_NEG: r = iv_neg(A); d = iv_pt(-1.0); break;
        case OP_POWI:
            r = iv_powi(A, x->k);
            if (gi) d = x->k == 0 ? iv_pt(0.0) : iv_mul(iv_pt((double)x->k), iv_powi(A, x->k - 1));
            break;
        case OP_POWR: {
            if (A.lo < 0.0) inf.clipped = true;
            Iv Ac = A.lo < 0.0 ? iv_meet(A, ivx(0.0, INFINITY)) : A;
            r = iv_powr(A, x->c);
            if (gi) d = iv_mul(iv_const(x->c), iv_powr(Ac, x->c - 1.0));
            break;
        }
        case OP_RTODD: {
            r = iv_rtodd(A, x->c);
            if (gi) {                             /* c |x|^(c-1) */
                Iv aa = iv_abs(A);
                d = iv_mul(iv_const(x->c), iv_powr(aa, x->c - 1.0));
                if (aa.lo <= 0.0) d.hi = INFINITY;
            }
            break;
        }
        case OP_EXP: r = iv_exp(A); d = r; break;
        case OP_POWB: r = iv_powb(A, x->c); if (gi) d = iv_mul(iv_const(log(x->c)), r); break;
        case OP_LOG: {
            if (A.lo <= 0.0) inf.clipped = true;
            r = iv_log(A);
            if (gi) d = iv_recip(iv_meet(A, ivx(0.0, INFINITY)));
            break;
        }
        case OP_SQRT:
            if (A.lo < 0.0) inf.clipped = true;
            r = iv_sqrt(A);
            if (gi) d = iv_recip(iv_mul(iv_pt(2.0), r));
            break;
        case OP_SIN: case OP_COS: case OP_TAN:
            if (A.lo <= -OSC_ALIAS || A.hi >= OSC_ALIAS) inf.osc = true;
            if (A.lo >= OSC_ALIAS || A.hi <= -OSC_ALIAS) inf.alias = true;
            if (x->op == OP_SIN) { r = iv_sin(A); if (gi) d = iv_cos(A); }
            else if (x->op == OP_COS) { r = iv_cos(A); if (gi) d = iv_neg(iv_sin(A)); }
            else { r = iv_tan(A); if (gi) d = iv_add(iv_pt(1.0), iv_powi(r, 2)); }
            break;
        case OP_ATAN: r = iv_atan(A); if (gi) d = iv_recip(iv_add(iv_pt(1.0), iv_powi(A, 2))); break;
        case OP_ASIN: case OP_ACOS: {
            if (A.lo < -1.0 || A.hi > 1.0) inf.clipped = true;
            r = x->op == OP_ASIN ? iv_asin(A) : iv_acos(A);
            if (gi) {
                Iv Ac = iv_meet(A, ivx(-1.0, 1.0));
                d = iv_recip(iv_sqrt(iv_sub(iv_pt(1.0), iv_powi(Ac, 2))));
                if (x->op == OP_ACOS) d = iv_neg(d);
            }
            break;
        }
        case OP_SINH: r = iv_sinh(A); if (gi) d = iv_cosh(A); break;
        case OP_COSH: r = iv_cosh(A); if (gi) d = iv_sinh(A); break;
        case OP_TANH: r = iv_tanh(A); if (gi) d = iv_sub(iv_pt(1.0), iv_powi(r, 2)); break;
        case OP_ASINH: r = iv_asinh(A); if (gi) d = iv_recip(iv_sqrt(iv_add(iv_pt(1.0), iv_powi(A, 2)))); break;
        case OP_ACOSH: {
            if (A.lo < 1.0) inf.clipped = true;
            r = iv_acosh(A);
            if (gi) d = iv_recip(iv_sqrt(iv_sub(iv_powi(iv_meet(A, ivx(1.0, INFINITY)), 2), iv_pt(1.0))));
            break;
        }
        case OP_ATANH: {
            if (A.lo <= -1.0 || A.hi >= 1.0) inf.clipped = true;
            r = iv_atanh(A);
            if (gi) d = iv_recip(iv_sub(iv_pt(1.0), iv_powi(iv_meet(A, ivx(-1.0, 1.0)), 2)));
            break;
        }
        case OP_ABS: r = iv_abs(A); if (gi) d = iv_sign(A); break;
        case OP_W0: case OP_WM1: {
            if (A.lo < -INV_E || (x->op == OP_WM1 && A.hi >= 0.0)) inf.clipped = true;
            r = iv_w(A, x->op == OP_W0 ? 0 : -1);
            if (gi) d = iv_recip(iv_mul(iv_exp(r), iv_add(iv_pt(1.0), r)));   /* 1/(e^W (1 + W)) */
            break;
        }
        default: r = IV_ALL; break;
        }
        v[i] = r;
        if (gi && unary) for (int j = 0; j < n; j++) gi[j] = iv_mul(d, ga[j]);
    }
    if (info) *info = inf;
}

/* f'(A) of a unary node with operand value A and value r = f(A). */
static double unary_deriv(const Node* x, double A, double r) {
    switch (x->op) {
    case OP_NEG: return -1.0;
    case OP_POWI: return x->k == 0 ? 0.0 : x->k * pow(A, (double)(x->k - 1));
    case OP_POWR: return x->c * pow(A, x->c - 1.0);
    case OP_RTODD: return x->c * pow(fabs(A), x->c - 1.0);
    case OP_EXP: return r;
    case OP_POWB: return log(x->c) * r;
    case OP_LOG: return 1.0 / A;
    case OP_SQRT: return 0.5 / r;
    case OP_SIN: return cos(A);
    case OP_COS: return -sin(A);
    case OP_TAN: return 1.0 + r * r;
    case OP_ATAN: return 1.0 / (1.0 + A * A);
    case OP_ASIN: return 1.0 / sqrt(1.0 - A * A);
    case OP_ACOS: return -1.0 / sqrt(1.0 - A * A);
    case OP_SINH: return cosh(A);
    case OP_COSH: return sinh(A);
    case OP_TANH: return 1.0 - r * r;
    case OP_ASINH: return 1.0 / sqrt(1.0 + A * A);
    case OP_ACOSH: return 1.0 / sqrt(A * A - 1.0);
    case OP_ATANH: return 1.0 / (1.0 - A * A);
    case OP_ABS: return A > 0 ? 1.0 : A < 0 ? -1.0 : 0.0;
    case OP_W0: case OP_WM1: return 1.0 / (exp(r) * (1.0 + r));
    default: return 0.0;
    }
}

static double unary_value(const Node* x, double A) {
    switch (x->op) {
    case OP_NEG: return -A;
    case OP_POWI: return x->k == 0 ? 1.0 : pow(A, (double)x->k);
    case OP_POWR: return A < 0.0 ? NAN : pow(A, x->c);
    case OP_RTODD: return rtodd(A, x->c);
    case OP_EXP: return exp(A);
    case OP_POWB: return pow(x->c, A);
    case OP_LOG: return A < 0.0 ? NAN : log(A);
    case OP_SQRT: return A < 0.0 ? NAN : sqrt(A);
    case OP_SIN: return sin(A);
    case OP_COS: return cos(A);
    case OP_TAN: return tan(A);
    case OP_ATAN: return atan(A);
    case OP_ASIN: return asin(A);
    case OP_ACOS: return acos(A);
    case OP_SINH: return sinh(A);
    case OP_COSH: return cosh(A);
    case OP_TANH: return tanh(A);
    case OP_ASINH: return asinh(A);
    case OP_ACOSH: return acosh(A);
    case OP_ATANH: return atanh(A);
    case OP_ABS: return fabs(A);
    case OP_W0: return A < -INV_E ? NAN : lambert_w(A, 0);
    case OP_WM1: return (A < -INV_E || A >= 0.0) ? NAN : lambert_w(A, -1);
    default: return NAN;
    }
}

/* Point evaluation with gradient (doubles).  False on a non-finite residual. */
static bool tp_eval_pt(const Tape* T, const double* xv, double* v, double* g) {
    int n = T->n;
    for (int i = 0; i < T->nn; i++) {
        const Node* x = &T->nd[i];
        double A = x->a >= 0 ? v[x->a] : 0.0;
        double B = x->b >= 0 ? v[x->b] : 0.0;
        double* gi = g + (size_t)i * n;
        const double* ga = x->a >= 0 ? g + (size_t)x->a * n : NULL;
        const double* gb = x->b >= 0 ? g + (size_t)x->b * n : NULL;
        double r;
        switch (x->op) {
        case OP_CONST: r = x->c; for (int j = 0; j < n; j++) gi[j] = 0.0; break;
        case OP_VAR: r = xv[x->k]; for (int j = 0; j < n; j++) gi[j] = j == x->k ? 1.0 : 0.0; break;
        case OP_ADD: r = A + B; for (int j = 0; j < n; j++) gi[j] = ga[j] + gb[j]; break;
        case OP_SUB: r = A - B; for (int j = 0; j < n; j++) gi[j] = ga[j] - gb[j]; break;
        case OP_MUL: r = A * B; for (int j = 0; j < n; j++) gi[j] = A * gb[j] + B * ga[j]; break;
        case OP_DIV: r = A / B; for (int j = 0; j < n; j++) gi[j] = (ga[j] - r * gb[j]) / B; break;
        default: {
            r = unary_value(x, A);
            double d = unary_deriv(x, A, r);
            for (int j = 0; j < n; j++) gi[j] = d * ga[j];
            break;
        }
        }
        v[i] = r;
    }
    for (int i = 0; i < T->m; i++) {
        if (!isfinite(v[T->out[i]])) return false;
        for (int j = 0; j < n; j++) if (!isfinite(g[(size_t)T->out[i] * n + j])) return false;
    }
    return true;
}

/* The first-order bound of the rounding error of each residual at the point
 * x (after a successful tp_eval_pt into v): each operation contributes its
 * own rounding (eps |result|, 2 eps for libm functions) plus the propagation
 * of its operands' errors -- a + b: E_a + E_b, a b: |a| E_b + |b| E_a,
 * a / b: (E_a + |a/b| E_b) / |b|, f(a): |f'(a)| E_a (Higham, Accuracy and
 * Stability of Numerical Algorithms, sec. 3.3).  Unlike a bound on the
 * magnitudes of the terms, it stays relative where a factor vanishes:
 * (E^x - 1)^2 at x = 5e-8 is ~2.5e-15, computed to ~1e-23. */
static void tp_eval_err(const Tape* T, const double* v, double* E, double* eout) {
    const double eps = DBL_EPSILON;
    for (int i = 0; i < T->nn; i++) {
        const Node* x = &T->nd[i];
        double ea = x->a >= 0 ? E[x->a] : 0.0, eb = x->b >= 0 ? E[x->b] : 0.0;
        double A = x->a >= 0 ? v[x->a] : 0.0, B = x->b >= 0 ? v[x->b] : 0.0;
        double r;
        switch (x->op) {
        case OP_CONST: r = eps * fabs(x->c); break;
        case OP_VAR: r = 0.0; break;
        case OP_ADD: case OP_SUB: r = ea + eb + eps * fabs(v[i]); break;
        case OP_MUL: r = fabs(A) * eb + fabs(B) * ea + eps * fabs(v[i]); break;
        case OP_DIV: r = (ea + fabs(v[i]) * eb) / fabs(B) + eps * fabs(v[i]); break;
        case OP_NEG: r = ea; break;
        default: r = fabs(unary_deriv(x, A, v[i])) * ea + 2.0 * eps * fabs(v[i]); break;
        }
        E[i] = isnan(r) ? INFINITY : r;
    }
    for (int i = 0; i < T->m; i++) eout[i] = E[T->out[i]];
}

/* ------------------------------------------------------------------ */
/*  3. Context and dense linear algebra                               */
/* ------------------------------------------------------------------ */

typedef struct {
    const Tape* T;
    int   n, m;
    int*  rows;            /* the square subset of equations (n of m) */
    Iv*   v; Iv* g;        /* interval scratch (nn, nn n) */
    Iv*   v2;              /* a second value pass (nn) */
    double* pv; double* pg;/* point scratch */
    double* pe; double* eo;/* error scratch (nn), per-residual error bound (m) */
    /* dense scratch */
    double *J, *Jm, *Y, *M, *dsc, *F, *step, *xt, *W, *mid, *A, *xr, *xs, *xn;
    bool*  used;
    Iv *JX, *Fm, *Xc, *Pm, *K, *K2, *Yb, *Xt, *X1, *X2, *H;
    int*  rows2;
} Ctx;

static void ctx_init(Ctx* C, const Tape* T) {
    int n = T->n, m = T->m, nn = T->nn > 0 ? T->nn : 1;
    size_t mm = (size_t)(m ? m : 1);
    C->T = T; C->n = n; C->m = m;
    C->rows = malloc((size_t)n * sizeof(int));
    C->rows2 = malloc((size_t)n * sizeof(int));
    for (int i = 0; i < n; i++) C->rows[i] = i;
    C->v = malloc((size_t)nn * sizeof(Iv));
    C->v2 = malloc((size_t)nn * sizeof(Iv));
    C->g = malloc((size_t)nn * n * sizeof(Iv));
    C->pv = malloc((size_t)nn * sizeof(double));
    C->pg = malloc((size_t)nn * n * sizeof(double));
    C->pe = malloc((size_t)nn * sizeof(double));
    C->eo = malloc(mm * sizeof(double));
    C->J = malloc((size_t)n * n * sizeof(double));
    C->Jm = malloc(mm * n * sizeof(double));
    C->Y = malloc((size_t)n * n * sizeof(double));
    C->M = malloc((size_t)n * 2 * n * sizeof(double));
    C->A = malloc((size_t)n * n * sizeof(double));
    C->W = malloc(mm * n * sizeof(double));
    C->dsc = malloc((size_t)n * sizeof(double));
    C->F = malloc((size_t)n * sizeof(double));
    C->step = malloc((size_t)n * sizeof(double));
    C->xt = malloc((size_t)n * sizeof(double));
    C->mid = malloc((size_t)n * sizeof(double));
    C->xr = malloc((size_t)n * sizeof(double));
    C->xs = malloc((size_t)n * sizeof(double));
    C->xn = malloc((size_t)n * sizeof(double));
    C->used = malloc(mm * sizeof(bool));
    C->JX = malloc((size_t)n * n * sizeof(Iv));
    C->Fm = malloc((size_t)n * sizeof(Iv));
    C->Xc = malloc((size_t)n * sizeof(Iv));
    C->Pm = malloc((size_t)n * sizeof(Iv));
    C->K = malloc((size_t)n * sizeof(Iv));
    C->K2 = malloc((size_t)n * sizeof(Iv));
    C->Yb = malloc((size_t)n * sizeof(Iv));
    C->Xt = malloc((size_t)n * sizeof(Iv));
    C->X1 = malloc((size_t)n * sizeof(Iv));
    C->X2 = malloc((size_t)n * sizeof(Iv));
    C->H = malloc((size_t)n * sizeof(Iv));
}

static void ctx_free(Ctx* C) {
    free(C->rows); free(C->rows2); free(C->v); free(C->v2); free(C->g);
    free(C->pv); free(C->pg); free(C->pe); free(C->eo);
    free(C->J); free(C->Jm); free(C->Y); free(C->M); free(C->A); free(C->W);
    free(C->dsc); free(C->F); free(C->step); free(C->xt); free(C->mid); free(C->xr); free(C->xs); free(C->xn);
    free(C->used);
    free(C->JX); free(C->Fm); free(C->Xc); free(C->Pm); free(C->K); free(C->K2);
    free(C->Yb); free(C->Xt); free(C->X1); free(C->X2); free(C->H);
}

/* Inverse of the n x n matrix A (row-major) into Y; false when singular.
 * Rows are equilibrated first (D A with D = diag(1/max_j |A_ij|), so
 * A^-1 = (D A)^-1 D): the singularity test then reads each row on its own
 * scale -- the Jacobian of E^x - 10^100 y beside y - 1 has rows of size 1e100
 * and 1, and is perfectly conditioned once scaled.  A pivot below n eps of
 * its row's scale is singular to working precision. */
static bool mat_inverse(Ctx* C, const double* A, double* Y) {
    int n = C->n, w = 2 * n;
    double* M = C->M;
    double* d = C->dsc;
    for (int i = 0; i < n; i++) {
        double r = 0.0;
        for (int j = 0; j < n; j++) r = fmax(r, fabs(A[i * n + j]));
        if (!(r > 0.0) || !isfinite(r)) return false;
        d[i] = 1.0 / r;
    }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < w; j++)
            M[i * w + j] = j < n ? A[i * n + j] * d[i] : (j - n == i ? 1.0 : 0.0);
    double tiny = (double)n * DBL_EPSILON;
    for (int c = 0; c < n; c++) {
        int p = c;
        for (int i = c + 1; i < n; i++) if (fabs(M[i * w + c]) > fabs(M[p * w + c])) p = i;
        if (!(fabs(M[p * w + c]) > tiny)) return false;
        if (p != c) for (int j = 0; j < w; j++) { double t = M[c * w + j]; M[c * w + j] = M[p * w + j]; M[p * w + j] = t; }
        double piv = M[c * w + c];
        for (int j = 0; j < w; j++) M[c * w + j] /= piv;
        for (int i = 0; i < n; i++) {
            if (i == c || M[i * w + c] == 0.0) continue;
            double f = M[i * w + c];
            for (int j = 0; j < w; j++) M[i * w + j] -= f * M[c * w + j];
        }
    }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            Y[i * n + j] = M[i * w + n + j] * d[j];
            if (!isfinite(Y[i * n + j])) return false;
        }
    return true;
}

/* Choose n rows of the m x n Jacobian (point, row-major Jm) by greedy row
 * pivoting: the best-conditioned square subset for Newton / Krawczyk. */
static void pick_rows(Ctx* C, const double* Jm, int* rows) {
    int m = C->m, n = C->n;
    if (m == n) { for (int i = 0; i < n; i++) rows[i] = i; return; }
    double* W = C->W;
    memcpy(W, Jm, (size_t)m * n * sizeof(double));
    for (int i = 0; i < m; i++) {                 /* equilibrate */
        double r = 0.0;
        for (int j = 0; j < n; j++) r = fmax(r, fabs(W[i * n + j]));
        if (r > 0.0 && isfinite(r)) for (int j = 0; j < n; j++) W[i * n + j] /= r;
        C->used[i] = false;
    }
    for (int c = 0; c < n; c++) {
        int p = -1; double best = -1.0;
        for (int i = 0; i < m; i++)
            if (!C->used[i] && fabs(W[i * n + c]) > best) { best = fabs(W[i * n + c]); p = i; }
        if (p < 0) { for (int i = 0; i < m; i++) if (!C->used[i]) { p = i; break; } }
        C->used[p] = true; rows[c] = p;
        if (W[p * n + c] != 0.0 && isfinite(W[p * n + c]))
            for (int i = 0; i < m; i++) {
                if (C->used[i]) continue;
                double f = W[i * n + c] / W[p * n + c];
                for (int j = 0; j < n; j++) W[i * n + j] -= f * W[p * n + j];
            }
    }
}

/* max_i |f_i(x)| over all m equations; Inf when undefined. */
static double resid_max(Ctx* C, const double* x) {
    if (!tp_eval_pt(C->T, x, C->pv, C->pg)) return INFINITY;
    double r = 0.0;
    for (int i = 0; i < C->m; i++) r = fmax(r, fabs(C->pv[C->T->out[i]]));
    return r;
}

/* The Euclidean norm of F(x): Newton's merit function.  The Newton (and the
 * Levenberg-Marquardt) direction descends it from every point where J is
 * invertible, which the max norm does not guarantee: next to a tangential
 * root (rank J = n - 1 there) the max-norm line search stalled ~1e-9 off the
 * root, where no evaluation is zero within roundoff, and every minimal box of
 * the band about the root was enumerated one by one (issue #318). */
static double resid_norm(Ctx* C, const double* x) {
    if (!tp_eval_pt(C->T, x, C->pv, C->pg)) return INFINITY;
    double r = 0.0;
    for (int i = 0; i < C->m; i++) r = hypot(r, C->pv[C->T->out[i]]);
    return r;
}

/* Is every residual at x zero within its own rounding error -- that of the
 * evaluation, and that of x itself, which is a double: no point of the double
 * grid lies on the line y == x - 2 Pi, so Sin[x] - Sin[y] is at best
 * |grad| ulp(x) ~ 4e-16 near (Pi, -Pi) while its evaluation error there is
 * ~1e-23 (issue #318: a tangential root on that line was never recognised as
 * a zero, and the band of boxes about it was split to the last ulp). */
static bool roundoff_zero(Ctx* C, const double* x) {
    if (!tp_eval_pt(C->T, x, C->pv, C->pg)) return false;
    tp_eval_err(C->T, C->pv, C->pe, C->eo);
    int n = C->n;
    for (int i = 0; i < C->m; i++) {
        int o = C->T->out[i];
        double q = 0.0;
        for (int j = 0; j < n; j++) q += fabs(C->pg[(size_t)o * n + j]) * ulp_of(x[j]);
        if (!(fabs(C->pv[o]) <= KAPPA * (C->eo[i] + q))) return false;
    }
    return true;
}

/* The Newton (or, at a singular Jacobian, Levenberg-Marquardt) correction at
 * the point evaluation in C->pv / C->pg, on the rows chosen there, into
 * C->step.  False when no step can be formed. */
static bool newton_step(Ctx* C) {
    int n = C->n, m = C->m;
    const Tape* T = C->T;
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++) C->Jm[i * n + j] = C->pg[(size_t)T->out[i] * n + j];
    pick_rows(C, C->Jm, C->rows2);
    for (int i = 0; i < n; i++) {
        C->F[i] = C->pv[T->out[C->rows2[i]]];
        for (int j = 0; j < n; j++) C->J[i * n + j] = C->Jm[C->rows2[i] * n + j];
    }
    if (mat_inverse(C, C->J, C->Y)) {
        for (int i = 0; i < n; i++) {
            C->step[i] = 0.0;
            for (int j = 0; j < n; j++) C->step[i] += C->Y[i * n + j] * C->F[j];
        }
        return true;
    }
    /* singular Jacobian (a multiple root): (J^T J + lambda I)^-1 J^T F over
     * every equation, which still converges to it */
    double tr = 0.0;
    for (int a = 0; a < n; a++) {
        C->xt[a] = 0.0;
        for (int i = 0; i < m; i++) C->xt[a] += C->Jm[i * n + a] * C->pv[T->out[i]];
        for (int b = 0; b < n; b++) {
            double t = 0.0;
            for (int i = 0; i < m; i++) t += C->Jm[i * n + a] * C->Jm[i * n + b];
            C->A[a * n + b] = t;
        }
        tr += C->A[a * n + a];
    }
    if (!(tr > 0.0) || !isfinite(tr)) return false;
    for (int a = 0; a < n; a++) C->A[a * n + a] += DBL_EPSILON * tr;
    if (!mat_inverse(C, C->A, C->Y)) return false;
    for (int i = 0; i < n; i++) {
        C->step[i] = 0.0;
        for (int j = 0; j < n; j++) C->step[i] += C->Y[i * n + j] * C->xt[j];
    }
    return true;
}

/* Newton with backtracking from x, in place, until the residual stops
 * decreasing.  True when it converged (a step at the rounding level, or a
 * zero residual). */
static bool newton(Ctx* C, double* x) {
    int n = C->n;
    double r = resid_norm(C, x);
    if (!isfinite(r)) return false;
    double* xt = C->xn;
    bool ok = false;
    for (int it = 0; it < NEWTON_MAX; it++) {
        if (r == 0.0) { ok = true; break; }
        if (!tp_eval_pt(C->T, x, C->pv, C->pg) || !newton_step(C)) break;
        bool tiny = true;
        for (int i = 0; i < n; i++) if (fabs(C->step[i]) > 2.0 * ulp_of(x[i])) tiny = false;
        double t = 1.0, rt = INFINITY;
        for (int bt = 0; bt < DBL_MANT_DIG; bt++) {
            for (int i = 0; i < n; i++) xt[i] = x[i] - t * C->step[i];
            rt = resid_norm(C, xt);
            if (rt <= r) break;
            t *= 0.5;
        }
        /* no further decrease: converged if the step is at the rounding
         * level of x, or F is zero within roundoff (a coordinate next to 0
         * has ulps far below any absolute accuracy, so its step is never
         * "tiny" there -- issue #318) */
        if (!(rt <= r)) { ok = tiny || roundoff_zero(C, x); break; }
        bool moved = false;
        for (int i = 0; i < n; i++) if (xt[i] != x[i]) moved = true;
        memcpy(x, xt, (size_t)n * sizeof(double));
        if (tiny || !moved || (rt == r && t < 1.0)) { r = rt; ok = true; break; }
        /* a full step that did not decrease the residual, at a zero within
         * roundoff: the iteration only cycles from here */
        if (rt == r && roundoff_zero(C, x)) { ok = true; break; }
        r = rt;
    }
    return ok;
}

/* ------------------------------------------------------------------ */
/*  4. Krawczyk                                                       */
/* ------------------------------------------------------------------ */

typedef enum { KR_NONE, KR_UNIQUE, KR_EMPTY, KR_PRUNED } KrResult;

/* With the box's interval Jacobian already in C->g (value pass done, not
 * clipped), compute K(X) into K.  Rows C->rows. */
static KrResult krawczyk(Ctx* C, const Iv* X, Iv* K) {
    int n = C->n;
    const Tape* T = C->T;
    for (int i = 0; i < n; i++) {
        C->mid[i] = iv_mid(X[i]);
        for (int j = 0; j < n; j++) {
            Iv d = C->g[(size_t)T->out[C->rows[i]] * n + j];
            if (!iv_finite(d)) return KR_NONE;
            C->JX[i * n + j] = d;
            C->A[i * n + j] = iv_mid(d);
        }
    }
    if (!mat_inverse(C, C->A, C->Y)) return KR_NONE;
    /* F(m), rigorously: an interval evaluation at the point box */
    for (int j = 0; j < n; j++) C->Pm[j] = iv_pt(C->mid[j]);
    tp_eval_iv(T, C->Pm, C->v2, NULL, NULL, false);
    for (int i = 0; i < n; i++) {
        C->Fm[i] = C->v2[T->out[C->rows[i]]];
        if (!iv_finite(C->Fm[i])) return KR_NONE;
    }
    for (int j = 0; j < n; j++) C->Xc[j] = iv_sub(X[j], iv_pt(C->mid[j]));
    bool inside = true;
    for (int i = 0; i < n; i++) {
        Iv k = iv_pt(C->mid[i]);
        for (int j = 0; j < n; j++) k = iv_sub(k, iv_mul(iv_pt(C->Y[i * n + j]), C->Fm[j]));
        for (int j = 0; j < n; j++) {
            Iv mij = iv_pt(i == j ? 1.0 : 0.0);
            for (int l = 0; l < n; l++) mij = iv_sub(mij, iv_mul(iv_pt(C->Y[i * n + l]), C->JX[l * n + j]));
            k = iv_add(k, iv_mul(mij, C->Xc[j]));
        }
        k.pos = k.neg = k.lg = false;
        K[i] = k;
        if (!(k.lo > X[i].lo && k.hi < X[i].hi)) inside = false;
    }
    if (inside) return KR_UNIQUE;
    for (int i = 0; i < n; i++) {
        Iv q = iv_meet(K[i], X[i]);
        if (iv_is_empty(q)) return KR_EMPTY;
        K[i] = q;
    }
    return KR_PRUNED;
}

/* Rows from the midpoint Jacobian of the last gradient pass, into C->rows. */
static void rows_from_mid(Ctx* C) {
    int n = C->n, m = C->m;
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++) C->Jm[i * n + j] = iv_mid(C->g[(size_t)C->T->out[i] * n + j]);
    pick_rows(C, C->Jm, C->rows);
}

/* Evaluate box X (value and gradient) and run Krawczyk on it. */
static KrResult krawczyk_box(Ctx* C, const Iv* X, Iv* K) {
    EvalInfo info;
    tp_eval_iv(C->T, X, C->v, C->g, &info, false);
    if (info.clipped) return KR_NONE;
    rows_from_mid(C);
    return krawczyk(C, X, K);
}

/* ------------------------------------------------------------------ */
/*  5. The search                                                     */
/* ------------------------------------------------------------------ */

/* Certified roots: point, certified box, rows of the certificate. */
typedef struct { double* x; Iv* box; int* rows; int n; size_t cnt, cap; } RootSet;
/* Clusters: hull of the undecided boxes, and a representative point. */
typedef struct { Iv* hull; double* p; int n; size_t cnt, cap; } ClusterSet;

static void rs_push(RootSet* R, const double* x, const Iv* box, const int* rows) {
    if (R->cnt == R->cap) {
        R->cap = R->cap ? 2 * R->cap : 16;
        R->x = realloc(R->x, R->cap * (size_t)R->n * sizeof(double));
        R->box = realloc(R->box, R->cap * (size_t)R->n * sizeof(Iv));
        R->rows = realloc(R->rows, R->cap * (size_t)R->n * sizeof(int));
    }
    memcpy(R->x + R->cnt * (size_t)R->n, x, (size_t)R->n * sizeof(double));
    memcpy(R->box + R->cnt * (size_t)R->n, box, (size_t)R->n * sizeof(Iv));
    memcpy(R->rows + R->cnt * (size_t)R->n, rows, (size_t)R->n * sizeof(int));
    R->cnt++;
}
static void rs_free(RootSet* R) { free(R->x); free(R->box); free(R->rows); }

static void cs_push(ClusterSet* S, const Iv* hull, const double* p) {
    if (S->cnt == S->cap) {
        S->cap = S->cap ? 2 * S->cap : 8;
        S->hull = realloc(S->hull, S->cap * (size_t)S->n * sizeof(Iv));
        S->p = realloc(S->p, S->cap * (size_t)S->n * sizeof(double));
    }
    memcpy(S->hull + S->cnt * (size_t)S->n, hull, (size_t)S->n * sizeof(Iv));
    memcpy(S->p + S->cnt * (size_t)S->n, p, (size_t)S->n * sizeof(double));
    S->cnt++;
}
static void cs_free(ClusterSet* S) { free(S->hull); free(S->p); }

/* A stack of boxes, charged to MemoryConstrained. */
typedef struct { Iv* b; size_t n, cap; int dim; } BoxStack;

static void bs_push(BoxStack* S, const Iv* X) {
    if (S->n == S->cap) {
        size_t ncap = S->cap ? 2 * S->cap : 256;
        MTH_MEM_CHARGE_BLOCK((ncap - S->cap) * (size_t)S->dim * sizeof(Iv));
        S->cap = ncap;
        S->b = realloc(S->b, S->cap * (size_t)S->dim * sizeof(Iv));
    }
    memcpy(S->b + S->n * (size_t)S->dim, X, (size_t)S->dim * sizeof(Iv));
    S->n++;
}
static void bs_free(BoxStack* S) {
    MTH_MEM_RELEASE(S->cap * (size_t)S->dim * sizeof(Iv));
    free(S->b);
    S->b = NULL; S->n = S->cap = 0;
}

/* t = asinh(x): the compact coordinate of a side */
static double t_width(Iv a) { return asinh(a.hi) - asinh(a.lo); }

/* the compact-coordinate bisection point of [lo, hi] */
static double split_point(Iv a) {
    double s = sinh(0.5 * (asinh(a.lo) + asinh(a.hi)));
    if (!(s > a.lo && s < a.hi)) s = iv_mid(a);
    return s;
}

/* A side that cannot be usefully split: within a few ulps of its own
 * coordinates, or no double strictly inside. */
static bool side_minimal(Iv a) {
    double s = split_point(a);
    if (!(s > a.lo && s < a.hi)) return true;
    return iv_wid(a) <= MIN_ULPS * ulp_of(fmax(fabs(a.lo), fabs(a.hi)));
}
static bool box_minimal(const Iv* X, int n) {
    for (int i = 0; i < n; i++) if (!side_minimal(X[i])) return false;
    return true;
}
static bool box_small(const Iv* X, int n) {
    for (int i = 0; i < n; i++) if (!(t_width(X[i]) <= SMALL_T)) return false;
    return true;
}
static bool touches_boundary(const Iv* X, int n) {
    for (int i = 0; i < n; i++) if (X[i].hi >= DBL_MAX || X[i].lo <= -DBL_MAX) return true;
    return false;
}

/* The constraints, on the last value pass: is one certainly violated? */
static bool infeasible(const Ctx* C) {
    const Tape* T = C->T;
    for (int k = 0; k < T->nq; k++) {
        Iv g = C->v[T->cout[k]];
        if (iv_is_empty(g) || sn(g) || (T->cstrict[k] && np(g))) return true;
    }
    return false;
}

/* Exclusion: is 0 outside some f_i's enclosure (natural extension met with
 * the mean-value form, the latter only on an unclipped box)?  Uses the value
 * and gradient pass in C->v, C->g. */
static bool excluded(Ctx* C, const Iv* X, bool clipped) {
    const Tape* T = C->T;
    int n = C->n;
    for (int i = 0; i < C->m; i++) {
        Iv f = C->v[T->out[i]];
        if (iv_is_empty(f) || !iv_has0(f)) return true;
    }
    if (infeasible(C)) return true;
    if (clipped) return false;
    for (int j = 0; j < n; j++) { C->mid[j] = iv_mid(X[j]); C->Pm[j] = iv_pt(C->mid[j]); }
    tp_eval_iv(T, C->Pm, C->v2, NULL, NULL, false);
    for (int i = 0; i < C->m; i++) {
        Iv f = C->v2[T->out[i]];
        if (iv_is_empty(f)) continue;          /* midpoint off the domain: no information */
        for (int j = 0; j < n; j++)
            f = iv_add(f, iv_mul(C->g[(size_t)T->out[i] * n + j], iv_sub(X[j], iv_pt(C->mid[j]))));
        if (!iv_has0(f)) return true;
    }
    return false;
}

/* Is F zero within roundoff on the whole box (mean-value form against the
 * rounding bound at the midpoint)?  Such a box lies in the roundoff blob of a
 * singular root, or on a solution set of positive dimension: it goes to the
 * cluster stage whole, where Rolle / deflation decide which.  Needs the
 * gradient pass in C->g; not for a clipped box. */
static bool zero_box(Ctx* C, const Iv* X) {
    const Tape* T = C->T;
    int n = C->n;
    for (int j = 0; j < n; j++) C->xs[j] = iv_mid(X[j]);
    if (!tp_eval_pt(T, C->xs, C->pv, C->pg)) return false;
    tp_eval_err(T, C->pv, C->pe, C->eo);
    for (int i = 0; i < C->m; i++) {
        double tol = KAPPA * C->eo[i];
        if (!(fabs(C->pv[T->out[i]]) <= tol)) return false;
        Iv f = iv_pt(C->pv[T->out[i]]);
        for (int j = 0; j < n; j++)
            f = iv_add(f, iv_mul(C->g[(size_t)T->out[i] * n + j], iv_sub(X[j], iv_pt(C->xs[j]))));
        if (!(f.lo >= -tol && f.hi <= tol)) return false;
    }
    return true;
}

/* A tight box around a polished root x: x +- (2 |Newton step| + a few ulps). */
static bool tight_box(Ctx* C, const double* x, Iv* Xt) {
    int n = C->n;
    bool have = tp_eval_pt(C->T, x, C->pv, C->pg) && newton_step(C);
    for (int j = 0; j < n; j++) {
        double r = MIN_ULPS * ulp_of(x[j]) + (have ? 2.0 * fabs(C->step[j]) : 0.0);
        if (!isfinite(r)) return false;
        Xt[j] = ivx(dn(x[j] - r), up(x[j] + r));
    }
    return true;
}

/* A root certified unique in K (rows C->rows): polish, tighten the
 * certificate, check every other equation and the constraints, record. */
static void accept_root(Ctx* C, const Iv* K, RootSet* R) {
    int n = C->n;
    const Tape* T = C->T;
    double* x = C->xr;
    int* rows = malloc((size_t)n * sizeof(int));
    Iv* box = malloc((size_t)n * sizeof(Iv));
    memcpy(rows, C->rows, (size_t)n * sizeof(int));
    memcpy(box, K, (size_t)n * sizeof(Iv));
    for (int j = 0; j < n; j++) x[j] = iv_mid(K[j]);
    newton(C, x);
    for (int j = 0; j < n; j++)
        if (!(x[j] >= K[j].lo && x[j] <= K[j].hi)) { for (int i = 0; i < n; i++) x[i] = iv_mid(K[i]); break; }
    /* tighten: Krawczyk on a box of the size of the Newton correction */
    if (tight_box(C, x, C->Xt) && krawczyk_box(C, C->Xt, C->K2) == KR_UNIQUE) {
        memcpy(box, C->K2, (size_t)n * sizeof(Iv));
        memcpy(rows, C->rows, (size_t)n * sizeof(int));
    }
    for (int j = 0; j < n; j++)
        if (!(x[j] >= box[j].lo && x[j] <= box[j].hi)) x[j] = iv_mid(box[j]);
    /* every equation outside the square subset, and every constraint, must be
     * consistent with a root in the certified box */
    tp_eval_iv(T, box, C->v, NULL, NULL, false);
    bool ok = !infeasible(C);
    for (int i = 0; i < C->m && ok; i++) {
        bool in = false;
        for (int j = 0; j < n; j++) if (rows[j] == i) in = true;
        if (!in && !iv_has0(C->v[T->out[i]])) ok = false;
    }
    if (ok) {
        /* a coordinate whose certified range holds 0 is 0 when the residual
         * stays at the rounding level there */
        for (int j = 0; j < n; j++) {
            if (x[j] == 0.0 || !(box[j].lo <= 0.0 && box[j].hi >= 0.0)) continue;
            double keep = x[j];
            double r0 = resid_max(C, x);
            x[j] = 0.0;
            if (!(resid_max(C, x) <= r0) && !roundoff_zero(C, x)) x[j] = keep;
        }
        rs_push(R, x, box, rows);
    }
    free(rows); free(box);
}

/* Epsilon-inflation (Rump): from a small undecided box X, Newton from its
 * midpoint, and the Krawczyk test on the hull of X and a ball around the
 * Newton point.  A root on a face of every box that holds it (a bisection
 * plane through the root) is never interior to one of them; the inflated box
 * holds it in its interior.  True with the certificate in K when the inflated
 * box holds exactly one root.
 *
 * *attracted says whether Newton from the box settled within a few box widths
 * on a zero within roundoff: when the test fails, the signature of a singular
 * root (a multiple root, or the cusp-like (0, 0) of Sin[x] == y,
 * Sin[y] == x, where no box around the root can be proven); the box goes to the
 * cluster stage instead of being subdivided to the minimal width. */
/* The radius of the roundoff blob of a zero x (F zero within roundoff at x):
 * how far one can move from x along the flattest direction of F -- the
 * smallest right singular vector of J(x), by inverse iteration on J^T J --
 * and still find F zero within roundoff, found by doubling from a few ulps.
 * A few ulps at a well-conditioned root; at a singular one the size of the
 * region no evaluation in doubles can tell from the root (about 1e-7 along
 * the diagonal for the triple zero (0, 0) of Sin[x] == y, Sin[y] == x). */
static double blob_radius(Ctx* C, const double* x) {
    int n = C->n, m = C->m;
    double* v = C->step;                     /* the direction */
    double* xs = C->xs;
    for (int j = 0; j < n; j++) v[j] = 1.0;
    if (n > 1 && tp_eval_pt(C->T, x, C->pv, C->pg)) {
        double tr = 0.0;
        for (int a = 0; a < n; a++)
            for (int b = 0; b < n; b++) {
                double t = 0.0;
                for (int i = 0; i < m; i++)
                    t += C->pg[(size_t)C->T->out[i] * n + a] * C->pg[(size_t)C->T->out[i] * n + b];
                C->J[a * n + b] = t;
                if (a == b) tr += t;
            }
        for (int a = 0; a < n; a++) C->J[a * n + a] += DBL_EPSILON * tr + DBL_MIN;
        if (mat_inverse(C, C->J, C->Y))
            for (int it = 0; it < 2 * n + 2; it++) {     /* converges like (s_min / s_next)^it */
                double mx = 0.0;
                for (int a = 0; a < n; a++) {
                    double t = 0.0;
                    for (int b = 0; b < n; b++) t += C->Y[a * n + b] * v[b];
                    C->F[a] = t;
                    mx = fmax(mx, fabs(t));
                }
                if (!(mx > 0.0) || !isfinite(mx)) break;
                for (int a = 0; a < n; a++) v[a] = C->F[a] / mx;
            }
    }
    double t = DBL_MIN;
    for (int j = 0; j < n; j++) t = fmax(t, MIN_ULPS * ulp_of(x[j]));
    for (; t < DBL_MAX / 4.0; t *= 2.0) {
        bool zero = true;
        for (int sgn = -1; sgn <= 1 && zero; sgn += 2) {
            for (int j = 0; j < n; j++) xs[j] = x[j] + sgn * t * v[j];
            zero = roundoff_zero(C, xs);
        }
        if (!zero) break;
    }
    return t;
}

/* Levenberg-Marquardt from x, each step at most `rad` long in every
 * coordinate.  A short step follows J^T F, the normal of the zero set, so it
 * reaches the zero within roundoff nearest x, where Newton next to a singular
 * root slides along the zero set instead.  True with x moved there. */
static bool project_zero(Ctx* C, double* x, double rad) {
    int n = C->n, m = C->m;
    const Tape* T = C->T;
    double* g = malloc((size_t)n * sizeof(double));
    double* d = malloc((size_t)n * sizeof(double));
    double* xt = malloc((size_t)n * sizeof(double));
    double* A = malloc((size_t)n * (size_t)n * sizeof(double));
    double* Al = malloc((size_t)n * (size_t)n * sizeof(double));
    double* Y = malloc((size_t)n * (size_t)n * sizeof(double));
    bool ok = false;
    for (int it = 0; it < NEWTON_MAX; it++) {
        if (roundoff_zero(C, x)) { ok = true; break; }     /* fills pv, pg */
        double r0 = 0.0, tr = 0.0;
        for (int i = 0; i < m; i++) r0 = hypot(r0, C->pv[T->out[i]]);
        for (int a = 0; a < n; a++) {
            g[a] = 0.0;
            for (int i = 0; i < m; i++) g[a] += C->pg[(size_t)T->out[i] * n + a] * C->pv[T->out[i]];
            for (int b = 0; b < n; b++) {
                double t = 0.0;
                for (int i = 0; i < m; i++)
                    t += C->pg[(size_t)T->out[i] * n + a] * C->pg[(size_t)T->out[i] * n + b];
                A[a * n + b] = t;
            }
            tr += A[a * n + a];
        }
        if (!(tr > 0.0) || !isfinite(tr) || !isfinite(r0)) break;
        bool moved = false;
        for (double lam = DBL_EPSILON * tr; lam < DBL_MAX / 16.0 && !moved; lam *= 4.0) {
            memcpy(Al, A, (size_t)n * (size_t)n * sizeof(double));
            for (int a = 0; a < n; a++) Al[a * n + a] += lam;
            if (!mat_inverse(C, Al, Y)) continue;
            double len = 0.0;
            for (int a = 0; a < n; a++) {
                d[a] = 0.0;
                for (int b = 0; b < n; b++) d[a] += Y[a * n + b] * g[b];
                len = fmax(len, fabs(d[a]));
            }
            if (!(len <= rad)) continue;
            if (len == 0.0) break;
            for (int a = 0; a < n; a++) xt[a] = x[a] - d[a];
            if (resid_norm(C, xt) < r0) { memcpy(x, xt, (size_t)n * sizeof(double)); moved = true; }
        }
        if (!moved) break;
    }
    free(g); free(d); free(xt); free(A); free(Al); free(Y);
    return ok;
}

/* Epsilon-inflation (Rump): from a small undecided box X, Newton from its
 * midpoint, and the Krawczyk test on the hull of X and a ball around the
 * Newton point.  A root on a face of every box that holds it (a bisection
 * plane through the root) is never interior to one of them; the inflated box
 * holds it in its interior.  True with the certificate in K when the inflated
 * box holds exactly one root.
 *
 * *attracted says whether Newton from the box settled on a zero within
 * roundoff whose roundoff blob reaches the box: when the test fails, the box
 * lies where doubles cannot tell F from 0 near a singular root (a multiple
 * root, or the cusp-like (0, 0) of Sin[x] == y, Sin[y] == x, where no box
 * around the root can be proven, and boxes along the blob would be split to
 * the last ulp forever); it goes to the cluster stage instead. */
static bool try_inflation(Ctx* C, const Iv* X, Iv* K, bool* attracted) {
    int n = C->n;
    double* x = C->xr;
    *attracted = false;
    for (int j = 0; j < n; j++) x[j] = iv_mid(X[j]);
    if (!newton(C, x)) return false;
    double dist = 0.0, wmax = 0.0;
    bool near = true;
    for (int j = 0; j < n; j++) wmax = fmax(wmax, iv_wid(X[j]));
    /* near: within a few box widths -- the widest side's, not each side's
     * own: a side next to 0 is split to widths far below the absolute
     * accuracy of any zero there (ulps of 1e-16 are 1e-32), and a root on
     * the bisection plane x == 0 was never tried (issue #318: the root
     * {0, 0, Log[8]} of E^x + E^y + E^z == 10 && x + y + z == Log[8] && x == y
     * tiled the plane with minimal boxes) */
    for (int j = 0; j < n; j++) {
        double dj = fabs(x[j] - iv_mid(X[j]));
        dist = fmax(dist, dj);
        if (!(dj <= 8.0 * wmax)) near = false;
    }
    if (roundoff_zero(C, x)) {
        if (near) *attracted = true;
        else {
            double* keep = malloc((size_t)n * sizeof(double));
            memcpy(keep, x, (size_t)n * sizeof(double));
            *attracted = dist <= blob_radius(C, keep) + 8.0 * wmax;
            /* the blob of a root of high contact order is curved (the
             * order-4 contact of Cos[x] == y with the unit circle at (0, 1)
             * is roundoff-zero along y ~ 1 - x^2/2 for |x| up to ~1e-4) and
             * a straight radius misses most of it: a box next to a zero
             * within roundoff -- found by short steps along the normal of
             * the zero set -- lies in the blob too (issue #318) */
            if (!*attracted) {
                double* mid = malloc((size_t)n * sizeof(double));
                for (int j = 0; j < n; j++) mid[j] = iv_mid(X[j]);
                if (project_zero(C, mid, wmax)) {
                    *attracted = true;
                    for (int j = 0; j < n; j++)
                        if (!(fabs(mid[j] - iv_mid(X[j])) <= 8.0 * wmax)) *attracted = false;
                }
                free(mid);
            }
            memcpy(x, keep, (size_t)n * sizeof(double));
            free(keep);
        }
    }
    if (!near) return false;
    /* the ball: a quarter of the box's widest side in the compact metric
     * (relative to max(1, |x|)) on every side, so a side pruned to a point --
     * or to the denormals around a root at 0 -- has room for K */
    double rel = 0.0;
    for (int j = 0; j < n; j++) rel = fmax(rel, iv_wid(X[j]) / fmax(1.0, fabs(x[j])));
    for (int j = 0; j < n; j++) {
        double sc = fmax(1.0, fabs(x[j]));
        double d = fmax(0.25 * fmax(iv_wid(X[j]), rel * sc), MIN_ULPS * ulp_of(sc));
        C->Yb[j] = ivx(dn(fmin(X[j].lo, x[j]) - d), up(fmax(X[j].hi, x[j]) + d));
    }
    return krawczyk_box(C, C->Yb, K) == KR_UNIQUE;
}

/* The affine form a x_k + b of a tape node in a single variable, for the
 * initial box: a constraint 1/100 < x becomes the side [1/100, ...]. */
typedef struct { bool ok; int var; double a, b; } Aff;

/* Contract box X0 by the constraints that are affine in one variable.
 * Rounding in a and b is covered by widening the bound by a few ulps of the
 * terms: the box only has to contain the feasible set (the constraint is
 * still tested on every box and on every root). */
static bool contract_box(const Tape* T, Iv* X) {
    if (T->nq == 0) return true;
    Aff* f = malloc((size_t)(T->nn ? T->nn : 1) * sizeof(Aff));
    for (int i = 0; i < T->nn; i++) {
        const Node* x = &T->nd[i];
        Aff r = { false, -1, 0.0, 0.0 };
        Aff A = x->a >= 0 ? f[x->a] : r, B = x->b >= 0 ? f[x->b] : r;
        switch (x->op) {
        case OP_CONST: r.ok = true; r.b = x->c; break;
        case OP_VAR: r.ok = true; r.var = x->k; r.a = 1.0; break;
        case OP_ADD: case OP_SUB:
            if (A.ok && B.ok && (A.var < 0 || B.var < 0 || A.var == B.var)) {
                double s = x->op == OP_ADD ? 1.0 : -1.0;
                r.ok = true; r.var = A.var >= 0 ? A.var : B.var;
                r.a = A.a + s * B.a; r.b = A.b + s * B.b;
            }
            break;
        case OP_NEG: if (A.ok) { r = A; r.a = -A.a; r.b = -A.b; } break;
        case OP_MUL:
            if (A.ok && B.ok && (A.var < 0 || B.var < 0)) {
                double c = A.var < 0 ? A.b : B.b;
                Aff o = A.var < 0 ? B : A;
                r.ok = true; r.var = o.var; r.a = c * o.a; r.b = c * o.b;
            }
            break;
        case OP_DIV:
            if (A.ok && B.ok && B.var < 0 && B.b != 0.0) { r = A; r.a = A.a / B.b; r.b = A.b / B.b; }
            break;
        default: break;
        }
        if (r.ok && !(isfinite(r.a) && isfinite(r.b))) r.ok = false;
        f[i] = r;
    }
    bool nonempty = true;
    for (int k = 0; k < T->nq; k++) {
        Aff g = f[T->cout[k]];
        if (!g.ok || g.var < 0 || g.a == 0.0) continue;
        double bnd = -g.b / g.a;
        double slack = 16.0 * (ulp_of(bnd) + ulp_of(g.b / g.a));
        if (g.a > 0.0) X[g.var].lo = fmax(X[g.var].lo, dn(bnd - slack));
        else           X[g.var].hi = fmin(X[g.var].hi, up(bnd + slack));
        if (X[g.var].lo > X[g.var].hi) nonempty = false;
    }
    free(f);
    return nonempty;
}

/* Deadline and memory poll. */
/* The box budget of the running nsolve_bnp_reals (BnpOpts.max_boxes): the
 * boxes still allowed, or -1 for none; set on every entry, so a
 * TimeConstrained unwind out of an earlier call leaves nothing behind. */
static long g_box_budget = -1;
static bool g_box_budget_hit = false;

static bool search_stop(long* count) {
    if (g_box_budget >= 0) {
        if (g_box_budget == 0) { g_box_budget_hit = true; return true; }
        g_box_budget--;
    }
    if ((++*count & 255) != 0) return false;
    return tc_deadline_passed() || MTH_CF_POLL_DUE();
}

/* The widest side (compact width) among the splittable ones, preferring a
 * side at the boundary of the compactified line; -1 when none. */
static int split_side(const Iv* X, int n, bool prefer_boundary) {
    int best = -1, bestb = -1;
    double bw = -1.0, bwb = -1.0;
    for (int i = 0; i < n; i++) {
        if (side_minimal(X[i])) continue;
        double w = t_width(X[i]);
        if (w > bw) { bw = w; best = i; }
        if (prefer_boundary && (X[i].hi >= DBL_MAX || X[i].lo <= -DBL_MAX) && w > bwb) { bwb = w; bestb = i; }
    }
    return bestb >= 0 ? bestb : best;
}

/* distance of a box from the origin in the compact coordinate */
static double t_dist(const Iv* X, int n) {
    double d = 0.0;
    for (int i = 0; i < n; i++) {
        double lo = asinh(X[i].lo), hi = asinh(X[i].hi);
        double di = (lo <= 0.0 && hi >= 0.0) ? 0.0 : fmin(fabs(lo), fabs(hi));
        d = fmax(d, di);
    }
    return d;
}
static int t_dist_n;
static int cmp_far_first(const void* a, const void* b) {
    double da = t_dist((const Iv*)a, t_dist_n), db = t_dist((const Iv*)b, t_dist_n);
    return da < db ? 1 : da > db ? -1 : 0;
}

static const Iv* g_sweep_boxes;
static int g_sweep_n;
static int cmp_box_lo(const void* a, const void* b) {
    double x = g_sweep_boxes[*(const size_t*)a * (size_t)g_sweep_n].lo;
    double y = g_sweep_boxes[*(const size_t*)b * (size_t)g_sweep_n].lo;
    return x < y ? -1 : x > y ? 1 : 0;
}

/* Merge undecided boxes into clusters (boxes that touch, closed), with a
 * representative point each (Newton from the hull's centre). */
static void make_clusters(Ctx* C, const BoxStack* U, ClusterSet* CL) {
    int n = C->n;
    size_t nu = U->n;
    if (nu == 0) return;
    int* lab = malloc(nu * sizeof(int));
    for (size_t i = 0; i < nu; i++) lab[i] = (int)i;
    /* sweep in the order of the first coordinate: a pair can touch only while
     * the later box starts before the earlier one ends */
    size_t* ord = malloc(nu * sizeof(size_t));
    for (size_t i = 0; i < nu; i++) ord[i] = i;
    g_sweep_boxes = U->b; g_sweep_n = n;
    qsort(ord, nu, sizeof(size_t), cmp_box_lo);
    for (size_t oi = 0; oi < nu; oi++)
        for (size_t oj = oi + 1; oj < nu; oj++) {
            size_t i = ord[oi], j = ord[oj];
            const Iv* a = U->b + i * (size_t)n;
            const Iv* b = U->b + j * (size_t)n;
            if (b[0].lo > a[0].hi) break;
            bool touch = true;
            for (int d = 0; d < n && touch; d++)
                if (a[d].hi < b[d].lo || b[d].hi < a[d].lo) touch = false;
            if (touch) {
                int la = lab[i], lb = lab[j];
                while (lab[la] != la) la = lab[la];
                while (lab[lb] != lb) lb = lab[lb];
                if (la != lb) lab[lb] = la;
            }
        }
    free(ord);
    /* hulls by label, in one pass */
    Iv* hull = malloc(nu * (size_t)n * sizeof(Iv));
    for (size_t i = 0; i < nu; i++) {
        int r = (int)i;
        while (lab[r] != r) r = lab[r];
        lab[i] = r;
    }
    for (size_t i = 0; i < nu * (size_t)n; i++) hull[i] = IV_EMPTY;
    for (size_t j = 0; j < nu; j++)
        for (int d = 0; d < n; d++)
            hull[(size_t)lab[j] * n + d] = iv_hull(hull[(size_t)lab[j] * n + d], U->b[j * (size_t)n + d]);
    double* p = malloc((size_t)n * sizeof(double));
    for (size_t i = 0; i < nu; i++) {
        if (lab[i] != (int)i) continue;
        for (int d = 0; d < n; d++) C->H[d] = hull[i * (size_t)n + d];
        for (int d = 0; d < n; d++) { C->H[d].pos = C->H[d].neg = C->H[d].lg = false; p[d] = iv_mid(C->H[d]); }
        double* q = C->xs;
        memcpy(q, p, (size_t)n * sizeof(double));
        if (newton(C, q)) {
            bool in = true;
            for (int d = 0; d < n; d++)
                if (!(fabs(q[d] - p[d]) <= iv_wid(C->H[d]) + MIN_ULPS * ulp_of(p[d]))) in = false;
            if (in) memcpy(p, q, (size_t)n * sizeof(double));
        }
        cs_push(CL, C->H, p);
    }
    free(p);
    free(hull);
    free(lab);
}

/*
 * The search over X0.  Phase 1 surveys for unbounded oscillation: a box that
 * is not excluded and has a circular function whose argument reaches
 * +-Infinity (at the compactification boundary, or at a pole of the argument
 * inside the box) is split -- boundary sides first -- until it is excluded,
 * free of the oscillation (deferred to phase 2), or cannot be split (the
 * oscillation reaches the region's boundary: BNP_INFINITE).  Phase 2 is
 * branch-and-prune to completion over the deferred boxes.  Undecided boxes
 * become clusters for the driver.
 */
static BnpStatus bnp_search(const Tape* T, const Iv* X0, long max_roots,
                            RootSet* R, ClusterSet* CL, Iv* where) {
    int n = T->n;
    Ctx C;
    ctx_init(&C, T);
    BoxStack S1 = { NULL, 0, 0, n }, S2 = { NULL, 0, 0, n }, U = { NULL, 0, 0, n };
    Iv* X = malloc((size_t)n * sizeof(Iv));
    memcpy(X, X0, (size_t)n * sizeof(Iv));
    BnpStatus st = BNP_OK;
    long polls = 0;
    EvalInfo info;

    if (contract_box(T, X)) bs_push(&S1, X);

    /* phase 1 */
    while (S1.n > 0 && st == BNP_OK) {
        S1.n--;
        memcpy(X, S1.b + S1.n * (size_t)n, (size_t)n * sizeof(Iv));
        if (search_stop(&polls)) { st = BNP_TIMEOUT; break; }
        tp_eval_iv(T, X, C.v, C.g, &info, false);
        if (excluded(&C, X, info.clipped)) continue;
        bool osc = info.osc, alias = info.alias;
        if (!osc && touches_boundary(X, n)) {
            EvalInfo i2;
            tp_eval_iv(T, X, C.v2, NULL, &i2, true);
            osc = i2.osc;
            alias = i2.alias;
        }
        if (!osc) { bs_push(&S2, X); continue; }
        /* a box where a circular function aliases on all of it is split
         * only while some side spans more than a factor of 2: that may still
         * exclude it through the other equations, while splitting the
         * aliasing argument itself never resolves anything (Tan[x] == x on
         * [2^54, 2^55] would be split to the last ulp) */
        if (alias) {
            double tw = 0.0;
            for (int i = 0; i < n; i++) tw = fmax(tw, t_width(X[i]));
            alias = !(tw > M_LN2);
        }
        /* ... unless the aliasing term is too small to make roots: Krawczyk
         * still decides the box (x == 10^200 + Sin[x]/10^300) */
        if (alias && !info.clipped) {
            tp_eval_iv(T, X, C.v, C.g, &info, false);
            rows_from_mid(&C);
            KrResult kr = krawczyk(&C, X, C.K);
            if (kr == KR_EMPTY) continue;
            if (kr == KR_UNIQUE) { accept_root(&C, C.K, R); continue; }
        }
        int d = alias ? -1 : split_side(X, n, true);
        if (d < 0) {
            if (max_roots >= 0) continue;      /* asked for some roots only: skip it */
            if (where) memcpy(where, X, (size_t)n * sizeof(Iv));
            st = BNP_INFINITE;
            break;
        }
        double s = split_point(X[d]);
        memcpy(C.X1, X, (size_t)n * sizeof(Iv));
        memcpy(C.X2, X, (size_t)n * sizeof(Iv));
        C.X1[d].hi = s; C.X2[d].lo = s;
        bs_push(&S1, C.X2);
        bs_push(&S1, C.X1);
    }
    bs_free(&S1);

    /* phase 2: nearest boxes first (they are popped from the end) */
    if (st == BNP_OK && S2.n > 1) {
        t_dist_n = n;
        qsort(S2.b, S2.n, (size_t)n * sizeof(Iv), cmp_far_first);
    }
    while (S2.n > 0 && st == BNP_OK) {
        if (max_roots >= 0 && (long)R->cnt >= max_roots) break;
        S2.n--;
        memcpy(X, S2.b + S2.n * (size_t)n, (size_t)n * sizeof(Iv));
        bool zb = false;
        for (;;) {
            if (search_stop(&polls)) { st = BNP_TIMEOUT; break; }
            tp_eval_iv(T, X, C.v, C.g, &info, false);
            if (excluded(&C, X, info.clipped)) goto next_box;
            if (!info.clipped) {
                rows_from_mid(&C);
                KrResult kr = krawczyk(&C, X, C.K);
                if (kr == KR_EMPTY) goto next_box;
                if (kr == KR_UNIQUE) { accept_root(&C, C.K, R); goto next_box; }
                if (kr == KR_PRUNED) {
                    bool shrunk = false;
                    for (int i = 0; i < n; i++)
                        if (iv_wid(C.K[i]) < 0.7 * iv_wid(X[i])) shrunk = true;
                    memcpy(X, C.K, (size_t)n * sizeof(Iv));
                    if (shrunk) continue;
                    tp_eval_iv(T, X, C.v, C.g, &info, false);
                    if (excluded(&C, X, info.clipped)) goto next_box;
                }
                zb = !info.clipped && zero_box(&C, X);
            }
            break;
        }
        if (st != BNP_OK) break;
        if (box_small(X, n)) {
            bool attracted;
            if (try_inflation(&C, X, C.K, &attracted)) { accept_root(&C, C.K, R); continue; }
            if (attracted) { bs_push(&U, X); continue; }
        }
        if (zb) { bs_push(&U, X); continue; }
        if (box_minimal(X, n)) { bs_push(&U, X); continue; }
        {
            int d = split_side(X, n, false);
            double s = split_point(X[d]);
            memcpy(C.X1, X, (size_t)n * sizeof(Iv));
            memcpy(C.X2, X, (size_t)n * sizeof(Iv));
            C.X1[d].hi = s; C.X2[d].lo = s;
            bs_push(&S2, C.X2);
            bs_push(&S2, C.X1);
        }
        continue;
next_box:;
    }
    bs_free(&S2);

    if (st == BNP_OK && !(max_roots >= 0 && (long)R->cnt >= max_roots)) make_clusters(&C, &U, CL);
    bs_free(&U);
    free(X);
    ctx_free(&C);
    return st;
}

/* ------------------------------------------------------------------ */
/*  6. The driver                                                     */
/* ------------------------------------------------------------------ */

/* A system: owned residuals, variables and constraints. */
typedef struct {
    Expr** res; size_t m;
    Expr** vars; size_t n;
    Expr** ineq; bool* strict; size_t nq;
} Sys;

static void sys_free(Sys* S) {
    for (size_t i = 0; i < S->m; i++) expr_free(S->res[i]);
    for (size_t i = 0; i < S->n; i++) expr_free(S->vars[i]);
    for (size_t i = 0; i < S->nq; i++) expr_free(S->ineq[i]);
    free(S->res); free(S->vars); free(S->ineq); free(S->strict);
    memset(S, 0, sizeof *S);
}

static Expr** copy_exprs(Expr* const* a, size_t k, size_t extra) {
    Expr** r = malloc((k + extra + 1) * sizeof(Expr*));
    for (size_t i = 0; i < k; i++) r[i] = expr_copy(a[i]);
    return r;
}

/* Roots found: point and certified box (n each), and the polishing system. */
typedef struct { double* x; Iv* box; Expr** polish; size_t n, cnt, cap; } Found;

static void found_push(Found* F, const double* x, const Iv* box, Expr* polish) {
    if (F->cnt == F->cap) {
        F->cap = F->cap ? 2 * F->cap : 16;
        F->x = realloc(F->x, F->cap * F->n * sizeof(double));
        F->box = realloc(F->box, F->cap * F->n * sizeof(Iv));
        F->polish = realloc(F->polish, F->cap * sizeof(Expr*));
    }
    memcpy(F->x + F->cnt * F->n, x, F->n * sizeof(double));
    memcpy(F->box + F->cnt * F->n, box, F->n * sizeof(Iv));
    F->polish[F->cnt] = polish;
    F->cnt++;
}
static void found_free(Found* F) {
    for (size_t i = 0; i < F->cnt; i++) if (F->polish[i]) expr_free(F->polish[i]);
    free(F->x); free(F->box); free(F->polish);
    memset(F, 0, sizeof *F);
}

static Expr* mk_list(Expr** a, size_t k) {
    return expr_new_function(expr_new_symbol(SYM_List), a, k);
}

/* {eqs, vars, start}: the rows of S at the point x */
static Expr* polish_expr(const Sys* S, const int* rows, const double* x) {
    size_t n = S->n;
    Expr** e = malloc(n * sizeof(Expr*));
    Expr** v = malloc(n * sizeof(Expr*));
    Expr** s = malloc(n * sizeof(Expr*));
    for (size_t j = 0; j < n; j++) {
        e[j] = expr_copy(S->res[rows[j]]);
        v[j] = expr_copy(S->vars[j]);
        s[j] = expr_new_real(x[j] + 0.0);
    }
    Expr* r = mk_list((Expr*[]){ mk_list(e, n), mk_list(v, n), mk_list(s, n) }, 3);
    free(e); free(v); free(s);
    return r;
}

static bool x_in_box(const double* x, const Iv* b, size_t n) {
    for (size_t j = 0; j < n; j++) {
        double u = ulp_of(fmax(fabs(b[j].lo), fabs(b[j].hi)));
        if (!(x[j] >= b[j].lo - u && x[j] <= b[j].hi + u)) return false;
    }
    return true;
}

/* sort order of Found entries */
static const Found* g_sort_found;
static int cmp_found(const void* a, const void* b) {
    size_t i = *(const size_t*)a, j = *(const size_t*)b, n = g_sort_found->n;
    const double* x = g_sort_found->x + i * n;
    const double* y = g_sort_found->x + j * n;
    for (size_t d = 0; d < n; d++) if (x[d] != y[d]) return x[d] < y[d] ? -1 : 1;
    return i < j ? -1 : i > j ? 1 : 0;
}

/* Remove duplicates (one root in the other's certified box) and sort. */
static void found_tidy(Found* F) {
    size_t c = F->cnt, n = F->n;
    if (c == 0) return;
    size_t* idx = malloc(c * sizeof(size_t));
    for (size_t i = 0; i < c; i++) idx[i] = i;
    g_sort_found = F;
    qsort(idx, c, sizeof(size_t), cmp_found);
    bool* dead = calloc(c, sizeof(bool));
    for (size_t a = 0; a < c; a++) {
        size_t i = idx[a];
        if (dead[i]) continue;
        for (size_t b = a + 1; b < c; b++) {
            size_t j = idx[b];
            /* sorted by the first coordinate: past the box, no more overlap */
            double reach = fmax(F->box[i * n].hi, F->x[i * n]);
            if (F->x[j * n] > reach && F->box[j * n].lo > reach) break;
            if (dead[j]) continue;
            if (x_in_box(F->x + j * n, F->box + i * n, n) || x_in_box(F->x + i * n, F->box + j * n, n))
                dead[j] = true;
        }
    }
    Found G = { NULL, NULL, NULL, n, 0, 0 };
    for (size_t a = 0; a < c; a++) {
        size_t i = idx[a];
        if (dead[i]) { if (F->polish[i]) expr_free(F->polish[i]); continue; }
        found_push(&G, F->x + i * n, F->box + i * n, F->polish[i]);
    }
    free(F->x); free(F->box); free(F->polish);
    *F = G;
    free(idx); free(dead);
}

static BnpStatus solve_system(const Sys* S, const Iv* X0, long max_roots, int depth,
                              Found* out, Expr** where);

static Iv* whole_box(size_t n) {
    Iv* X = malloc((n ? n : 1) * sizeof(Iv));
    for (size_t j = 0; j < n; j++) X[j] = ivx(-DBL_MAX, DBL_MAX);
    return X;
}

/* The hull inflated on each side by the largest of the hull's widths,
 * measured relative to max(1, |x|) per coordinate (the compact metric), so a
 * side the pruning collapsed to a point gets room for a Krawczyk image too. */
static void inflate(const Iv* H, Iv* B, size_t n) {
    double rel = 0.0;
    for (size_t j = 0; j < n; j++)
        rel = fmax(rel, iv_wid(H[j]) / fmax(1.0, fmax(fabs(H[j].lo), fabs(H[j].hi))));
    for (size_t j = 0; j < n; j++) {
        double sc = fmax(1.0, fmax(fabs(H[j].lo), fabs(H[j].hi)));
        double w = fmax(fmax(iv_wid(H[j]), rel * sc), MIN_ULPS * ulp_of(sc));
        B[j] = ivx(fmax(-DBL_MAX, dn(H[j].lo - w)), fmin(DBL_MAX, up(H[j].hi + w)));
    }
}

static Expr* differentiate(Expr* f, Expr* x) {
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_D),
                         (Expr*[]){ expr_copy(f), expr_copy(x) }, 2));
}

/* f on the point x (1 variable), as an enclosure; EMPTY off the domain. */
static Iv point_value(const Tape* T, double x) {
    Iv* v = malloc((size_t)(T->nn ? T->nn : 1) * sizeof(Iv));
    Iv P = iv_pt(x);
    tp_eval_iv(T, &P, v, NULL, NULL, false);
    Iv r = v[T->out[0]];
    free(v);
    return r;
}
static Iv range_value(const Tape* T, double lo, double hi) {
    Iv* v = malloc((size_t)(T->nn ? T->nn : 1) * sizeof(Iv));
    Iv P = ivx(lo, hi);
    tp_eval_iv(T, &P, v, NULL, NULL, false);
    Iv r = v[T->out[0]];
    free(v);
    return r;
}

/* the sign of the tape's residual at a: +1, -1, 0 (the enclosure holds 0),
 * 2 (off the domain) */
static int sign_at(const Tape* T, double a) {
    Iv v = point_value(T, a);
    if (iv_is_empty(v)) return 2;
    if (sp(v)) return 1;
    if (sn(v)) return -1;
    return 0;
}

/* from `out` (off the domain) towards `in` (on it): the domain's edge */
static double domain_edge(const Tape* T, double in, double out) {
    for (;;) {
        double m = 0.5 * in + 0.5 * out;
        if (m == in || m == out) break;
        if (sign_at(T, m) == 2) out = m; else in = m;
    }
    return in;
}

/* A point of the derivative hierarchy in one variable: a root of f^(j) with
 * its bracket, and the level at which it was found as a sign change (its
 * simple-root level, for polishing). */
typedef struct { double x, lo, hi; int origin; } CritPt;

static int crit_cmp(const void* a, const void* b) {
    double x = ((const CritPt*)a)->x, y = ((const CritPt*)b)->x;
    return x < y ? -1 : x > y ? 1 : 0;
}

/* The root of a strict sign change of the residual on [a, b] (sign sa at a):
 * bisection to the first midpoint whose enclosure holds 0, or to adjacent
 * doubles.  A bracket holding 0 where the residual vanishes gives 0. */
static CritPt bisect_root(const Tape* T, double a, double b, int sa, int origin) {
    CritPt r = { 0.0, a, b, origin };
    for (;;) {
        double m = 0.5 * a + 0.5 * b;
        if (m == a || m == b) { r.x = m; break; }
        int s = sign_at(T, m);
        if (s == 0 || s == 2) { r.x = m; break; }
        if (s == sa) a = m; else b = m;
    }
    r.lo = a; r.hi = b;
    if (a <= 0.0 && b >= 0.0 && r.x != 0.0 && sign_at(T, 0.0) == 0) r.x = 0.0;
    return r;
}

static void crit_push(CritPt** P, size_t* n, size_t* cap, CritPt c) {
    if (*n == *cap) { *cap = *cap ? 2 * *cap : 8; *P = realloc(*P, *cap * sizeof(CritPt)); }
    (*P)[(*n)++] = c;
}

/* Every root of the one-variable residual f in the interval H, by the
 * derivative hierarchy (appended to `out`, n = 1).
 *
 * Rolle: when f^(K) has no zero on H, f^(K-1) is strictly monotone there.
 * Going down, the roots of f^(j+1) cut H into pieces on which f^(j) is
 * strictly monotone: a piece holds one root of f^(j) when the signs at its
 * ends are opposite (found by bisection, to the last bit), none when they
 * agree or when an end is itself a root of f^(j); a root of f^(j+1) is a root
 * of f^(j) as well when f^(j)'s enclosure over its bracket holds 0 (a multiple
 * root, located where the simple root of the higher derivative is: Sin[x] == 1
 * is located at the root of Cos, to full precision).  The result is complete
 * for H: a cluster with no root (a near-tangency, the roundoff blob of a
 * nearby multiple root) is certified empty.
 *
 * H is first cut to f's domain (an end off the domain moves to the edge), and
 * an f whose enclosure over H excludes 0 needs no derivative.  A derivative
 * unbounded on H (a pole or a log at the edge) ends the hierarchy: no higher
 * one is bounded either. */
static BnpStatus roots_1d(Expr* f, Expr* const* vars, Iv H, Found* out) {
    Expr* x = vars[0];
    Expr** d = malloc((DERIV_MAX + 2) * sizeof(Expr*));
    Tape* T = malloc((DERIV_MAX + 2) * sizeof(Tape));
    int nd = 0, K = -1;
    BnpStatus st = BNP_UNRESOLVED;
    d[0] = expr_copy(f);
    if (tp_build(&T[0], &d[0], 1, vars, 1, NULL, NULL, 0)) nd = 1;
    else { tp_free(&T[0]); expr_free(d[0]); }
    if (nd == 1) {
        /* cut H to the domain */
        bool lo_off = sign_at(&T[0], H.lo) == 2, hi_off = sign_at(&T[0], H.hi) == 2;
        if (lo_off && hi_off) {
            if (iv_is_empty(range_value(&T[0], H.lo, H.hi))) st = BNP_OK;
            K = 0;                                /* nothing more to try */
        } else {
            if (lo_off) H.lo = domain_edge(&T[0], H.hi, H.lo);
            if (hi_off) H.hi = domain_edge(&T[0], H.lo, H.hi);
            Iv e = range_value(&T[0], H.lo, H.hi);
            if (iv_is_empty(e) || !iv_has0(e)) { st = BNP_OK; K = 0; }
        }
    }
    for (int k = 1; K < 0 && nd == k && k <= DERIV_MAX; k++) {
        d[k] = differentiate(d[k - 1], x);
        if (tc_deadline_passed()) { expr_free(d[k]); st = BNP_TIMEOUT; break; }
        if (d[k]->type == EXPR_INTEGER && d[k]->data.integer == 0) { expr_free(d[k]); break; }
        if (!tp_build(&T[k], &d[k], 1, vars, 1, NULL, NULL, 0)) { tp_free(&T[k]); expr_free(d[k]); break; }
        nd = k + 1;
        Iv e = range_value(&T[k], H.lo, H.hi);
        if (iv_is_empty(e)) break;
        if (sp(e) || sn(e)) { K = k; break; }
        if (!iv_finite(e)) break;
    }
    if (K > 0) {
        CritPt* pts = NULL; size_t np_ = 0;
        bool ok = true;
        for (int j = K - 1; j >= 0 && ok; j--) {
            const Tape* Tj = &T[j];
            CritPt* nw = NULL; size_t nn = 0, ncap = 0;
            bool* isroot = calloc(np_ ? np_ : 1, sizeof(bool));
            for (size_t i = 0; i < np_; i++) {
                Iv e = range_value(Tj, pts[i].lo, pts[i].hi);
                if (!iv_is_empty(e) && iv_has0(e)) { isroot[i] = true; crit_push(&nw, &nn, &ncap, pts[i]); }
            }
            for (size_t i = 0; i <= np_ && ok; i++) {
                if ((i > 0 && isroot[i - 1]) || (i < np_ && isroot[i])) continue;
                double a = i == 0 ? H.lo : pts[i - 1].hi;
                double b = i == np_ ? H.hi : pts[i].lo;
                if (!(a < b)) continue;
                int sa = sign_at(Tj, a), sb = sign_at(Tj, b);
                if (sa == 2 && sb == 2) {
                    if (iv_is_empty(range_value(Tj, a, b))) continue;
                    ok = false; break;                 /* a domain strictly inside */
                }
                if (sa == 2) { a = domain_edge(Tj, b, a); sa = sign_at(Tj, a); }
                if (sb == 2) { b = domain_edge(Tj, a, b); sb = sign_at(Tj, b); }
                if (sa == 0) crit_push(&nw, &nn, &ncap, (CritPt){ a, a, a, j });
                if (sb == 0 && b != a) crit_push(&nw, &nn, &ncap, (CritPt){ b, b, b, j });
                if (sa * sb == -1) crit_push(&nw, &nn, &ncap, bisect_root(Tj, a, b, sa, j));
            }
            free(isroot);
            free(pts);
            if (nn > 1) qsort(nw, nn, sizeof(CritPt), crit_cmp);
            pts = nw; np_ = nn;
        }
        if (ok) {
            for (size_t i = 0; i < np_; i++) {
                Iv box = ivx(pts[i].lo, pts[i].hi);
                Expr* pe = mk_list((Expr*[]){
                    mk_list((Expr*[]){ expr_copy(d[pts[i].origin]) }, 1),
                    mk_list((Expr*[]){ expr_copy(x) }, 1),
                    mk_list((Expr*[]){ expr_new_real(pts[i].x + 0.0) }, 1) }, 3);
                found_push(out, &pts[i].x, &box, pe);
            }
            st = BNP_OK;
        }
        free(pts);
    }
    for (int i = 0; i < nd; i++) { expr_free(d[i]); tp_free(&T[i]); }
    free(d); free(T);
    return st;
}

/* Is a root in `box` consistent with every residual (except row `skip`) and
 * every constraint of the tape? */
static bool box_consistent(const Tape* T, const Iv* box, int skip) {
    Iv* v = malloc((size_t)(T->nn ? T->nn : 1) * sizeof(Iv));
    tp_eval_iv(T, box, v, NULL, NULL, false);
    bool ok = true;
    for (int i = 0; i < T->m && ok; i++) {
        if (i == skip) continue;
        Iv f = v[T->out[i]];
        if (iv_is_empty(f) || !iv_has0(f)) ok = false;
    }
    for (int k = 0; k < T->nq && ok; k++) {
        Iv g = v[T->cout[k]];
        if (iv_is_empty(g) || sn(g) || (T->cstrict[k] && np(g))) ok = false;
    }
    free(v);
    return ok;
}

/* Every residual defined, and no constraint certainly violated, at the point
 * box P. */
static bool point_defined(const Tape* T, const Iv* P) {
    Iv* v = malloc((size_t)(T->nn ? T->nn : 1) * sizeof(Iv));
    tp_eval_iv(T, P, v, NULL, NULL, false);
    bool ok = true;
    for (int i = 0; i < T->m && ok; i++) if (iv_is_empty(v[T->out[i]])) ok = false;
    for (int k = 0; k < T->nq && ok; k++) {
        Iv g = v[T->cout[k]];
        if (iv_is_empty(g) || sn(g) || (T->cstrict[k] && np(g))) ok = false;
    }
    free(v);
    return ok;
}

/* Certify a cluster of a one-variable system on its hull H: the complete
 * root set of one equation on H (roots_1d), each root kept when every other
 * equation and every constraint is consistent with it.  The equations are
 * tried in turn until one can be isolated. */
static BnpStatus certify_1d(const Sys* S, const Tape* Tfull, const Iv* H0, Found* out) {
    Iv H = H0[0];
    double u = MIN_ULPS * ulp_of(fmax(fabs(H.lo), fabs(H.hi)));
    H = ivx(fmax(-DBL_MAX, dn(H.lo - u)), fmin(DBL_MAX, up(H.hi + u)));
    for (size_t i = 0; i < S->m; i++) {
        Found tmp = { NULL, NULL, NULL, 1, 0, 0 };
        BnpStatus st = roots_1d(S->res[i], S->vars, H, &tmp);
        if (st == BNP_OK) {
            for (size_t k = 0; k < tmp.cnt; k++) {
                /* every equation holds within its enclosure over the bracket,
                 * and is defined, with the constraints, at the root itself */
                Iv pt = iv_pt(tmp.x[k]);
                if (!box_consistent(Tfull, tmp.box + k, (int)i) || !point_defined(Tfull, &pt)) continue;
                found_push(out, tmp.x + k, tmp.box + k, tmp.polish[k]);
                tmp.polish[k] = NULL;
            }
        }
        found_free(&tmp);
        if (st == BNP_OK || st == BNP_TIMEOUT) return st;
    }
    return BNP_UNRESOLVED;
}

/* Placeholders for Sin[a], Cos[a], Sinh[a], Cosh[a], so that Together sees a
 * rational function (the evaluator would fold Sin[a]/Cos[a] back into Tan[a]),
 * and the way back, unevaluated, for the tape. */
typedef struct { Expr* sym; const char* fn; Expr* arg; } Ph;
typedef struct { Ph* p; size_t n, cap; } PhSet;

static Expr* ph_of(PhSet* P, const char* fn, Expr* arg /* owned */) {
    for (size_t i = 0; i < P->n; i++)
        if (P->p[i].fn == fn && expr_eq(P->p[i].arg, arg)) { expr_free(arg); return expr_copy(P->p[i].sym); }
    if (P->n == P->cap) { P->cap = P->cap ? 2 * P->cap : 8; P->p = realloc(P->p, P->cap * sizeof(Ph)); }
    char name[64];
    snprintf(name, sizeof name, "NSolve`Private`bnpTrig%u", (unsigned)(P->n + 1));
    P->p[P->n].sym = expr_new_symbol(name);
    P->p[P->n].fn = fn;
    P->p[P->n].arg = arg;
    return expr_copy(P->p[P->n++].sym);
}
static void ph_free(PhSet* P) {
    for (size_t i = 0; i < P->n; i++) { expr_free(P->p[i].sym); expr_free(P->p[i].arg); }
    free(P->p);
}

static Expr* ph_rewrite(const Expr* e, PhSet* P) {
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    size_t na = e->data.function.arg_count;
    Expr** a = malloc((na ? na : 1) * sizeof(Expr*));
    for (size_t i = 0; i < na; i++) a[i] = ph_rewrite(e->data.function.args[i], P);
    const Expr* h = e->data.function.head;
    if (na == 1 && h->type == EXPR_SYMBOL) {
        const char* s = h->data.symbol.name;
        const char *num = NULL, *den = NULL;
        if (s == SYM_Sin || s == SYM_Cos || s == SYM_Sinh || s == SYM_Cosh) {
            Expr* r = ph_of(P, s, a[0]);
            free(a);
            return r;
        }
        if (s == SYM_Tan) { num = SYM_Sin; den = SYM_Cos; }
        else if (s == SYM_Cot) { num = SYM_Cos; den = SYM_Sin; }
        else if (s == SYM_Sec) { den = SYM_Cos; }
        else if (s == SYM_Csc) { den = SYM_Sin; }
        else if (s == SYM_Tanh) { num = SYM_Sinh; den = SYM_Cosh; }
        else if (s == SYM_Coth) { num = SYM_Cosh; den = SYM_Sinh; }
        else if (s == SYM_Sech) { den = SYM_Cosh; }
        else if (s == SYM_Csch) { den = SYM_Sinh; }
        if (den) {
            Expr* dn_ = expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){
                ph_of(P, den, expr_copy(a[0])), expr_new_integer(-1) }, 2);
            Expr* r = num ? expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
                ph_of(P, num, expr_copy(a[0])), dn_ }, 2) : dn_;
            expr_free(a[0]); free(a);
            return r;
        }
    }
    Expr* r = expr_new_function(expr_copy((Expr*)h), a, na);
    free(a);
    return r;
}

static Expr* ph_restore(const Expr* e, const PhSet* P) {
    if (e->type == EXPR_SYMBOL) {
        for (size_t i = 0; i < P->n; i++)
            if (expr_eq(P->p[i].sym, (Expr*)e)) {
                Expr* arg = ph_restore(P->p[i].arg, P);
                return expr_new_function(expr_new_symbol(P->p[i].fn), (Expr*[]){ arg }, 1);
            }
        return expr_copy((Expr*)e);
    }
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    size_t na = e->data.function.arg_count;
    Expr** a = malloc((na ? na : 1) * sizeof(Expr*));
    for (size_t i = 0; i < na; i++) a[i] = ph_restore(e->data.function.args[i], P);
    Expr* r = expr_new_function(expr_copy(e->data.function.head), a, na);
    free(a);
    return r;
}

/* 1/f over a common denominator, Tan & co. as quotients of Sin and Cos
 * (unevaluated: an expression for the tape only).  NULL on failure. */
static Expr* reciprocal_together(const Expr* f) {
    PhSet P = { NULL, 0, 0 };
    Expr* r = expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ ph_rewrite(f, &P), expr_new_integer(-1) }, 2);
    Expr* g = eval_and_free(expr_new_function(expr_new_symbol(SYM_Together), (Expr*[]){ r }, 1));
    Expr* out = g ? ph_restore(g, &P) : NULL;
    if (g) expr_free(g);
    ph_free(&P);
    return out;
}

/* Is the cluster with hull H certainly empty?  Some residual's enclosure, or
 * some constraint, excludes it; or a residual is unbounded on H (a pole) and
 * its reciprocal, combined over a common denominator, is bounded there -- a
 * zero of f would be a pole of 1/f.  That is how the pole of Tan[x] - x at
 * Pi/2 is told from a root: 1/(Tan[x] - x) = Cos[x]/(Sin[x] - x Cos[x]). */
static bool cluster_empty(const Sys* S, const Tape* T, const Iv* H) {
    if (!box_consistent(T, H, -1)) return true;
    Iv* v = malloc((size_t)(T->nn ? T->nn : 1) * sizeof(Iv));
    tp_eval_iv(T, H, v, NULL, NULL, false);
    bool empty = false;
    for (int i = 0; i < T->m && !empty; i++) {
        if (iv_finite(v[T->out[i]])) continue;
        Expr* g = reciprocal_together(S->res[i]);
        Tape G;
        memset(&G, 0, sizeof G);
        if (g && tp_build(&G, &g, 1, S->vars, (int)S->n, NULL, NULL, 0)) {
            Iv* w = malloc((size_t)(G.nn ? G.nn : 1) * sizeof(Iv));
            EvalInfo info;
            tp_eval_iv(&G, H, w, NULL, &info, false);
            if (!info.clipped && iv_finite(w[G.out[0]])) empty = true;
            free(w);
        }
        tp_free(&G);
        if (g) expr_free(g);
    }
    free(v);
    return empty;
}

/* Numerical rank of the m x n matrix J (rows equilibrated, complete
 * pivoting; a pivot below sqrt(eps) of the largest is zero: the accuracy of a
 * point on a double root's roundoff blob), with the pivot rows and columns
 * (each of length >= rank). */
static int numerical_rank(const double* J, int m, int n, int* prow, int* pcol) {
    double* W = malloc((size_t)(m ? m : 1) * n * sizeof(double));
    memcpy(W, J, (size_t)m * n * sizeof(double));
    for (int i = 0; i < m; i++) {
        double r = 0.0;
        for (int j = 0; j < n; j++) r = fmax(r, fabs(W[i * n + j]));
        if (r > 0.0 && isfinite(r)) for (int j = 0; j < n; j++) W[i * n + j] /= r;
    }
    int rank = 0;
    double first = -1.0;
    bool* ur = calloc((size_t)(m ? m : 1), sizeof(bool));
    bool* uc = calloc((size_t)(n ? n : 1), sizeof(bool));
    for (int s = 0; s < m && s < n; s++) {
        int pi = -1, pj = -1; double best = 0.0;
        for (int i = 0; i < m; i++) if (!ur[i])
            for (int j = 0; j < n; j++) if (!uc[j] && fabs(W[i * n + j]) > best) { best = fabs(W[i * n + j]); pi = i; pj = j; }
        if (pi < 0 || !isfinite(best)) break;
        if (first < 0.0) first = best;
        if (best <= SMALL_T * first) break;
        ur[pi] = uc[pj] = true;
        prow[rank] = pi; pcol[rank] = pj; rank++;
        for (int i = 0; i < m; i++) {
            if (ur[i]) continue;
            double f = W[i * n + pj] / W[pi * n + pj];
            for (int j = 0; j < n; j++) W[i * n + j] -= f * W[pi * n + j];
        }
    }
    free(W); free(ur); free(uc);
    return rank;
}

/* Certify a cluster of an n-variable system by isosingular deflation
 * (Hauenstein and Wampler): at a singular root of G the Jacobian has rank
 * r < n there, so every (r+1)-minor of J_G vanishes -- and it suffices to
 * take the minors bordering a nonsingular r x r block (rows P, columns Q of
 * the pivoting at the cluster's point).  Appending them to G lowers the
 * multiplicity without adding variables; repeated until J_G has rank n at
 * the point, when the search over the cluster's box certifies the root on a
 * square subset and checks every other equation (F's among them) on the
 * certified box.  The multiplicity drops with every step that adds a minor
 * (the rank itself may take several steps to rise: at the triple zero (0, 0)
 * of Sin[x] == y, Sin[y] == x, det J has a zero gradient, and the minor of
 * grad f1 with grad det J is what completes the rank); a step that adds none
 * ends it unresolved. */
static BnpStatus certify_deflate(const Sys* S, const Iv* B, const double* p, int depth,
                                 Found* out, Expr** where) {
    int n = (int)S->n;
    Sys G;
    memset(&G, 0, sizeof G);
    G.n = S->n; G.vars = copy_exprs(S->vars, S->n, 0);
    G.m = S->m; G.res = copy_exprs(S->res, S->m, 0);
    G.nq = S->nq; G.ineq = copy_exprs(S->ineq, S->nq, 0);
    if (S->nq) { G.strict = malloc(S->nq * sizeof(bool)); memcpy(G.strict, S->strict, S->nq * sizeof(bool)); }
    BnpStatus st = BNP_UNRESOLVED;
    for (int level = 0; level <= DEPTH_MAX; level++) {
        int m = (int)G.m;
        Tape T;
        if (!tp_build(&T, G.res, m, G.vars, n, NULL, NULL, 0)) { tp_free(&T); break; }
        double* pv = malloc((size_t)(T.nn ? T.nn : 1) * sizeof(double));
        double* pg = malloc((size_t)(T.nn ? T.nn : 1) * n * sizeof(double));
        double* J = malloc((size_t)m * n * sizeof(double));
        int* prow = malloc((size_t)(m + n) * sizeof(int));
        int* pcol = malloc((size_t)(m + n) * sizeof(int));
        int rank = -1;
        if (tp_eval_pt(&T, p, pv, pg)) {
            for (int i = 0; i < m; i++)
                for (int j = 0; j < n; j++) J[i * n + j] = pg[(size_t)T.out[i] * n + j];
            rank = numerical_rank(J, m, n, prow, pcol);
        }
        free(pv); free(pg); free(J);
        tp_free(&T);
        if (rank < 0) { free(prow); free(pcol); break; }
        if (rank == n) {
            free(prow); free(pcol);
            /* regular already: the Krawczyk test on the cluster's box failed
             * (solve_system tried it), and a search would only find the same
             * cluster again */
            if (level == 0) break;
            Found sub = { NULL, NULL, NULL, G.n, 0, 0 };
            st = solve_system(&G, B, -1, depth + 1, &sub, where);
            if (st == BNP_OK)
                for (size_t i = 0; i < sub.cnt; i++) {
                    found_push(out, sub.x + i * G.n, sub.box + i * G.n, sub.polish[i]);
                    sub.polish[i] = NULL;
                }
            found_free(&sub);
            break;
        }
        /* the bordered minors */
        bool* inP = calloc((size_t)m, sizeof(bool));
        bool* inQ = calloc((size_t)n, sizeof(bool));
        for (int k = 0; k < rank; k++) { inP[prow[k]] = true; inQ[pcol[k]] = true; }
        size_t add = (size_t)(m - rank) * (size_t)(n - rank);
        Expr** nr = malloc((G.m + add + 1) * sizeof(Expr*));
        for (size_t i = 0; i < G.m; i++) nr[i] = G.res[i];
        size_t nm = G.m;
        Expr** DJ = malloc((size_t)m * n * sizeof(Expr*));
        for (int i = 0; i < m * n; i++) DJ[i] = NULL;
        bool timed_out = false;
        for (int i = 0; i < m && !timed_out; i++) {
            if (inP[i]) continue;
            for (int j = 0; j < n && !timed_out; j++) {
                if (inQ[j]) continue;
                int sz = rank + 1;
                int* rr = malloc((size_t)sz * sizeof(int));
                int* cc = malloc((size_t)sz * sizeof(int));
                for (int k = 0; k < rank; k++) { rr[k] = prow[k]; cc[k] = pcol[k]; }
                rr[rank] = i; cc[rank] = j;
                Expr** rows = malloc((size_t)sz * sizeof(Expr*));
                for (int a = 0; a < sz; a++) {
                    Expr** row = malloc((size_t)sz * sizeof(Expr*));
                    for (int b = 0; b < sz; b++) {
                        int idx = rr[a] * n + cc[b];
                        if (!DJ[idx]) DJ[idx] = differentiate(G.res[rr[a]], G.vars[cc[b]]);
                        row[b] = expr_copy(DJ[idx]);
                    }
                    rows[a] = mk_list(row, (size_t)sz);
                    free(row);
                }
                Expr* det = eval_and_free(expr_new_function(expr_new_symbol(SYM_Det),
                                (Expr*[]){ mk_list(rows, (size_t)sz) }, 1));
                free(rows); free(rr); free(cc);
                if (tc_deadline_passed()) { timed_out = true; if (det) expr_free(det); break; }
                bool fresh = det && !(det->type == EXPR_INTEGER && det->data.integer == 0);
                for (size_t q = 0; q < nm && fresh; q++) if (expr_eq(nr[q], det)) fresh = false;
                if (fresh) nr[nm++] = det;
                else if (det) expr_free(det);
            }
        }
        for (int i = 0; i < m * n; i++) if (DJ[i]) expr_free(DJ[i]);
        free(DJ); free(inP); free(inQ); free(prow); free(pcol);
        free(G.res);
        G.res = nr; G.m = nm;
        if (timed_out) { st = BNP_TIMEOUT; break; }
        if ((int)nm == m) break;     /* no new minor (all identically 0, or known): no progress */
    }
    sys_free(&G);
    return st;
}

static Expr* where_rules(Expr* const* vars, size_t n, const Iv* X) {
    Expr** r = malloc(n * sizeof(Expr*));
    for (size_t j = 0; j < n; j++) {
        Expr* val;
        if (X[j].hi >= DBL_MAX && X[j].lo > 0.0) val = expr_new_symbol(SYM_Infinity);
        else if (X[j].lo <= -DBL_MAX && X[j].hi < 0.0)
            val = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ expr_new_integer(-1), expr_new_symbol(SYM_Infinity) }, 2);
        else if (X[j].hi >= DBL_MAX || X[j].lo <= -DBL_MAX)
            val = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ expr_new_real(X[j].lo), expr_new_real(X[j].hi) }, 2);
        else val = expr_new_real(iv_mid(X[j]) + 0.0);
        r[j] = expr_new_function(expr_new_symbol(SYM_Rule), (Expr*[]){ expr_copy(vars[j]), val }, 2);
    }
    Expr* l = mk_list(r, n);
    free(r);
    return l;
}

/* Every real root of S in X0: the search, then the certification of each
 * cluster.  Roots are appended to `out` (whose n is S->n). */
static BnpStatus solve_system(const Sys* S, const Iv* X0, long max_roots, int depth,
                              Found* out, Expr** where) {
    if (depth > DEPTH_MAX) return BNP_UNRESOLVED;
    Tape T;
    if (!tp_build(&T, S->res, (int)S->m, S->vars, (int)S->n, S->ineq, S->strict, (int)S->nq)) {
        tp_free(&T);
        return BNP_DECLINE;
    }
    int n = (int)S->n;
    RootSet R = { NULL, NULL, NULL, n, 0, 0 };
    ClusterSet CL = { NULL, NULL, n, 0, 0 };
    Iv* wbox = malloc((size_t)n * sizeof(Iv));
    abort_protect_push();
    BnpStatus st = bnp_search(&T, X0, max_roots, &R, &CL, wbox);
    abort_protect_pop();
    if (st == BNP_TIMEOUT && tc_deadline_passed()) tc_note_deadline();
    if (st == BNP_INFINITE && where && !*where) *where = where_rules(S->vars, S->n, wbox);
    if (st == BNP_OK) {
        for (size_t k = 0; k < R.cnt; k++)
            found_push(out, R.x + k * n, R.box + k * n, polish_expr(S, R.rows + k * n, R.x + k * n));
        Iv* B = malloc((size_t)n * sizeof(Iv));
        Ctx C;
        ctx_init(&C, &T);
        for (size_t c = 0; c < CL.cnt && st == BNP_OK; c++) {
            if (max_roots >= 0 && (long)out->cnt >= max_roots) break;
            const Iv* H = CL.hull + c * n;
            if (cluster_empty(S, &T, H)) continue;
            inflate(H, B, (size_t)n);
            /* a regular root whose boxes reached the rounding level (zero
             * within roundoff, undecided): Krawczyk on the inflated hull */
            {
                RootSet R1 = { NULL, NULL, NULL, n, 0, 0 };
                /* proven: the hull holds exactly one root of the square subset,
                 * kept when the other equations agree */
                bool done = krawczyk_box(&C, B, C.K) == KR_UNIQUE;
                if (done) accept_root(&C, C.K, &R1);
                for (size_t k = 0; k < R1.cnt; k++)
                    found_push(out, R1.x + k * n, R1.box + k * n, polish_expr(S, R1.rows + k * n, R1.x + k * n));
                rs_free(&R1);
                if (done) continue;
            }
            BnpStatus s2 = S->n == 1 ? certify_1d(S, &T, H, out)
                                     : certify_deflate(S, B, CL.p + c * n, depth, out, where);
            if (s2 != BNP_OK) {
                st = s2 == BNP_DECLINE ? BNP_UNRESOLVED : s2;
                if (st == BNP_UNRESOLVED && where && !*where) *where = where_rules(S->vars, S->n, H);
            }
        }
        ctx_free(&C);
        free(B);
    }
    free(wbox);
    rs_free(&R);
    cs_free(&CL);
    tp_free(&T);
    return st;
}

/* ---- negative bases ---- */

/* A power b^g with a variable exponent whose base is not certainly positive. */
typedef struct { const Expr* node; bool neg_const; } NegPow;

static bool pos_const_base(Expr* const* vars, int n, const Expr* b, bool* negc) {
    *negc = false;
    if (b->type == EXPR_SYMBOL && b->data.symbol.name == SYM_E) return true;
    if (!free_of_vars(vars, n, b)) return false;
    double v;
    if (numeric_value(b, &v) && v > 0.0) return true;
    if (numeric_value(b, &v) && v < 0.0) *negc = true;
    return false;
}

static void find_negpow(Expr* const* vars, int n, const Expr* e, NegPow** P, size_t* np_, size_t* cap) {
    if (e->type != EXPR_FUNCTION) return;
    for (size_t i = 0; i < e->data.function.arg_count; i++) find_negpow(vars, n, e->data.function.args[i], P, np_, cap);
    const Expr* h = e->data.function.head;
    if (!(h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Power && e->data.function.arg_count == 2)) return;
    const Expr* b = e->data.function.args[0];
    const Expr* g = e->data.function.args[1];
    if (free_of_vars(vars, n, g)) return;
    bool negc;
    if (pos_const_base(vars, n, b, &negc)) return;
    if (free_of_vars(vars, n, b) && !negc) return;      /* a zero base: the tape declines */
    for (size_t i = 0; i < *np_; i++) if (expr_eq((Expr*)(*P)[i].node, (Expr*)e)) return;
    if (*np_ == *cap) { *cap = *cap ? 2 * *cap : 4; *P = realloc(*P, *cap * sizeof(NegPow)); }
    (*P)[*np_].node = e; (*P)[*np_].neg_const = negc;
    (*np_)++;
}

/* e with each listed power replaced by its branch form: choice 0 keeps b^g
 * (b > 0), 1 is (-b)^g (b < 0, g even), 2 is -(-b)^g (b < 0, g odd). */
static Expr* rewrite_branch(const Expr* e, const NegPow* P, size_t np_, const int* choice) {
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    for (size_t i = 0; i < np_; i++) {
        if (!expr_eq((Expr*)P[i].node, (Expr*)e)) continue;
        Expr* b = rewrite_branch(e->data.function.args[0], P, np_, choice);
        Expr* g = rewrite_branch(e->data.function.args[1], P, np_, choice);
        if (choice[i] == 0) return expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ b, g }, 2);
        Expr* mb = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ expr_new_integer(-1), b }, 2);
        Expr* pw = expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ mb, g }, 2);
        if (choice[i] == 1) return pw;
        return expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ expr_new_integer(-1), pw }, 2);
    }
    size_t na = e->data.function.arg_count;
    Expr** a = malloc((na ? na : 1) * sizeof(Expr*));
    for (size_t i = 0; i < na; i++) a[i] = rewrite_branch(e->data.function.args[i], P, np_, choice);
    Expr* r = expr_new_function(expr_copy(e->data.function.head), a, na);
    free(a);
    return r;
}

/* Sin[Pi g/2] (g even) or Cos[Pi g/2] (g odd) */
static Expr* parity_eq(const Expr* g, bool odd) {
    Expr* arg = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
        expr_new_function(expr_new_symbol(SYM_Rational), (Expr*[]){ expr_new_integer(1), expr_new_integer(2) }, 2),
        expr_new_symbol(SYM_Pi), expr_copy((Expr*)g) }, 3);
    return expr_new_function(expr_new_symbol(odd ? SYM_Cos : SYM_Sin), (Expr*[]){ arg }, 1);
}

static Expr* sols_from_found(const Found* F, Expr* const* vars, size_t n) {
    Expr** sols = malloc((F->cnt ? F->cnt : 1) * sizeof(Expr*));
    for (size_t k = 0; k < F->cnt; k++) {
        Expr** rules = malloc(n * sizeof(Expr*));
        for (size_t j = 0; j < n; j++)
            rules[j] = expr_new_function(expr_new_symbol(SYM_Rule),
                (Expr*[]){ expr_copy(vars[j]), expr_new_real(F->x[k * F->n + j] + 0.0) }, 2);
        sols[k] = mk_list(rules, n);
        free(rules);
    }
    Expr* r = mk_list(sols, F->cnt);
    free(sols);
    return r;
}

BnpStatus nsolve_bnp_reals(Expr* const* residuals, size_t m,
                           Expr* const* vars, size_t n,
                           const BnpOpts* opts,
                           Expr** sols_out, Expr** polish_out, Expr** where_out) {
    *sols_out = NULL;
    if (polish_out) *polish_out = NULL;
    if (where_out) *where_out = NULL;
    if (n == 0 || m < n) return BNP_DECLINE;
    BnpOpts none = { NULL, NULL, 0, -1, NULL, 0 };
    if (!opts) opts = &none;
    g_box_budget = opts->max_boxes > 0 ? opts->max_boxes : -1;
    g_box_budget_hit = false;

    /* every variable must occur in an equation */
    for (size_t j = 0; j < n; j++) {
        bool occurs = false;
        for (size_t i = 0; i < m && !occurs; i++) occurs = !free_of_vars(&vars[j], 1, residuals[i]);
        if (!occurs) return BNP_DECLINE;
    }

    NegPow* P = NULL; size_t np_ = 0, pcap = 0;
    for (size_t i = 0; i < m; i++) find_negpow(vars, (int)n, residuals[i], &P, &np_, &pcap);
    for (size_t i = 0; i < opts->nineq; i++) find_negpow(vars, (int)n, opts->ineqs[i], &P, &np_, &pcap);

    int* choice = calloc(np_ ? np_ : 1, sizeof(int));
    for (size_t i = 0; i < np_; i++) if (P[i].neg_const) choice[i] = 1;
    Found all = { NULL, NULL, NULL, n, 0, 0 };
    BnpStatus st = BNP_OK;
    for (;;) {
        /* the branch system */
        Sys S;
        memset(&S, 0, sizeof S);
        S.n = n;
        S.vars = copy_exprs(vars, n, 0);
        S.res = malloc((m + np_ + 1) * sizeof(Expr*));
        for (size_t i = 0; i < m; i++) S.res[S.m++] = rewrite_branch(residuals[i], P, np_, choice);
        S.ineq = malloc((opts->nineq + np_ + 1) * sizeof(Expr*));
        S.strict = malloc((opts->nineq + np_ + 1) * sizeof(bool));
        for (size_t i = 0; i < opts->nineq; i++) {
            S.ineq[S.nq] = rewrite_branch(opts->ineqs[i], P, np_, choice);
            S.strict[S.nq++] = opts->strict ? opts->strict[i] : false;
        }
        for (size_t i = 0; i < np_; i++) {
            const Expr* b = P[i].node->data.function.args[0];
            const Expr* g = P[i].node->data.function.args[1];
            if (choice[i] > 0) S.res[S.m++] = parity_eq(g, choice[i] == 2);
            if (P[i].neg_const) continue;
            Expr* bb = rewrite_branch(b, P, np_, choice);
            S.ineq[S.nq] = choice[i] == 0 ? bb
                : expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ expr_new_integer(-1), bb }, 2);
            S.strict[S.nq++] = true;
        }
        Iv* X0 = whole_box(n);
        if (opts->box)
            for (size_t j = 0; j < n; j++) X0[j] = ivx(opts->box[2 * j], opts->box[2 * j + 1]);
        BnpStatus s = solve_system(&S, X0, opts->max_roots, 0, &all, where_out);
        free(X0);
        sys_free(&S);
        if (s != BNP_OK) {
            /* the most informative failure wins: a decline anywhere declines */
            if (s == BNP_DECLINE || st == BNP_OK || (s == BNP_TIMEOUT && st != BNP_DECLINE)) st = s;
            if (s == BNP_DECLINE || s == BNP_TIMEOUT) break;
        }
        /* next branch assignment */
        size_t i = 0;
        for (; i < np_; i++) {
            if (++choice[i] <= 2) break;
            choice[i] = P[i].neg_const ? 1 : 0;
        }
        if (i == np_) break;
    }
    free(choice);
    free(P);

    if (st == BNP_TIMEOUT && g_box_budget_hit) st = BNP_BUDGET;
    g_box_budget = -1;
    g_box_budget_hit = false;
    if (st == BNP_OK) {
        found_tidy(&all);
        size_t keep = all.cnt;
        if (opts->max_roots >= 0 && (long)keep > opts->max_roots) keep = (size_t)opts->max_roots;
        for (size_t k = keep; k < all.cnt; k++) { expr_free(all.polish[k]); all.polish[k] = NULL; }
        all.cnt = keep;
        *sols_out = sols_from_found(&all, vars, n);
        if (polish_out) {
            Expr** pl = malloc((keep ? keep : 1) * sizeof(Expr*));
            for (size_t k = 0; k < keep; k++) { pl[k] = all.polish[k]; all.polish[k] = NULL; }
            *polish_out = mk_list(pl, keep);
            free(pl);
        }
    }
    found_free(&all);
    return st;
}
