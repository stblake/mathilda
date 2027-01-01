/* Machine-precision (raw double re/im) Meijer G-function.
 *
 *   MeijerG[{{a1..an},{an+1..ap}}, {{b1..bm},{bm+1..bq}}, z, r]
 *
 * This is the ONE implementation behind every machine surface of MeijerG: the
 * scalar builtin (src/special_functions/meijer_g.c), its NDArray / packed
 * buffer path, and the n-ary kernel registered in ndkernels.c that Compile[]
 * and auto-compilation reach. Sharing it is what makes scalar == List ==
 * packed == NDArray == Compile bit-for-bit (CLAUDE.md).
 *
 * Method (Slater's theorem). With w = z^(1/r) = exp(log z / r):
 *
 *   p < q, or p == q and |w| < 1:  the sum over h = 1..m of
 *
 *     C_h  w^{b_h}  pFq~(1+b_h-a_*; 1+b_h-b_{*!=h}; (-1)^{p-m-n} w)
 *
 *     C_h = prod_{j<=m, j!=h} pi / sin(pi (b_j - b_h))
 *           prod_{j<=n} Gamma(1+b_h-a_j) / prod_{j>n} Gamma(a_j-b_h)
 *
 *   where pFq~ is the REGULARIZED hypergeometric function (so lower parameters
 *   that are non-positive integers are finite, not poles). The pi/sin factor is
 *   Gamma(b_j-b_h) Gamma(1+b_h-b_j) -- the regularization of the m-1 lower
 *   parameters that come from the b_j, j <= m -- folded into one closed form.
 *
 *   p > q, or p == q and |w| > 1: the same sum applied to the dual function,
 *     G^{m,n}_{p,q}(a; b; w) = G^{n,m}_{q,p}(1-b; 1-a; 1/w).
 *
 * Everything that does not depend on z (the C_h, the shifted parameter lists,
 * the regularization shifts) is computed ONCE into an SfMgPlan, so a buffer or
 * a compiled loop pays only the per-point pFq evaluations.
 *
 * The log case (two of b_1..b_m an integer apart, so the pi/sin factors of C_h
 * have poles that cancel between terms) is not a Slater sum of pFq's at all;
 * it is summed directly as the residue series of the Mellin-Barnes integrand
 *
 *   F(s) = prod_{j<=m} Gamma(b_j - s) prod_{j<=n} Gamma(1 - a_j + s)
 *          / ( prod_{j>m} Gamma(1 - b_j + s) prod_{j>n} Gamma(a_j - s) ),
 *
 *   G = - sum over the poles s* of Res F(s) w^s,
 *
 * grouping b_1..b_m into classes of integer-spaced members with base beta (the
 * member of least real part). The poles of a class sit at s* = beta + k, of
 * order up to the class size T, so the residue there is
 *
 *   w^{beta+k} sum_{j<T} c[k][j] (log w)^j,   c[k][j] = -f^{(k)}_{-1-j} / j!
 *
 * with f^{(k)} the Laurent coefficients of F about beta + k. Those are
 * z-independent, so the plan tabulates them once (SfMgLogTab): the expansion
 * about beta comes from arb (flint_mg_laurent: Gamma / 1/Gamma series), and
 * each next one from the exact step F(s+1) = F(s) R(s),
 *
 *   R(s) = prod_{j<=n} (1-a_j+s) prod_{j>n} (a_j-s-1)
 *          / ( prod_{j<=m} (b_j-s-1) prod_{j>m} (1-b_j+s) ),
 *
 * as truncated power series in eps carried in double-double (a linear factor
 * whose constant term is an exact zero only moves the pole order). Per point
 * the series is summed in double while measuring its own cancellation (the
 * largest-term mass against the sum); past SF_MG_LOG_D_LOST_BITS it is re-summed
 * with log w and w in double-double (sf_dd.h), which absorbs up to
 * SF_MG_DD_MAX_LOST_BITS -- the e^{+|w|} terms of a decaying e^{-|w|} G at
 * large |w|. Integer-valued parameter differences are snapped to the exact
 * integer by the same is_int(double difference) rule that detected the case.
 *
 * Cancellation-free closed forms. Three shapes have one (no cancellation
 * between terms, and no log case), used where the series cannot be summed --
 * near |w| = 1 for p = q, where the residue table runs out, or past
 * double-double's cancellation budget -- and for U past |w| = 30 first:
 *
 *   G^{2,1}_{1,2}(w | a; b1, b2) = G(1-a+b1) G(1-a+b2) w^{b1} U(1-a+b1, 1+b1-b2, w)
 *   G^{2,0}_{0,2}(w | ; b1, b2)  = 2 w^{(b1+b2)/2} K_{b1-b2}(2 sqrt w)
 *   G^{2,n}_{2,2}, s = a1+a2-b1-b2 (the 2F1 connection about the singular point):
 *     n = 0, |w| <= 1: w^{b1} (1-w)^{s-1} 2F1~(a2-b2, a1-b2; s; 1-w)
 *     n = 2:  prod_{i,j} G(1-a_i+b_j) w^{b1} 2F1~(1-a1+b1, 1-a2+b1; 2-s; 1-w)
 *     n = 1:  G(1+b1-a1) G(1+b2-a1) w^{a1-1} 2F1~(1+b1-a1, 1+b2-a1; 1-a1+a2; -1/w)
 *
 * each read off the shared U, BesselK and 2F1 kernels, real parameters only,
 * and only while log w is on the principal sheet the kernel's own log assumes
 * (a point past it is reflected, G(conj w) = conj G(w), when that brings it
 * back). The n = 1 form is the 2F1 connection at infinity applied to the two
 * Slater terms; the other two are PBM vol. 3, 8.4.49. Elsewhere the series is
 * the more accurate route: it carries the parameters exactly, where a shape's
 * combined parameters (2 - a1 - a2 + b1 + b2) are rounded and G can amplify
 * that ~100x.
 *
 * Accuracy. The double Slater sum is accepted only while its terms cancel by at
 * most SF_MG_FAST_LOST_BITS (each term carries a few ulp of its own, which the
 * cancellation multiplies). Where long double has a 64-bit mantissa in
 * hardware (x87), a real-parameter non-log sum whose term series are short is
 * first summed in it (eval_series_ld: 11 more bits, term ratios tabulated per
 * plan, coefficients from tgammal), accepted up to 9 bits of cancellation.
 * Past that, the same series is re-summed in double-double from a residue
 * table: for a real non-log series the table's first row is each C_h from a
 * double-double Gamma (a Taylor polynomial of 1/Gamma on [1, 2) and the
 * recurrence; no arb) and its rows are added on demand; otherwise (complex
 * parameters, a regularized term) the log-case builder's arb table, built
 * lazily the first time a point needs it. The log case re-sums its classes
 * the same way when they cancel against each other.
 *
 * Decline contract: sf_mg_eval_machine returns false when it cannot produce a
 * machine answer it trusts -- a Slater sum that cancels past SF_MG_FAST_LOST_BITS
 * and cannot be re-summed (no FLINT, or a table that ends before the series
 * does), a pFq kernel declining, a log-case series that loses more than
 * SF_MG_DD_MAX_LOST_BITS or runs past its SF_MG_LOG_KMAX tabulated terms (|w|
 * near 1 when p == q, outside the closed forms above), or overflow. sf_mg_eval
 * then retries the same point through the arbitrary-precision arb engine
 * (flint_mg_eval_d) at 53 good bits, so the surfaces never disagree and a
 * declined point never becomes a NaN.
 *
 * The unit circle (p == q, |w| = 1). With delta = m + n - p, G has no value at
 * the points sf_mg_unit_undefined names (Indeterminate there): for delta < 0 the whole circle; for delta = 0 every
 * point but w = 1 (the two expansions are different functions and the circle
 * separates them), and w = 1 itself when the radial limits diverge; for
 * delta > 0 only the singular point on the edge of the Mellin-Barnes sector,
 * w = e^{+-i delta pi}, and only when the parameter excess
 * Re(sum a - sum b) - 1 <= 0 says its singular part diverges (inside the sector
 * G is analytic: G^{2,2}_{2,2}(1 | 0, 0; 0, 0) = 1).
 *
 * Real values off the positive axis. For real parameters and a real w = e^{i k pi}
 * |w| (the negative axis for r = 1) at which every Slater term's power w^{b_h}
 * is real (k b_h an integer), G is real and is summed on the real lane there
 * (a Real: MeijerG[{{},{}},{{0},{}},-12.] = E^12).
 *
 * Complex arithmetic is spelled out on (re, im) pairs: no <complex.h>.
 */
#ifndef MATHILDA_SF_MACHINE_MEIJERG_H
#define MATHILDA_SF_MACHINE_MEIJERG_H

#include <stdbool.h>
#include <stddef.h>

/* Largest p and q handled on the machine path (and by the n-ary kernel). */
#define SF_MG_MAXP 12

/* Cancellation (bits) between the Slater terms (or the log-case classes) up to
 * which the double sum is accepted; past it the series is re-summed in
 * double-double (or, when that is not available, in arb). */
#define SF_MG_FAST_LOST_BITS 1.0

/* Log case: the cancellation a double-double re-sum still certifies to double
 * precision (106 - 53 - 8 guard bits), and the number of residue terms the
 * plan tabulates per class. */
#define SF_MG_DD_MAX_LOST_BITS 45.0
#define SF_MG_LOG_D_LOST_BITS 1.0
#define SF_MG_LOG_KMAX 256

/* One integer-spaced class of b_1..b_m: residues at w^{beta + k}, k < K, each
 * a polynomial of degree < T in log w. c holds K * T complex double-doubles,
 * c[4 (k T + j) + 0..3] = (re.hi, re.lo, im.hi, im.lo) of c[k][j]. */
typedef struct {
    double  br, bi;             /* beta (double) */
    double  brl, bil;           /* beta's low parts: beta = br + brl + i (bi + bil) */
    size_t  T, K;
    double* c;
    /* A table grown on demand (a one-member class of a non-log series, real
     * parameters): rows [0, K) are final, later rows come from the term ratio
     * prod num(k) / prod den(k), num/den linear in k (f = c0 + dir k), under
     * the plan lock; done: the remaining rows are zero or beyond the table. */
    bool    lazy, done;
    size_t  nnum, nden;
    double  fnum[2 * SF_MG_MAXP][3];   /* c0.hi, c0.lo, dir */
    double  fden[2 * SF_MG_MAXP][3];
} SfMgLogClass;

typedef struct {
    size_t       nc;
    SfMgLogClass cl[SF_MG_MAXP];
} SfMgLogTab;

/* One Slater expansion (in w, or in 1/w for the dual): nt terms of the shape
 * coef * w^{e} * x^{k} * pFq(u; l; x), x = sgn * w. */
typedef struct {
    bool   valid;               /* parameters admit this expansion */
    bool   log_case;            /* integer-differing b's: summed from lt instead */
    SfMgLogTab* lt;             /* the log-case residue table (owned; NULL: decline) */
    size_t nt;                  /* number of terms (m, or n for the dual) */
    size_t pu, ql;              /* pFq shape of every term */
    double sgn;                 /* (-1)^{p-m-n} */
    double cr[SF_MG_MAXP], ci[SF_MG_MAXP];   /* C_h (regularization folded in) */
    double er[SF_MG_MAXP], ei[SF_MG_MAXP];   /* exponent of w */
    int    kx[SF_MG_MAXP];                   /* extra integer power of x (shift) */
    double ur[SF_MG_MAXP][SF_MG_MAXP], ui[SF_MG_MAXP][SF_MG_MAXP];  /* upper */
    double lr[SF_MG_MAXP][SF_MG_MAXP], li[SF_MG_MAXP][SF_MG_MAXP];  /* lower */
    bool   real;                /* every coefficient and parameter is real */
    /* The expansion's own G^{gm,gn}_{gp,gq}(A; B; .): the call's parameters, or
     * for the dual 1 - b, 1 - a (with the low parts 1 - x lost to rounding). */
    size_t gn, gp, gm, gq;
    double Ar[SF_MG_MAXP], Ai[SF_MG_MAXP], Arl[SF_MG_MAXP];
    double Br[SF_MG_MAXP], Bi[SF_MG_MAXP], Brl[SF_MG_MAXP];
    bool   has_lo;              /* Arl / Brl are meaningful (the dual) */
    /* A cancellation-free closed form (SF_MG_SHAPE_*, see the header comment). */
    int    shape;
    double sh_pref;             /* constant factor */
    double sh_e;                /* exponent of w */
    double sh_u, sh_v, sh_c;    /* kernel parameters: U(u, v), K_u, 2F1(u, v; c) */
    double sh_s1;               /* G^{2,0}_{2,2}: the power s - 1 of (1 - w) */
    /* The double-double re-sum table of a non-log series, built on first use
     * (slt_state 0: not yet, 1: built, 2: failed). Guarded by the plan memo's
     * lock; freed with the plan. */
    SfMgLogTab* slt;
    int    slt_state;
    /* The extended-precision sum (x87 targets): eligible, and C_h in it. */
    bool   ld_ok;
    long double ldc[SF_MG_MAXP];
    /* its term ratios, tabulated on first need: ldr[k * gm + h],
     * k < ldr_n (under the plan lock); freed with the plan */
    long double* ldr;
    size_t ldr_n;
    bool   ldr_done;
} SfMgSeries;

enum { SF_MG_SHAPE_NONE = 0, SF_MG_SHAPE_U, SF_MG_SHAPE_K,
       SF_MG_SHAPE_22N0, SF_MG_SHAPE_22N1, SF_MG_SHAPE_22N2 };

typedef struct {
    size_t n, p, m, q;          /* MeijerG shape */
    double r;                   /* the generalized form's r (1 by default) */
    bool   ok;                  /* the plan was built */
    bool   real_params;         /* every a_j, b_j is real */
    /* The raw parameters, kept for the arb fallback. a[0..p), b[0..q). */
    double ar[SF_MG_MAXP], ai[SF_MG_MAXP], br[SF_MG_MAXP], bi[SF_MG_MAXP];
    SfMgSeries zs;              /* expansion in w   */
    SfMgSeries ds;              /* expansion in 1/w */
} SfMgPlan;

/* Build the plan for MeijerG[{{a[0..n)},{a[n..p)}}, {{b[0..m)},{b[m..q)}}, ., r].
 * ai / bi may be NULL for real parameters. Returns false (plan unusable) when
 * p or q exceeds SF_MG_MAXP, m > q, n > p, a parameter is not finite, or r is
 * zero / not finite. A plan that builds may still decline individual points.
 * A log-case plan owns heap tables: release every plan with sf_mg_plan_free
 * (also after a failed build, which is harmless). */
bool sf_mg_plan(const double* ar, const double* ai, size_t n, size_t p,
                const double* br, const double* bi, size_t m, size_t q,
                double r, SfMgPlan* P);
void sf_mg_plan_free(SfMgPlan* P);

/* The plan for these parameters from the process-wide memo, building it on a
 * miss. A built plan is published to the memo when `memo_all` is set or when
 * it carries a log table (the expensive build); otherwise, or once the memo is
 * full, it is built into *scratch. Returns the plan to use, or NULL when it
 * does not build; when the result is `scratch` the caller frees it with
 * sf_mg_plan_free. Memoised plans are immutable and live for the process, so
 * the result may be shared across threads. */
const SfMgPlan* sf_mg_plan_get(const double* ar, const double* ai, size_t n, size_t p,
                               const double* br, const double* bi, size_t m, size_t q,
                               double r, bool memo_all, SfMgPlan* scratch);

/* The evaluator thread's plan cache (the scalar builtin and its buffer path):
 * the shared memo's plan, or one of a few owned plans, least recently used
 * evicted, so a parameter set's lazily built re-sum table survives between
 * calls. Do not free the result; it stays valid until the next call. NULL when
 * the plan does not build. Not for worker threads (they use sf_mg_plan_get). */
const SfMgPlan* sf_mg_plan_cached(const double* ar, const double* ai, size_t n, size_t p,
                                  const double* br, const double* bi, size_t m, size_t q,
                                  double r);

/* The pure machine evaluation at z = zr + i zi. *is_c reports whether the
 * value is complex (false only for the all-real lane: real parameters and
 * z > 0). Returns false to decline (see the contract above). */
bool sf_mg_eval_machine(const SfMgPlan* P, double zr, double zi,
                        double* rr, double* ri, bool* is_c);

/* The full machine-precision answer: the machine evaluation, and on decline
 * the arb engine rounded to double. Returns false only when the value does not
 * exist (a genuine pole / ComplexInfinity / non-finite input) or, in a build
 * without FLINT, when the machine path declined. */
bool sf_mg_eval(const SfMgPlan* P, double zr, double zi,
                double* rr, double* ri, bool* is_c);

/* sf_mg_eval's fallback on its own: the point through the arb engine at 53
 * good bits (false at a point without a value). A buffer loop calls the
 * machine evaluation first and polls its deadline before this, the one slow
 * step (~ms). */
bool sf_mg_eval_arb(const SfMgPlan* P, double zr, double zi,
                    double* rr, double* ri, bool* is_c);

/* p == q and |w| = 1: does G have no value at the point (Indeterminate)?
 * excess = Re(sum a - sum b); on_ray: w is real, log w = i k pi (else k is
 * ignored). See the header comment. */
bool sf_mg_unit_undefined(size_t n, size_t p, size_t m, size_t q, double excess,
                          bool on_ray, long k);

/* The same question for a machine point z of plan P. */
bool sf_mg_point_undefined(const SfMgPlan* P, double zr, double zi);

/* Flattened n-ary layout shared by the ndkernels.c kernel and Compile[]:
 *   v[0] = n + 64 p + 4096 m   (q is implied by the operand count)
 *   v[1] = r
 *   v[2 .. 2+p)       a_1 .. a_p
 *   v[2+p .. 2+p+q)   b_1 .. b_q
 *   v[2+p+q]          z
 * so count = p + q + 3. */
double sf_mg_shape_code(size_t n, size_t p, size_t m);
bool   sf_mg_eval_flat(const double* re, const double* im, size_t count,
                       double* rr, double* ri);

#endif /* MATHILDA_SF_MACHINE_MEIJERG_H */
