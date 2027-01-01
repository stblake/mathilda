/* plotrange_complex.c -- automatic windows for ComplexPlot and ComplexPlot3D:
 * ComplexPlot`EstimatePlotRange (ComplexPlot3D`EstimatePlotRange delegates),
 * the feature routines ComplexPlot`EstimatePlotRange`Zeros, `Poles,
 * `BranchPoints, `BranchCuts, `EssentialSingularities and `Period, and the
 * iterator-less ComplexPlot[f] / ComplexPlot3D[f] forms (through
 * plot_auto_range_rewrite_kind, plotrange.c).
 *
 * Design: docs/design/plot_range_estimation.md §19.  A domain-colouring
 * picture shows the phase of f as hue and its modulus as lightness, so what
 * a reader must see are the points where the phase winds (zeros and poles,
 * with their orders), the points where it is discontinuous on every small
 * circle (branch points, and the cuts of the principal branches that leave
 * them), the points where every value is taken (essential singularities and
 * accumulation points of zeros or poles), the period of a periodic f (two
 * periods of Exp, Sin, Tan), and, for a lone feature, the scale at which the
 * modulus passes through the readable band of the lightness ramp.
 *
 * Every candidate comes from a symbolic source -- Solve over the complexes on
 * f, on its denominator, on the pole and branch arguments of its heads -- or
 * from an argument-principle scan of grids, and is kept only when the
 * numbers confirm it: the winding number of f on two small circles (equal,
 * and matching the growth of log |f|) for a zero or a pole, a discontinuity
 * of f on both circles together with the order of the head's argument for a
 * branch point, and a spread of log |f| that grows as the circle shrinks for
 * an essential singularity.  Everything runs quietly under the budgets of the
 * other estimators (PR_SOLVE_SECS per Solve, PR_BUDGET_2D per estimate). */

#include "plotrange.h"
#include "plotrange_internal.h"
#include "plot_common.h"
#include "arithmetic.h"
#include "assoc.h"
#include "message.h"
#include "symtab.h"
#include <string.h>
#include <complex.h>   /* after every header above: I is a macro */

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef double _Complex cplx;

#define CZ_RING        64      /* samples on a probe circle */
#define CZ_GRID        40      /* cells per axis of an argument-principle grid */
#define CZ_CUT_GRID    96      /* cells per axis when tracing branch cuts */
#define CZ_FAM_K       3       /* family members C = -3 .. 3 */
#define CZ_MAX_OCC     24      /* multivalued occurrences read per body */
#define CZ_BAND        2.0     /* the readable modulus band [1/2, 2] of a lone feature */
#define CZ_MARGIN      2.0     /* across a period: half-width / half-extent of the strip features */
#define CZ_GRID_OX     0.1234567   /* the grid nodes' offset from the axes, in cells */
#define CZ_GRID_OY     0.2345678
#define CZ_GRID_SECS   0.05    /* a slow body's argument-principle grid costs about this */
#define CZ_NEWTON_MIN_EVALS 200  /* a grid's Newton refinements: at least this many values */
#define CZ_GROWTH_DECADES 3.0  /* displayable: |f| within 1000-fold of its level at the features */
#define CZ_GROWTH_FAST 1.5     /* faster than a power: the outer half rises 1.5x the quarter before */
#define CZ_GROWTH_PTS  13      /* samples on a growth transect */
#define CZ_GROWTH_STEPS 12     /* transects per side */
#define CZ_SLOW_EVAL   2e-5    /* seconds a value above which a body is slow (half the circle samples) */

/* ------------------------------------------------------------------ */
/* Numbers and the complex sampler                                     */
/* ------------------------------------------------------------------ */

/* A literal number (real, or Complex of two reals) as a machine complex. */
static bool cz_number(const Expr* e, cplx* out) {
    double r;
    if (expr_to_real_double(e, &r)) {
        if (!isfinite(r)) return false;
        *out = r;
        return true;
    }
    Expr *re, *im;
    if (is_complex((Expr*)e, &re, &im)) {
        double a, b;
        if (expr_to_real_double(re, &a) && expr_to_real_double(im, &b) && isfinite(a) && isfinite(b)) {
            *out = a + b * (cplx)I;
            return true;
        }
    }
    return false;
}

/* e numericized (N) as a machine complex. */
static bool cz_numericize(PrScope* s, const Expr* e, cplx* out) {
    if (cz_number(e, out)) return true;
    Expr* n = pr_eval(s, mk1(SYM_N, expr_copy((Expr*)e)));
    bool ok = n && cz_number(n, out);
    expr_free(n);
    return ok;
}

/* The machine complex z as an expression: a real when its imaginary part is
 * negligible beside its size (rounding left by Solve or Newton). */
static Expr* cz_expr(cplx z) {
    double a = creal(z), b = cimag(z);
    double m = fmax(1.0, cabs(z));
    if (fabs(b) < 1e-12 * m) return expr_new_real(fabs(a) < 1e-14 ? 0.0 : a);
    if (fabs(a) < 1e-12 * m) a = 0.0;
    return mk2(SYM_Complex, expr_new_real(a), expr_new_real(b));
}

/* f(z) for complex z: compiled with a complex argument when possible
 * (autocompile_new_z, as ComplexPlot samples), else the interpreter with the
 * variable bound to Complex[x, y].
 *
 * The interpreter's fallback is needed where the compiled kernel declines
 * and the value is an ordinary one (MathieuC's machine kernel declines near
 * a real zero at a tiny imaginary part, 0.1 ms a value; the interpreter's
 * Zeta is the only one there is, 0.4 ms).  It is useless where f has left
 * the range any window can show: MathieuC[3, 1, z] is 10^13 .. 10^294 over
 * most of the rows |Im z| > 4 of [-10, 10]^2, beyond the machine range from
 * 10 + 10 I, and there the kernel declines and the interpreter takes 2-3 ms
 * for a huge value and 10-20 ms (arbitrary precision) for an overflowing
 * one: 246 such values were 3.2 s of MathieuC's 3.7 s estimate, and left the
 * classification and the window past the budget (the fallback window).
 * So when a survey of a region samples at step h (the grids' nodes, the
 * check that the window is defined, the growth transects), a costly
 * interpreter value (over CZ_INTERP_COSTLY seconds) that is no machine number
 * or exceeds 10^CZ_HUGE_LOG is recorded, and the survey does not ask the
 * interpreter again within CZ_SKIP_NEAR h of a recorded point -- where the
 * skipped point is recorded too, so the skipped set spreads through the
 * region where the kernel declines next to a useless value and stops where
 * the kernel works again (the grids evaluate from the origin outward, so it
 * is entered from inside, alike in every direction).  The circles and
 * Newton steps about a feature are local and always ask: MathieuC's kernel
 * declines at the real zeros too, at a tiny imaginary part, where the
 * interpreter is cheap and right. */
#define CZ_INTERP_COSTLY 2e-4
#define CZ_HUGE_LOG      15.0
#define CZ_SKIP_NEAR     1.5

typedef struct {
    size_t evals;         /* values asked for */
    size_t interp;        /* of which by the interpreter */
    double secs;          /* time spent on the values kept */
    cplx*  useless;       /* the costly useless interpreter points of surveys ... */
    double* urad;         /* ... and the radius about each where a survey does not ask */
    size_t nuseless, capuseless;
    double survey;        /* > 0: a survey of a region is sampling at this step (the skip applies) */
} CzCost;

typedef struct {
    Expr*         body;   /* borrowed */
    AutoCompiled* ac;
    CzCost*       cost;   /* owned; mutable through a const CzFn */
    int           ring;   /* samples on a probe circle (fewer for a slow body) */
} CzFn;

/* Evaluations made by the estimate in progress, over every CzFn it opens
 * (plot_estimate_complex_cost). */
static size_t cz_total_evals, cz_total_interp, cz_total_wasted;

static void czfn_init(CzFn* f, PrScope* s, Expr* body) {
    f->body = body;
    f->ac = body ? autocompile_new_z(body, (const Expr* const*)s->vars, 1) : NULL;
    f->cost = calloc(1, sizeof(CzCost));
    f->ring = CZ_RING;
}

static void czfn_free(CzFn* f) {
    if (f->cost) { free(f->cost->useless); free(f->cost->urad); }
    if (f->ac) autocompiled_free(f->ac);
    free(f->cost);
    f->ac = NULL;
    f->cost = NULL;
    f->body = NULL;
}

/* Seconds per value of f so far (0 before the first). */
static double czfn_per_eval(const CzFn* f) {
    return f->cost && f->cost->evals ? f->cost->secs / (double)f->cost->evals : 0;
}

/* Is z within the radius of a recorded useless point? */
static bool cz_near_useless(const CzCost* c, cplx z) {
    for (size_t i = c->nuseless; i-- > 0;)     /* newest first: the neighbours */
        if (cabs(z - c->useless[i]) <= c->urad[i]) return true;
    return false;
}

/* Record a useless point met by a survey sampling at step h: no survey
 * asks the interpreter again within CZ_SKIP_NEAR h of it. */
static void cz_note_useless(CzCost* c, cplx z, double h) {
    if (c->nuseless == c->capuseless) {
        c->capuseless = c->capuseless ? 2 * c->capuseless : 64;
        c->useless = realloc(c->useless, sizeof(cplx) * c->capuseless);
        c->urad = realloc(c->urad, sizeof(double) * c->capuseless);
    }
    c->useless[c->nuseless] = z;
    c->urad[c->nuseless++] = CZ_SKIP_NEAR * h;
}

/* A survey of a region sampling at step h begins (h > 0) or ends (0). */
static void czfn_survey(const CzFn* f, double h) { if (f->cost) f->cost->survey = h; }

/* True and *w set iff f(z) is a finite complex number. */
static bool cz_at(PrScope* s, const CzFn* f, cplx z, cplx* w) {
    if (!f->body) return false;
    CzCost* c = f->cost;
    double t0 = pr_now();
    c->evals++;
    cz_total_evals++;
    if (f->ac) {
        cplx out;
        if (autocompiled_eval_z(f->ac, &z, &out)) {
            c->secs += pr_now() - t0;
            if (isfinite(creal(out)) && isfinite(cimag(out))) { *w = out; return true; }
            return false;
        }
        if (c->survey > 0 && cz_near_useless(c, z)) {
            /* presumed useless too: the skipped set grows through the region
             * where the kernel declines, and stops where it works again */
            cz_note_useless(c, z, c->survey);
            return false;
        }
    }
    c->interp++;
    cz_total_interp++;
    Expr* v = mk2(SYM_Complex, expr_new_real(creal(z)), expr_new_real(cimag(z)));
    iter_bind(s->vars[0], v);
    expr_free(v);
    Expr* r = evaluate(f->body);
    bool ok = cz_number(r, w);
    expr_free(r);
    double dt = pr_now() - t0;
    if (!ok) cz_total_wasted++;
    if (f->ac && dt > CZ_INTERP_COSTLY && (!ok || !(log10(cabs(*w)) <= CZ_HUGE_LOG))) {
        /* its cost is not the cost per value ahead */
        if (c->survey > 0) cz_note_useless(c, z, c->survey);
    } else
        c->secs += dt;
    return ok;
}

/* ------------------------------------------------------------------ */
/* Probe circles                                                       */
/* ------------------------------------------------------------------ */

/* What a circle of radius rho about z0 shows of f: the winding number of
 * the phase, the discontinuities (a jump between neighbouring samples that
 * does not shrink when its arc is resampled), and log10 |f| over it. */
typedef struct {
    int    defined;       /* samples with a finite value */
    bool   ok;            /* every sample finite and nonzero */
    int    winding;
    int    jumps;
    double lmin, lmax, lmean;
} CzRing;

static void cz_ring(PrScope* s, const CzFn* f, cplx z0, double rho, int n, bool want_jumps, CzRing* out) {
    cplx w[CZ_RING + 1];
    bool d[CZ_RING + 1];
    if (n > CZ_RING) n = CZ_RING;
    out->defined = 0;
    out->ok = true;
    out->winding = 0;
    out->jumps = 0;
    out->lmin = INFINITY;
    out->lmax = -INFINITY;
    out->lmean = 0;
    for (int k = 0; k < n; k++) {
        double th = 2 * M_PI * k / n;
        d[k] = cz_at(s, f, z0 + rho * (cos(th) + sin(th) * (cplx)I), &w[k]) && cabs(w[k]) > 0;
        if (!d[k]) { out->ok = false; continue; }
        out->defined++;
        double l = log10(cabs(w[k]));
        if (l < out->lmin) out->lmin = l;
        if (l > out->lmax) out->lmax = l;
        out->lmean += l;
    }
    if (out->defined) out->lmean /= out->defined;
    if (!out->ok) return;
    w[n] = w[0];
    double diff[CZ_RING], sorted[CZ_RING];
    double wind = 0;
    for (int k = 0; k < n; k++) {
        wind += carg(w[k + 1] * conj(w[k]));
        diff[k] = sorted[k] = cabs(w[k + 1] - w[k]);
    }
    out->winding = (int)lround(wind / (2 * M_PI));
    if (!want_jumps) return;
    qsort(sorted, (size_t)n, sizeof(double), dbl_cmp);
    double med = sorted[n / 2];
    /* a jump: one of the largest steps, above the median, that keeps (half)
     * its size when its arc is resampled 16 times -- a smooth step shrinks
     * 16-fold.  The six largest are tried: a jump can be small beside the
     * smooth steps (z^Pi turns its phase by 2 Pi (Pi - 3) across its cut) */
    double floor_abs = 1e-12 * pow(10, out->lmax);
    int tried = 0;
    for (int r = n - 1; r >= 0 && tried < 6; r--) {
        double target = sorted[r];
        if (!(target > 1.5 * med) || !(target > floor_abs)) break;
        if (r < n - 1 && sorted[r + 1] == target) continue;     /* ties: done below */
        for (int k = 0; k < n && tried < 6; k++) {
            if (diff[k] != target) continue;
            tried++;
            double th0 = 2 * M_PI * k / n, dth = 2 * M_PI / n / 16;
            cplx prev = w[k], cur;
            double big = 0;
            bool all = true;
            for (int j = 1; j <= 16; j++) {
                double th = th0 + j * dth;
                if (j == 16) cur = w[k + 1];
                else if (!cz_at(s, f, z0 + rho * (cos(th) + sin(th) * (cplx)I), &cur)) { all = false; break; }
                double st = cabs(cur - prev);
                if (st > big) big = st;
                prev = cur;
            }
            if (!all || big > 0.5 * diff[k]) out->jumps++;
        }
    }
    if (out->jumps) out->winding = 0;
}

/* ------------------------------------------------------------------ */
/* Candidates, families                                                */
/* ------------------------------------------------------------------ */

enum { CZK_ZERO = 0, CZK_POLE, CZK_BRANCH, CZK_ESS, CZK_N };

typedef struct {
    cplx z;
    unsigned char kind;   /* the feature sought */
    signed char fam;      /* the family it is a member of, or -1 */
    short occ, val;       /* BRANCH: the occurrence and branch value */
    bool partial;         /* from a search that sees only part of the plane
                             (the grids; NSolve of a transcendental equation) */
} CzCand;

typedef struct { CzCand* c; size_t n, cap; } CzCands;

static void cands_push(CzCands* C, cplx z, int kind, int fam, int occ, int val) {
    if (!isfinite(creal(z)) || !isfinite(cimag(z)) || cabs(z) > 1e12 || C->n >= PR_MAX_FEATURES) return;
    if (C->n == C->cap) {
        C->cap = C->cap ? 2 * C->cap : 32;
        C->c = realloc(C->c, sizeof(CzCand) * C->cap);
    }
    CzCand* c = &C->c[C->n++];
    c->z = z;
    c->kind = (unsigned char)kind;
    c->fam = (signed char)fam;
    c->occ = (short)occ;
    c->val = (short)val;
    c->partial = false;
}

/* Solution families met (Solve answers with C[k]): the value, the kind of
 * feature its equation seeks, the accumulation point (the value at
 * C -> Infinity, when finite), and, once classified, how many members were
 * confirmed. */
#define CZ_MAX_FAM 32
typedef struct {
    Expr* val[CZ_MAX_FAM];
    unsigned char kind[CZ_MAX_FAM];
    int   confirmed[CZ_MAX_FAM];
    cplx  acc[CZ_MAX_FAM];
    bool  has_acc[CZ_MAX_FAM];
    int   n;
} CzFams;

/* The member of a family at C[_] = k, or the limit C[_] -> Infinity (kinf):
 * false when not a finite number or its condition fails. */
static bool cz_family_at(PrScope* s, const Expr* val, int64_t k, bool kinf, cplx* out) {
    const Expr* v = val;
    const Expr* cond = NULL;
    if (head_name(val) == SYM_ConditionalExpression && val->data.function.arg_count == 2) {
        v = val->data.function.args[0];
        cond = val->data.function.args[1];
    }
    Expr* by = kinf ? expr_new_symbol(SYM_Infinity) : expr_new_integer(k);
    Expr* rule = mk2(SYM_Rule, mk1(SYM_C, expr_new_function(expr_new_symbol(SYM_Blank), NULL, 0)), by);
    Expr* pair = mk2(SYM_List, expr_copy((Expr*)v),
                     (cond && !kinf) ? expr_copy((Expr*)cond) : expr_new_symbol(SYM_True));
    Expr* r = pr_eval(s, mk2(SYM_ReplaceAll, pair, rule));
    bool ok = head_name(r) == SYM_List && r->data.function.arg_count == 2
              && sym_is(r->data.function.args[1], SYM_True)
              && cz_numericize(s, r->data.function.args[0], out);
    expr_free(r);
    return ok;
}

/* Solve[lhs == 0, z] over the complexes (NSolve when it declines and
 * `nsolve_too`), the solutions pushed as candidates of `kind`; a family
 * (C[k]) pushes its members C = -3 .. 3 and is recorded. */
static void cz_solve(PrScope* s, Expr* lhs, int kind, int occ, int val, bool nsolve_too,
                     CzCands* out, CzFams* fams) {
    Expr* var = s->vars[0];
    if (!lhs || !mentions(lhs, var) || !pr_solvable(lhs)) { expr_free(lhs); return; }
    Expr* eq = mk2(SYM_Equal, lhs, expr_new_integer(0));
    Expr* r = pr_guarded(s, mk2(SYM_Solve, expr_copy(eq), expr_copy(var)), PR_SOLVE_SECS);
    bool solved = r && head_name(r) == SYM_List;
    bool partial = false;
    if (!solved && nsolve_too) {
        expr_free(r);
        r = pr_guarded(s, mk2(SYM_NSolve, expr_copy(eq), expr_copy(var)), PR_NSOLVE_SECS);
        solved = r && head_name(r) == SYM_List;
        /* NSolve finds every root of a polynomial, of anything else those in
         * its own search region */
        if (solved) {
            Expr* pq = pr_eval(s, mk2(SYM_PolynomialQ, mk1(SYM_Numerator, mk1(SYM_Together, expr_copy(lhs))),
                                      expr_copy(var)));
            partial = !sym_is(pq, SYM_True);
            expr_free(pq);
        }
    }
    expr_free(eq);
    size_t first = out->n;
    if (!solved) { expr_free(r); return; }
    size_t nsol = r->data.function.arg_count;
    if (nsol > PR_MAX_SOLUTIONS) nsol = PR_MAX_SOLUTIONS;
    for (size_t i = 0; i < nsol && !pr_expired(s); i++) {
        Expr* sol = r->data.function.args[i];
        if (head_name(sol) != SYM_List || sol->data.function.arg_count != 1) continue;
        Expr* rule = sol->data.function.args[0];
        if (head_name(rule) != SYM_Rule || rule->data.function.arg_count != 2
            || !sym_is(rule->data.function.args[0], var->data.symbol.name)) continue;
        Expr* v = rule->data.function.args[1];
        if (pr_has_C(v)) {
            int fi = -1;
            if (fams->n < CZ_MAX_FAM) {
                fi = fams->n++;
                fams->val[fi] = expr_copy(v);
                fams->kind[fi] = (unsigned char)kind;
                fams->confirmed[fi] = 0;
                fams->has_acc[fi] = false;
                fams->acc[fi] = 0;
            }
            for (int k = -CZ_FAM_K; k <= CZ_FAM_K; k++) {
                cplx m;
                if (cz_family_at(s, v, k, false, &m)) cands_push(out, m, kind, fi, occ, val);
            }
            if (fi >= 0) {
                cplx a;
                if (cz_family_at(s, v, 0, true, &a)) { fams->acc[fi] = a; fams->has_acc[fi] = true; }
            }
        } else {
            cplx z;
            if (cz_numericize(s, v, &z)) cands_push(out, z, kind, -1, occ, val);
        }
    }
    for (size_t i = first; i < out->n; i++) out->c[i].partial = partial;
    expr_free(r);
}

/* ------------------------------------------------------------------ */
/* Multivalued heads: branch values and principal cuts                 */
/* ------------------------------------------------------------------ */

/* A branch value of a head (where its argument u puts it at a branch
 * point): the value (finite, or infinite), and the branching type: an
 * algebraic exponent p/q (the head behaves like (u - b)^(p/q)) or
 * logarithmic. */
typedef struct { double re, im; bool inf; int p, q; } CzBVal;   /* q == 0: logarithmic */

/* A segment of a head's principal cut in the u-plane: s + d t, 0 <= t <= len
 * (len INFINITY for a ray). */
typedef struct { double sre, sim, dre, dim, len; } CzSeg;

/* The cut condition's shape: Im[u] == 0 (or Re[u] == 0 when `imag`) with a
 * condition on the other part. */
enum { CC_NEG, CC_ABS_GE1, CC_ABS_LE1, CC_LE1, CC_ABS_LT1, CC_NEG_OR_GT1, CC_LE_M1E };

typedef struct {
    const char* const* head;   /* the head's SYM_ pointer */
    int nb;
    CzBVal b[3];
    int ns;
    CzSeg seg[2];
    bool imag;                 /* the cut lies on the imaginary u-axis */
    int cond;
} CzBranchHead;

#define LOG_ 0, 0
static const CzBranchHead cz_branch_heads[] = {
    { &SYM_Log,        2, { {0, 0, false, LOG_}, {0, 0, true, LOG_} },
      1, { {0, 0, -1, 0, INFINITY} }, false, CC_NEG },
    { &SYM_ArcSin,     3, { {1, 0, false, 1, 2}, {-1, 0, false, 1, 2}, {0, 0, true, LOG_} },
      2, { {1, 0, 1, 0, INFINITY}, {-1, 0, -1, 0, INFINITY} }, false, CC_ABS_GE1 },
    { &SYM_ArcCos,     3, { {1, 0, false, 1, 2}, {-1, 0, false, 1, 2}, {0, 0, true, LOG_} },
      2, { {1, 0, 1, 0, INFINITY}, {-1, 0, -1, 0, INFINITY} }, false, CC_ABS_GE1 },
    { &SYM_ArcTan,     2, { {0, 1, false, LOG_}, {0, -1, false, LOG_} },
      2, { {0, 1, 0, 1, INFINITY}, {0, -1, 0, -1, INFINITY} }, true, CC_ABS_GE1 },
    { &SYM_ArcCot,     2, { {0, 1, false, LOG_}, {0, -1, false, LOG_} },
      1, { {0, -1, 0, 1, 2} }, true, CC_ABS_LE1 },
    { &SYM_ArcSinh,    3, { {0, 1, false, 1, 2}, {0, -1, false, 1, 2}, {0, 0, true, LOG_} },
      2, { {0, 1, 0, 1, INFINITY}, {0, -1, 0, -1, INFINITY} }, true, CC_ABS_GE1 },
    { &SYM_ArcCosh,    3, { {1, 0, false, 1, 2}, {-1, 0, false, 1, 2}, {0, 0, true, LOG_} },
      1, { {1, 0, -1, 0, INFINITY} }, false, CC_LE1 },
    { &SYM_ArcTanh,    2, { {1, 0, false, LOG_}, {-1, 0, false, LOG_} },
      2, { {1, 0, 1, 0, INFINITY}, {-1, 0, -1, 0, INFINITY} }, false, CC_ABS_GE1 },
    { &SYM_ArcCoth,    2, { {1, 0, false, LOG_}, {-1, 0, false, LOG_} },
      1, { {-1, 0, 1, 0, 2} }, false, CC_ABS_LE1 },
    { &SYM_ArcSec,     3, { {1, 0, false, 1, 2}, {-1, 0, false, 1, 2}, {0, 0, false, LOG_} },
      1, { {-1, 0, 1, 0, 2} }, false, CC_ABS_LT1 },
    { &SYM_ArcCsc,     3, { {1, 0, false, 1, 2}, {-1, 0, false, 1, 2}, {0, 0, false, LOG_} },
      1, { {-1, 0, 1, 0, 2} }, false, CC_ABS_LT1 },
    { &SYM_ArcSech,    3, { {1, 0, false, 1, 2}, {-1, 0, false, 1, 2}, {0, 0, false, LOG_} },
      2, { {0, 0, -1, 0, INFINITY}, {1, 0, 1, 0, INFINITY} }, false, CC_NEG_OR_GT1 },
    { &SYM_ArcCsch,    3, { {0, 1, false, 1, 2}, {0, -1, false, 1, 2}, {0, 0, false, LOG_} },
      1, { {0, -1, 0, 1, 2} }, true, CC_ABS_LT1 },
    { &SYM_ProductLog, 2, { {-0.36787944117144233, 0, false, 1, 2}, {0, 0, true, LOG_} },
      1, { {-0.36787944117144233, 0, -1, 0, INFINITY} }, false, CC_LE_M1E },
    { &SYM_LogGamma,   2, { {0, 0, false, LOG_}, {0, 0, true, LOG_} },
      1, { {0, 0, -1, 0, INFINITY} }, false, CC_NEG },
};
#undef LOG_
#define CZ_NBRANCH_HEADS (sizeof cz_branch_heads / sizeof cz_branch_heads[0])

/* One multivalued occurrence in the body: the subexpression, its argument,
 * and its head's branch data (for a power u^a, built from a). */
typedef struct {
    Expr* fn;            /* borrowed: the occurrence (Log[u], u^(1/2), ...) */
    Expr* u;             /* borrowed */
    CzBranchHead h;      /* for Power: filled in from the exponent */
} CzOcc;

typedef struct {
    CzOcc o[CZ_MAX_OCC];
    int n;
} CzOccs;

/* The branch data of u^a: a rational non-integer p/q is algebraic at 0 and
 * infinity; any other non-integer exponent (irrational, complex) is
 * logarithmic there.  False when a is an integer or not numeric. */
static bool cz_power_branch(PrScope* s, const Expr* a, CzBranchHead* h) {
    int p = 0, q = 0;
    if (a->type == EXPR_INTEGER) return false;
    if (head_name(a) == SYM_Rational && a->data.function.arg_count == 2
        && a->data.function.args[0]->type == EXPR_INTEGER && a->data.function.args[1]->type == EXPR_INTEGER) {
        int64_t pp = a->data.function.args[0]->data.integer, qq = a->data.function.args[1]->data.integer;
        if (qq <= 1 || llabs((long long)pp) > 1000000 || qq > 1000000) return false;
        p = (int)pp;
        q = (int)qq;
    } else {
        cplx v;
        if (!cz_numericize(s, a, &v)) return false;
        if (fabs(cimag(v)) < 1e-14 && fabs(creal(v) - round(creal(v))) < 1e-14) return false;
        if (fabs(cimag(v)) < 1e-14) {
            /* an approximate rational exponent (z^2.5) is algebraic */
            double x = fabs(creal(v)), t = x, h0 = 0, h1 = 1, k0 = 1, k1 = 0;
            for (int it = 0; it < 20 && k1 <= 1000; it++) {
                double an = floor(t), h2 = an * h1 + h0, k2 = an * k1 + k0;
                h0 = h1; h1 = h2; k0 = k1; k1 = k2;
                if (k1 <= 1000 && fabs(x - h1 / k1) <= 1e-12 * fmax(1.0, x)) {
                    p = (int)(creal(v) < 0 ? -h1 : h1);
                    q = (int)k1;
                    break;
                }
                if (t - an < 1e-15) break;
                t = 1 / (t - an);
            }
        }
    }
    memset(h, 0, sizeof *h);
    h->head = &SYM_Power;
    h->nb = 2;
    h->b[0].inf = false;
    h->b[0].p = p; h->b[0].q = q;
    h->b[1].inf = true;
    h->b[1].p = -p; h->b[1].q = q;
    h->ns = 1;
    h->seg[0].dre = -1;
    h->seg[0].len = INFINITY;
    h->cond = CC_NEG;
    return true;
}

/* -b for a branch value, exact where it is an integer point (or -1/E). */
static Expr* cz_neg_bval(const CzBVal* bv) {
    if (fabs(bv->re + 0.36787944117144233) < 1e-15 && bv->im == 0)
        return mk2(SYM_Power, expr_new_symbol(SYM_E), expr_new_integer(-1));
    if (bv->re == floor(bv->re) && bv->im == floor(bv->im)) {
        Expr* re = expr_new_integer((int64_t)-bv->re);
        if (bv->im == 0) return re;
        return mk2(SYM_Complex, re, expr_new_integer((int64_t)-bv->im));
    }
    return cz_expr(-(bv->re + bv->im * (cplx)I));
}

static bool cz_occ_dup(const CzOccs* O, const Expr* fn) {
    for (int i = 0; i < O->n; i++) if (expr_eq(O->o[i].fn, fn)) return true;
    return false;
}

/* ------------------------------------------------------------------ */
/* The structural walk: pole, branch and essential-singularity sources */
/* ------------------------------------------------------------------ */

/* Heads whose function is entire or meromorphic and transcendental, so a pole
 * of the argument is an essential (or non-isolated) singularity of the
 * composition. */
static bool cz_transcendental_head(const char* h) {
    return h == SYM_Exp || h == SYM_Sin || h == SYM_Cos || h == SYM_Tan || h == SYM_Cot
        || h == SYM_Sec || h == SYM_Csc || h == SYM_Sinh || h == SYM_Cosh || h == SYM_Tanh
        || h == SYM_Coth || h == SYM_Sech || h == SYM_Csch || h == SYM_Gamma || h == SYM_Erf
        || h == SYM_Erfc || h == SYM_Erfi || h == SYM_Zeta;
}

typedef struct {
    PrScope* s;
    CzCands* cands;
    CzFams*  fams;
    CzOccs*  occs;
    bool     pole_family;   /* Gamma-type poles: infinitely many */
} CzWalk;

static void cz_walk(CzWalk* W, const Expr* e, int depth) {
    Expr* var = W->s->vars[0];
    if (!e || e->type != EXPR_FUNCTION || depth > 64 || !mentions(e, var) || pr_expired(W->s)) return;
    const char* h = head_name(e);
    size_t argc = e->data.function.arg_count;
    Expr* const* a = e->data.function.args;
    if (h && argc == 1) {
        Expr* u = a[0];
        /* poles of the meromorphic heads: their denominators' zeros */
        const char* den = NULL;
        if (h == SYM_Tan || h == SYM_Sec) den = SYM_Cos;
        else if (h == SYM_Cot || h == SYM_Csc) den = SYM_Sin;
        else if (h == SYM_Tanh || h == SYM_Sech) den = SYM_Cosh;
        else if (h == SYM_Coth || h == SYM_Csch) den = SYM_Sinh;
        if (den) cz_solve(W->s, mk1(den, expr_copy(u)), CZK_POLE, -1, -1, false, W->cands, W->fams);
        if (h == SYM_Gamma) {
            /* u = 0, -1, -2, ...: representatives, the set infinite */
            for (int k = 0; k <= 2 * CZ_FAM_K && !pr_expired(W->s); k++)
                cz_solve(W->s, mk2(SYM_Plus, expr_copy(u), expr_new_integer(k)), CZK_POLE, -1, -1, true,
                         W->cands, W->fams);
            W->pole_family = true;
        }
        if (h == SYM_Zeta)
            cz_solve(W->s, mk2(SYM_Plus, expr_copy(u), expr_new_integer(-1)), CZK_POLE, -1, -1, true,
                     W->cands, W->fams);
        /* essential singularities: the poles of a transcendental head's argument */
        if (cz_transcendental_head(h)) {
            Expr* d = pr_eval(W->s, mk1(SYM_Denominator, mk1(SYM_Together, expr_copy(u))));
            cz_solve(W->s, d, CZK_ESS, -1, -1, true, W->cands, W->fams);
        }
        /* multivalued heads */
        for (size_t i = 0; i < CZ_NBRANCH_HEADS; i++) {
            if (*cz_branch_heads[i].head != h) continue;
            if (W->occs->n < CZ_MAX_OCC && !cz_occ_dup(W->occs, e)) {
                CzOcc* o = &W->occs->o[W->occs->n++];
                o->fn = (Expr*)e;
                o->u = u;
                o->h = cz_branch_heads[i];
            }
            break;
        }
    }
    if (h == SYM_Power && argc == 2) {
        Expr* b = a[0];
        Expr* x = a[1];
        if (!mentions(x, var)) {
            CzBranchHead bh;
            if (cz_power_branch(W->s, x, &bh) && W->occs->n < CZ_MAX_OCC && !cz_occ_dup(W->occs, e)) {
                CzOcc* o = &W->occs->o[W->occs->n++];
                o->fn = (Expr*)e;
                o->u = b;
                o->h = bh;
            }
        } else if (!mentions(b, var)) {
            /* b^u = Exp[u Log[b]]: essential at the poles of u */
            Expr* d = pr_eval(W->s, mk1(SYM_Denominator, mk1(SYM_Together, expr_copy(x))));
            cz_solve(W->s, d, CZK_ESS, -1, -1, true, W->cands, W->fams);
        } else {
            /* u^v, both in z: Exp[v Log[u]], logarithmic at the zeros of u */
            if (W->occs->n < CZ_MAX_OCC && !cz_occ_dup(W->occs, e)) {
                CzOcc* o = &W->occs->o[W->occs->n++];
                o->fn = (Expr*)e;
                o->u = b;
                o->h = cz_branch_heads[0];   /* Log */
                o->h.head = &SYM_Power;
            }
        }
    }
    for (size_t i = 0; i < argc; i++) cz_walk(W, a[i], depth + 1);
}

/* ------------------------------------------------------------------ */
/* The argument-principle grid                                         */
/* ------------------------------------------------------------------ */

/* Newton's method from z on f (pole: on 1/f), the derivative by a central
 * difference, at most 40 steps and never further than `reach` from the
 * start.  False when it does not converge.  Converged: a step below 1e-13
 * of the size, or -- at the noise floor of the values, which a kernel
 * accurate to a few ulps of a large intermediate reaches well above 1e-13
 * (MathieuC) -- a step below 1e-8 of the size that no longer halves: every
 * Newton run there took all 40 steps, 120 values. */
static bool cz_newton(PrScope* s, const CzFn* f, bool pole, int m, cplx* z, double reach) {
    cplx z0 = *z, x = *z;
    double prev = INFINITY;
    if (m == 0) m = 1;
    m = abs(m);
    for (int it = 0; it < 40; it++) {
        double h = 1e-7 * fmax(1.0, cabs(x));
        cplx w, wp, wm;
        if (!cz_at(s, f, x, &w) || !cz_at(s, f, x + h, &wp) || !cz_at(s, f, x - h, &wm)) {
            if (!pole) return false;
            /* at a pole the value itself is undefined: close enough */
            *z = x;
            return cabs(x - z0) <= reach;
        }
        if (pole) { w = 1 / w; wp = 1 / wp; wm = 1 / wm; }
        cplx dw = (wp - wm) / (2 * h);
        if (cabs(dw) == 0 || !isfinite(creal(dw))) return false;
        cplx step = m * w / dw;
        x -= step;
        if (cabs(x - z0) > reach) return false;
        double st = cabs(step), sz = fmax(1.0, cabs(x));
        if (st < 1e-13 * sz || (st < 1e-8 * sz && st > 0.5 * prev)) { *z = x; return true; }
        prev = st;
    }
    *z = x;
    return true;
}

static int cz_abs_cmp(const void* a, const void* b);

/* The winding number of f around the boundary of the square cell of side h
 * at corner x0 sampled k times per edge (counterclockwise from x0), the
 * corner values given; 0 with *ok false when a value is undefined. */
static int cz_cell_boundary(PrScope* s, const CzFn* f, cplx x0, double h, const cplx cw[4], int k, bool* ok) {
    static const double off[5][2] = { { 0, 0 }, { 1, 0 }, { 1, 1 }, { 0, 1 }, { 0, 0 } };
    double wind = 0;
    cplx prev = cw[0];
    *ok = true;
    for (int e = 0; e < 4; e++)
        for (int j = 1; j <= k; j++) {
            cplx cur;
            if (j == k) cur = cw[(e + 1) & 3];
            else {
                double t = (double)j / k;
                double ox = off[e][0] + t * (off[e + 1][0] - off[e][0]), oy = off[e][1] + t * (off[e + 1][1] - off[e][1]);
                if (!cz_at(s, f, x0 + h * (ox + oy * (cplx)I), &cur) || cabs(cur) == 0) { *ok = false; return 0; }
            }
            wind += carg(cur * conj(prev));
            prev = cur;
        }
    return (int)lround(wind / (2 * M_PI));
}

/* The winding number of f around a grid cell from its corner values cw,
 * trusted only when the edges sampled twice as finely agree: where f
 * oscillates faster than the grid -- MathieuC[3, 1, z] where it grows: its
 * phase turns by 270 degrees along one edge of a cell of a 40 x 40 grid over
 * [-10, 10]^2, which the corners read as -90 -- the corners gave windings of
 * -1, poles of an entire function, and Newton's method was run from each.
 * A nonzero reading is checked on 8 boundary points, and on 16 when those
 * disagree; two readings that differ give 0 (the cell is unresolved). */
static int cz_cell_winding(PrScope* s, const CzFn* f, cplx x0, double h, const cplx cw[4]) {
    bool ok;
    int m4 = cz_cell_boundary(s, f, x0, h, cw, 1, &ok);
    if (m4 == 0) return 0;
    int m8 = cz_cell_boundary(s, f, x0, h, cw, 2, &ok);
    if (!ok) return 0;
    if (m8 == m4) return m4;
    int m16 = cz_cell_boundary(s, f, x0, h, cw, 4, &ok);
    return ok && m16 == m8 ? m8 : 0;
}

/* On an n x n grid over [-S, S]^2: the cells around which the phase winds
 * (wrapped differences of the four corner values), refined by Newton's
 * method and pushed as zero or pole candidates.  A cell crossed by a cut has
 * an arbitrary winding; the circle test drops what it gives. */
static void cz_grid_scan(PrScope* s, const CzFn* f, double S, int n, CzCands* out) {
    size_t N = (size_t)(n + 1) * (size_t)(n + 1);
    cplx* w = malloc(sizeof(cplx) * N);
    bool* d = malloc(N);
    double h = 2 * S / n;
    /* the nodes are offset from the axes, where the features of the
     * examples sit, by a good fraction of a cell: a row of nodes a hair
     * above a zero on the real axis (the offset was 0.0023 of a cell) sees
     * the phase turn by very nearly Pi between two nodes, and the sign of
     * that turn -- so the cell's winding -- is decided by rounding: the real
     * zeros of MathieuC[3, 1, z] and BesselJ[0, z] were all missed.
     * They are evaluated from the origin outward, so that a region the
     * interpreter cannot usefully answer (cz_at) is entered from the inside
     * and skipped alike in every direction (row by row, it was entered from
     * below and skipped down to the real axis, while the rows above were
     * evaluated: a lopsided set of zeros). */
    double (*ord)[2] = malloc(sizeof(double[2]) * N);
    for (size_t k = 0; k < N; k++) {
        int ix = (int)(k % (size_t)(n + 1)), iy = (int)(k / (size_t)(n + 1));
        ord[k][0] = hypot(-S + ix * h + CZ_GRID_OX * h, -S + iy * h + CZ_GRID_OY * h);
        ord[k][1] = (double)k;
    }
    qsort(ord, N, sizeof(double[2]), cz_abs_cmp);
    czfn_survey(f, h);
    for (size_t q = 0; q < N && !pr_expired(s); q++) {
        size_t k = (size_t)ord[q][1];
        int ix = (int)(k % (size_t)(n + 1)), iy = (int)(k / (size_t)(n + 1));
        cplx z = (-S + ix * h + CZ_GRID_OX * h) + (-S + iy * h + CZ_GRID_OY * h) * (cplx)I;
        d[k] = cz_at(s, f, z, &w[k]) && cabs(w[k]) > 0;
    }
    free(ord);
    /* the cells that wind, nearest the origin first (a slow body's Newton
     * budget is spent on the central ones) */
    typedef struct { double r; cplx z; int m; } Wc;
    Wc* wc = NULL;
    size_t nwc = 0, capwc = 0;
    for (int iy = 0; iy < n && !pr_expired(s); iy++)
        for (int ix = 0; ix < n; ix++) {
            size_t k00 = (size_t)iy * (n + 1) + ix, k10 = k00 + 1, k11 = k10 + (n + 1), k01 = k00 + (n + 1);
            if (!d[k00] || !d[k10] || !d[k11] || !d[k01]) continue;
            cplx x0 = (-S + ix * h + CZ_GRID_OX * h) + (-S + iy * h + CZ_GRID_OY * h) * (cplx)I;
            cplx cw[4] = { w[k00], w[k10], w[k11], w[k01] };
            int m = cz_cell_winding(s, f, x0, h, cw);
            if (m == 0) continue;
            if (nwc == capwc) { capwc = capwc ? 2 * capwc : 16; wc = realloc(wc, sizeof(Wc) * capwc); }
            wc[nwc].z = x0 + 0.5 * h * (1 + (cplx)I);
            wc[nwc].r = cabs(wc[nwc].z);
            wc[nwc].m = m;
            nwc++;
        }
    czfn_survey(f, 0);
    if (nwc > 1) qsort(wc, nwc, sizeof(Wc), cz_abs_cmp);
    size_t evals0 = f->cost->evals;
    double per = czfn_per_eval(f);
    double cap = per > 0 ? fmax(CZ_NEWTON_MIN_EVALS, CZ_GRID_SECS * s->scale / per) : INFINITY;
    for (size_t i = 0; i < nwc && !pr_expired(s); i++) {
        if ((double)(f->cost->evals - evals0) > cap) break;
        cplx z = wc[i].z;
        int m = wc[i].m;
        if (cz_newton(s, f, m < 0, m, &z, 2 * h)) {
            size_t k = out->n;
            cands_push(out, z, m > 0 ? CZK_ZERO : CZK_POLE, -1, -1, -1);
            if (out->n > k) out->c[k].partial = true;
        }
    }
    free(wc);
    free(w);
    free(d);
}

/* ------------------------------------------------------------------ */
/* Classification                                                      */
/* ------------------------------------------------------------------ */

typedef struct {
    cplx z;
    int  kind;
    int  order;          /* zero / pole: the order; branch: 0 */
    int  occ;            /* branch: the occurrence */
    bool partial;        /* only a partial search found it */
} CzFeat;

typedef struct { CzFeat* f; size_t n, cap; } CzFeats;

static void feats_push(CzFeats* F, cplx z, int kind, int order, int occ, bool partial) {
    if (F->n >= PR_MAX_FEATURES) return;
    if (F->n == F->cap) {
        F->cap = F->cap ? 2 * F->cap : 32;
        F->f = realloc(F->f, sizeof(CzFeat) * F->cap);
    }
    F->f[F->n].z = z;
    F->f[F->n].kind = kind;
    F->f[F->n].order = order;
    F->f[F->n].occ = occ;
    F->f[F->n].partial = partial;
    F->n++;
}

/* Everything the estimator and the routines read for one function. */
typedef struct {
    Expr*   g;                    /* borrowed */
    CzFn    f;
    CzCands cands;
    CzFams  fams;
    CzOccs  occs;
    CzFeats feats;                /* confirmed */
    bool    infinite[CZK_N];      /* a family of confirmed members */
    cplx    period_of[CZK_N];     /* the set's period, read from its points (0: none) */
    bool    has_acc[CZK_N];
    cplx    acc_of[CZK_N];
    cplx    period;               /* of f (0: not periodic) */
    double  per_eval;             /* seconds per value of f (measured) */
} CzPool;

/* The probe radius at z0: small beside z0 and a quarter of the distance to
 * the nearest other candidate. */
static double cz_probe_radius(const CzPool* P, cplx z0) {
    double rho = 1e-3 * fmax(1.0, cabs(z0));
    double tol = 1e-9 * fmax(1.0, cabs(z0));
    for (size_t i = 0; i < P->cands.n; i++) {
        double dd = cabs(P->cands.c[i].z - z0);
        if (dd > tol && 0.25 * dd < rho) rho = 0.25 * dd;
    }
    return fmax(rho, 1e-9 * fmax(1.0, cabs(z0)));
}

/* A zero (order > 0) or a pole (order < 0) at z0: the same winding number on
 * circles of radius rho and rho/4, neither cut, and log |f| growing between
 * them at the rate of that order.  0 when neither. */
static int cz_zero_pole_order(PrScope* s, const CzFn* f, cplx z0, double rho) {
    CzRing a, b;
    cz_ring(s, f, z0, rho, f->ring, true, &a);
    if (!a.ok || a.jumps || a.winding == 0) return 0;
    cz_ring(s, f, z0, rho / 4, f->ring, true, &b);
    if (!b.ok || b.jumps || b.winding != a.winding) return 0;
    double slope = (a.lmean - b.lmean) / log10(4.0);
    if (fabs(slope - a.winding) > 0.25 * abs(a.winding) + 0.15) return 0;
    return a.winding;
}

/* The order of u - b (b infinite: of 1/u) at z0, from the winding of u - b
 * on a circle; INT_MIN-like sentinel -1000 when u is cut there. */
static int cz_arg_order(PrScope* s, const Expr* u, const CzBVal* bv, cplx z0, double rho) {
    Expr* g = bv->inf ? expr_copy((Expr*)u)
                      : pr_eval(s, mk2(SYM_Plus, expr_copy((Expr*)u), cz_neg_bval(bv)));
    CzFn fu;
    czfn_init(&fu, s, g);
    CzRing r;
    cz_ring(s, &fu, z0, rho, CZ_RING, true, &r);
    czfn_free(&fu);
    expr_free(g);
    if (!r.ok || r.jumps) return -1000;
    return bv->inf ? -r.winding : r.winding;
}

/* A branch point at z0 of occurrence o (branch value bv): the principal f is
 * cut on circles of radius rho and rho/4, and the head does branch there --
 * logarithmic with u - b of nonzero order, algebraic (u - b)^(p/q) with
 * order k such that k p/q is not an integer (Sqrt[z^2] is cut through 0
 * without branching there). */
static bool cz_is_branch(PrScope* s, const CzPool* P, const CzOcc* o, const CzBVal* bv, cplx z0, double rho) {
    CzRing a, b;
    int n = P->f.ring;
    cz_ring(s, &P->f, z0, rho, n, true, &a);
    if (a.defined < n / 2 || a.jumps == 0) return false;
    cz_ring(s, &P->f, z0, rho / 4, n, true, &b);
    if (b.defined < n / 2 || b.jumps == 0) return false;
    int k = cz_arg_order(s, o->u, bv, z0, rho);
    if (k == -1000) return true;          /* u itself cut: the numbers decide */
    if (k == 0) return false;
    if (bv->q == 0) return true;          /* logarithmic */
    return ((int64_t)k * bv->p) % bv->q != 0;
}

/* The spread of log10 |f| (max - min over the defined samples) on a circle;
 * NAN when fewer than half the samples are defined. */
static double cz_spread(PrScope* s, const CzFn* f, cplx z0, double rho) {
    CzRing r;
    cz_ring(s, f, z0, rho, f->ring, false, &r);
    if (r.defined < f->ring / 2) return NAN;
    return r.lmax - r.lmin;
}

/* An essential singularity at z0 (Casorati-Weierstrass): near it f takes
 * values both huge and tiny, more so on every smaller circle -- the spread
 * of log |f| at least doubles when the radius is quartered (at a pole or a
 * zero it is constant). */
static bool cz_is_essential(PrScope* s, const CzPool* P, cplx z0) {
    double rho = 0.5 * fmax(1.0, cabs(z0));
    double tol = 1e-9 * fmax(1.0, cabs(z0));
    for (size_t i = 0; i < P->feats.n; i++) {
        double dd = cabs(P->feats.f[i].z - z0);
        if (dd > tol && 0.25 * dd < rho) rho = 0.25 * dd;
    }
    /* too close for the machine range (Exp[1/z] overflows within 1/709):
     * larger circles */
    for (int up = 0; up < 4; up++, rho *= 4) {
        double a = cz_spread(s, &P->f, z0, rho);
        double b = cz_spread(s, &P->f, z0, rho / 4);
        if (!isfinite(a) || !isfinite(b)) continue;
        /* growing but not yet past the test: smaller circles (at most two
         * more), where the spread of an essential singularity is larger --
         * Sin[1/(z - 2)] + Exp[1/(z + 1)] spreads 0.7 and 2.3 decades on
         * circles of 0.75 and 0.19 about 2, 18 on one of 0.047; at a pole
         * or a zero the spread stays as it is */
        double r = rho / 4;
        for (int down = 0; down < 2 && !(b > 3 && b >= 2 * a + 1) && b >= 1.5 * a + 0.3; down++) {
            r /= 4;
            double c = cz_spread(s, &P->f, z0, r);
            if (!isfinite(c)) break;
            a = b;
            b = c;
        }
        return b > 3 && b >= 2 * a + 1;
    }
    return false;
}

static bool feat_near(const CzFeats* F, cplx z, int kind) {
    double tol = 1e-7 * fmax(1.0, cabs(z));
    for (size_t i = 0; i < F->n; i++)
        if (F->f[i].kind == kind && cabs(F->f[i].z - z) <= tol) return true;
    return false;
}

/* Remove near-duplicate candidates of the same kind (exact Solve values
 * first, as pushed). */
static void cands_unique(CzCands* C) {
    size_t m = 0;
    for (size_t i = 0; i < C->n; i++) {
        bool dup = false;
        double tol = 1e-8 * fmax(1.0, cabs(C->c[i].z));
        for (size_t j = 0; j < m && !dup; j++)
            if (C->c[j].kind == C->c[i].kind && C->c[j].occ == C->c[i].occ && C->c[j].val == C->c[i].val
                && cabs(C->c[j].z - C->c[i].z) <= tol) {
                dup = true;
                if (C->c[j].fam < 0) C->c[j].fam = C->c[i].fam;
                if (!C->c[i].partial) C->c[j].partial = false;
            }
        if (!dup) C->c[m++] = C->c[i];
    }
    C->n = m;
}

/* Is some point of z[0 .. n) within tol of w? */
static bool cz_in_set(const cplx* z, size_t n, cplx w, double tol) {
    for (size_t i = 0; i < n; i++) if (cabs(z[i] - w) <= tol) return true;
    return false;
}

/* The least translation d of a point set that maps every point p with p + d
 * inside the set's bounding box onto another point (at least two such
 * pairs): the candidates are the differences from the point nearest the
 * origin, shortest first.  It is the set's period when it divides f's period
 * fperiod, or when no two points are closer than d (no gaps: the zeros of
 * Sin[z]/z miss 0, and 4 Pi maps them into themselves inside their box).
 * 0 when none (those of Tan's two families interleave into period Pi). */
static cplx cz_set_period(const cplx* z, size_t n, cplx fperiod) {
    if (n < 3) return 0;
    size_t i0 = 0;
    double xlo = INFINITY, xhi = -INFINITY, ylo = INFINITY, yhi = -INFINITY, scale = 0;
    for (size_t i = 0; i < n; i++) {
        if (cabs(z[i]) < cabs(z[i0])) i0 = i;
        if (creal(z[i]) < xlo) xlo = creal(z[i]);
        if (creal(z[i]) > xhi) xhi = creal(z[i]);
        if (cimag(z[i]) < ylo) ylo = cimag(z[i]);
        if (cimag(z[i]) > yhi) yhi = cimag(z[i]);
        if (cabs(z[i]) > scale) scale = cabs(z[i]);
    }
    double tol = 1e-6 * fmax(1.0, scale);
    double dmin = INFINITY;
    for (size_t i = 0; i < n; i++)
        for (size_t j = i + 1; j < n; j++) {
            double e = cabs(z[i] - z[j]);
            if (e > tol && e < dmin) dmin = e;
        }
    cplx best = 0;
    for (size_t j = 0; j < n; j++) {
        cplx d = z[j] - z[i0];
        if (cabs(d) <= tol || (cabs(best) > 0 && cabs(d) >= cabs(best) - tol)) continue;
        /* a period up to its sign: test d and -d alike */
        int pairs = 0;
        bool ok = true;
        for (size_t i = 0; i < n && ok; i++)
            for (int sg = -1; sg <= 1 && ok; sg += 2) {
                cplx w = z[i] + sg * d;
                if (creal(w) < xlo - tol || creal(w) > xhi + tol || cimag(w) < ylo - tol || cimag(w) > yhi + tol)
                    continue;
                if (cz_in_set(z, n, w, tol)) pairs++;
                else ok = false;
            }
        if (!ok || pairs < 4) continue;
        bool divides = false;
        if (cabs(fperiod) > 0) {
            cplx q = fperiod / d;
            divides = fabs(cimag(q)) < 1e-6 * cabs(q) && fabs(creal(q) - round(creal(q))) < 1e-6 * cabs(q);
        }
        if (divides || cabs(d) <= dmin * (1 + 1e-6)) best = d;
    }
    return best;
}

static void cz_classify(PrScope* s, CzPool* P) {
    cands_unique(&P->cands);
    /* essential singularities last: their circles are sized by the confirmed
     * features, not by candidates that the numbers rejected */
    for (size_t i = 0; i < 2 * P->cands.n && !pr_expired(s); i++) {
        bool second = i >= P->cands.n;
        CzCand* c = &P->cands.c[second ? i - P->cands.n : i];
        if ((c->kind == CZK_ESS) != second) continue;
        double rho = cz_probe_radius(P, c->z);
        bool ok = false;
        switch (c->kind) {
        case CZK_ZERO:
        case CZK_POLE: {
            /* either kind: a denominator's root can be cancelled into a zero */
            int m = cz_zero_pole_order(s, &P->f, c->z, rho);
            if (m == 0) break;
            int kind = m > 0 ? CZK_ZERO : CZK_POLE;
            if (!feat_near(&P->feats, c->z, kind)) feats_push(&P->feats, c->z, kind, abs(m), -1, c->partial);
            ok = (kind == c->kind);
            break;
        }
        case CZK_BRANCH: {
            const CzOcc* o = &P->occs.o[c->occ];
            if (cz_is_branch(s, P, o, &o->h.b[c->val], c->z, rho)) {
                ok = true;
                if (!feat_near(&P->feats, c->z, CZK_BRANCH)) feats_push(&P->feats, c->z, CZK_BRANCH, 0, c->occ, c->partial);
            }
            break;
        }
        case CZK_ESS:
            if (cz_is_essential(s, P, c->z)) {
                ok = true;
                if (!feat_near(&P->feats, c->z, CZK_ESS)) feats_push(&P->feats, c->z, CZK_ESS, 0, -1, false);
            }
            break;
        }
        if (ok && c->fam >= 0) P->fams.confirmed[c->fam]++;
    }
    /* families: two confirmed members make the set infinite; a finite
     * accumulation point of zeros or poles is a non-isolated singularity */
    for (int k = 0; k < CZK_N; k++) { P->infinite[k] = false; P->period_of[k] = 0; P->has_acc[k] = false; }
    for (int i = 0; i < P->fams.n; i++) {
        if (P->fams.confirmed[i] < 2) continue;
        int k = P->fams.kind[i];
        P->infinite[k] = true;
        if (P->fams.has_acc[i]) {
            P->has_acc[k] = true;
            P->acc_of[k] = P->fams.acc[i];
            if ((k == CZK_ZERO || k == CZK_POLE || k == CZK_BRANCH) && !feat_near(&P->feats, P->fams.acc[i], CZK_ESS))
                feats_push(&P->feats, P->fams.acc[i], CZK_ESS, 0, -1, false);
        }
    }
    /* the period of an infinite set: read from its points */
    for (int k = 0; k < CZK_N; k++) {
        if (!P->infinite[k] || P->has_acc[k]) continue;
        cplx* z = malloc(sizeof(cplx) * (P->feats.n + 1));
        size_t n = 0;
        for (size_t i = 0; i < P->feats.n; i++) if (P->feats.f[i].kind == k) z[n++] = P->feats.f[i].z;
        P->period_of[k] = cz_set_period(z, n, P->period);
        free(z);
    }
}

/* ------------------------------------------------------------------ */
/* The period of f in the complex plane                                */
/* ------------------------------------------------------------------ */

enum { CZP_FREE = 0, CZP_PERIODIC, CZP_NONE };
typedef struct { int st; cplx P; } CzPer;

/* The least common multiple of two periods: parallel (a real ratio) and
 * commensurate (the ratio p/q with q <= 64 to 1e-9); else not periodic. */
static CzPer cz_lcm(cplx P1, cplx P2) {
    CzPer r = { CZP_NONE, 0 };
    cplx q = P2 / P1;
    if (fabs(cimag(q)) > 1e-9 * cabs(q)) return r;
    double x = fabs(creal(q));
    /* continued fraction of x */
    double h0 = 0, h1 = 1, k0 = 1, k1 = 0, t = x;
    for (int it = 0; it < 20; it++) {
        double a = floor(t);
        double h2 = a * h1 + h0, k2 = a * k1 + k0;
        h0 = h1; h1 = h2; k0 = k1; k1 = k2;
        if (k1 > 64) return r;
        if (fabs(x - h1 / k1) <= 1e-9 * x) {
            r.st = CZP_PERIODIC;
            r.P = P1 * h1;          /* P1 p = P2 q */
            return r;
        }
        if (t - a < 1e-15) break;
        t = 1 / (t - a);
    }
    return r;
}

/* The structural period: every occurrence of z inside a periodic head whose
 * argument is a z + b (Sin, Cos, Sec, Csc: 2 Pi/a; Tan, Cot: Pi/a; Exp,
 * Sinh, Cosh, Sech, Csch: 2 Pi I/a; Tanh, Coth: Pi I/a; b^(a z + c):
 * 2 Pi I/(a Log[b])), the periods combined by their common multiple. */
static CzPer cz_period_walk(PrScope* s, const Expr* e, int depth) {
    Expr* var = s->vars[0];
    CzPer r = { CZP_FREE, 0 };
    if (!mentions(e, var)) return r;
    r.st = CZP_NONE;
    if (e->type != EXPR_FUNCTION || depth > 64 || pr_expired(s)) return r;
    const char* h = head_name(e);
    if (!h) return r;
    size_t argc = e->data.function.arg_count;
    Expr* const* a = e->data.function.args;
    cplx base = 0;
    const Expr* u = NULL;
    if (argc == 1) {
        if (h == SYM_Sin || h == SYM_Cos || h == SYM_Sec || h == SYM_Csc) base = 2 * M_PI;
        else if (h == SYM_Tan || h == SYM_Cot) base = M_PI;
        else if (h == SYM_Exp || h == SYM_Sinh || h == SYM_Cosh || h == SYM_Sech || h == SYM_Csch) base = 2 * M_PI * (cplx)I;
        else if (h == SYM_Tanh || h == SYM_Coth) base = M_PI * (cplx)I;
        u = a[0];
    } else if (h == SYM_Power && argc == 2 && !mentions(a[0], var)) {
        cplx b;
        if (cz_numericize(s, a[0], &b) && cabs(b) > 0 && cabs(b - 1) > 1e-15) {
            base = 2 * M_PI * (cplx)I / clog(b);
            u = a[1];
        }
    }
    if (base != 0) {
        Expr* du = pr_eval(s, mk2(SYM_D, expr_copy((Expr*)u), expr_copy(var)));
        cplx slope;
        bool lin = du && !mentions(du, var) && cz_numericize(s, du, &slope) && cabs(slope) > 0;
        expr_free(du);
        if (lin) {
            r.st = CZP_PERIODIC;
            r.P = base / slope;
            return r;
        }
    }
    CzPer acc = { CZP_FREE, 0 };
    for (size_t i = 0; i < argc; i++) {
        CzPer c = cz_period_walk(s, a[i], depth + 1);
        if (c.st == CZP_FREE) continue;
        if (c.st == CZP_NONE) return c;
        if (acc.st == CZP_FREE) acc = c;
        else {
            acc = cz_lcm(acc.P, c.P);
            if (acc.st == CZP_NONE) return acc;
        }
    }
    if (acc.st == CZP_FREE) return r;   /* z in head position only */
    return acc;
}

/* Does f(z + P) == f(z) at nine scattered points (at least five defined)? */
static bool cz_period_holds(PrScope* s, const CzFn* f, cplx P) {
    static const double pts[9][2] = {
        { 0.3172, 0.1234 }, { -0.8471, 0.5913 }, { 1.2345, -0.7654 }, { -0.2718, -1.3141 }, { 0.6931, 1.0986 },
        { -1.4142, 0.2236 }, { 0.5772, -0.3333 }, { 1.6180, 0.9182 }, { -0.9003, -0.4142 }
    };
    int good = 0;
    for (int i = 0; i < 9; i++) {
        cplx z = pts[i][0] + pts[i][1] * (cplx)I, w0, w1;
        if (!cz_at(s, f, z, &w0) || !cz_at(s, f, z + P, &w1)) continue;
        if (cabs(w1 - w0) > 1e-7 * (cabs(w0) + 1e-3)) return false;
        good++;
    }
    return good >= 5;
}

/* The least period of f: the structural one, verified, then its smallest
 * divisor P/k (k <= 24) after which f repeats.  0 when f is not periodic. */
static cplx cz_period(PrScope* s, const Expr* g, const CzFn* f) {
    CzPer p = cz_period_walk(s, g, 0);
    if (p.st != CZP_PERIODIC || !(cabs(p.P) > 0)) return 0;
    if (!cz_period_holds(s, f, p.P)) return 0;
    for (int k = 24; k >= 2; k--)
        if (cz_period_holds(s, f, p.P / k)) return p.P / k;
    return p.P;
}

/* ------------------------------------------------------------------ */
/* The pool                                                            */
/* ------------------------------------------------------------------ */

/* Cells per axis of an argument-principle grid: CZ_GRID, fewer for a slow
 * body so that the grid's (n + 1)^2 values cost about CZ_GRID_SECS (at
 * least 10). */
static int cz_grid_cells(const PrScope* s, const CzFn* f) {
    double per = czfn_per_eval(f);
    if (!(per > 0)) return CZ_GRID;
    double cap = sqrt(CZ_GRID_SECS * s->scale / per) - 1;
    if (cap >= CZ_GRID) return CZ_GRID;
    return cap < 10 ? 10 : (int)cap;
}

static void cz_pool_build(PrScope* s, Expr* g, CzPool* P) {
    memset(P, 0, sizeof *P);
    P->g = g;
    czfn_init(&P->f, s, g);
    if (!mentions(g, s->vars[0])) return;
    P->period = cz_period(s, g, &P->f);
    /* zeros: f == 0; poles: the denominator of Together[f] */
    cz_solve(s, expr_copy(g), CZK_ZERO, -1, -1, true, &P->cands, &P->fams);
    Expr* den = pr_eval(s, mk1(SYM_Denominator, mk1(SYM_Together, expr_copy(g))));
    cz_solve(s, den, CZK_POLE, -1, -1, true, &P->cands, &P->fams);
    /* pole arguments, multivalued occurrences, essential singularities */
    CzWalk W = { s, &P->cands, &P->fams, &P->occs, false };
    cz_walk(&W, g, 0);
    for (int i = 0; i < P->occs.n && !pr_expired(s); i++) {
        const CzOcc* o = &P->occs.o[i];
        for (int j = 0; j < o->h.nb; j++) {
            const CzBVal* bv = &o->h.b[j];
            Expr* lhs = bv->inf ? pr_eval(s, mk1(SYM_Denominator, mk1(SYM_Together, expr_copy(o->u))))
                                : pr_eval(s, mk2(SYM_Plus, expr_copy(o->u), cz_neg_bval(bv)));
            cz_solve(s, lhs, CZK_BRANCH, i, j, true, &P->cands, &P->fams);
        }
    }
    /* the argument-principle grids catch the zeros and poles Solve missed
     * (transcendental equations); the widest only when nothing was found */
    size_t before = P->cands.n;
    /* a slow body (the interpreter's Zeta takes ~0.5 ms a value) gets
     * coarser grids, each sized to about CZ_GRID_SECS from the cost of the
     * values so far, and fewer samples on its probe circles */
    for (int k = 0; k < 8; k++) {
        cplx w;
        (void)cz_at(s, &P->f, (0.37 * k - 1.1) + (0.61 - 0.23 * k) * (cplx)I, &w);
    }
    cz_grid_scan(s, &P->f, 1.0, cz_grid_cells(s, &P->f), &P->cands);
    cz_grid_scan(s, &P->f, 10.0, cz_grid_cells(s, &P->f), &P->cands);
    bool any = false;
    for (size_t i = 0; i < P->cands.n; i++)
        if (P->cands.c[i].kind == CZK_ZERO || P->cands.c[i].kind == CZK_POLE) any = true;
    if (!any && P->cands.n == before) cz_grid_scan(s, &P->f, 100.0, cz_grid_cells(s, &P->f), &P->cands);
    P->per_eval = czfn_per_eval(&P->f);
    if (P->per_eval > CZ_SLOW_EVAL) P->f.ring = CZ_RING / 2;
    cz_classify(s, P);
    if (W.pole_family) {
        int np = 0;
        for (size_t i = 0; i < P->feats.n; i++) if (P->feats.f[i].kind == CZK_POLE) np++;
        if (np >= 2) P->infinite[CZK_POLE] = true;
    }
}

static void cz_pool_free(CzPool* P) {
    czfn_free(&P->f);
    free(P->cands.c);
    free(P->feats.f);
    for (int i = 0; i < P->fams.n; i++) expr_free(P->fams.val[i]);
    memset(P, 0, sizeof *P);
}

/* ------------------------------------------------------------------ */
/* The window                                                          */
/* ------------------------------------------------------------------ */

/* The median distance from each point of z[0 .. n) to its nearest distinct
 * neighbour. */
static double cz_median_spacing(const cplx* z, size_t n) {
    double* d = malloc(sizeof(double) * (n + 1));
    size_t m = 0;
    for (size_t i = 0; i < n; i++) {
        double best = INFINITY;
        double tol = 1e-9 * fmax(1.0, cabs(z[i]));
        for (size_t j = 0; j < n; j++) {
            double e = cabs(z[j] - z[i]);
            if (j != i && e > tol && e < best) best = e;
        }
        if (isfinite(best)) d[m++] = best;
    }
    double med = 0;
    if (m) {
        qsort(d, m, sizeof(double), dbl_cmp);
        med = d[m / 2];
    }
    free(d);
    return med;
}

static int cz_abs_cmp(const void* a, const void* b) {
    double x = ((const double*)a)[0], y = ((const double*)b)[0];
    return (x > y) - (x < y);
}

/* The representatives of an infinite set of kind k, in place: with a period P, the points within 2 |P| of the origin (as the 1-D
 * routines keep them); when the set accumulates at a point, the 12 farthest
 * from it; otherwise the points within four typical spacings beyond the one
 * nearest the origin (ties kept, so the set stays as symmetric as it is). */
static void cz_representatives(const CzPool* P, int k, CzFeat* sel, size_t* n, bool open) {
    if (!(P->infinite[k] || open) || *n == 0) return;
    cplx per = P->infinite[k] ? P->period_of[k] : 0;
    if (cabs(per) > 0) {
        size_t m = 0;
        double lim = 2 * cabs(per) * (1 + 1e-9);
        for (size_t i = 0; i < *n; i++) if (cabs(sel[i].z) <= lim) sel[m++] = sel[i];
        if (m > 0) { *n = m; return; }
    }
    bool acc = P->has_acc[k] && P->infinite[k];
    if (!acc) {
        cplx* z = malloc(sizeof(cplx) * *n);
        double rmin = INFINITY;
        for (size_t i = 0; i < *n; i++) {
            z[i] = sel[i].z;
            if (cabs(z[i]) < rmin) rmin = cabs(z[i]);
        }
        double cut = (rmin + 4 * cz_median_spacing(z, *n)) * (1 + 1e-9) + 1e-12;
        free(z);
        size_t m = 0;
        for (size_t i = 0; i < *n; i++) if (cabs(sel[i].z) <= cut) sel[m++] = sel[i];
        *n = m;
        return;
    }
    if (*n <= 12) return;
    double (*key)[2] = malloc(sizeof(double[2]) * *n);
    for (size_t i = 0; i < *n; i++) {
        double d = acc ? -cabs(sel[i].z - P->acc_of[k]) : cabs(sel[i].z);
        key[i][0] = d;
        key[i][1] = (double)i;
    }
    qsort(key, *n, sizeof(double[2]), cz_abs_cmp);
    CzFeat* keep = malloc(sizeof(CzFeat) * 12);
    for (size_t i = 0; i < 12; i++) keep[i] = sel[(size_t)key[i][1]];
    memcpy(sel, keep, sizeof(CzFeat) * 12);
    *n = 12;
    free(keep);
    free(key);
}

/* The smallest circle enclosing z[0 .. n) (incremental construction). */
static void cz_enclosing(const cplx* z, size_t n, cplx* c, double* R) {
    *c = n ? z[0] : 0;
    *R = 0;
    for (size_t i = 1; i < n; i++) {
        if (cabs(z[i] - *c) <= *R * (1 + 1e-12)) continue;
        *c = z[i];
        *R = 0;
        for (size_t j = 0; j < i; j++) {
            if (cabs(z[j] - *c) <= *R * (1 + 1e-12)) continue;
            *c = 0.5 * (z[i] + z[j]);
            *R = 0.5 * cabs(z[i] - z[j]);
            for (size_t k = 0; k < j; k++) {
                if (cabs(z[k] - *c) <= *R * (1 + 1e-12)) continue;
                /* the circle through z[i], z[j], z[k] */
                cplx a = z[i], b = z[j], d = z[k];
                double ax = creal(a), ay = cimag(a), bx = creal(b), by = cimag(b), dx = creal(d), dy = cimag(d);
                double D = 2 * (ax * (by - dy) + bx * (dy - ay) + dx * (ay - by));
                if (fabs(D) < 1e-300) continue;
                double a2 = ax * ax + ay * ay, b2 = bx * bx + by * by, d2 = dx * dx + dy * dy;
                double ux = (a2 * (by - dy) + b2 * (dy - ay) + d2 * (ay - by)) / D;
                double uy = (a2 * (dx - bx) + b2 * (ax - dx) + d2 * (bx - ax)) / D;
                *c = ux + uy * (cplx)I;
                *R = cabs(a - *c);
            }
        }
    }
}

/* The radius about z0 to which the picture stays in the readable band of
 * the lightness ramp (|f| within [1/2, 2] on the whole circle): scanning
 * circles of radius 10^-6 .. 10^6 outward, the end of the first readable
 * run, refined by bisection -- twice that about a point that is no feature
 * (`ends_twice`: the window must show f leave the band).  A run that never
 * ends (f tends to a nonzero constant: an essential singularity at z0 is
 * seen inside the radius where the run starts) gives its start.  0 when no
 * circle is readable. */
static double cz_band_radius(PrScope* s, const CzFn* f, cplx z0, bool ends_twice) {
    const double lb = log10(CZ_BAND);
    const int K = 97;   /* 10^-6 .. 10^6, eight radii per decade */
    int start = -1, end = -1;
    for (int k = 0; k < K && !pr_expired(s); k++) {
        double rho = pow(10.0, -6 + k / 8.0);
        CzRing r;
        cz_ring(s, f, z0, rho, 32, false, &r);
        bool in = r.defined >= 16 && r.lmin >= -lb && r.lmax <= lb;
        if (in && start < 0) start = k;
        if (!in && start >= 0) { end = k; break; }
    }
    if (start < 0) return 0;
    if (end < 0) return pow(10.0, -6 + start / 8.0);
    double lo = pow(10.0, -6 + (end - 1) / 8.0), hi = pow(10.0, -6 + end / 8.0);
    for (int it = 0; it < 12; it++) {
        double mid = sqrt(lo * hi);
        CzRing r;
        cz_ring(s, f, z0, mid, 32, false, &r);
        if (r.defined >= 16 && r.lmin >= -lb && r.lmax <= lb) lo = mid; else hi = mid;
    }
    return ends_twice ? 2 * lo : lo;
}

/* The end `v` tidied to the short decimal it stands for. */
static double cz_tidy(double v) {
    char buf[64];
    snprintf(buf, sizeof buf, "%.12g", v);
    return strtod(buf, NULL);
}

/* The square window of centre c and half-width H.  `exact`: kept as it is
 * (a periodic direction spans exactly two periods, and the other side of
 * the square matches it); otherwise rounded outward to a nice step, both
 * axes to the same step and then to equal widths. */
static void cz_square(cplx c, double H, bool exact, double r[4]) {
    double cc[2] = { creal(c), cimag(c) };
    if (exact) {
        for (int a = 0; a < 2; a++) { r[2 * a] = cc[a] - H; r[2 * a + 1] = cc[a] + H; }
        return;
    }
    double step = gfx_nice_step(2 * H, 20);
    double lo[2], hi[2];
    for (int a = 0; a < 2; a++) {
        lo[a] = floor((cc[a] - H) / step + 1e-9) * step;
        hi[a] = ceil((cc[a] + H) / step - 1e-9) * step;
    }
    /* equal widths: the domain colouring is drawn at aspect ratio 1 */
    double w = fmax(hi[0] - lo[0], hi[1] - lo[1]);
    for (int a = 0; a < 2; a++) {
        double k = round((w - (hi[a] - lo[a])) / step);
        double kl = floor(k / 2);
        lo[a] -= kl * step;
        hi[a] += (k - kl) * step;
        r[2 * a] = cz_tidy(lo[a]);
        r[2 * a + 1] = cz_tidy(hi[a]);
    }
}

static void cz_fallback(double r[4]) {
    r[0] = r[2] = -PR_DEFAULT_HALF;
    r[1] = r[3] = PR_DEFAULT_HALF;
}

/* At least PR_MIN_DEFINED of a 41 x 41 grid over the window defined (11 x 11
 * past the budget or for a slow body, as the 1-D safeguards coarsen; 7 x 7
 * over 0.1 ms a value). */
static bool cz_defined_enough(PrScope* s, const CzPool* P, const double r[4]) {
    int good = 0, tot = 0;
    int G = (pr_expired(s) || P->per_eval * PR_GRID2 * PR_GRID2 > 0.2) ? (P->per_eval > 1e-4 ? 7 : 11) : PR_GRID2;
    czfn_survey(&P->f, (r[1] - r[0]) / G);
    for (int iy = 0; iy < G; iy++)
        for (int ix = 0; ix < G; ix++) {
            cplx z = (r[0] + (r[1] - r[0]) * (ix + 0.5) / G)
                   + (r[2] + (r[3] - r[2]) * (iy + 0.5) / G) * (cplx)I, w;
            tot++;
            if (cz_at(s, &P->f, z, &w)) good++;
        }
    czfn_survey(&P->f, 0);
    return good >= PR_MIN_DEFINED * tot;
}

/* ------------------------------------------------------------------ */
/* Growth: the window keeps |f| displayable                            */
/* ------------------------------------------------------------------ */

/* The level of |f| on a transect: the 90th percentile of log10 |f| over n
 * points of the segment from a to b (an undefined value -- an overflow, a
 * value the interpreter was not asked for -- counts as above every level).
 * A high percentile, not the median: across Exp[Exp[z]]'s growth the modulus
 * is huge where Cos[Im z] > 0 and tiny where it is negative, and the median
 * of the two halves is 1 (the upper quartile, Cos = 0.71, let the real axis
 * reach 10^5.3); and not the maximum, which a pole on the segment sets.
 * *med and *rise, when asked for: the median, and how far the largest value
 * stands above it (Infinity with an undefined value). */
static double cz_level_rise(PrScope* s, const CzFn* f, cplx a, cplx b, int n, double* med, double* rise) {
    double v[2 * CZ_GROWTH_PTS];
    if (n > 2 * CZ_GROWTH_PTS) n = 2 * CZ_GROWTH_PTS;
    for (int i = 0; i < n; i++) {
        cplx w;
        cplx z = a + (b - a) * ((n > 1) ? (double)i / (n - 1) : 0.5);
        bool ok = cz_at(s, f, z, &w);
        v[i] = !ok ? INFINITY : (cabs(w) > 0 ? log10(cabs(w)) : -INFINITY);
    }
    qsort(v, (size_t)n, sizeof(double), dbl_cmp);
    if (med) *med = v[(n - 1) / 2];
    if (rise) *rise = v[n - 1] - v[(n - 1) / 2];
    return v[(9 * (n - 1) + 5) / 10];
}

static double cz_level(PrScope* s, const CzFn* f, cplx a, cplx b, int n) {
    return cz_level_rise(s, f, a, b, n, NULL, NULL);
}

/* The level (90th percentile of log10 |f|, an undefined value above every
 * level) on the boundary of the square of centre c, half-width H: n samples
 * on each edge. */
static double cz_boundary_level(PrScope* s, const CzFn* f, cplx c, double H, int n) {
    double v[8 * CZ_GROWTH_PTS];
    if (n > 2 * CZ_GROWTH_PTS) n = 2 * CZ_GROWTH_PTS;
    static const double cs[5][2] = { { -1, -1 }, { 1, -1 }, { 1, 1 }, { -1, 1 }, { -1, -1 } };
    int k = 0;
    for (int e = 0; e < 4; e++)
        for (int i = 0; i < n; i++) {
            double t = (i + 0.5) / n;
            cplx z = c + H * ((cs[e][0] + t * (cs[e + 1][0] - cs[e][0])) + (cs[e][1] + t * (cs[e + 1][1] - cs[e][1])) * (cplx)I), w;
            bool ok = cz_at(s, f, z, &w);
            v[k++] = !ok ? INFINITY : (cabs(w) > 0 ? log10(cabs(w)) : -INFINITY);
        }
    qsort(v, (size_t)k, sizeof(double), dbl_cmp);
    return v[(9 * (k - 1) + 5) / 10];
}

/* Keep the modulus of f displayable in the square of centre *c, half-width
 * *H chosen from the features z[0 .. m) (keep[i]: a member of a finite set
 * found whole, which must stay inside; the others are representatives of an
 * infinite or partially searched set, and the periodic strip's).
 *
 * The domain colouring's lightness |f|/(1 + |f|) is white from |f| ~ 20,
 * and ComplexPlot3D's surface is drawn to the true maximum of |f| when
 * nothing runs away (plot3d_height_band, §19.7): a window in which |f|
 * rises by many decades past its level at the features shows the features
 * as a black speck on white, or as a flat floor under a wall.  MathieuC[3, 1,
 * z] on +-10 +-10 I rises from ~1 on the real axis to 10^5201 at the
 * corners.  The window is displayable when |f|, read across the features'
 * box (the upper quartile of log10 |f|: cz_level), stays within
 * CZ_GROWTH_DECADES of its level along the lines through the centre across
 * that box -- 1000-fold, DiscretePlot's
 * faster-than-power growth cut (PD_GROWTH), and what the periodic windows
 * judged readable already reach (Exp[z] 535 at 2 Pi, Sin[z] and Cosh[z]
 * 268).
 *
 * Each of the four sides is read outward from the features' box along the
 * axis, on transects across the box (the growth of MathieuC is in Im z and
 * not along the real axis, where its zeros are; Exp[Exp[z]]'s toward +Re z
 * only).  A side whose level passes the bound is cut there (bisected) when
 * the growth is faster than any power: the rise over the outer half of the
 * distance at least CZ_GROWTH_FAST times that over the quarter before (a
 * power r^k rises by k log10 2 over both; an exponential twice as much over
 * the outer; a power-law rise past the bound keeps its window).  The square
 * is then the largest inside the cut sides, moved as little as possible:
 * its half-width is reduced to fit (the periodic direction's two periods
 * too: Exp[Exp[z]] keeps them and moves left, away from its growth), never
 * below what the whole finite sets need, and it keeps exact period multiples
 * on an axis it was not cut or moved along. */
static void cz_growth_fit(PrScope* s, const CzFn* f, const cplx* z, const bool* keep, size_t m, cplx Pd,
                          cplx* cp, double* Hp, bool* exact) {
    double H = *Hp;
    double cc[2] = { creal(*cp), cimag(*cp) };
    /* the features' box (the core), and the box of those that must stay */
    double lo[2] = { INFINITY, INFINITY }, hi[2] = { -INFINITY, -INFINITY };
    double klo[2] = { INFINITY, INFINITY }, khi[2] = { -INFINITY, -INFINITY };
    for (size_t i = 0; i < m; i++) {
        double p[2] = { creal(z[i]), cimag(z[i]) };
        for (int a = 0; a < 2; a++) {
            if (p[a] < lo[a]) lo[a] = p[a];
            if (p[a] > hi[a]) hi[a] = p[a];
            if (keep[i] && p[a] < klo[a]) klo[a] = p[a];
            if (keep[i] && p[a] > khi[a]) khi[a] = p[a];
        }
    }
    /* The features nearest the centre always stay, whatever set they belong
     * to: those within one typical spacing beyond the nearest (MathieuC's real
     * zeros +-1.207 and its zeros +-1.49 I).  Without this floor a cut read
     * across the whole box could close in on the centre: MathieuC's imaginary
     * axis is calm (|f| <= 1.13) while |f| is 10^3 a little off it, and the
     * sides toward +-Re z, whose first transect lay on that axis, were cut at
     * +-0.07 -- a window of 0.14 about 0.16 I, far below the spacing. */
    double d = m >= 2 ? cz_median_spacing(z, m) : 0;
    double r1 = INFINITY;
    for (size_t i = 0; i < m; i++) if (cabs(z[i] - *cp) < r1) r1 = cabs(z[i] - *cp);
    double plo[2] = { INFINITY, INFINITY }, phi[2] = { -INFINITY, -INFINITY };
    for (size_t i = 0; i < m; i++) {
        if (cabs(z[i] - *cp) > (r1 + d) * (1 + 1e-9) + 1e-12) continue;
        double p[2] = { creal(z[i]), cimag(z[i]) };
        for (int a = 0; a < 2; a++) {
            if (p[a] < plo[a]) plo[a] = p[a];
            if (p[a] > phi[a]) phi[a] = p[a];
            if (p[a] < klo[a]) klo[a] = p[a];
            if (p[a] > khi[a]) khi[a] = p[a];
        }
    }
    /* padded by half the features' spacing, and at least a quarter of the
     * half-width (the modulus a hair from a zero is no level: Sin[z]^2's
     * zeros all reduce to 0 in its strip); a periodic f's box spans a whole
     * period along it.  The features' box (lo, hi) carries the features'
     * level; the box of the nearest ones (plo, phi) the transects across
     * which the sides are read -- across the whole box, the sides toward
     * +-Re z of MathieuC read its growth toward +-I Infinity */
    double pad = 0.5 * d;
    if (pad < H / 4) pad = H / 4;
    double pcross = fmax(0.5 * d, H / 16);
    int pa = fabs(creal(Pd)) >= fabs(cimag(Pd)) ? 0 : 1;
    bool axis_period = cabs(Pd) > 0 && fabs(pa == 0 ? cimag(Pd) : creal(Pd)) < 1e-12 * cabs(Pd);
    for (int a = 0; a < 2; a++) {
        if (m == 0) { lo[a] = plo[a] = cc[a] - H / 4; hi[a] = phi[a] = cc[a] + H / 4; }
        else { lo[a] -= pad; hi[a] += pad; plo[a] -= pcross; phi[a] += pcross; }
        if (axis_period && a == pa) {
            lo[a] = fmin(lo[a], cc[a] - 0.5 * cabs(Pd));
            hi[a] = fmax(hi[a], cc[a] + 0.5 * cabs(Pd));
            plo[a] = fmin(plo[a], cc[a] - 0.5 * cabs(Pd));
            phi[a] = fmax(phi[a], cc[a] + 0.5 * cabs(Pd));
        }
        if (lo[a] < cc[a] - H) lo[a] = cc[a] - H;
        if (hi[a] > cc[a] + H) hi[a] = cc[a] + H;
        if (plo[a] < cc[a] - H) plo[a] = cc[a] - H;
        if (phi[a] > cc[a] + H) phi[a] = cc[a] + H;
    }
    double per = czfn_per_eval(f);
    int np = (per > CZ_SLOW_EVAL) ? 7 : CZ_GROWTH_PTS;
    /* the features' level: the median of log10 |f| (the typical modulus,
     * where a side's level is its upper one) along the two lines through the
     * centre across their box, the larger of those that are calm (their
     * largest value within CZ_GROWTH_DECADES of their median); of the two,
     * the lower when neither is.  A line can lie in the growth -- Erf's
     * imaginary axis (10^10 at 5 I) -- and then says nothing of the
     * features' level; and the box's corners may be in it too (MathieuC's
     * zeros on the imaginary axis, at +-1.5 I .. +-2.4 I, put them at
     * 10^3.5), so the box itself is not read.  The larger calm one: Sin[z]/z
     * decays along the real axis, and its level there (10^-0.9) would cut
     * off the zeros at +-3 Pi that its imaginary axis reads at a level of 1. */
    double rh, rv, Lh, Lv;
    (void)cz_level_rise(s, f, lo[0] + cc[1] * (cplx)I, hi[0] + cc[1] * (cplx)I, 2 * np, &Lh, &rh);
    (void)cz_level_rise(s, f, cc[0] + lo[1] * (cplx)I, cc[0] + hi[1] * (cplx)I, 2 * np, &Lv, &rv);
    bool ch = isfinite(Lh) && rh <= CZ_GROWTH_DECADES, cv = isfinite(Lv) && rv <= CZ_GROWTH_DECADES;
    double L0 = (ch && cv) ? fmax(Lh, Lv) : ch ? Lh : cv ? Lv
              : (isfinite(Lh) && isfinite(Lv)) ? fmin(Lh, Lv) : isfinite(Lh) ? Lh : Lv;
    /* the sides are surveys: an undefined value next to a useless one
     * (cz_at) is in the growth, and counts as above every level */
    czfn_survey(f, (H - 0.0) / CZ_GROWTH_STEPS);
    double bound = L0 + CZ_GROWTH_DECADES;
    double B[2][2] = { { -INFINITY, INFINITY }, { -INFINITY, INFINITY } };   /* cut bounds per axis */
    bool cut = false;
    /* Two rounds: a side whose transects start above the bound reads, across
     * the box, the growth along the other axis; it waits for that axis to be
     * cut, and is read again across the narrowed box. */
    bool done[4] = { false, false, false, false };
    for (int round = 0; round < 2 && isfinite(L0); round++) {
    /* a round reads every side across the cuts of the round before, so the
     * order of the sides does not matter */
    double Bp[2][2] = { { B[0][0], B[0][1] }, { B[1][0], B[1][1] } };
    for (int side = 0; side < 4 && !pr_expired(s); side++) {
        if (done[side]) continue;
        int a = side / 2, b = 1 - a;
        double sg = (side & 1) ? 1.0 : -1.0;
        /* across the nearest features' box, within the other axis's cuts */
        double xlo = fmax(plo[b], Bp[b][0]), xhi = fmin(phi[b], Bp[b][1]);
        if (!(xhi > xlo)) { done[side] = true; continue; }
        /* outward from the features that must stay (the representatives of an
         * infinite or partial set may be cut: MathieuC's zeros on the
         * imaginary axis go on, ever closer, where |f| is 10^3 off the axis) */
        double t0 = 0;
        if (khi[a] >= klo[a]) t0 = sg > 0 ? khi[a] - cc[a] : cc[a] - klo[a];
        if (t0 < 0) t0 = 0;
        if (!(H > t0)) { done[side] = true; continue; }
#define CZ_AT_T(t) ((a == 0) ? cz_level(s, f, (cc[0] + sg * (t)) + xlo * (cplx)I, (cc[0] + sg * (t)) + xhi * (cplx)I, np) \
                             : cz_level(s, f, xlo + (cc[1] + sg * (t)) * (cplx)I, xhi + (cc[1] + sg * (t)) * (cplx)I, np))
        /* cheap first: a side within the bound at its end and half-way is not cut */
        if (CZ_AT_T(H) <= bound && CZ_AT_T(0.5 * (t0 + H)) <= bound) { done[side] = true; continue; }
        /* a side whose first transect is already past the bound cannot be
         * cut outside what must stay: it waits a round for the other axis to
         * be cut, and is left alone if it was not */
        double lstart = CZ_AT_T(t0);
        if (lstart > bound) {
            if (round == 0) continue;
            done[side] = true;
            continue;
        }
        done[side] = true;
        double tin = t0, tout = -1;
        for (int k = 1; k <= CZ_GROWTH_STEPS; k++) {
            double t = t0 + (H - t0) * k / CZ_GROWTH_STEPS;
            if (CZ_AT_T(t) > bound) { tout = t; break; }
            tin = t;
        }
        if (tout < 0) continue;
        for (int it = 0; it < 6; it++) {
            double t = 0.5 * (tin + tout);
            if (CZ_AT_T(t) > bound) tout = t; else tin = t;
        }
        /* faster than any power: the rise over the outer half of the
         * distance against the quarter before (an undefined level -- an
         * overflow -- is faster than any) */
        double l1 = CZ_AT_T(tout), lh = CZ_AT_T(0.5 * tout), lq = CZ_AT_T(0.25 * tout);
#undef CZ_AT_T
        bool fast = !isfinite(l1) || !isfinite(lh) || l1 - lh >= CZ_GROWTH_FAST * (lh - lq);
        if (!fast) continue;
        B[a][sg > 0] = cc[a] + sg * tin;
        cut = true;
    }
    }
    /* the largest square inside the cut sides, not below what must stay */
    double Hn = H;
    bool moved[2] = { false, false };
    if (cut) {
        for (int a = 0; a < 2; a++) {
            double w = B[a][1] - B[a][0];
            if (0.5 * w < Hn) Hn = 0.5 * w;
        }
        for (int a = 0; a < 2; a++)
            if (khi[a] >= klo[a] && 0.5 * (khi[a] - klo[a]) * 1.05 > Hn) Hn = 0.5 * (khi[a] - klo[a]) * 1.05;
        /* and never below the features' spacing */
        if (Hn < d) Hn = fmin(d, H);
        if (!(Hn > 0)) { czfn_survey(f, 0); return; }
        double step = gfx_nice_step(2 * Hn, 20);
        for (int a = 0; a < 2; a++) {
            double c0 = cc[a];
            double cmin = B[a][0] + Hn, cmax = B[a][1] - Hn;
            double tol = 1e-9 * fmax(Hn, fabs(cc[a]));
            if (cmin > cmax + tol) cc[a] = 0.5 * (B[a][0] + B[a][1]);
            else if (cc[a] < cmin - tol) {
                /* moved inward, the cut side on a nice step inside its bound */
                double e = ceil(B[a][0] / step - 1e-9) * step + Hn;
                cc[a] = e <= cmax + tol ? e : cmin;
            } else if (cc[a] > cmax + tol) {
                double e = floor(B[a][1] / step + 1e-9) * step - Hn;
                cc[a] = e >= cmin - tol ? e : cmax;
            }
            /* the whole finite sets stay inside */
            if (khi[a] >= klo[a]) {
                if (cc[a] + Hn < khi[a]) cc[a] = khi[a] - Hn;
                if (cc[a] - Hn > klo[a]) cc[a] = klo[a] + Hn;
            }
            moved[a] = cc[a] != c0;
        }
    }
    /* The sides are read along the axes, across the nearest features; a
     * growth along the diagonals is seen on the square's own boundary
     * (AiryBi grows in the sectors |Arg z| < Pi/3, MathieuS toward its
     * corners): while the boundary's level passes the bound, and the growth
     * is faster than any power, the square shrinks about its centre -- never
     * below what must stay and the features' spacing. */
    if (isfinite(L0) && !pr_expired(s)) {
        double Hf = fmin(d, Hn);
        for (int a = 0; a < 2; a++)
            if (khi[a] >= klo[a]) Hf = fmax(Hf, 1.05 * fmax(khi[a] - cc[a], cc[a] - klo[a]));
        cplx c2 = cc[0] + cc[1] * (cplx)I;
        double lb = cz_boundary_level(s, f, c2, Hn, np);
        if (lb > bound && Hf < Hn) {
            double lh = cz_boundary_level(s, f, c2, 0.5 * Hn, np), lq = cz_boundary_level(s, f, c2, 0.25 * Hn, np);
            bool fast = !isfinite(lb) || !isfinite(lh) || lb - lh >= CZ_GROWTH_FAST * (lh - lq);
            if (fast) {
                double hin = Hf, hout = Hn;
                if (cz_boundary_level(s, f, c2, hin, np) <= bound) {
                    for (int it = 0; it < 8; it++) {
                        double hm = 0.5 * (hin + hout);
                        if (cz_boundary_level(s, f, c2, hm, np) > bound) hout = hm; else hin = hm;
                    }
                }
                Hn = hin;
            }
        }
    }
    czfn_survey(f, 0);
    /* exact period multiples survive on the period's axis when the half-width
     * is kept and the square was moved across it only */
    if (*exact) *exact = Hn == H && !moved[pa];
    *Hp = Hn;
    *cp = cc[0] + cc[1] * (cplx)I;
}

/* The window of one function from its pool. */
static void cz_window(PrScope* s, const CzPool* P, double r[4]) {
    if (!mentions(P->g, s->vars[0])) { cz_fallback(r); return; }
    size_t n = P->feats.n;
    cplx* z = malloc(sizeof(cplx) * (n + 1));
    bool* keep = malloc(n + 1);    /* a feature of a finite set, found whole: never cut */
    CzFeat* sel = malloc(sizeof(CzFeat) * (n + 1));
    size_t m = 0;
    cplx Pd = P->period;
    bool periodic = cabs(Pd) > 0;
    cplx u = periodic ? Pd / cabs(Pd) : 1;
    for (int k = 0; k < CZK_N; k++) {
        /* an infinite set is seen through its representatives */
        size_t ns = 0;
        for (size_t i = 0; i < n; i++)
            if (P->feats.f[i].kind == k) sel[ns++] = P->feats.f[i];
        /* a set that a partial search found in numbers (eight or more: the
         * zeros of BesselJ[0, z] that NSolve returns, out to where it
         * stopped) is seen like an infinite one */
        size_t npart = 0;
        for (size_t i = 0; i < ns; i++) if (sel[i].partial) npart++;
        if (!periodic) cz_representatives(P, k, sel, &ns, npart >= 8);
        bool whole = periodic || !(P->infinite[k] || npart >= 8);
        for (size_t i = 0; i < ns; i++) {
            cplx q = sel[i].z;
            if (periodic) {
                /* reduce into the strip of one period about the origin */
                double t = creal(q * conj(u)) / cabs(Pd);
                q -= round(t) * Pd;
            }
            keep[m] = whole;
            z[m++] = q;
        }
    }
    free(sel);
    cplx c;
    double R;
    cz_enclosing(z, m, &c, &R);
    double H = 0;
    bool exact = false, fit = false;
    if (periodic) {
        /* two periods along the period's direction, centred on the origin
         * there; across it, the features of the strip (centred on the
         * origin too when they lie well inside) */
        double nlo = INFINITY, nhi = -INFINITY;
        for (size_t i = 0; i < m; i++) {
            double d = cimag(z[i] * conj(u));
            if (d < nlo) nlo = d;
            if (d > nhi) nhi = d;
        }
        double ncen = m ? 0.5 * (nlo + nhi) : 0;
        double spread = m ? 0.5 * (nhi - nlo) : 0;
        double hp = fmax(fabs(creal(Pd)), fabs(cimag(Pd)));
        H = fmax(hp, CZ_MARGIN * spread);
        if (fabs(ncen) + CZ_MARGIN * spread <= 0.75 * H) ncen = 0;
        c = ncen * u * (cplx)I;
        /* a real or imaginary period keeps its exact multiples */
        exact = H == hp && (fabs(cimag(Pd)) < 1e-12 * cabs(Pd) || fabs(creal(Pd)) < 1e-12 * cabs(Pd));
        fit = true;
    } else if (m >= 2 && R > 1e-9 * fmax(1.0, cabs(c))) {
        /* the enclosing circle, widened by half the typical spacing of the
         * features (at most by R: two features are seen at twice their
         * distance) */
        H = R + fmin(R, 0.5 * cz_median_spacing(z, m));
        fit = true;
    } else {
        /* a lone feature, or none: the scale of f about it */
        bool none = m == 0;
        if (none) c = 0;
        H = cz_band_radius(s, &P->f, c, none);
        if (!(H > 0)) H = none ? PR_DEFAULT_HALF : fmax(1.0, 0.5 * cabs(c));
    }
    if (fit && H > 0 && isfinite(H) && cabs(c) + H <= PR_MAG_CAP && !pr_expired(s))
        cz_growth_fit(s, &P->f, z, keep, m, periodic ? Pd : 0, &c, &H, &exact);
    free(z);
    free(keep);
    if (!(H > 0) || !isfinite(H) || cabs(c) + H > PR_MAG_CAP) { cz_fallback(r); return; }
    double minw = fmax(1e-10, 1e-6 * cabs(c));
    if (2 * H < minw) H = minw / 2;
    cz_square(c, H, exact, r);
    bool sane = true;
    for (int a = 0; a < 2; a++) if (!pr_sane(&r[2 * a], &r[2 * a + 1])) sane = false;
    if (!sane || !cz_defined_enough(s, P, r)) cz_fallback(r);
}

/* ------------------------------------------------------------------ */
/* Public estimator                                                    */
/* ------------------------------------------------------------------ */

static void cz_estimate_body(PrScope* s, Expr* g, double r[4]) {
    CzPool P;
    cz_pool_build(s, g, &P);
    cz_window(s, &P, r);
    cz_pool_free(&P);
}

void plot_estimate_complex_cost(size_t* evals, size_t* interpreted, size_t* wasted) {
    if (evals) *evals = cz_total_evals;
    if (interpreted) *interpreted = cz_total_interp;
    if (wasted) *wasted = cz_total_wasted;
}

void plot_estimate_range_complex(Expr* body, Expr* zv, double r[4]) {
    cz_total_evals = cz_total_interp = cz_total_wasted = 0;
    mth_msg_suppress_push();
    PrScope s;
    pr_scope_open(&s, &zv, 1, PR_BUDGET_2D);
    Expr* g = pr_eval_body(&s, body);
    if (head_name(g) == SYM_List && g->data.function.arg_count > 0) {
        size_t n = g->data.function.arg_count;
        double per = fmax(0.5, PR_BUDGET_2D / (double)n);
        double lo[2] = { INFINITY, INFINITY }, hi[2] = { -INFINITY, -INFINITY };
        for (size_t i = 0; i < n; i++) {
            double q[4];
            s.deadline = pr_now() + per * s.scale;
            cz_estimate_body(&s, g->data.function.args[i], q);
            for (int a = 0; a < 2; a++) {
                if (q[2 * a] < lo[a]) lo[a] = q[2 * a];
                if (q[2 * a + 1] > hi[a]) hi[a] = q[2 * a + 1];
            }
        }
        /* the hull, made square about its centre */
        double w = fmax(hi[0] - lo[0], hi[1] - lo[1]);
        for (int a = 0; a < 2; a++) {
            double extra = w - (hi[a] - lo[a]);
            r[2 * a] = lo[a] - extra / 2;
            r[2 * a + 1] = hi[a] + extra / 2;
            if (!pr_sane(&r[2 * a], &r[2 * a + 1])) { r[2 * a] = -PR_DEFAULT_HALF; r[2 * a + 1] = PR_DEFAULT_HALF; }
        }
    } else {
        cz_estimate_body(&s, g, r);
    }
    expr_free(g);
    pr_scope_close(&s);
    mth_msg_suppress_pop();
}

static Expr* cz_corners(const double r[4]) {
    return mk2(SYM_List, cz_expr(r[0] + r[2] * (cplx)I), cz_expr(r[1] + r[3] * (cplx)I));
}

static Expr* cz_estimate_call(const char* head, Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 2) return NULL;
    Expr* var;
    if (!pr_call_vars(head, res, 1, &var)) return NULL;
    double r[4];
    plot_estimate_range_complex(res->data.function.args[0], var, r);
    expr_free(var);
    return cz_corners(r);
}

Expr* builtin_complex_estimate_range(Expr* res) {
    return cz_estimate_call("ComplexPlot`EstimatePlotRange", res);
}

Expr* builtin_complex3d_estimate_range(Expr* res) {
    return cz_estimate_call("ComplexPlot3D`EstimatePlotRange", res);
}

/* ------------------------------------------------------------------ */
/* Routines                                                            */
/* ------------------------------------------------------------------ */

static Expr* cz_rule(const char* key, Expr* val) {
    return mk2(SYM_Rule, expr_new_string(key), val);
}

static Expr* cz_assoc(Expr** rules, size_t n) {
    Expr* a = assoc_from_rules(rules, n);
    for (size_t i = 0; i < n; i++) expr_free(rules[i]);
    return a;
}

static int feat_cmp(const void* a, const void* b) {
    const CzFeat* x = a;
    const CzFeat* y = b;
    double xr = creal(x->z), yr = creal(y->z), xi = cimag(x->z), yi = cimag(y->z);
    if (fabs(xr - yr) > 1e-9 * fmax(1.0, fabs(xr))) return (xr > yr) - (xr < yr);
    return (xi > yi) - (xi < yi);
}

/* The confirmed features of `kind`, sorted by real then imaginary part: a
 * List of points, or of {point, order} when `with_order`; an infinite set
 * is <|"Points" -> ..., "Infinite" -> True, "Period" -> P, "AccumulatesAt"
 * -> z0|>. */
static Expr* cz_kind_result(const CzPool* P, int kind, bool with_order) {
    CzFeat* sel = malloc(sizeof(CzFeat) * (P->feats.n + 1));
    size_t n = 0;
    for (size_t i = 0; i < P->feats.n; i++) {
        if (P->feats.f[i].kind != kind) continue;
        /* an accumulation point is not itself a member */
        if (kind != CZK_ESS && P->has_acc[kind] && cabs(P->feats.f[i].z - P->acc_of[kind]) < 1e-9) continue;
        sel[n++] = P->feats.f[i];
    }
    if (kind != CZK_ESS) cz_representatives(P, kind, sel, &n, false);
    qsort(sel, n, sizeof(CzFeat), feat_cmp);
    Expr** items = malloc(sizeof(Expr*) * (n + 1));
    for (size_t i = 0; i < n; i++)
        items[i] = with_order ? mk2(SYM_List, cz_expr(sel[i].z), expr_new_integer(sel[i].order)) : cz_expr(sel[i].z);
    Expr* list = expr_new_function(expr_new_symbol(SYM_List), items, n);
    free(items);
    free(sel);
    if (!P->infinite[kind] || kind == CZK_ESS) return list;
    Expr* rules[4];
    size_t k = 0;
    rules[k++] = cz_rule("Points", list);
    rules[k++] = cz_rule("Infinite", expr_new_symbol(SYM_True));
    if (cabs(P->period_of[kind]) > 0) {
        /* a spacing is a period up to its sign: the one with a positive
         * real part, or the positive imaginary one */
        cplx p = P->period_of[kind];
        if (creal(p) < -1e-12 * cabs(p) || (fabs(creal(p)) <= 1e-12 * cabs(p) && cimag(p) < 0)) p = -p;
        rules[k++] = cz_rule("Period", cz_expr(p));
    }
    if (P->has_acc[kind]) rules[k++] = cz_rule("AccumulatesAt", cz_expr(P->acc_of[kind]));
    return cz_assoc(rules, k);
}

typedef struct { int kind; bool order; } CzKindReq;

static Expr* cz_points_one(PrScope* s, Expr* g, void* data) {
    const CzKindReq* q = data;
    CzPool P;
    cz_pool_build(s, g, &P);
    Expr* out = cz_kind_result(&P, q->kind, q->order);
    cz_pool_free(&P);
    return out;
}

/* The routines run per function of a List body, as the 1-D ones do
 * (pr_each_call): quiet, in the body's single free variable, budgeted. */
typedef Expr* (*CzPerFunction)(PrScope* s, Expr* g, void* data);

static Expr* cz_each_call(const char* head, Expr* res, CzPerFunction fn, void* data) {
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 2) return NULL;
    Expr* var;
    if (!pr_call_vars(head, res, 1, &var)) return NULL;
    mth_msg_suppress_push();
    PrScope s;
    pr_scope_open(&s, &var, 1, PR_BUDGET_2D);
    Expr* g = pr_eval_body(&s, res->data.function.args[0]);
    Expr* out;
    if (head_name(g) == SYM_List && g->data.function.arg_count > 0) {
        size_t n = g->data.function.arg_count;
        Expr** outs = malloc(sizeof(Expr*) * n);
        for (size_t i = 0; i < n; i++) {
            s.deadline = pr_now() + fmax(0.5, PR_BUDGET_2D / (double)n) * s.scale;
            outs[i] = fn(&s, g->data.function.args[i], data);
        }
        out = expr_new_function(expr_new_symbol(SYM_List), outs, n);
        free(outs);
    } else {
        out = fn(&s, g, data);
    }
    expr_free(g);
    pr_scope_close(&s);
    mth_msg_suppress_pop();
    expr_free(var);
    return out;
}

Expr* builtin_prz_zeros(Expr* res) {
    CzKindReq q = { CZK_ZERO, true };
    return cz_each_call("ComplexPlot`EstimatePlotRange`Zeros", res, cz_points_one, &q);
}

Expr* builtin_prz_poles(Expr* res) {
    CzKindReq q = { CZK_POLE, true };
    return cz_each_call("ComplexPlot`EstimatePlotRange`Poles", res, cz_points_one, &q);
}

Expr* builtin_prz_branch_points(Expr* res) {
    CzKindReq q = { CZK_BRANCH, false };
    return cz_each_call("ComplexPlot`EstimatePlotRange`BranchPoints", res, cz_points_one, &q);
}

Expr* builtin_prz_essential_singularities(Expr* res) {
    CzKindReq q = { CZK_ESS, false };
    return cz_each_call("ComplexPlot`EstimatePlotRange`EssentialSingularities", res, cz_points_one, &q);
}

static Expr* cz_period_one(PrScope* s, Expr* g, void* data) {
    (void)data;
    if (!mentions(g, s->vars[0])) return expr_new_symbol(SYM_None);
    CzFn f;
    czfn_init(&f, s, g);
    cplx P = cz_period(s, g, &f);
    czfn_free(&f);
    if (!(cabs(P) > 0)) return expr_new_symbol(SYM_None);
    if (creal(P) < -1e-12 * cabs(P) || (fabs(creal(P)) <= 1e-12 * cabs(P) && cimag(P) < 0)) P = -P;
    return cz_expr(P);
}

Expr* builtin_prz_period(Expr* res) {
    return cz_each_call("ComplexPlot`EstimatePlotRange`Period", res, cz_period_one, NULL);
}

/* ------------------------------------------------------------------ */
/* Branch cuts                                                         */
/* ------------------------------------------------------------------ */

/* The cut condition of an occurrence, in its argument u. */
static Expr* cz_cut_condition(const CzOcc* o) {
    Expr* u = o->u;
    const char* on = o->h.imag ? SYM_Re : SYM_Im;     /* the part that vanishes */
    const char* pn = o->h.imag ? SYM_Im : SYM_Re;     /* the part that is bounded */
    Expr* zero = mk2(SYM_Equal, mk1(on, expr_copy(u)), expr_new_integer(0));
    Expr* part = mk1(pn, expr_copy(u));
    Expr* other = NULL;
    switch (o->h.cond) {
    case CC_NEG:        other = mk2(SYM_Less, part, expr_new_integer(0)); break;
    case CC_ABS_GE1:    other = mk2(SYM_GreaterEqual, mk1(SYM_Abs, part), expr_new_integer(1)); break;
    case CC_ABS_LE1:    other = mk2(SYM_LessEqual, mk1(SYM_Abs, part), expr_new_integer(1)); break;
    case CC_LE1:        other = mk2(SYM_LessEqual, part, expr_new_integer(1)); break;
    case CC_ABS_LT1:    other = mk2(SYM_Less, mk1(SYM_Abs, part), expr_new_integer(1)); break;
    case CC_NEG_OR_GT1:
        other = mk2(SYM_Or, mk2(SYM_Less, part, expr_new_integer(0)),
                    mk2(SYM_Greater, expr_copy(part), expr_new_integer(1)));
        break;
    case CC_LE_M1E:
        other = mk2(SYM_LessEqual, part,
                    mk1(SYM_Minus, mk2(SYM_Power, expr_new_symbol(SYM_E), expr_new_integer(-1))));
        break;
    default:            other = mk2(SYM_Less, part, expr_new_integer(0)); break;
    }
    return mk2(SYM_And, zero, other);
}

/* w = (u - s)/d for a segment: the cut is Im w == 0, 0 <= Re w <= len. */
static bool cz_seg_w(PrScope* s, const CzFn* fu, const CzSeg* sg, cplx z, cplx* w) {
    cplx u;
    if (!cz_at(s, fu, z, &u)) return false;
    *w = (u - (sg->sre + sg->sim * (cplx)I)) / (sg->dre + sg->dim * (cplx)I);
    return true;
}

/* A crossing of the cut segment on the grid edge [za, zb]: Im w changes
 * strict sign, bisected; kept when w is continuous there (not the pole of u,
 * nor u's own cut), 0 <= Re w <= len, and f itself jumps across it. */
static bool cz_edge_cross(PrScope* s, const CzFn* f, const CzFn* fu, const CzSeg* sg, cplx za, cplx zb,
                          cplx wa, cplx wb, cplx* zc) {
    if (!(cimag(wa) * cimag(wb) < 0)) return false;
    cplx a = za, b = zb, fa = wa;
    for (int it = 0; it < 48; it++) {
        cplx mid = 0.5 * (a + b), wm;
        if (!cz_seg_w(s, fu, sg, mid, &wm)) return false;
        if ((cimag(wm) < 0) == (cimag(fa) < 0)) { a = mid; fa = wm; } else b = mid;
    }
    cplx w1, w2;
    if (!cz_seg_w(s, fu, sg, a, &w1) || !cz_seg_w(s, fu, sg, b, &w2)) return false;
    if (cabs(w1 - w2) > 1e-6 * (1 + cabs(w1))) return false;
    double t = creal(0.5 * (w1 + w2));
    double tol = 1e-9 * (1 + fabs(t));
    if (t < -tol || t > sg->len + tol) return false;
    /* f jumps across: the two sides differ by much more than the bracket */
    cplx va, vb;
    double h = 1e-7 * fmax(1.0, cabs(za)) + cabs(zb - za) * 1e-6;
    cplx dir = (zb - za) / cabs(zb - za);
    cplx m = 0.5 * (a + b);
    if (!cz_at(s, f, m - h * dir, &va) || !cz_at(s, f, m + h * dir, &vb)) return false;
    if (!(cabs(va - vb) > 1e-3 * fmax(cabs(va), cabs(vb)))) return false;
    *zc = m;
    return true;
}

/* The cut's preimage in the window r, traced as polylines: crossings on the
 * edges of a CZ_CUT_GRID grid, joined cell by cell. */
/* A coordinate of a traced point: rounding noise beside the window's width
 * (a cut along an axis) snapped to 0, the rest to 12 digits. */
static double cz_snap(double v, double W) {
    return fabs(v) < 1e-9 * W ? 0.0 : cz_tidy(v);
}

static Expr* cz_trace_cut(PrScope* s, const CzFn* f, const CzOcc* o, const double r[4]) {
    const int n = CZ_CUT_GRID;
    double wr = fmax(r[1] - r[0], r[3] - r[2]);
    double hx = (r[1] - r[0]) / n, hy = (r[3] - r[2]) / n;
    size_t NN = (size_t)(n + 1) * (size_t)(n + 1);
    CzFn fu;
    czfn_init(&fu, s, o->u);
    cplx* node = malloc(sizeof(cplx) * NN);
    bool* nd = malloc(NN);
    /* crossings: horizontal edges (ix, iy)-(ix+1, iy) and vertical ones */
    size_t NE = (size_t)n * (size_t)(n + 1);
    int* eh = malloc(sizeof(int) * NE);
    int* ev = malloc(sizeof(int) * NE);
    cplx* pts = malloc(sizeof(cplx) * (2 * NE + 1));
    size_t np = 0;
    Expr** lines = NULL;
    size_t nl = 0, capl = 0;
    for (int sgi = 0; sgi < o->h.ns && !pr_expired(s); sgi++) {
        const CzSeg* sg = &o->h.seg[sgi];
        for (size_t k = 0; k < NE; k++) eh[k] = ev[k] = -1;
        np = 0;
        for (int iy = 0; iy <= n; iy++)
            for (int ix = 0; ix <= n; ix++) {
                size_t k = (size_t)iy * (n + 1) + ix;
                cplx z = (r[0] + ix * hx + 1.234567e-4 * hx) + (r[2] + iy * hy + 2.345678e-4 * hy) * (cplx)I;
                nd[k] = cz_seg_w(s, &fu, sg, z, &node[k]);
            }
#define NODEZ(ix, iy) ((r[0] + (ix) * hx + 1.234567e-4 * hx) + (r[2] + (iy) * hy + 2.345678e-4 * hy) * (cplx)I)
        for (int iy = 0; iy <= n && !pr_expired(s); iy++)
            for (int ix = 0; ix < n; ix++) {
                size_t ka = (size_t)iy * (n + 1) + ix, kb = ka + 1;
                cplx zc;
                if (nd[ka] && nd[kb] && cz_edge_cross(s, f, &fu, sg, NODEZ(ix, iy), NODEZ(ix + 1, iy), node[ka], node[kb], &zc)) {
                    eh[(size_t)iy * n + ix] = (int)np;
                    pts[np++] = zc;
                }
            }
        for (int iy = 0; iy < n && !pr_expired(s); iy++)
            for (int ix = 0; ix <= n; ix++) {
                size_t ka = (size_t)iy * (n + 1) + ix, kb = ka + (n + 1);
                cplx zc;
                if (nd[ka] && nd[kb] && cz_edge_cross(s, f, &fu, sg, NODEZ(ix, iy), NODEZ(ix, iy + 1), node[ka], node[kb], &zc)) {
                    ev[(size_t)ix * n + iy] = (int)np;
                    pts[np++] = zc;
                }
            }
#undef NODEZ
        if (np == 0) continue;
        /* each crossing's neighbours: the other crossings of the (at most
         * two) cells sharing its edge; a cell with two crossings joins them,
         * one with four joins the pairs of least total length */
        int (*nb)[2] = malloc(sizeof(int[2]) * np);
        for (size_t i = 0; i < np; i++) nb[i][0] = nb[i][1] = -1;
        for (int iy = 0; iy < n; iy++)
            for (int ix = 0; ix < n; ix++) {
                int e[4] = { eh[(size_t)iy * n + ix], ev[(size_t)(ix + 1) * n + iy],
                             eh[(size_t)(iy + 1) * n + ix], ev[(size_t)ix * n + iy] };
                int c[4], nc = 0;
                for (int j = 0; j < 4; j++) if (e[j] >= 0) c[nc++] = e[j];
                int pa[2][2];
                int npair = 0;
                if (nc == 2) { pa[0][0] = c[0]; pa[0][1] = c[1]; npair = 1; }
                else if (nc == 4) {
                    double d1 = cabs(pts[c[0]] - pts[c[1]]) + cabs(pts[c[2]] - pts[c[3]]);
                    double d2 = cabs(pts[c[0]] - pts[c[3]]) + cabs(pts[c[1]] - pts[c[2]]);
                    if (d1 <= d2) { pa[0][0] = c[0]; pa[0][1] = c[1]; pa[1][0] = c[2]; pa[1][1] = c[3]; }
                    else { pa[0][0] = c[0]; pa[0][1] = c[3]; pa[1][0] = c[1]; pa[1][1] = c[2]; }
                    npair = 2;
                }
                for (int j = 0; j < npair; j++) {
                    int p = pa[j][0], q = pa[j][1];
                    if (nb[p][0] < 0) nb[p][0] = q; else if (nb[p][1] < 0) nb[p][1] = q;
                    if (nb[q][0] < 0) nb[q][0] = p; else if (nb[q][1] < 0) nb[q][1] = p;
                }
            }
        /* walk the chains: from each end first, then the closed loops */
        bool* used = calloc(np, 1);
        for (int pass = 0; pass < 2; pass++)
            for (size_t i = 0; i < np; i++) {
                if (used[i]) continue;
                bool end = nb[i][0] < 0 || nb[i][1] < 0;
                if (pass == 0 && !end) continue;
                size_t cap = 64, len = 0;
                Expr** pl = malloc(sizeof(Expr*) * cap);
                int prev = -1, cur = (int)i;
                while (cur >= 0 && !used[cur]) {
                    used[cur] = true;
                    if (len == cap) { cap *= 2; pl = realloc(pl, sizeof(Expr*) * cap); }
                    pl[len++] = mk2(SYM_List, expr_new_real(cz_snap(creal(pts[cur]), wr)),
                                    expr_new_real(cz_snap(cimag(pts[cur]), wr)));
                    int nx = nb[cur][0] == prev ? nb[cur][1] : nb[cur][0];
                    if (nx >= 0 && used[nx] && nx == (int)i && len > 2) {
                        /* a closed loop */
                        if (len == cap) { cap *= 2; pl = realloc(pl, sizeof(Expr*) * cap); }
                        pl[len++] = expr_copy(pl[0]);
                    }
                    prev = cur;
                    cur = nx;
                }
                if (len >= 2) {
                    Expr* poly = expr_new_function(expr_new_symbol(SYM_List), pl, len);
                    if (nl == capl) { capl = capl ? 2 * capl : 8; lines = realloc(lines, sizeof(Expr*) * capl); }
                    lines[nl++] = mk1(SYM_Line, poly);
                } else {
                    for (size_t j = 0; j < len; j++) expr_free(pl[j]);
                }
                free(pl);
            }
        free(used);
        free(nb);
    }
    free(node);
    free(nd);
    free(eh);
    free(ev);
    free(pts);
    czfn_free(&fu);
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), lines, nl);
    free(lines);
    return out;
}

static Expr* cz_cuts_one(PrScope* s, Expr* g, void* data) {
    (void)data;
    CzPool P;
    cz_pool_build(s, g, &P);
    double r[4];
    cz_window(s, &P, r);
    Expr** items = malloc(sizeof(Expr*) * (P.occs.n + 1));
    size_t n = 0;
    for (int i = 0; i < P.occs.n; i++) {
        const CzOcc* o = &P.occs.o[i];
        /* a little more time for the tracing, which reads the window */
        if (pr_expired(s)) s->deadline = pr_now() + 0.5 * s->scale;
        Expr* rules[3];
        rules[0] = cz_rule("Function", expr_copy(o->fn));
        rules[1] = cz_rule("Cut", cz_cut_condition(o));
        rules[2] = cz_rule("Lines", cz_trace_cut(s, &P.f, o, r));
        items[n++] = cz_assoc(rules, 3);
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), items, n);
    free(items);
    cz_pool_free(&P);
    return out;
}

Expr* builtin_prz_branch_cuts(Expr* res) {
    return cz_each_call("ComplexPlot`EstimatePlotRange`BranchCuts", res, cz_cuts_one, NULL);
}
