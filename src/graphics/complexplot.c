/* complexplot.c — ComplexPlot and ComplexPlot3D.
 *
 * Both functions share the same domain-parsing logic and option set.
 * The only structural difference is what they build from the evaluated
 * grid: ComplexPlot emits Rectangle primitives into Graphics[], and
 * ComplexPlot3D emits Polygon quads (height = |w|, colour = arg(w))
 * into Graphics3D[].
 *
 * Coloring convention: the default maps the phase arg(w) onto the cyclic
 * "Cyclic" ramp (t = (atan2(im, re) + π) / (2π) ∈ [0, 1]) and folds the
 * modulus in as an HSL lightness — zeros fade to black, poles to white — so
 * ComplexPlot[f] and ComplexPlot[f, ColorFunction -> "Cyclic"] are identical.
 * A custom ColorFunction receives the eight Mathematica arguments
 *   Re[z], Im[z], Abs[z], Arg[z], Re[f], Im[f], Abs[f], Arg[f]
 * (so #8 is the phase of the value); with ColorFunctionScaling→True (default)
 * each is scaled to [0,1] across the sampled domain.
 *
 * Both are HoldAll: the body and the iterator spec are held unevaluated
 * until z is bound to Complex[x, y] at each grid point.
 *
 * Domain spec:
 *   {z, zmin, zmax}  — z is the complex iterator variable; zmin and zmax
 *   are evaluated and their Re/Im parts define the rectangular plotting
 *   domain: xmin=Re(zmin), xmax=Re(zmax), ymin=Im(zmin), ymax=Im(zmax).
 *   Both endpoints may be real (imaginary part = 0). */

#include "complexplot.h"
#include "plot_common.h"
#include "plotrange.h"
#include "plot3d.h"
#include "compile/autocompile.h"   /* machine fast path, complex argument */
#include "iter.h"
#include "eval.h"
#include "symtab.h"
#include "sym_names.h"
#include "arithmetic.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>   /* the I in x + y I; included AFTER the headers above */

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ------------------------------------------------------------------ */
/* Option struct shared by both 2D and 3D                               */
/* ------------------------------------------------------------------ */

typedef struct {
    int   plot_points;          /* cells along x (the real axis) */
    int   plot_points_y;        /* cells along y (the imaginary axis) */
    Expr* color_function;         /* borrowed; NULL = thermal default */
    bool  color_function_scaling;
    Expr* region_function;        /* borrowed; NULL = none */
    bool  show_legend;            /* PlotLegends -> Automatic / True */
    bool  explicit_range;         /* PlotRange given, and not Automatic */
} CPlotOpts;

/* Parse trailing Rule args starting at index `first_opt_idx`.
 * Fills `o`, builds a passthrough list for Graphics/Graphics3D opts.
 * Returns true on success; on failure frees *pt_out and returns false. */
static bool split_cplot_options(Expr* res, size_t first_opt_idx, int default_plot_points,
                                 bool is3d, CPlotOpts* o,
                                 Expr*** pt_out, size_t* pt_n_out) {
    o->plot_points            = default_plot_points;
    o->plot_points_y          = default_plot_points;
    o->color_function         = NULL;
    o->color_function_scaling = true;
    o->region_function        = NULL;
    o->show_legend            = false;
    o->explicit_range         = false;

    size_t argc = res->data.function.arg_count;
    size_t extra = (argc > first_opt_idx ? argc - first_opt_idx : 0);
    /* +5 headroom for the injected defaults: Frame, Axes, AspectRatio (2D);
     * Axes, BoxRatios (3D). PlotRange and $StreamColorBar are appended by
     * realloc (embed_plot_range*, emit_phase_color_bar). */
    Expr** pt = malloc(sizeof(Expr*) * (extra + 5));
    size_t n = 0;

    bool have_axes   = false;
    bool have_aspect = false;
    bool have_frame  = false;
    bool have_box    = false;

#define CP_FAIL() do { free(pt); return false; } while (0)

    for (size_t i = first_opt_idx; i < argc; i++) {
        Expr* arg = res->data.function.args[i];
        if (!is_rule_arg(arg)) CP_FAIL();
        Expr* lhs = arg->data.function.args[0];
        Expr* rhs = arg->data.function.args[1];
        const char* name = (lhs->type == EXPR_SYMBOL) ? lhs->data.symbol.name : NULL;

        if (name == SYM_PlotPoints) {
            /* n, {nx, ny} (audit ComplexPlot#2), {n} or Automatic */
            long vx = o->plot_points, vy = o->plot_points_y;
            if (!parse_plot_points_pair(is3d ? "ComplexPlot3D" : "ComplexPlot", rhs, &vx, &vy)) CP_FAIL();
            o->plot_points = (int)vx; o->plot_points_y = (int)vy;
        } else if (name == SYM_ColorFunction) {
            o->color_function = rhs; /* borrowed */
        } else if (name == SYM_ColorFunctionScaling) {
            Expr* v = evaluate(rhs);
            o->color_function_scaling = !(v->type == EXPR_SYMBOL
                                           && v->data.symbol.name == SYM_False);
            expr_free(v);
        } else if (name == SYM_RegionFunction) {
            o->region_function = rhs; /* borrowed */
        } else if (name == SYM_PlotLegends) {
            Expr* v = evaluate(rhs);
            o->show_legend = !(v->type == EXPR_SYMBOL
                               && (v->data.symbol.name == SYM_None
                                   || v->data.symbol.name == SYM_False));
            expr_free(v);
        } else {
            if      (name == SYM_Axes)        have_axes   = true;
            else if (name == SYM_AspectRatio) have_aspect = true;
            else if (name == SYM_BoxRatios)   have_box    = true;
            else if (name == SYM_Frame) {
                /* any explicit Frame, False included, suppresses the injected
                 * Frame -> True (audit ArrayPlot#1, ComplexPlot#1) */
                have_frame = true;
            }
            Expr* val  = evaluate(rhs);
            if (name == SYM_PlotRange) {
                /* PlotRange -> Automatic is the default: dropped here, so the
                 * plot embeds its own automatic range. Anything else (All, a
                 * number, a range) is the user's and is kept as given. */
                if (val->type == EXPR_SYMBOL && val->data.symbol.name == SYM_Automatic) {
                    expr_free(val);
                    continue;
                }
                o->explicit_range = true;
            }
            Expr* a[2] = { expr_copy(lhs), val };
            pt[n++] = expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
        }
    }

    /* Inject defaults.  The 2D raster defaults to Frame -> True, Axes -> False,
     * each independently of the other (audit ComplexPlot#3: an explicit
     * Axes -> True dropped the frame).  The 3D surface is a Graphics3D, which
     * has no Frame: it defaults to Axes -> True and its own aspect (audit
     * ComplexPlot3D#3). */
    if (is3d) {
        if (!have_axes) {
            Expr* aa[2] = { expr_new_symbol(SYM_Axes), expr_new_symbol(SYM_True) };
            pt[n++] = expr_new_function(expr_new_symbol(SYM_Rule), aa, 2);
        }
        /* The display box 1:1:0.4, Plot3D's default (plot3d_split_options):
         * without it the renderer draws true proportions, and a modulus that
         * reaches 400 over a 4 x 4 square is a needle. A user BoxRatios wins;
         * AspectRatio, which shapes the image and not the box, passes
         * through beside it. */
        if (!have_box) {
            Expr* r[3] = { expr_new_real(1.0), expr_new_real(1.0), expr_new_real(0.4) };
            Expr* ba[2] = { expr_new_symbol(SYM_BoxRatios),
                            expr_new_function(expr_new_symbol(SYM_List), r, 3) };
            pt[n++] = expr_new_function(expr_new_symbol(SYM_Rule), ba, 2);
        }
        *pt_out   = pt;
        *pt_n_out = n;
        return true;
    }
    if (!have_frame) {
        Expr* fa[2] = { expr_new_symbol(SYM_Frame), expr_new_symbol(SYM_True) };
        pt[n++] = expr_new_function(expr_new_symbol(SYM_Rule), fa, 2);
    }
    if (!have_axes) {
        Expr* aa[2] = { expr_new_symbol(SYM_Axes), expr_new_symbol(SYM_False) };
        pt[n++] = expr_new_function(expr_new_symbol(SYM_Rule), aa, 2);
    }
    if (!have_aspect) {
        Expr* a[2] = { expr_new_symbol(SYM_AspectRatio), expr_new_integer(1) };
        pt[n++] = expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
    }

    *pt_out   = pt;
    *pt_n_out = n;
    return true;
#undef CP_FAIL
}

/* ------------------------------------------------------------------ */
/* Domain parsing: {z, zmin, zmax}                                      */
/* ------------------------------------------------------------------ */

/* Extract (re, im) from an already-evaluated expression.
 * Accepts Complex[a,b], a pure real, or an integer; returns false otherwise. */
static bool bound_to_complex(Expr* e, double* re_out, double* im_out) {
    double r;
    if (expr_to_real_double(e, &r) && isfinite(r)) {
        *re_out = r;
        *im_out = 0.0;
        return true;
    }
    Expr *re, *im;
    if (is_complex(e, &re, &im)) {
        double rv, iv;
        if (plot_sample_real(re, &rv)
            && expr_to_real_double(im, &iv) && isfinite(iv)) {
            *re_out = rv;
            *im_out = iv;
            return true;
        }
    }
    return false;
}

/* Parse iterator arg `{z, zmin, zmax}` and extract:
 *   zvar   — borrowed symbol expression from the iterator
 *   xmin/xmax — Re(zmin), Re(zmax)
 *   ymin/ymax — Im(zmin), Im(zmax)
 * Returns false on any parse / numeric failure. */
static bool parse_complex_iterator(Expr* iter, Expr** zvar_out,
                                    double* xmin, double* xmax,
                                    double* ymin, double* ymax) {
    if (!iter || iter->type != EXPR_FUNCTION
        || !iter->data.function.head
        || iter->data.function.head->type != EXPR_SYMBOL
        || iter->data.function.head->data.symbol.name != SYM_List
        || iter->data.function.arg_count != 3)
        return false;

    Expr* zvar = iter->data.function.args[0];
    if (!zvar || zvar->type != EXPR_SYMBOL) return false;

    Expr* e_zmin = evaluate(iter->data.function.args[1]);
    Expr* e_zmax = evaluate(iter->data.function.args[2]);

    double x0, y0, x1, y1;
    bool ok = bound_to_complex(e_zmin, &x0, &y0)
           && bound_to_complex(e_zmax, &x1, &y1);
    expr_free(e_zmin);
    expr_free(e_zmax);

    if (!ok) return false;
    if (x0 == x1 || y0 == y1) return false; /* degenerate domain */

    *zvar_out = zvar;   /* borrowed from res — do not free */
    *xmin = (x0 < x1 ? x0 : x1);
    *xmax = (x0 < x1 ? x1 : x0);
    *ymin = (y0 < y1 ? y0 : y1);
    *ymax = (y0 < y1 ? y1 : y0);
    return true;
}

/* ------------------------------------------------------------------ */
/* Grid evaluation                                                      */
/* ------------------------------------------------------------------ */

/* Bind z = Complex[x, y], evaluate body, extract (re, im) of result.
 * Returns true and sets *re_out, *im_out on success; returns false on
 * failure (unevaluated, non-numeric, or infinite result). */
static bool cp_eval(const AutoCompiled* ac, Expr* zvar, Expr* body, double x, double y,
                    double* re_out, double* im_out) {
    /* Compiled f(z) with a genuinely COMPLEX argument — the only sampler here
     * whose variable ranges over the plane, so it needs autocompile_new_z rather
     * than a real-input program.  A decline falls through to the interpreter,
     * which also covers every head that has a real kernel but no complex one. */
    if (ac) {
        double _Complex z = x + y * (double _Complex)I, w;
        if (autocompiled_eval_z(ac, &z, &w)) {
            double wr = creal(w), wi = cimag(w);
            /* A pole makes the compiled program yield inf/nan.  Guard here just
             * as the interpreter path below does (ComplexInfinity → invalid):
             * without it the cell is marked valid with |w| = inf and poisons
             * the min/max ranges used for ColorFunctionScaling. */
            if (isfinite(wr) && isfinite(wi)) {
                *re_out = wr; *im_out = wi;
                return true;
            }
            return false;
        }
    }
    Expr* ra[2] = { expr_new_real(x), expr_new_real(y) };
    Expr* zval  = expr_new_function(expr_new_symbol(SYM_Complex), ra, 2);
    symtab_add_own_value(zvar->data.symbol.name, zvar, zval);

    Expr* result = evaluate(body);
    bool ok = false;
    double r = 0.0, i = 0.0;

    double rv;
    Expr *rp, *ip;
    if (!is_complex(result, NULL, NULL) && plot_sample_real(result, &rv)) {
        r = rv; i = 0.0; ok = true;
    } else if (is_complex(result, &rp, &ip)) {
        double rv2, iv;
        if (plot_sample_real(rp, &rv2)
            && expr_to_real_double(ip, &iv) && isfinite(iv)) {
            r = rv2; i = iv; ok = true;
        }
    }
    expr_free(result);
    expr_free(zval);

    if (ok) { *re_out = r; *im_out = i; }
    return ok;
}

/* ------------------------------------------------------------------ */
/* Coloring                                                             */
/* ------------------------------------------------------------------ */

/* cp_ramp_color — a phase-keyed named ramp × modulus brightness. This is the
 * ONE path used by both the default (ramp "Cyclic") and any explicit string
 * ColorFunction, so `ComplexPlot[f]` and `ComplexPlot[f, ColorFunction ->
 * "Cyclic"]` are byte-for-byte identical (previously the default multiplied in
 * the modulus brightness but a string ramp did not, so the two disagreed).
 *
 * t = (atan2(im, re) + π) / (2π) — the normalised argument, wrapping in [0, 1];
 * a cyclic ramp (e.g. "Cyclic") therefore has no seam at arg = ±π.
 *
 * The modulus is folded in as an HSL-style *lightness*, not a plain brightness
 * multiplier: L = |w|/(1+|w|) ∈ [0, 1), which is exactly 1/2 at |w| = 1. Below
 * 1/2 the saturated hue fades toward BLACK (zeros → black); above 1/2 it fades
 * toward WHITE (poles → white), matching Mathematica's domain colouring. The
 * previous code multiplied the hue by L, so |w| ≈ 1 rendered at only ~50 %
 * brightness and a bounded function (|f| ≈ 1 over most of the plane) came out
 * uniformly dark. Returns NULL if `name` is not a recognised ramp. */
static Expr* cp_ramp_color(const char* name, double re, double im) {
    double arg = atan2(im, re);
    double t   = (arg + M_PI) / (2.0 * M_PI);
    if (t < 0.0) t = 0.0;   /* clamp atan2's (-π, π] edge cases */
    if (t > 1.0) t = 1.0;
    double rv, gv, bv;
    if (!resolve_ramp_to_rgb(name, t, &rv, &gv, &bv)) return NULL;
    double mod = sqrt(re * re + im * im);
    double L   = mod / (1.0 + mod);     /* lightness; 1/2 at |w| = 1 */
    if (L <= 0.5) {
        double s = L / 0.5;             /* 0 at |w|=0 → 1 at |w|=1 (toward black) */
        rv *= s; gv *= s; bv *= s;
    } else {
        double s = (L - 0.5) / 0.5;     /* 0 at |w|=1 → 1 at |w|→∞ (toward white) */
        rv += (1.0 - rv) * s;
        gv += (1.0 - gv) * s;
        bv += (1.0 - bv) * s;
    }
    Expr* a[3] = { expr_new_real(rv), expr_new_real(gv), expr_new_real(bv) };
    return expr_new_function(expr_new_symbol(SYM_RGBColor), a, 3);
}

static bool is_color_head(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION || !e->data.function.head
        || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (!(h == SYM_RGBColor || h == SYM_GrayLevel || h == SYM_Hue || h == SYM_CMYKColor))
        return false;
    /* Every component must be a real number to render.  This rejects e.g.
     * Hue[0.5 + #8] left half-symbolic by a ColorFunction that referenced a
     * slot we did not supply — which must fall through to the fallback rather
     * than be handed to the renderer as a "colour". */
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        double d;
        if (!expr_to_real_double(e->data.function.args[i], &d) || !isfinite(d))
            return false;
    }
    return true;
}

/* The eight arguments Mathematica supplies to a ComplexPlot ColorFunction, in
 * order: Re[z], Im[z], Abs[z], Arg[z], Re[f], Im[f], Abs[f], Arg[f] — where
 * z = x + i·y is the sample point and f = re + i·im is the value there.  So a
 * user's ColorFunction -> (Hue[#8 + 0.5] &) colours by the phase Arg[f]. */
static void cf_eight(double x, double y, double re, double im, double a[8]) {
    a[0] = x;                        /* Re[z]  */
    a[1] = y;                        /* Im[z]  */
    a[2] = sqrt(x * x + y * y);      /* Abs[z] */
    a[3] = atan2(y, x);              /* Arg[z] */
    a[4] = re;                       /* Re[f]  */
    a[5] = im;                       /* Im[f]  */
    a[6] = sqrt(re * re + im * im);  /* Abs[f] */
    a[7] = atan2(im, re);            /* Arg[f] */
}

/* Per-argument [min,max] of the eight cf_eight values across the sampled grid,
 * used to scale them to [0,1] when ColorFunctionScaling→True. */
typedef struct { double lo[8], hi[8]; } CFRange;

/* Resolve color for one grid cell from a custom ColorFunction or the default.
 * (x, y) is the sample point in the z-plane; (re, im) the value f(z) there.
 * A custom function receives the eight cf_eight arguments, each scaled to [0,1]
 * over the grid (via `cfr`) when `scaling` is on — Mathematica's default. */
static Expr* cp_color(Expr* cfn, bool scaling, const CFRange* cfr,
                      double x, double y, double re, double im) {
    /* Default: the "Cyclic" phase ramp — the SAME cp_ramp_color path an explicit
     * ColorFunction -> "Cyclic" takes, so the two render identically. */
    if (!cfn) return cp_ramp_color("Cyclic", re, im);

    if (cfn->type == EXPR_STRING) {
        /* "PhaseRings" needs both re and im — intercept before the 1-D ramp path. */
        if (strcmp(cfn->data.string, "PhaseRings") == 0) {
            double rv, gv, bv;
            phase_rings_rgb(re, im, &rv, &gv, &bv);
            Expr* a[3] = { expr_new_real(rv), expr_new_real(gv), expr_new_real(bv) };
            return expr_new_function(expr_new_symbol(SYM_RGBColor), a, 3);
        }
        /* Any other named ramp: phase-keyed hue × modulus brightness, matching
         * the default. (Domain colouring wants the magnitude to read, so every
         * string ramp gets the brightness — not just the default.) */
        Expr* c = cp_ramp_color(cfn->data.string, re, im);
        if (c) return c;
    }

    /* Custom function: supply the eight Mathematica arguments, scaled to [0,1]
     * across the grid when ColorFunctionScaling is on. */
    double raw[8], sc[8];
    cf_eight(x, y, re, im, raw);
    for (int k = 0; k < 8; k++) {
        sc[k] = raw[k];
        if (scaling && cfr) {
            double span = cfr->hi[k] - cfr->lo[k];
            sc[k] = (span > 0.0) ? (raw[k] - cfr->lo[k]) / span : 0.0;
            if (sc[k] < 0.0) sc[k] = 0.0;
            if (sc[k] > 1.0) sc[k] = 1.0;
        }
    }

    Expr* a8[8];
    for (int k = 0; k < 8; k++) a8[k] = expr_new_real(sc[k]);
    Expr* call8 = expr_new_function(expr_copy(cfn), a8, 8);
    Expr* r8    = evaluate(call8);
    expr_free(call8);
    if (is_color_head(r8)) return r8;
    expr_free(r8);

    /* Fallback for a one-argument colour map (e.g. a ColorData gradient handed
     * in directly): key it to the phase Arg[f], the dominant complex-plot
     * colouring variable. */
    Expr* a1[1] = { expr_new_real(sc[7]) };
    Expr* call1 = expr_new_function(expr_copy(cfn), a1, 1);
    Expr* r1    = evaluate(call1);
    expr_free(call1);
    if (is_color_head(r1)) return r1;
    expr_free(r1);

    /* Fallback: neutral mid-gray */
    Expr* ga[1] = { expr_new_real(0.5) };
    return expr_new_function(expr_new_symbol(SYM_GrayLevel), ga, 1);
}

/* ------------------------------------------------------------------ */
/* Grid storage                                                         */
/* ------------------------------------------------------------------ */

typedef struct {
    double re, im;  /* evaluated complex result */
    bool   valid;   /* evaluation succeeded and RegionFunction passed */
} CGrid;

/* The grid is sampled with `ac`, the body compiled for a complex argument
 * (autocompile_new_z; NULL = interpreter only), owned by the caller so that
 * ComplexPlot3D's off-grid probes (cp_height) reuse it. */
static CGrid* build_cgrid(const AutoCompiled* ac, Expr* zvar, Expr* body, Expr* region_fn,
                           double xmin, double xmax,
                           double ymin, double ymax, int NX, int NY) {
    CGrid* grid = malloc(sizeof(CGrid) * (size_t)(NX + 1) * (size_t)(NY + 1));
    if (!grid) return NULL;

    double dx = (xmax - xmin) / NX;
    double dy = (ymax - ymin) / NY;

    /* Sampling a function with poles hits 1/0 at grid points on top of a pole
     * (z = 0 for (z^3-3)/z; z = ±i for 1/(z^2+1)).  Those cells are simply
     * dropped (invalid), so mute the informational Power::infy / Infinity::indet
     * chatter the interpreter would otherwise print for every such point —
     * exactly as Plot and the numeric optimizers do around divergent probes. */
    arith_warnings_mute_push();
    for (int iy = 0; iy <= NY; iy++) {
        double y = ymin + iy * dy;
        if (iy == NY) y = ymax;
        for (int ix = 0; ix <= NX; ix++) {
            double x = xmin + ix * dx;
            if (ix == NX) x = xmax;
            CGrid* p = &grid[iy * (NX + 1) + ix];
            double re, im;
            bool ok = cp_eval(ac, zvar, body, x, y, &re, &im);
            if (ok && region_fn && !eval_region(region_fn, x, y)) ok = false;
            p->re    = ok ? re : 0.0;
            p->im    = ok ? im : 0.0;
            p->valid = ok;
        }
    }
    arith_warnings_mute_pop();
    return grid;
}

/* Per-argument [min,max] of the eight ColorFunction arguments across valid grid
 * points, for ColorFunctionScaling→True.  Computed from the sampled grid points
 * (the corners the cell colours are averaged from), which bound the cell-centre
 * values; scaled results are clamped to [0,1] regardless. */
static void grid_cfrange(const CGrid* grid, int NX, int NY,
                         double xmin, double xmax, double ymin, double ymax,
                         CFRange* r) {
    for (int k = 0; k < 8; k++) { r->lo[k] = 1e300; r->hi[k] = -1e300; }
    double dx = (xmax - xmin) / NX;
    double dy = (ymax - ymin) / NY;
    size_t stride = (size_t)(NX + 1);
    for (int iy = 0; iy <= NY; iy++) {
        double y = ymin + iy * dy;
        for (int ix = 0; ix <= NX; ix++) {
            const CGrid* p = &grid[(size_t)iy * stride + (size_t)ix];
            if (!p->valid) continue;
            double a[8];
            cf_eight(xmin + ix * dx, y, p->re, p->im, a);
            for (int k = 0; k < 8; k++) {
                if (a[k] < r->lo[k]) r->lo[k] = a[k];
                if (a[k] > r->hi[k]) r->hi[k] = a[k];
            }
        }
    }
    for (int k = 0; k < 8; k++)
        if (r->lo[k] > r->hi[k]) { r->lo[k] = 0.0; r->hi[k] = 1.0; }
}

/* ------------------------------------------------------------------ */
/* Embed PlotRange matching the domain                                  */
/* ------------------------------------------------------------------ */

static void embed_plot_range(double xmin, double xmax, double ymin, double ymax,
                              Expr*** pt, size_t* pt_n) {
    /* Check if caller already supplied a PlotRange rule */
    for (size_t i = 0; i < *pt_n; i++) {
        const Expr* e = (*pt)[i];
        if (e->type == EXPR_FUNCTION && e->data.function.arg_count == 2
            && e->data.function.args[0]->type == EXPR_SYMBOL
            && e->data.function.args[0]->data.symbol.name == SYM_PlotRange)
            return;
    }
    *pt = realloc(*pt, sizeof(Expr*) * (*pt_n + 1));
    Expr* xr[2] = { expr_new_real(xmin), expr_new_real(xmax) };
    Expr* yr[2] = { expr_new_real(ymin), expr_new_real(ymax) };
    Expr* rl[2] = { expr_new_function(expr_new_symbol(SYM_List), xr, 2),
                    expr_new_function(expr_new_symbol(SYM_List), yr, 2) };
    Expr* pr    = expr_new_function(expr_new_symbol(SYM_List), rl, 2);
    Expr* a[2]  = { expr_new_symbol(SYM_PlotRange), pr };
    (*pt)[(*pt_n)++] = expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
}

/* 3D variant: x/y domain + explicit z-range so the renderer frames the
 * surface correctly when pole heights are clamped. */
static void embed_plot_range3(double xmin, double xmax,
                               double ymin, double ymax,
                               double zmin, double zmax,
                               Expr*** pt, size_t* pt_n) {
    for (size_t i = 0; i < *pt_n; i++) {
        const Expr* e = (*pt)[i];
        if (e->type == EXPR_FUNCTION && e->data.function.arg_count == 2
            && e->data.function.args[0]->type == EXPR_SYMBOL
            && e->data.function.args[0]->data.symbol.name == SYM_PlotRange)
            return;
    }
    *pt = realloc(*pt, sizeof(Expr*) * (*pt_n + 1));
    Expr* xr[2] = { expr_new_real(xmin), expr_new_real(xmax) };
    Expr* yr[2] = { expr_new_real(ymin), expr_new_real(ymax) };
    Expr* zr[2] = { expr_new_real(zmin), expr_new_real(zmax) };
    Expr* rl[3] = { expr_new_function(expr_new_symbol(SYM_List), xr, 2),
                    expr_new_function(expr_new_symbol(SYM_List), yr, 2),
                    expr_new_function(expr_new_symbol(SYM_List), zr, 2) };
    Expr* pr   = expr_new_function(expr_new_symbol(SYM_List), rl, 3);
    Expr* a[2] = { expr_new_symbol(SYM_PlotRange), pr };
    (*pt)[(*pt_n)++] = expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
}

/* Append $StreamColorBar[-π, π, cfn_or_"Cyclic"] so the renderer draws a
 * vertical phase-angle color scale.  The bar parameter t ∈ [0,1] maps to
 * arg = -π + t·2π, identical to our normalization t = (arg+π)/(2π). The default
 * (cfn == NULL) passes the "Cyclic" named ramp explicitly so the bar's
 * resolve_ramp_to_rgb("Cyclic", t) matches cp_default_color's cyclic_phase_rgb —
 * NOT Automatic, which the renderer would resolve to the Viridis default and
 * drift from the cells. */
static void emit_phase_color_bar(Expr* cfn, Expr*** pt, size_t* pt_n) {
    *pt = realloc(*pt, sizeof(Expr*) * (*pt_n + 1));
    Expr* cfn_copy = cfn ? expr_copy(cfn) : expr_new_string("Cyclic");
    Expr* cb_args[3] = { expr_new_real(-M_PI), expr_new_real(M_PI), cfn_copy };
    (*pt)[(*pt_n)++] = expr_new_function(expr_new_symbol(SYM_StreamColorBar), cb_args, 3);
}

/* ------------------------------------------------------------------ */
/* builtin_complexplot                                                  */
/* ------------------------------------------------------------------ */

Expr* builtin_complexplot(Expr* res) {
    size_t argc = res->data.function.arg_count;
    /* ComplexPlot[f], ComplexPlot[f, z], with options: the window chosen by
     * ComplexPlot`EstimatePlotRange (docs/design/plot_range_estimation.md §19) */
    if (argc >= 1 && plot_auto_range_form(res, PR_KIND_COMPLEX)) {
        Expr* rw = plot_auto_range_rewrite_kind(res, PR_KIND_COMPLEX, "ComplexPlot");
        if (!rw) return NULL;
        Expr* r = evaluate(rw);
        expr_free(rw);
        return r;
    }
    if (argc < 2) return NULL;
    /* Options given as a list, ComplexPlot[f, {z, a, b}, {PlotPoints -> 2}]
     * (audit ComplexPlot#5). */
    Expr* flat = plot_splice_option_lists(res, 2);
    if (flat) { Expr* r = evaluate(flat); expr_free(flat); return r; }

    Expr* body = res->data.function.args[0]; /* held */

    /* Parse {z, zmin, zmax} */
    Expr*  zvar;
    double xmin, xmax, ymin, ymax;
    if (!parse_complex_iterator(res->data.function.args[1],
                                 &zvar, &xmin, &xmax, &ymin, &ymax))
        return NULL;

    CPlotOpts opts;
    Expr** pt = NULL; size_t pt_n = 0;
    /* 2D raster: default 400 grid points/axis. The plane is drawn as a grid of
     * coloured cells, so the cell pitch is the on-screen resolution; 200 was
     * visibly pixelated near zeros/poles where the phase turns fastest. The
     * body is autocompiled per grid (autocompile_new_z), so 400x400 stays well
     * under ~0.5s. */
    if (!split_cplot_options(res, 2, 400, false, &opts, &pt, &pt_n)) return NULL;

    int NX = opts.plot_points, NY = opts.plot_points_y;
    size_t stride = (size_t)(NX + 1);

    IterShadow old_z = iter_spec_shadow(zvar);
    const Expr* zv[1] = { zvar };
    AutoCompiled* ac = autocompile_new_z(body, zv, 1);
    CGrid* grid = build_cgrid(ac, zvar, body, opts.region_function,
                               xmin, xmax, ymin, ymax, NX, NY);
    autocompiled_free(ac);
    iter_spec_restore(zvar, old_z);

    if (!grid) {
        for (size_t i = 0; i < pt_n; i++) expr_free(pt[i]);
        free(pt);
        return NULL;
    }

    /* Per-argument ranges for ColorFunctionScaling (only a custom ColorFunction
     * consumes them; the default and string ramps key off the raw phase). */
    CFRange cfr = {{0}, {0}};
    if (opts.color_function)
        grid_cfrange(grid, NX, NY, xmin, xmax, ymin, ymax, &cfr);

    double dx = (xmax - xmin) / NX;
    double dy = (ymax - ymin) / NY;

    /* 2 primitives per cell: color directive + Rectangle */
    size_t cap   = (size_t)NX * (size_t)NY * 2 + 2;
    Expr** prims = malloc(sizeof(Expr*) * cap);
    size_t np    = 0;

    for (int iy = 0; iy < NY; iy++) {
        double y0 = ymin + iy * dy;
        for (int ix = 0; ix < NX; ix++) {
            double x0 = xmin + ix * dx;

            /* Average the four corner values for smooth appearance */
            const CGrid* p00 = &grid[ iy      * (int)stride + ix    ];
            const CGrid* p10 = &grid[ iy      * (int)stride + ix + 1];
            const CGrid* p11 = &grid[(iy + 1) * (int)stride + ix + 1];
            const CGrid* p01 = &grid[(iy + 1) * (int)stride + ix    ];

            if (!p00->valid || !p10->valid || !p11->valid || !p01->valid)
                continue;

            double re_avg = (p00->re + p10->re + p11->re + p01->re) * 0.25;
            double im_avg = (p00->im + p10->im + p11->im + p01->im) * 0.25;

            /* Sample point at the cell centre — z the ColorFunction sees. */
            double xc = x0 + 0.5 * dx;
            double yc = y0 + 0.5 * dy;
            prims[np++] = cp_color(opts.color_function, opts.color_function_scaling,
                                    &cfr, xc, yc, re_avg, im_avg);

            /* Rectangle in plot coordinates (x = Re axis, y = Im axis).
             * The far corner overlaps one full cell into the +x/+y neighbours
             * (drawn later, so they overdraw the overlap and each cell still
             * shows its own colour), clamped at the plot edges. This closes the
             * sub-pixel seams that otherwise leave the white background showing
             * as thin lines between adjacent Rectangle fills. */
            double x1 = x0 + 2.0 * dx; if (x1 > xmax) x1 = xmax;
            double y1 = y0 + 2.0 * dy; if (y1 > ymax) y1 = ymax;
            Expr* p1[2] = { expr_new_real(x0), expr_new_real(y0) };
            Expr* p2[2] = { expr_new_real(x1), expr_new_real(y1) };
            Expr* ra[2] = { expr_new_function(expr_new_symbol(SYM_List), p1, 2),
                             expr_new_function(expr_new_symbol(SYM_List), p2, 2) };
            prims[np++] = expr_new_function(expr_new_symbol(SYM_Rectangle), ra, 2);
        }
    }

    free(grid);

    embed_plot_range(xmin, xmax, ymin, ymax, &pt, &pt_n);
    if (opts.show_legend) emit_phase_color_bar(opts.color_function, &pt, &pt_n);

    Expr* plist  = expr_new_function(expr_new_symbol(SYM_List), prims, np);
    free(prims);

    size_t gargc = 1 + pt_n;
    Expr** gargs = malloc(sizeof(Expr*) * gargc);
    gargs[0] = plist;
    for (size_t i = 0; i < pt_n; i++) gargs[1 + i] = pt[i];
    free(pt);

    Expr* out = expr_new_function(expr_new_symbol(SYM_Graphics), gargs, gargc);
    free(gargs);   /* expr_new_function copies the argument array */
    return out;
}

/* ------------------------------------------------------------------ */
/* builtin_complexplot3d                                                */
/* ------------------------------------------------------------------ */

static Expr* point3d(double x, double y, double z) {
    Expr* a[3] = { expr_new_real(x), expr_new_real(y), expr_new_real(z) };
    return expr_new_function(expr_new_symbol(SYM_List), a, 3);
}

/* The surface's default colouring is the phase Arg[f] on the "Cyclic" ramp,
 * the hue wheel of ComplexPlot without its lightness (the height already
 * shows |f|), so it agrees with the phase legend emit_phase_color_bar draws
 * (PlotLegends -> Automatic) and has no seam at Arg = +-Pi. An explicit
 * ColorFunction goes through cp_color, as in ComplexPlot. */
static Expr* cp3_color(const CPlotOpts* o, const CFRange* cfr,
                       double x, double y, double re, double im) {
    if (o->color_function)
        return cp_color(o->color_function, o->color_function_scaling, cfr, x, y, re, im);
    double t = (atan2(im, re) + M_PI) / (2.0 * M_PI);
    double r, g, b;
    if (!resolve_ramp_to_rgb("Cyclic", t, &r, &g, &b)) thermal_rgb(t, &r, &g, &b);
    Expr* ca[3] = { expr_new_real(r), expr_new_real(g), expr_new_real(b) };
    return expr_new_function(expr_new_symbol(SYM_RGBColor), ca, 3);
}

/* What plot3d_height_band needs to probe |f| between the grid samples. */
typedef struct {
    const AutoCompiled* ac;
    Expr* zvar;
    Expr* body;
    Expr* region_fn;
} CPHeightCtx;

static bool cp_height(void* ud, double x, double y, double* h) {
    const CPHeightCtx* c = (const CPHeightCtx*)ud;
    double re, im;
    if (!cp_eval(c->ac, c->zvar, c->body, x, y, &re, &im)) return false;
    if (c->region_fn && !eval_region(c->region_fn, x, y)) return false;
    *h = hypot(re, im);
    return true;
}

/* The automatic vertical range of the modulus surface: Plot3D's rule
 * (plot3d_height_band) over |f| on the sampled grid. The grid is y-major
 * (grid[iy * (NX + 1) + ix]); plot3d_height_band reads x-major. Returns true
 * when the band was trimmed at a runaway spike. */
static bool cp_height_band(CPHeightCtx* hctx, const CGrid* grid, int NX, int NY,
                           double xmin, double xmax, double ymin, double ymax,
                           double* lo, double* hi) {
    long nx = NX + 1, ny = NY + 1;
    size_t total = (size_t)nx * (size_t)ny;
    double* z = malloc(sizeof(double) * total);
    unsigned char* valid = malloc(total);
    if (!z || !valid) {
        free(z); free(valid);
        *lo = INFINITY; *hi = -INFINITY;
        return false;
    }
    for (long ix = 0; ix < nx; ix++)
        for (long iy = 0; iy < ny; iy++) {
            const CGrid* p = &grid[(size_t)iy * (size_t)nx + (size_t)ix];
            size_t k = (size_t)ix * (size_t)ny + (size_t)iy;
            double h = p->valid ? hypot(p->re, p->im) : 0.0;
            valid[k] = p->valid && isfinite(h);
            z[k] = valid[k] ? h : 0.0;
        }
    arith_warnings_mute_push();
    bool trimmed = plot3d_height_band(z, valid, nx, ny, xmin, xmax, ymin, ymax,
                                      cp_height, hctx, lo, hi);
    arith_warnings_mute_pop();
    free(z);
    free(valid);
    return trimmed;
}

Expr* builtin_complexplot3d(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc >= 1 && plot_auto_range_form(res, PR_KIND_COMPLEX)) {
        Expr* rw = plot_auto_range_rewrite_kind(res, PR_KIND_COMPLEX, "ComplexPlot3D");
        if (!rw) return NULL;
        Expr* r = evaluate(rw);
        expr_free(rw);
        return r;
    }
    if (argc < 2) return NULL;
    Expr* flat = plot_splice_option_lists(res, 2);
    if (flat) { Expr* r = evaluate(flat); expr_free(flat); return r; }

    Expr* body = res->data.function.args[0]; /* held */

    /* ComplexPlot3D[{f1, f2, ...}, ...]: one surface per function, overlaid by Show (whose range
     * union covers every surface) -- audit ComplexPlot3D#2: the list body gave an empty plot. */
    if (body->type == EXPR_FUNCTION && body->data.function.head->type == EXPR_SYMBOL
        && body->data.function.head->data.symbol.name == SYM_List && body->data.function.arg_count > 0) {
        size_t nf = body->data.function.arg_count;
        Expr** parts = malloc(sizeof(Expr*) * nf);
        if (!parts) return NULL;
        for (size_t i = 0; i < nf; i++) {
            Expr** a = malloc(sizeof(Expr*) * argc);
            a[0] = expr_copy(body->data.function.args[i]);
            for (size_t j = 1; j < argc; j++) a[j] = expr_copy(res->data.function.args[j]);
            parts[i] = expr_new_function(expr_copy(res->data.function.head), a, argc);
            free(a);
        }
        Expr* show = expr_new_function(expr_new_symbol(SYM_Show), parts, nf);
        free(parts);
        Expr* r = evaluate(show);
        expr_free(show);
        if (!(r->type == EXPR_FUNCTION && r->data.function.head->type == EXPR_SYMBOL
              && r->data.function.head->data.symbol.name == SYM_Graphics3D)) { expr_free(r); return NULL; }
        return r;
    }

    Expr*  zvar;
    double xmin, xmax, ymin, ymax;
    if (!parse_complex_iterator(res->data.function.args[1],
                                 &zvar, &xmin, &xmax, &ymin, &ymax))
        return NULL;

    CPlotOpts opts;
    Expr** pt = NULL; size_t pt_n = 0;
    /* 3D: default passthrough gets Axes → True (reusing split_cplot_options).
     * Keep 200 here — this samples an N×N polygon *mesh*, not a 2D raster, so a
     * 400² grid would be 320k triangles baked into the 3D scene for no
     * comparable gain (the surface is already smoothly shaded). */
    if (!split_cplot_options(res, 2, 200, true, &opts, &pt, &pt_n)) return NULL;

    int NX = opts.plot_points, NY = opts.plot_points_y;
    size_t stride = (size_t)(NX + 1);

    IterShadow old_z = iter_spec_shadow(zvar);
    const Expr* zv[1] = { zvar };
    AutoCompiled* ac = autocompile_new_z(body, zv, 1);
    CGrid* grid = build_cgrid(ac, zvar, body, opts.region_function,
                               xmin, xmax, ymin, ymax, NX, NY);
    CPHeightCtx hctx = { ac, zvar, body, opts.region_function };

    if (!grid) {
        autocompiled_free(ac);
        iter_spec_restore(zvar, old_z);
        for (size_t i = 0; i < pt_n; i++) expr_free(pt[i]);
        free(pt);
        return NULL;
    }

    /* Per-argument ranges for ColorFunctionScaling (custom ColorFunction only). */
    CFRange cfr = {{0}, {0}};
    if (opts.color_function)
        grid_cfrange(grid, NX, NY, xmin, xmax, ymin, ymax, &cfr);

    /* The vertical range. An explicit PlotRange (All, or a range) asks for the
     * true heights, drawn as they are (audit ComplexPlot3D#1). Automatic is
     * Plot3D's: the heights' band, trimmed only where a spike runs away
     * (plot3d_height_band) -- a pole of 1/z or Gamma, an essential singularity
     * -- so smooth growth (MathieuC, Exp, Sin off the axis) keeps its full
     * extent. */
    double zlo = 0.0, zhi = 1.0;
    bool trimmed = false;
    if (!opts.explicit_range) {
        trimmed = cp_height_band(&hctx, grid, NX, NY, xmin, xmax, ymin, ymax, &zlo, &zhi);
        if (!(zlo <= zhi)) { zlo = 0.0; zhi = 1.0; }    /* nothing valid */
        else if (!(zhi - zlo > 1e-12 * fmax(1.0, fabs(zhi)))) {
            /* A constant modulus (|E^(I z)| on the real axis, a constant f):
             * a box around the level, not a zero-height one. */
            double m = 0.5 * fmax(fabs(zlo), 1.0);
            zlo = fmax(0.0, zlo - m);
            zhi = zhi + m;
        }
    }
    /* Past a trimmed band the surface climbs toward a singularity that the box
     * does not show. The heights there are held just beyond the band, as
     * Plot3D holds its rim (build_surface_primitives), and the renderer clips
     * the box at PlotRange, so the surface leaves through the top of the box
     * instead of standing as a flat plateau inside it. */
    double over = 0.05 * (zhi - zlo);
    double hold_hi = zhi + over, hold_lo = zlo - over;

    /* 2 primitives per cell (colour + Polygon); a rim cell adds up to
     * 2 * CP_RIM_SUB^2. */
    size_t cap   = (size_t)NX * (size_t)NY * 2 + 2;
    Expr** prims = malloc(sizeof(Expr*) * cap);
    size_t np    = 0;

#define CP_PUSH(e) do { \
        if (np == cap) { cap *= 2; prims = realloc(prims, sizeof(Expr*) * cap); } \
        prims[np++] = (e); \
    } while (0)
#define CP_HOLD(v) (trimmed ? ((v) > hold_hi ? hold_hi : ((v) < hold_lo ? hold_lo : (v))) : (v))

    arith_warnings_mute_push();
    for (int iy = 0; iy < NY; iy++) {
        for (int ix = 0; ix < NX; ix++) {
            const CGrid* p00 = &grid[ iy      * (int)stride + ix    ];
            const CGrid* p10 = &grid[ iy      * (int)stride + ix + 1];
            const CGrid* p11 = &grid[(iy + 1) * (int)stride + ix + 1];
            const CGrid* p01 = &grid[(iy + 1) * (int)stride + ix    ];

            if (!p00->valid || !p10->valid || !p11->valid || !p01->valid)
                continue;

            double h00 = hypot(p00->re, p00->im), h10 = hypot(p10->re, p10->im);
            double h11 = hypot(p11->re, p11->im), h01 = hypot(p01->re, p01->im);

            /* x axis = Re(z), y axis = Im(z), z axis = |f(z)| */
            double x0 = xmin + ix       * (xmax - xmin) / NX;
            double x1 = xmin + (ix + 1) * (xmax - xmin) / NX;
            double y0 = ymin + iy       * (ymax - ymin) / NY;
            double y1 = ymin + (iy + 1) * (ymax - ymin) / NY;

            if (trimmed && fmax(fmax(h00, h10), fmax(h11, h01)) > zhi) {
                /* A cell leaving the band climbs toward a singularity: one quad
                 * would be a sliver from its low corners to the runaway one, so
                 * it is drawn from CP_RIM_SUB x CP_RIM_SUB sub-cells of real
                 * values (Plot3D's RIM_SUB), each held just beyond the band. */
                enum { CP_RIM_SUB = 4 };
                double wr[CP_RIM_SUB + 1][CP_RIM_SUB + 1], wi[CP_RIM_SUB + 1][CP_RIM_SUB + 1];
                bool ok[CP_RIM_SUB + 1][CP_RIM_SUB + 1];
                for (int a = 0; a <= CP_RIM_SUB; a++)
                    for (int b = 0; b <= CP_RIM_SUB; b++) {
                        double xx = x0 + (x1 - x0) * a / CP_RIM_SUB;
                        double yy = y0 + (y1 - y0) * b / CP_RIM_SUB;
                        if (a % CP_RIM_SUB == 0 && b % CP_RIM_SUB == 0) {
                            const CGrid* c = a ? (b ? p11 : p10) : (b ? p01 : p00);
                            wr[a][b] = c->re; wi[a][b] = c->im; ok[a][b] = true;
                        } else {
                            ok[a][b] = cp_eval(ac, zvar, body, xx, yy, &wr[a][b], &wi[a][b])
                                    && (!opts.region_function || eval_region(opts.region_function, xx, yy));
                        }
                    }
                for (int a = 0; a < CP_RIM_SUB; a++)
                    for (int b = 0; b < CP_RIM_SUB; b++) {
                        if (!ok[a][b] || !ok[a+1][b] || !ok[a][b+1] || !ok[a+1][b+1]) continue;
                        double xa = x0 + (x1 - x0) * a / CP_RIM_SUB, xb = x0 + (x1 - x0) * (a + 1) / CP_RIM_SUB;
                        double ya = y0 + (y1 - y0) * b / CP_RIM_SUB, yb = y0 + (y1 - y0) * (b + 1) / CP_RIM_SUB;
                        double re_c = (wr[a][b] + wr[a+1][b] + wr[a][b+1] + wr[a+1][b+1]) * 0.25;
                        double im_c = (wi[a][b] + wi[a+1][b] + wi[a][b+1] + wi[a+1][b+1]) * 0.25;
                        CP_PUSH(cp3_color(&opts, &cfr, 0.5 * (xa + xb), 0.5 * (ya + yb), re_c, im_c));
                        Expr* sv[4] = { point3d(xa, ya, CP_HOLD(hypot(wr[a][b],     wi[a][b]))),
                                        point3d(xb, ya, CP_HOLD(hypot(wr[a+1][b],   wi[a+1][b]))),
                                        point3d(xb, yb, CP_HOLD(hypot(wr[a+1][b+1], wi[a+1][b+1]))),
                                        point3d(xa, yb, CP_HOLD(hypot(wr[a][b+1],   wi[a][b+1]))) };
                        Expr* sa[1] = { expr_new_function(expr_new_symbol(SYM_List), sv, 4) };
                        CP_PUSH(expr_new_function(expr_new_symbol(SYM_Polygon), sa, 1));
                    }
                continue;
            }

            /* Colour at the cell centre */
            double re_avg = (p00->re + p10->re + p11->re + p01->re) * 0.25;
            double im_avg = (p00->im + p10->im + p11->im + p01->im) * 0.25;
            CP_PUSH(cp3_color(&opts, &cfr, 0.5 * (x0 + x1), 0.5 * (y0 + y1), re_avg, im_avg));

            Expr* verts[4] = { point3d(x0, y0, CP_HOLD(h00)),
                               point3d(x1, y0, CP_HOLD(h10)),
                               point3d(x1, y1, CP_HOLD(h11)),
                               point3d(x0, y1, CP_HOLD(h01)) };
            Expr* vlist = expr_new_function(expr_new_symbol(SYM_List), verts, 4);
            Expr* pargs[1] = { vlist };
            CP_PUSH(expr_new_function(expr_new_symbol(SYM_Polygon), pargs, 1));
        }
    }
    arith_warnings_mute_pop();
#undef CP_HOLD
#undef CP_PUSH

    autocompiled_free(ac);
    iter_spec_restore(zvar, old_z);
    free(grid);

    /* PlotRange: the domain and the vertical range chosen above (an explicit
     * PlotRange passed through instead, and embed_plot_range3 keeps it). */
    embed_plot_range3(xmin, xmax, ymin, ymax, zlo, zhi, &pt, &pt_n);
    if (opts.show_legend) emit_phase_color_bar(opts.color_function, &pt, &pt_n);

    Expr* plist  = expr_new_function(expr_new_symbol(SYM_List), prims, np);
    free(prims);

    size_t gargc = 1 + pt_n;
    Expr** gargs = malloc(sizeof(Expr*) * gargc);
    gargs[0] = plist;
    for (size_t i = 0; i < pt_n; i++) gargs[1 + i] = pt[i];
    free(pt);

    Expr* out = expr_new_function(expr_new_symbol(SYM_Graphics3D), gargs, gargc);
    free(gargs);   /* expr_new_function copies the argument array */
    return out;
}
