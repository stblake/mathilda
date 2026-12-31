#ifndef MATHILDA_GRAPHICS_PLOT_H
#define MATHILDA_GRAPHICS_PLOT_H

#include "expr.h"
#include "sampling.h"

/* Plot[f, {x, xmin, xmax}, opts...] -- HoldAll. Adaptively samples f over
 * [xmin, xmax] (see sampling.h), builds a Graphics[{Line[...], ...}, opts]
 * expression, auto-displays it (graphics_show, see show.h), and returns
 * the Graphics[...] expression. */
Expr* builtin_plot(Expr* res);

/* Re-sample a Plot-produced Graphics object over a new x-window. The
 * renderer calls this on zoom/pan so curves like Sin[1/x^2] stay smooth
 * when magnified, instead of revealing the original coarse sampling.
 *
 * `graphics_expr` must be a Graphics[...] carrying the $PlotResample
 * metadata that builtin_plot embeds; returns a freshly sampled primitive
 * List[...] (caller owns, free with expr_free) for [xmin, xmax], or NULL
 * if the object has no such metadata (e.g. a hand-built Graphics) or
 * nothing is plottable over the window.
 *
 * [yclip_lo, yclip_hi] is the visible y-band the adaptive refinement should
 * track (the current zoom's extent); pass a degenerate band (lo >= hi) to
 * sample over the curve's full extent. */
Expr* plot_resample(const Expr* graphics_expr, double xmin, double xmax,
                    double yclip_lo, double yclip_hi);

/* Shared with listplot.c. Routes a (possibly symbolic-but-numeric, e.g.
 * 2 Pi / Sqrt[2]) expression through N[] and extracts a finite double.
 * Returns false if the result isn't a finite real. */
bool numericize_bound(Expr* e, double* out);

/* Shared with listplot.c. Returns a freshly owned RGBColor[...] directive
 * from Mathematica's default plot palette (ColorData[97]), cycling for
 * i beyond the table length. */
Expr* palette_color(size_t i);

/* Thermal color ramp for StreamPlot: dark blue-purple (t=0) → bright yellow (t=1).
 * Writes [0,1] RGB components; shared with render.c for drawing the color scale bar. */
void thermal_rgb(double t, double* r, double* g, double* b);

/* Shared with listplot.c. Builds a continuous Filling strip between the
 * polyline through (xs[i], ys[i]) and the horizontal `baseline`: one quad per
 * segment, split into two triangles where a segment crosses the baseline (so
 * render.c's triangle-fan Polygon fill stays correct). Returns a malloc'd
 * Expr* array (caller owns the array and the Exprs); *out_count is the shape
 * count, 0 (and NULL returned) when n < 2. */
Expr** gfx_build_fill_quads(const double* xs, const double* ys, size_t n,
                            double baseline, size_t* out_count);

/* A jump- or pole-carrying subexpression h[g] of a Plot body (the
 * Exclusions -> Automatic collector, shared with plotrange.c).  kind: 0 Floor,
 * 1 Ceiling, 2 Round, 3 IntegerPart / FractionalPart (jumps where g crosses an
 * integer or half-integer), 4 UnitStep / HeavisideTheta and 5 Sign (g = 0),
 * 6 Tan / Sec (poles at half-integer multiples of Pi), 7 Cot / Csc (integer
 * multiples of Pi), 8 a negative integer power (zeros of g).  g is borrowed
 * from the body. */
typedef struct { const Expr* g; int kind; } PlotJumpArg;

/* Append to out[*n .. cap) every jump argument of `e` that mentions the
 * interned symbol `var`: the pole kinds (6-8) when `poles`, else the step
 * kinds (0-5). */
void plot_collect_jump_args(const Expr* e, const char* var, bool poles,
                            PlotJumpArg* out, size_t* n, size_t cap);

/* Exclusions -> Automatic restricted to poles (Tan/Sec/Cot/Csc arguments,
 * negative integer powers): appends to excl[0 .. *nexcl) (grown with
 * realloc, sorted) the x in [xmin, xmax] where body has a pole; returns the
 * array.  Shared with ParametricPlot, which breaks a curve there. */
double* plot_pole_exclusions(Expr* body, Expr* var, double xmin, double xmax,
                             double* excl, size_t* nexcl);

/* The displayed band of one sampled curve p[0 .. n) (x the abscissa, in
 * order; breaks marked): its extent, with the runaway tail of a singularity
 * trimmed to the robust range -- at a break where either side runs away
 * (a pole, or a one-sided essential singularity such as Exp[1/x] at 0), or
 * at an end the curve stops short of (open_lo / open_hi: the function is
 * undefined or excluded at that end of the range).  Returns whether anything
 * was trimmed.  Plot's y-band; ParametricPlot reads each coordinate against
 * the parameter. */
bool plot_band_trim(const PlotPoint* p, size_t n, bool open_lo, bool open_hi,
                    double* lo, double* hi);

#endif /* MATHILDA_GRAPHICS_PLOT_H */
