/* graphics_options.h -- the option layer shared by every plotting routine,
 * Show, the layout heads (GraphicsRow/GraphicsGrid/GraphicsArray), PlotRange[g]
 * / AbsoluteOptions and the notebook export.
 *
 * Design (docs/design/graphics_options.md):
 *
 *   1. PARSE ONCE, ONE GRAMMAR.  An option value that several routines accept
 *      (PlotPoints, Mesh, MeshStyle, PlotRange, Filling/FillingStyle) is read
 *      by exactly one function here, so every routine accepts the same
 *      spellings: a number, a list, a list of one, Automatic, All, None, Full,
 *      per-axis lists.
 *
 *   2. WHAT A PLOT STORES.  A plot stores in its result
 *        - styles ON THE PRIMITIVES (a colour/directive at the head of a List
 *          scope), never as a picture-level option the whole scene inherits;
 *        - every option the user gave, RESOLVED to an explicit value where the
 *          meaning depends on the plot (PlotRange -> s is {-s, s} on the
 *          dependent axis of Plot but on every axis of a Graphics, so a plot
 *          writes {{xmin, xmax}, {-s, s}} out); a default left implicit stays
 *          implicit (the renderer, PlotRange[g] and AbsoluteOptions resolve it
 *          on demand, through gfx_graphic_range below).
 *
 *   3. ONE MERGE RULE.  Show[g1, g2, ...] (2D and 3D alike): each input's
 *      primitives become one List scope carrying that input's own style; the
 *      options are g1's, overridden by Show's own; PlotRange is the union of
 *      the inputs' resolved ranges when any input fixes one.  A layout head is
 *      a Graphics too, so Show accepts it like any other input.
 */
#ifndef MATHILDA_GRAPHICS_OPTIONS_H
#define MATHILDA_GRAPHICS_OPTIONS_H

#include "expr.h"
#include <stdbool.h>
#include <stddef.h>

/* ------------------------------------------------------------ lookup --- */

/* True for Rule[_, _] / RuleDelayed[_, _]. */
bool gopt_is_rule(const Expr* e);

/* The value of option `sym` among a graphics object's trailing rules (the
 * first one given wins), or NULL. */
const Expr* gopt_find(const Expr* g, const char* sym);

/* True for a Graphics[...] / Graphics3D[...] with a primitive argument. */
bool gopt_is_graphics(const Expr* e);

/* ------------------------------------------------------------ extents --- */

#define GFX_MAX_DIM 3
typedef struct { double lo[GFX_MAX_DIM], hi[GFX_MAX_DIM]; bool any; } GfxBox;

void gfx_box_add(GfxBox* b, const double* p, size_t d);

/* Extent of a primitive tree in d dimensions: the coordinates of the
 * geometric primitives only, so a directive such as Dashing[{0.02, 0.02}] is
 * never mistaken for a point.  Disk/Circle/Sphere/Cylinder radii count. */
void gfx_prims_extent(const Expr* prims, size_t d, GfxBox* b);

/* ---------------------------------------------------------- PlotRange --- */

/* How a plot reads its PlotRange value.  The leading `ndomain` axes are the
 * plot's domain (Plot: x; Plot3D: x and y; ListPlot: the data's x); Automatic
 * and Full on such an axis mean the domain, a bare number s leaves it at the
 * domain.  Every other axis is dependent: Automatic/All/Full mean the extent
 * of what was drawn, s means {-s, s}. */
typedef struct {
    size_t d;                        /* 2 or 3 */
    size_t ndomain;                  /* 0 for Graphics/ParametricPlot */
    double dom_lo[GFX_MAX_DIM], dom_hi[GFX_MAX_DIM];
    GfxBox data;                     /* extent of the plotted primitives */
} GfxRangeCtx;

/* Resolve a PlotRange value to explicit per-axis bounds lo[k] < hi[k]
 * (degenerate axes are widened by 1 either side).  Accepts Automatic, All,
 * Full, a positive number s, {min, max} (the last axis; either end may be
 * Automatic/All), {spec_1, ..., spec_d} (each axis Automatic/All/Full,
 * {min, max} or a number s for {-s, s}).  False on anything else. */
bool gfx_plot_range_resolve(const Expr* pr, const GfxRangeCtx* c,
                            double* lo, double* hi);

/* True when a PlotRange value is purely symbolic (Automatic, All, Full or a
 * List of only those): such a value is stored as given and the renderer
 * resolves it. */
bool gfx_plot_range_symbolic(const Expr* pr);

/* The axes a PlotRange value fixes by itself, without the data: s fixes
 * every axis to {-s, s}; {min, max} (both numeric) the last axis; a per-axis
 * spec each axis given as {min, max} or s.  fixed[k] is set for those axes
 * and lo[k] < hi[k] filled in; the other axes stay automatic (the back end
 * fits them to the data).  Returns whether any axis is fixed.  The back ends
 * (window renderer, notebook export, PDF export) all read PlotRange through
 * this, so a value draws the same range everywhere. */
bool gfx_plot_range_fixed_axes(const Expr* pr, size_t d, bool* fixed, double* lo, double* hi);

/* {{lo1, hi1}, ..., {lod, hid}} as machine reals. */
Expr* gfx_range_value(const double* lo, const double* hi, size_t d);

/* PlotRange -> value, ready to store in a plot's result: the value given by
 * the user resolved through `c` (pr must already be evaluated).  A symbolic
 * value is copied unchanged; a malformed one emits General::prng and returns
 * NULL (the caller drops it, as the reference ignores a bad PlotRange). */
Expr* gfx_plot_range_rule(const char* head, const Expr* pr, const GfxRangeCtx* c);

/* The PlotRange rule among a plot's result options opts[0 .. *n) is replaced
 * by its resolved form (gfx_plot_range_rule) for a plot whose primitives are
 * `prims` in d dimensions, the leading `ndomain` axes being the domain
 * [dlo[k], dhi[k]] (ndomain = 1 with dlo/dhi NULL takes the domain from the
 * extent of the primitives, as ListPlot's data x).  A malformed value is
 * dropped after General::prng.  Every plotting routine stores its PlotRange
 * through this one function (issue #208). Reserve one additional slot for
 * PlotRangePadding when a numeric range is resolved (issue #224). */
void gfx_store_plot_range(const char* head, Expr** opts, size_t* n, const Expr* prims,
                          size_t d, size_t ndomain, const double* dlo, const double* dhi);

/* Resolved range of a graphics object (what PlotRange[g] returns): its
 * PlotRange option read with Graphics semantics (s is {-s, s} on every axis)
 * against the extent of its primitives.  *d receives 2 or 3; *explicit_out
 * whether the option fixed any axis.  False when g has no extent at all and
 * no explicit range. */
bool gfx_graphic_range(const Expr* g, double* lo, double* hi, size_t* d,
                       bool* explicit_out);

/* ---------------------------------------------------------- PlotPoints --- */

/* PlotPoints -> n | {n1, ..., nk} | Automatic (v already evaluated) for a
 * plot with `nvars` sampling variables.  out[k] receives the count for
 * variable k (>= 2): an Automatic entry, or a list shorter than nvars, takes
 * defaults[k].  A list longer than nvars uses its first nvars entries.  False
 * on anything else (a count below 2, a non-integer), after head::ppts when
 * head is not NULL. */
bool gfx_plot_points(const char* head, const Expr* v, size_t nvars, const long* defaults, long* out);

/* ---------------------------------------------------------------- Mesh --- */

/* One parameter direction of a Mesh specification. */
typedef enum {
    GFX_MESH_NONE = 0,     /* no lines in this direction */
    GFX_MESH_AUTOMATIC,    /* the default mesh: GFX_MESH_DEFAULT_LINES lines */
    GFX_MESH_ALL,          /* one line through every sample row */
    GFX_MESH_FULL,         /* one line through every initial (PlotPoints) row */
    GFX_MESH_COUNT,        /* n equally spaced interior lines */
    GFX_MESH_POSITIONS     /* lines at the given parameter values */
} GfxMeshKind;

#define GFX_MESH_DEFAULT_LINES 15

typedef struct {
    GfxMeshKind kind;
    long count;            /* GFX_MESH_COUNT */
    double* pos;           /* GFX_MESH_POSITIONS (owned) */
    size_t npos;
} GfxMeshAxis;

typedef struct { GfxMeshAxis axis[3]; size_t nvars; } GfxMesh;

/* Parse a Mesh value (already evaluated) for `nvars` (one to three) parameter
 * directions: None/False, True/All, Automatic, Full, n, {n1, n2}, {{p...},
 * {q...}}, {n, {q...}}, ... -- a single spec applies to every direction.
 * False on anything else.  Release with gfx_mesh_free. */
bool gfx_mesh_parse(const Expr* v, size_t nvars, GfxMesh* m);
void gfx_mesh_free(GfxMesh* m);

/* The Mesh option of a plot: evaluate `rhs` (it may be held) and parse it
 * into *m, replacing what *m held.  A value that is not a mesh specification
 * emits Mesh::ilevels and leaves *m (the routine's default) unchanged, as the
 * reference draws the plot with its default mesh. */
void gfx_mesh_option(const Expr* rhs, size_t nvars, GfxMesh* m);
bool gfx_mesh_any(const GfxMesh* m);

/* The parameter values of direction `a`'s mesh lines over [u0, u1], for a
 * final sample grid of `nsamp` rows and an initial grid of `nbase` rows.
 * Interior lines only (the boundary is never a mesh line).  Returns a malloc'd
 * array (count in *n), or NULL when there are none. */
double* gfx_mesh_positions(const GfxMeshAxis* ax, double u0, double u1,
                           long nsamp, long nbase, size_t* n);

/* Shared constructors for sampled meshes and implicit surfaces. */
Expr* gfx_point3(double x, double y, double z);
void gfx_prims_push(Expr*** prims, size_t* n, size_t* cap, Expr* e);

/* A sampled surface: point (i, j) of an n1 x n2 grid over parameters
 * u in [u0, u1] (rows i) and v in [v0, v1] (columns j), at grid[i * n2 + j]. */
typedef struct { double x, y, z; bool valid; } GfxGridPt;

/* Mesh lines over a sampled surface: for each mesh parameter value, one Line
 * per run of valid points, interpolated linearly between the bracketing grid
 * rows.  The lines are appended to *prims (growing it, count *n, capacity
 * *cap), preceded by `style` (owned and consumed; NULL = GrayLevel[0.15]).
 * nbase1/nbase2 are the initial PlotPoints (for Mesh -> Full).  Returns the
 * number of Line primitives emitted (0 emits nothing, frees style). */
size_t gfx_mesh_grid_lines(const GfxMesh* m, const GfxGridPt* grid,
                           long n1, long n2, double u0, double u1,
                           double v0, double v1, long nbase1, long nbase2,
                           size_t dim, Expr* style, Expr*** prims, size_t* n, size_t* cap);

/* Optional intersection of a mesh plane with a partially sampled cell.
 * row is the lower grid index across the line, col the index along it.
 * Return both endpoints in parameter order, or false for no segment. */
typedef bool (*GfxMeshCut)(const void* data, int dir, long row, long col,
                           double p, GfxGridPt* first, GfxGridPt* last);
size_t gfx_mesh_grid_lines_clipped(const GfxMesh* m, const GfxGridPt* grid,
                           long n1, long n2, double u0, double u1,
                           double v0, double v1, long nbase1, long nbase2,
                           size_t dim, Expr* style, Expr*** prims, size_t* n, size_t* cap,
                           GfxMeshCut cut, const void* data);

/* Mesh points along a sampled curve: the parameter values of axis `ax`
 * (Count / Positions / Full) over [u0, u1], each located on the polyline
 * (us[i], xs[i], ys[i], zs[i]) -- us increasing within a run, brk[i] set
 * where a run starts -- by linear interpolation.  dim 2 ignores zs.  All
 * gives every sample.  Returns a Point[{...}] primitive, or NULL when there
 * are no points.  nbase is the initial sample count (Full). */
Expr* gfx_mesh_curve_points(const GfxMeshAxis* ax, const double* us, const double* xs,
                            const double* ys, const double* zs, const bool* brk,
                            size_t npts, double u0, double u1, long nbase, size_t dim);

/* MaxRecursion -> n | Automatic (rhs may be held): *out = n (n >= 0) or
 * `def` for Automatic.  False for anything else. */
bool gfx_max_recursion(const Expr* rhs, int def, int* out);

/* -------------------------------------------------------------- Filling --- */

typedef enum {
    GFX_FILL_NONE = 0,
    GFX_FILL_AXIS,          /* to y = 0 */
    GFX_FILL_BOTTOM,        /* to the bottom of the curve's range */
    GFX_FILL_TOP,           /* to the top of the curve's range */
    GFX_FILL_VALUE          /* to y = value */
} GfxFillKind;

typedef struct {
    GfxFillKind kind;
    double value;           /* GFX_FILL_VALUE */
    Expr* style;            /* owned: the fill's directive, NULL = default */
} GfxFill;

/* How curve `i` (0-based) of a plot is filled, from the Filling and
 * FillingStyle values (either may be NULL; held values are evaluated here):
 *   Filling -> Axis | Bottom | Top | y           every curve
 *   Filling -> {i -> target, ...}                 only the curves listed
 *   target   = Axis | Bottom | Top | y | {target, style}
 * The style is the one given inside {target, style}, else FillingStyle (a List
 * of styles cycles over the curves), else NULL.  Curve-to-curve targets ({j})
 * are not drawn (kind NONE).  Release with gfx_fill_clear. */
void gfx_filling_for_curve(const Expr* filling, const Expr* filling_style,
                           size_t i, GfxFill* out);
void gfx_fill_clear(GfxFill* f);

/* The baseline y of a fill for a curve spanning [ymin, ymax]. */
double gfx_fill_baseline(const GfxFill* f, double ymin, double ymax);

/* ---------------------------------------------------------- styles --- */

/* A plot's primitives as one style scope {style, prims...} (prims is a List
 * whose elements are spliced in).  `style` is consumed; NULL returns prims
 * itself.  The style of a multi-surface/multi-curve plot stays per curve. */
Expr* gfx_style_scope(Expr* style, Expr* prims);

#endif /* MATHILDA_GRAPHICS_OPTIONS_H */
