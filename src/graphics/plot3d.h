#ifndef MATHILDA_GRAPHICS_PLOT3D_H
#define MATHILDA_GRAPHICS_PLOT3D_H

#include "expr.h"
#include "graphics_options.h"

typedef struct {
    long plot_points;
    long shape[3];            /* counts along x,y,z for a volume grid */
    Expr* boundary;           /* borrowed boundary style */
    Expr* contours;            /* borrowed contour levels */
    Expr* legends;             /* borrowed legend specification */
    int  max_recursion;
    GfxMesh mesh;            /* Mesh (shared grammar; default Automatic, 15 lines) */
    Expr* mesh_style;        /* borrowed; held MeshStyle; NULL = GrayLevel[0.15] */
    Expr* region_function;   /* borrowed; held; NULL = none */
    Expr* color_function;    /* borrowed; held (function, or string "Rainbow"); NULL = none */
    bool  color_function_scaling; /* default true */
    Expr* exclusion_style;   /* borrowed; held; NULL = none (use default dark-gray line) */
    /* Explicit numeric z-band from PlotRange, fed to the refinement test the
     * same way Plot's yclip feeds sampling.c's flatness test. Degenerate
     * (lo >= hi) means "no explicit PlotRange z" -> use the full data extent. */
    double zclip_lo, zclip_hi;
} Plot3DSampleOpts;

bool plot3d_split_options(Expr* res, size_t dim, Plot3DSampleOpts* sopts,
                            Expr*** passthrough_out, size_t* passthrough_count_out,
                            Expr** single_color_out);
bool eval_region3(Expr* region_fn, double x, double y, double z);

/* The automatic vertical range of a sampled surface: the robust band of the
 * heights, trimmed only on a side where a grid spike RUNS AWAY (a pole, a
 * singular curve, an essential singularity) -- smooth growth, however steep,
 * and bounded peaks keep their full extent. See plot3d.c for the rule.
 *
 * z[i * ny + j] is the height at x_i, y_j (x-major), the nx x ny samples
 * spaced evenly over [xmin, xmax] x [ymin, ymax] with both ends included;
 * valid[k] is zero where the surface is undefined. `fn(ud, x, y, &h)` returns
 * the height at an off-grid point (false when undefined), for the runaway
 * probes. *lo, *hi receive the band: [min, max] of the valid heights when
 * nothing runs away (the return is then false), else the trimmed band (the
 * return is true). With no valid height, *lo > *hi. */
typedef bool (*Plot3DHeightFn)(void* ud, double x, double y, double* z);
bool plot3d_height_band(const double* z, const unsigned char* valid, long nx, long ny,
                        double xmin, double xmax, double ymin, double ymax,
                        Plot3DHeightFn fn, void* ud, double* lo, double* hi);

/* Plot3D[f, {x,xmin,xmax}, {y,ymin,ymax}, opts...] -- HoldAll. Samples f
 * over a uniform (x,y) grid (adaptively refined by MaxRecursion; see
 * plot3d.c), builds a Graphics3D[{Polygon[...], ...}, opts] expression,
 * and returns it. The REPL front end renders any top-level Graphics3D[...]
 * result, exactly as it does for Graphics[...] (see repl.c). */
Expr* builtin_plot3d(Expr* res);
Expr* builtin_regionplot3d(Expr* res);
Expr* builtin_contourplot3d(Expr* res);

#endif /* MATHILDA_GRAPHICS_PLOT3D_H */
