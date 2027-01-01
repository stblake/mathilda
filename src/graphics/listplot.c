/* listplot.c — ListPlot[data, opts...].
 *
 * Unlike Plot (which is HoldAll because its function body must stay symbolic
 * while x is unbound), ListPlot's data is concrete and must be evaluated
 * (so ListPlot[Table[i^2, {i, 5}]] / ListPlot[Range[10]] work), so ListPlot
 * is a plain protected builtin. Its arguments — the data and the option
 * values — therefore arrive already evaluated (named colours like Red are
 * RGBColor[...] by the time we see them, exactly as a bare Graphics[]'s own
 * arguments would be).
 *
 * The work is purely constructive: classify the data into one or more
 * datasets, turn each into Point[...] (or Line[...] when Joined) primitives,
 * and wrap them in a Graphics[...] carrying the passthrough options. The
 * existing renderer (render.c) interprets PlotRange/Axes/AspectRatio/Frame/
 * PlotStyle/PlotLegends, so ListPlot inherits all of them for free. Sampler
 * helpers numericize_bound/palette_color are shared from plot.c (see plot.h). */

#include "listplot.h"
#include "checked_alloc.h"
#include "compile/autocompile.h"
#include "iter.h"
#include "internal.h"
#include "plot.h"
#include "plot_common.h"
#include "plotrange.h"
#include "graphics_options.h"
#include "eval.h"
#include "symtab.h"
#include "sym_names.h"
#include "print.h"
#include "message.h"
#include <stdbool.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ---- small structural predicates (kept local; trivial) ---- */

/* is_rule_arg provided by plot_common.h */

static bool is_list(const Expr* e) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List;
}

/* Coerce an element to a double. Fast path for literal numbers; falls back
 * to N[] (via numericize_bound) for symbolic-but-numeric values like Pi. */
static bool to_double(Expr* e, double* v) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER) { *v = (double)e->data.integer; return true; }
    if (e->type == EXPR_REAL)    { *v = e->data.real; return true; }
    return numericize_bound(e, v);
}

/* True if `e` is a 2-element List of numericizable values, returning them. */
static bool point2(Expr* e, double* x, double* y) {
    return is_list(e) && e->data.function.arg_count == 2
        && to_double(e->data.function.args[0], x)
        && to_double(e->data.function.args[1], y);
}

/* ---- data model ---- */

/* brk[i]: a missing entry came between point i - 1 and point i, so a Joined
 * line breaks there (audit ListPlot#2). */
typedef struct { double* xs; double* ys; bool* brk; size_t n; } PointSet;

static void pointset_free(PointSet* p) {
    free(p->xs); free(p->ys); free(p->brk);
    p->xs = p->ys = NULL; p->brk = NULL; p->n = 0;
}

/* DataRange option, resolved. `force_multi` (DataRange -> All) makes a flat
 * list of pairs be read as several height-datasets rather than as points. */
typedef struct { bool has_range; double xmin, xmax; bool force_multi; } DataRange;

/* Turn one dataset list into a PointSet. A list whose every element is a
 * numeric 2-pair is read as explicit points; otherwise it is a list of
 * heights {y_i}, plotted at x running over the DataRange (default 1..n),
 * with non-numeric (missing) entries skipped but still occupying their
 * index slot. */
/* A list of 2-element lists is a list of points when at least one pair is
 * numeric: a non-numeric pair ({3, x}) is a missing point, not a reason to
 * re-read every pair as a height dataset (audit ListPlot#1). */
static bool is_point_list(Expr** el, size_t n) {
    bool any_numeric = false;
    for (size_t i = 0; i < n; i++) {
        double a, b;
        if (!is_list(el[i]) || el[i]->data.function.arg_count != 2) return false;
        if (point2(el[i], &a, &b)) any_numeric = true;
        else if (is_list(el[i]->data.function.args[0]) || is_list(el[i]->data.function.args[1]))
            return false;
    }
    return any_numeric;
}

static PointSet extract_dataset(Expr* ds, const DataRange* dr) {
    PointSet ps = { NULL, NULL, NULL, 0 };
    if (!is_list(ds)) return ps;
    size_t n = ds->data.function.arg_count;
    if (n == 0) return ps;
    Expr** el = ds->data.function.args;

    bool pairs = is_point_list(el, n);

    ps.xs = malloc(sizeof(double) * n);
    ps.ys = malloc(sizeof(double) * n);
    ps.brk = calloc(n, sizeof(bool));
    bool gap = false;
    if (pairs) {
        for (size_t i = 0; i < n; i++) {
            double a, b;
            if (!point2(el[i], &a, &b)) { gap = true; continue; }   /* a missing point */
            ps.brk[ps.n] = gap && ps.n > 0; gap = false;
            ps.xs[ps.n] = a; ps.ys[ps.n] = b; ps.n++;
        }
    } else {
        double xmin = dr->has_range ? dr->xmin : 1.0;
        double xmax = dr->has_range ? dr->xmax : (double)n;
        for (size_t i = 0; i < n; i++) {
            double y;
            if (!to_double(el[i], &y)) { gap = true; continue; } /* missing */
            double x = (n == 1) ? xmin : xmin + (double)i * (xmax - xmin) / (double)(n - 1);
            ps.brk[ps.n] = gap && ps.n > 0; gap = false;
            ps.xs[ps.n] = x; ps.ys[ps.n] = y; ps.n++;
        }
    }
    if (ps.n == 0) pointset_free(&ps);
    return ps;
}

/* Classify the top-level data into datasets. Returns a malloc'd array of
 * borrowed dataset Expr* (caller frees the array, not the Exprs), or NULL on
 * nothing classifiable. *nsets is the count. The single-dataset forms
 * ({y...} heights and {{x,y}...} points, unless DataRange -> All) return the
 * data list itself as the one dataset. */
static Expr** classify(Expr* data, const DataRange* dr, size_t* nsets) {
    *nsets = 0;
    if (!is_list(data)) return NULL;
    size_t nd = data->data.function.arg_count;
    if (nd == 0) return NULL;
    Expr** el = data->data.function.args;

    /* A list with no sublists is a flat list of heights (non-numeric entries
     * are missing); a list whose every element is a numeric 2-pair is a list
     * of points; anything else (some elements are sublists) is several
     * datasets. DataRange -> All forces the multi reading of a pair list. */
    bool has_list = false;
    for (size_t i = 0; i < nd; i++)
        if (is_list(el[i])) { has_list = true; break; }

    bool all_pairs = !dr->force_multi && is_point_list(el, nd);

    Expr** sets;
    if (all_pairs || !has_list) {
        sets = malloc(sizeof(Expr*));
        sets[0] = data;
        *nsets = 1;
    } else {
        sets = malloc(sizeof(Expr*) * nd);
        for (size_t i = 0; i < nd; i++)
            if (is_list(el[i])) sets[(*nsets)++] = el[i]; /* non-list elements are missing */
        if (*nsets == 0) { free(sets); return NULL; }
    }
    return sets;
}

/* ---- option splitting (mirrors plot.c's split_options) ---- */

typedef struct {
    bool   joined;          /* Joined -> True */
    Expr*  filling;         /* borrowed; held (Axis/Bottom/Top/number); NULL = None */
    Expr*  filling_style;   /* borrowed; held colour; NULL = default */
    bool   have_markers;    /* PlotMarkers given (accepted; glyphs not yet drawn) */
    DataRange dr;
    ScaleFnType sf_x, sf_y; /* ScalingFunctions per-axis */
    const Expr* plot_style; /* borrowed explicit PlotStyle (the owned
                             * single_color); NULL when not given */
} ListPlotOpts;


/* Split res's trailing Rule args into ListPlot's consumed options and a
 * passthrough Rule list bound for the Graphics[...] result. *legends_out
 * receives the (owned, evaluated) PlotLegends value or NULL; *single_color_out
 * a freshly owned copy of the resolved PlotStyle colour (default blue) used to
 * restore the curve colour after a Filling block on a single-curve plot.
 * Returns false on a malformed trailing argument. */
/* True when `key` names an option in Options[head]. */
static bool option_listed(const char* head, const char* key) {
    const Expr* defs = symtab_get_options(head);
    if (!defs || defs->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < defs->data.function.arg_count; i++) {
        const Expr* r = defs->data.function.args[i];
        if (r->type == EXPR_FUNCTION && r->data.function.arg_count == 2) {
            const Expr* k = r->data.function.args[0];
            if (k->type == EXPR_SYMBOL && k->data.symbol.name == key) return true;
        }
    }
    return false;
}

/* An option ListPlot accepts: one of its own (Options[ListPlot]), a Graphics
 * option it passes through (Options[Graphics]), or one of the plotting
 * options the renderer reads or ListPlot accepts and ignores.  A string key
 * ("Axes" -> True) is taken as given. */
static bool listplot_option_known(const Expr* key) {
    static const char* const extra[] = {
        "ScalingFunctions", "Ticks", "FrameTicksStyle", "ImagePadding", "ImageMargins",
        "BaseStyle", "PlotTheme", "InterpolationOrder", "Mesh", "MeshStyle",
        "LabelingFunction", "ClippingStyle", "ColorFunction", "ColorFunctionScaling",
        "IntervalMarkers", "IntervalMarkersStyle", "PlotRangeClipping", "Method",
        "PlotHighlighting", "PerformanceGoal", "TargetUnits", "AxesUnits", "Exclusions",
    };
    if (key->type == EXPR_STRING) return true;
    if (key->type != EXPR_SYMBOL) return false;
    const char* k = key->data.symbol.name;
    if (option_listed("ListPlot", k) || option_listed("Graphics", k)) return true;
    for (size_t i = 0; i < sizeof(extra) / sizeof(extra[0]); i++)
        if (strcmp(k, extra[i]) == 0) return true;
    return false;
}

static bool split_options(Expr* res, size_t from, ListPlotOpts* o,
                          Expr*** passthrough_out, size_t* passthrough_count_out,
                          Expr** single_color_out, Expr** legends_out) {
    o->joined = false;
    o->filling = NULL;
    o->filling_style = NULL;
    o->have_markers = false;
    o->dr.has_range = false;
    o->dr.xmin = o->dr.xmax = 0.0;
    o->dr.force_multi = false;
    o->sf_x = SF_NONE;
    o->sf_y = SF_NONE;
    o->plot_style = NULL;
    *single_color_out = NULL;
    *legends_out = NULL;

    size_t argc = res->data.function.arg_count;
    /* +3 headroom for injected Axes/AspectRatio/PlotStyle defaults. */
    size_t cap = (argc > 1 ? argc - 1 : 0) + 3 + 1; /* PlotRangePadding */
    Expr** passthrough = malloc(sizeof(Expr*) * cap);
    size_t n = 0;
    bool have_axes = false, have_aspect = false, have_style = false, have_frame = false;

#define FAIL_CLEANUP() do { \
        for (size_t k = 0; k < n; k++) expr_free(passthrough[k]); \
        free(passthrough); \
        expr_free(*single_color_out); *single_color_out = NULL; \
        expr_free(*legends_out); *legends_out = NULL; \
        return false; \
    } while (0)

    for (size_t i = from; i < argc; i++) {
        Expr* arg = res->data.function.args[i];
        if (!is_rule_arg(arg)) FAIL_CLEANUP();
        Expr* lhs = arg->data.function.args[0];
        Expr* rhs = arg->data.function.args[1];
        const char* name = (lhs->type == EXPR_SYMBOL) ? lhs->data.symbol.name : NULL;

        if (name == SYM_Joined) {
            o->joined = (rhs->type == EXPR_SYMBOL && rhs->data.symbol.name == SYM_True);
        } else if (name == SYM_Filling) {
            if (!(rhs->type == EXPR_SYMBOL && rhs->data.symbol.name == SYM_None)) o->filling = rhs;
        } else if (name == SYM_FillingStyle) {
            if (!(rhs->type == EXPR_SYMBOL && rhs->data.symbol.name == SYM_Automatic)) o->filling_style = rhs;
        } else if (name == SYM_PlotMarkers) {
            o->have_markers = !(rhs->type == EXPR_SYMBOL && rhs->data.symbol.name == SYM_None);
        } else if (name == SYM_DataRange) {
            if (rhs->type == EXPR_SYMBOL && rhs->data.symbol.name == SYM_All) {
                o->dr.force_multi = true;
            } else if (point2(rhs, &o->dr.xmin, &o->dr.xmax)) {
                o->dr.has_range = (o->dr.xmin < o->dr.xmax);
            } else if (!(rhs->type == EXPR_SYMBOL && rhs->data.symbol.name == SYM_Automatic)) {
                /* audit ListPlot#3: say why, rather than decline silently */
                char* as = expr_to_string(arg);
                mth_message("ListPlot", "drng",
                            "Value of option %s is not All, Automatic, or an appropriate range specification.",
                            as ? as : "?");
                free(as);
                FAIL_CLEANUP();
            }
        } else if (name == SYM_ScalingFunctions) {
            Expr* v = evaluate(rhs);
            parse_scaling_functions(v, &o->sf_x, &o->sf_y);
            expr_free(v);
        } else if (name == SYM_PlotLegends) {
            if (*legends_out) expr_free(*legends_out);
            *legends_out = expr_copy(rhs);
        } else if (name == SYM_PlotStyle) {
            Expr* style = plot_style_checked(expr_copy(rhs));
            if (!style) continue;
            have_style = true;
            if (*single_color_out) expr_free(*single_color_out);
            *single_color_out = style;
            Expr* a[2] = { expr_copy(lhs), expr_copy(*single_color_out) };
            passthrough[n++] = expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
        } else if (name == SYM_AspectRatio) {
            /* render.c has no evaluator: resolve here. Automatic/Full pass
             * through verbatim; anything else numericalizes to a real. */
            have_aspect = true;
            if (rhs->type == EXPR_SYMBOL
                && (rhs->data.symbol.name == SYM_Automatic || rhs->data.symbol.name == SYM_Full
                    || rhs->data.symbol.name == SYM_None)) {
                passthrough[n++] = expr_copy(arg);
            } else {
                double v;
                Expr* val = (numericize_bound(rhs, &v) && v > 0)
                    ? expr_new_real(v) : expr_new_symbol(SYM_Automatic);
                Expr* a[2] = { expr_new_symbol(SYM_AspectRatio), val };
                passthrough[n++] = expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
            }
        } else {
            if (!listplot_option_known(lhs)) {
                /* audit ListPlot#3: an unknown option is reported, not
                 * smuggled into the Graphics[...] result. */
                char* ks = expr_to_string(lhs);
                char* cs = expr_to_string(res);
                mth_message(res->data.function.head->data.symbol.name, "optx", "Unknown option %s in %s.",
                            lhs->type == EXPR_STRING ? lhs->data.string : (ks ? ks : "?"),
                            cs ? cs : "?");
                free(ks); free(cs);
                FAIL_CLEANUP();
            }
            if (name == SYM_Axes) have_axes = true;
            else if (name == SYM_Frame) {
                if (!(rhs->type == EXPR_SYMBOL
                      && (rhs->data.symbol.name == SYM_False || rhs->data.symbol.name == SYM_None)))
                    have_frame = true;
            }
            passthrough[n++] = expr_copy(arg);
        }
    }

    /* ListPlot-specific defaults: Axes -> True, AspectRatio -> 1/GoldenRatio,
     * PlotStyle -> blue, injected only when the caller didn't specify them. */
    if (!have_axes && !have_frame) {
        Expr* a[2] = { expr_new_symbol(SYM_Axes), expr_new_symbol(SYM_True) };
        passthrough[n++] = expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
    }
    if (!have_aspect) {
        const double inv_phi = 2.0 / (1.0 + sqrt(5.0)); /* 1/GoldenRatio */
        Expr* a[2] = { expr_new_symbol(SYM_AspectRatio), expr_new_real(inv_phi) };
        passthrough[n++] = expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
    }
    if (!have_style) {
        Expr* rgb_args[3] = { expr_new_real(0.2), expr_new_real(0.4), expr_new_real(0.8) };
        Expr* rgb = expr_new_function(expr_new_symbol(SYM_RGBColor), rgb_args, 3);
        Expr* a[2] = { expr_new_symbol(SYM_PlotStyle), expr_copy(rgb) };
        passthrough[n++] = expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
        *single_color_out = rgb;
    } else {
        o->plot_style = *single_color_out;
    }

    *passthrough_out = passthrough;
    *passthrough_count_out = n;
    return true;
}
#undef FAIL_CLEANUP

/* ---- primitive construction ---- */

/* Build a List[{x1,y1}, {x2,y2}, ...] from a PointSet. */
static Expr* coords_list(const PointSet* ps) {
    Expr** pts = malloc(sizeof(Expr*) * (ps->n ? ps->n : 1));
    for (size_t j = 0; j < ps->n; j++) {
        Expr* xy[2] = { expr_new_real(ps->xs[j]), expr_new_real(ps->ys[j]) };
        pts[j] = expr_new_function(expr_new_symbol(SYM_List), xy, 2);
    }
    Expr* list = expr_new_function(expr_new_symbol(SYM_List), pts, ps->n);
    free(pts);
    return list;
}

/* Append this dataset's primitives to prims[*pc]: its style (multi-dataset
 * only), optional Filling stems, then either a Line polyline (Joined) or a
 * Point[...] cloud (markers use render.c's data-scaled default point size,
 * matching every other Point primitive). `style` (borrowed, may be NULL) is
 * the dataset's colour or Directive -- its palette entry or PlotStyle entry;
 * it also restores the style after a Filling block. */
static void emit_dataset(Expr** prims, size_t* pc, const PointSet* ps,
                         bool multi, const ListPlotOpts* o, Expr* style, size_t index) {
    if (multi && style) prims[(*pc)++] = expr_copy(style);

    /* The shared Filling grammar: {i -> {target, style}} fills dataset i
     * only, in its own style (issue #200). */
    GfxFill fill;
    gfx_filling_for_curve(o->filling, o->filling_style, index, &fill);
    if (fill.kind != GFX_FILL_NONE && ps->n > 0) {
        double ymin = ps->ys[0], ymax = ps->ys[0];
        for (size_t j = 1; j < ps->n; j++) {
            if (ps->ys[j] < ymin) ymin = ps->ys[j];
            if (ps->ys[j] > ymax) ymax = ps->ys[j];
        }
        double base = gfx_fill_baseline(&fill, ymin, ymax);

        if (fill.style) {
            prims[(*pc)++] = expr_copy(fill.style);
        } else {
            Expr* op_arg[1] = { expr_new_real(0.3) };
            prims[(*pc)++] = expr_new_function(expr_new_symbol(SYM_Opacity), op_arg, 1);
        }
        if (o->joined) {
            /* The points are drawn as a connected polyline, so fill the whole
             * continuous region between that curve and the baseline (one quad
             * per segment, shared with Plot's filling), not isolated stems. */
            size_t nq = 0;
            Expr** quads = gfx_build_fill_quads(ps->xs, ps->ys, ps->n, base, &nq);
            for (size_t j = 0; j < nq; j++) prims[(*pc)++] = quads[j];
            free(quads);
        } else {
            /* Unconnected points: a vertical stem from the baseline to each. */
            for (size_t j = 0; j < ps->n; j++) {
                Expr* lo[2] = { expr_new_real(ps->xs[j]), expr_new_real(base) };
                Expr* hi[2] = { expr_new_real(ps->xs[j]), expr_new_real(ps->ys[j]) };
                Expr* seg[2] = {
                    expr_new_function(expr_new_symbol(SYM_List), lo, 2),
                    expr_new_function(expr_new_symbol(SYM_List), hi, 2),
                };
                Expr* sl = expr_new_function(expr_new_symbol(SYM_List), seg, 2);
                Expr* la[1] = { sl };
                prims[(*pc)++] = expr_new_function(expr_new_symbol(SYM_Line), la, 1);
            }
        }
        if (!fill.style) {
            Expr* op2[1] = { expr_new_integer(1) };
            prims[(*pc)++] = expr_new_function(expr_new_symbol(SYM_Opacity), op2, 1);
        }
        /* Restore the curve colour the markers/line should draw in. */
        if (style) prims[(*pc)++] = expr_copy(style);
    }
    gfx_fill_clear(&fill);

    if (o->joined) {
        /* One Line per run between missing entries; a run of one point has
         * no segment to draw (audit ListPlot#2). */
        size_t start = 0;
        for (size_t j = 1; j <= ps->n; j++) {
            if (j < ps->n && !ps->brk[j]) continue;
            if (j - start >= 2 || (start == 0 && j == ps->n)) {
                PointSet run = { ps->xs + start, ps->ys + start, NULL, j - start };
                Expr* ca[1] = { coords_list(&run) };
                prims[(*pc)++] = expr_new_function(expr_new_symbol(SYM_Line), ca, 1);
            }
            start = j;
        }
        return;
    }
    Expr* coords = coords_list(ps);
    Expr* ca[1] = { coords };
    prims[(*pc)++] = expr_new_function(expr_new_symbol(SYM_Point), ca, 1);
}

/* Build the internal $PlotLegendData[{color,label}, ...] metadata for the
 * renderer's draw_legend(), mirroring plot.c. `legends` (the evaluated option
 * value) is an explicit {labels...} list or Automatic; Automatic labels each
 * dataset with its 1-based index. idx[k] is the place of the k-th drawn
 * dataset among all those given (see plot_datasets). Returns NULL if
 * legends is None/absent. */
static Expr* build_listplot_legend_meta(Expr* legends, const size_t* idx, size_t nsets,
                                        size_t total, bool multi, Expr* single_color, const Expr* style) {
    if (!legends) return NULL;
    if (legends->type == EXPR_SYMBOL && legends->data.symbol.name == SYM_None) return NULL;

    bool explicit_list = is_list(legends);

    Expr** entries = mth_xmalloc(sizeof(Expr*) * (nsets ? nsets : 1));
    for (size_t k = 0; k < nsets; k++) {
        size_t i = idx[k];   /* the dataset's place among all those given */
        Expr* color = multi ? palette_color(i)
                     : (single_color && !style ? expr_copy(single_color) : palette_color(0));
        if (style) {
            /* The swatch shows the colour the dataset is drawn in. */
            bool scoped;
            Expr* cs = plot_series_style(style, i, total, color, &scoped);
            Expr* c2 = plot_style_color(cs, color);
            expr_free(cs);
            expr_free(color);
            color = c2;
        }
        Expr* label;
        if (explicit_list && i < legends->data.function.arg_count) {
            label = expr_copy(legends->data.function.args[i]);
        } else {
            char buf[32];
            snprintf(buf, sizeof(buf), "%zu", i + 1);
            label = expr_new_string(buf);
        }
        Expr* a[2] = { color, label };
        entries[k] = expr_new_function(expr_new_symbol(SYM_List), a, 2);
    }
    Expr* result = expr_new_function(expr_new_symbol(SYM_PlotLegendData), entries, nsets);
    free(entries);
    return result;
}

/* DiscretePlot samples an iterator, then uses ListPlot's PointSets. Table
 * supplies the lattice (including exact steps, descending and explicit
 * lists). Keep each original abscissa for interpreted predicates such as
 * IntegerQ, even though the numeric compiler and graphics use doubles. */
static Expr* discrete_values(Expr* spec) {
    Expr* args[2] = { expr_copy(spec->data.function.args[0]), expr_copy(spec) };
    /* The internal Table wrapper materialises a packed result for its
     * C caller, including when all abscissas are machine numbers. */
    Expr* xs = internal_table(args, 2);
    eval_park_unwind(xs);
    return xs;
}

typedef struct {
    Expr* value;  /* borrowed exact argument */
    double x;
} DiscreteX;

static int discrete_compare(const void* a, const void* b) {
    const DiscreteX* x = a;
    const DiscreteX* y = b;
    return (x->x > y->x) - (x->x < y->x);
}

/* A buffer the sample count sized could not be allocated: report
 * General::nomem (mth_malloc_n already did) and park the system exception,
 * so the remaining samples are skipped and the builtin's frame returns it. */
static void discrete_park_nomem(void) {
    Expr* t = mth_nomem_exception();
    eval_park_unwind(t);
    expr_free(t);
}

/* Sample one body over the iterator values.  The compiled path evaluates in
 * machine doubles, so it is used only at machine-real abscissae: at an exact
 * one (Integer, Rational, big integer, MPFR) a compiled Mod[3^n, 10] or
 * Mod[n!, 1000] silently loses the exact value once it passes 2^53.  There
 * the body is evaluated exactly, as Table[body, iter] does, and its value is
 * then taken to a double -- so every sample is N of the Table entry. */
static PointSet discrete_series(Expr* f, Expr* var, const DiscreteX* xs, size_t n) {
    PointSet ps = { mth_malloc_n((int64_t)n, sizeof(double)), mth_malloc_n((int64_t)n, sizeof(double)),
                    mth_calloc_n((int64_t)n, sizeof(bool)), 0 };
    if (!ps.xs || !ps.ys || !ps.brk) {
        pointset_free(&ps);
        discrete_park_nomem();
        return ps;
    }
    bool any_machine = false;
    for (size_t i = 0; i < n && !any_machine; i++) any_machine = xs[i].value->type == EXPR_REAL;
    IterShadow save = iter_spec_shadow(var);
    const Expr* vars[1] = { var };
    AutoCompiled* ac = any_machine ? autocompile_new(f, vars, 1) : NULL;
    bool gap = false;
    for (size_t i = 0; i < n && !eval_unwind_pending(); i++) {
        double x = xs[i].x, y;
        bool compiled = ac && xs[i].value->type == EXPR_REAL
                        && autocompiled_eval_real(ac, &x, &y) && isfinite(y);
        if (!compiled) {
            iter_bind(var, xs[i].value);
            Expr* result = eval_callback(f);
            bool ok = to_double(result, &y) && isfinite(y);
            expr_free(result);
            if (!ok) { gap = true; continue; }
        }
        ps.brk[ps.n] = gap && ps.n > 0;
        ps.xs[ps.n] = x;
        ps.ys[ps.n++] = y;
        gap = false;
    }
    autocompiled_free(ac);
    iter_spec_restore(var, save);
    return ps;
}

static Expr* plot_datasets(Expr* res, const DiscreteX* xs, size_t nx) {
    Expr* data = res->data.function.args[0];
    ListPlotOpts o;
    Expr** passthrough = NULL;
    size_t passthrough_count = 0;
    Expr* single_color = NULL;
    Expr* legends = NULL;
    if (!split_options(res, xs ? 2 : 1, &o, &passthrough, &passthrough_count, &single_color, &legends))
        return NULL;

    /* A dataset with no numeric point draws nothing, but it keeps its
     * place: psets[k] is dataset idx[k] of the `total` given, and that index
     * (not k) picks its palette colour, PlotStyle entry, Filling and legend
     * label -- {I n, n} draws n in the second colour, labelled "second". */
    size_t live = 0, total = 0;
    PointSet* psets;
    size_t* idx;
    if (xs) {
        Expr* var = res->data.function.args[1]->data.function.args[0];
        total = is_list(data) ? data->data.function.arg_count : 1;
        psets = mth_xmalloc(sizeof(PointSet) * (total ? total : 1));
        idx = mth_xmalloc(sizeof(size_t) * (total ? total : 1));
        for (size_t i = 0; i < total && !eval_unwind_pending(); i++) {
            Expr* body = is_list(data) ? data->data.function.args[i] : data;
            PointSet p = discrete_series(body, var, xs, nx);
            if (p.n == 0) { pointset_free(&p); continue; }
            idx[live] = i;
            psets[live++] = p;
        }
    } else {
        Expr** sets = classify(data, &o.dr, &total);
        if (!sets) goto fail_opts;
        psets = mth_xmalloc(sizeof(PointSet) * (total ? total : 1));
        idx = mth_xmalloc(sizeof(size_t) * (total ? total : 1));
        for (size_t i = 0; i < total; i++) {
            PointSet p = extract_dataset(sets[i], &o.dr);
            if (p.n == 0) { pointset_free(&p); continue; }
            idx[live] = i;
            psets[live++] = p;
        }
        free(sets);
        if (live == 0) { free(psets); free(idx); goto fail_opts; }
    }

    /* Apply ScalingFunctions: transform coords to world space in-place. */
    if (o.sf_x != SF_NONE || o.sf_y != SF_NONE) {
        for (size_t i = 0; i < live; i++) {
            for (size_t j = 0; j < psets[i].n; j++) {
                psets[i].xs[j] = scale_apply(o.sf_x, psets[i].xs[j]);
                psets[i].ys[j] = scale_apply(o.sf_y, psets[i].ys[j]);
            }
        }
    }

    /* several datasets, or one with a List of several styles: the style is
     * baked into the primitives (the renderer applies no base style for such
     * a List, audit Directive#1) */
    bool multi = (total > 1) || (o.plot_style && is_list(o.plot_style)
                                && o.plot_style->data.function.arg_count > 1);
    /* Worst case per dataset: 1 palette colour + (filling: style + fill shapes
     * + close + restore) + 1 Point/Line. A Joined fill emits up to 2*(n-1)
     * polygons (every segment crossing the baseline splits into 2 triangles),
     * which dominates the n stems of the unjoined case. Generous. */
    size_t cap = 0;
    for (size_t i = 0; i < live; i++) cap += 3 * psets[i].n + 8;   /* + the Joined runs */
    Expr** prims = malloc(sizeof(Expr*) * (cap ? cap : 1));
    size_t pc = 0;
    for (size_t i = 0; i < live; i++) {
        /* Dataset i's style: its palette colour, or its PlotStyle entry (a
         * List of styles cycles). A single dataset draws in the PlotStyle
         * option at render time; its resolved style is only needed to
         * restore after Filling. */
        Expr* style = single_color;
        Expr* owned = NULL;
        bool scoped = false;
        if (multi || o.plot_style) {
            Expr* base = multi ? palette_color(idx[i]) : NULL;
            if (!base) {
                Expr* rgb_args[3] = { expr_new_real(0.2), expr_new_real(0.4), expr_new_real(0.8) };
                base = expr_new_function(expr_new_symbol(SYM_RGBColor), rgb_args, 3);
            }
            owned = plot_series_style(o.plot_style, idx[i], total, base, &scoped);
            expr_free(base);
            style = owned;
        }
        if (multi && scoped) {
            /* Non-colour directives (PointSize, Dashed, ...) get their own
             * List scope so they cannot restyle the next dataset. */
            Expr** sub = malloc(sizeof(Expr*) * (3 * psets[i].n + 8));
            size_t sc = 0;
            emit_dataset(sub, &sc, &psets[i], multi, &o, style, idx[i]);
            prims[pc++] = expr_new_function(expr_new_symbol(SYM_List), sub, sc);
            free(sub);
        } else {
            emit_dataset(prims, &pc, &psets[i], multi, &o, style, idx[i]);
        }
        expr_free(owned);
    }

    for (size_t i = 0; i < live; i++) pointset_free(&psets[i]);
    free(psets);

    Expr* prim_list = expr_new_function(expr_new_symbol(SYM_List), prims, pc);
    free(prims);

    /* A numeric PlotRange is stored resolved, the data's x being the domain
     * (issue #208); not under ScalingFunctions (scaled coordinates). */
    if (o.sf_x == SF_NONE && o.sf_y == SF_NONE)
        gfx_store_plot_range("ListPlot", passthrough, &passthrough_count, prim_list, 2, 1, NULL, NULL);
    emit_scaling_meta(o.sf_x, o.sf_y, &passthrough, &passthrough_count);

    Expr* legend_meta = build_listplot_legend_meta(legends, idx, live, total, multi, single_color, o.plot_style);
    free(idx);
    expr_free(legends);
    expr_free(single_color);

    size_t gargc = 1 + passthrough_count + (legend_meta ? 1 : 0);
    Expr** gargs = malloc(sizeof(Expr*) * gargc);
    gargs[0] = prim_list;
    for (size_t i = 0; i < passthrough_count; i++) gargs[1 + i] = passthrough[i];
    if (legend_meta) gargs[gargc - 1] = legend_meta;
    free(passthrough);

    Expr* graphics = expr_new_function(expr_new_symbol(SYM_Graphics), gargs, gargc);
    free(gargs);
    /* The REPL renders any top-level Graphics[...] result (see repl.c). */
    return graphics;

fail_opts:
    for (size_t i = 0; i < passthrough_count; i++) expr_free(passthrough[i]);
    free(passthrough);
    expr_free(single_color);
    expr_free(legends);
    return NULL;
}

Expr* builtin_listplot(Expr* res) {
    if (res->data.function.arg_count < 1 || !is_list(res->data.function.args[0]))
        return NULL;
    return plot_datasets(res, NULL, 0);
}

Expr* builtin_discreteplot(Expr* res) {
    size_t argc = res->data.function.arg_count;
    Expr** a = res->data.function.args;
    /* DiscretePlot[f], DiscretePlot[f, n] (and with options): the integer
     * range is estimated (DiscretePlot`EstimatePlotRange) and plotted over. */
    if (argc >= 1 && plot_auto_range_form(res, PR_KIND_DISCRETE)) {
        Expr* rw = plot_auto_range_rewrite_kind(res, PR_KIND_DISCRETE, "DiscretePlot");
        if (!rw) return NULL;
        Expr* out = builtin_discreteplot(rw);
        expr_free(rw);
        return out;
    }
    if (argc < 2 || !is_list(a[1]) || a[1]->data.function.arg_count < 2
        || a[1]->data.function.arg_count > 4
        || a[1]->data.function.args[0]->type != EXPR_SYMBOL) return NULL;
    Expr* flat = plot_splice_option_lists(res, 2);
    if (flat) return flat;
    for (size_t i = 2; i < argc; i++) if (!is_rule_arg(a[i])) return NULL;
    if (!is_list(a[0])) {
        Expr* rd = plot_redispatch_list_body(res, 1);
        if (rd) return rd;
    }
    /* Table reports a malformed iterator itself (Table::iterb); one
     * message is enough, so ours is only for an iterator it accepted. */
    unsigned long fired = mth_msg_fired_count();
    Expr* xs = discrete_values(a[1]);
    if (!is_list(xs) || !xs->data.function.arg_count) {
        if (!eval_unwind_pending() && mth_msg_fired_count() == fired) {
            char* spec = expr_to_string(a[1]);
            if (is_list(xs))
                mth_message("DiscretePlot", "eitr",
                            "The iterator %s should correspond to a nonempty set of numbers.", spec);
            else
                mth_message("DiscretePlot", "iterb",
                            "Iterator %s does not have appropriate bounds.", spec);
            free(spec);
        }
        expr_free(xs);
        return NULL;
    }
    /* Flatten only list structure, before evaluating any held body. */
    Expr* data = is_list(a[0]) ? internal_flatten((Expr*[]){ expr_copy(a[0]) }, 1) : expr_copy(a[0]);
    size_t count = is_list(data) ? data->data.function.arg_count : 1;
    size_t nx = xs->data.function.arg_count;
    if (!mth_alloc_ok(nx, sizeof(DiscreteX), NULL)
        || !mth_alloc2_ok(count, nx, 3 * sizeof(Expr*))) {
        expr_free(data);
        expr_free(xs);
        return mth_nomem_abort();
    }

    DiscreteX* points = mth_malloc_n((int64_t)nx, sizeof(*points));
    if (!points) {
        expr_free(data);
        expr_free(xs);
        return mth_nomem_exception();
    }
    for (size_t i = 0; i < nx; i++) {
        points[i].value = xs->data.function.args[i];
        if (!to_double(points[i].value, &points[i].x) || !isfinite(points[i].x)) {
            free(points);
            expr_free(data);
            expr_free(xs);
            return NULL;
        }
    }
    qsort(points, nx, sizeof(*points), discrete_compare);

    /* The iterator and body are held. Evaluate options just as ListPlot
     * receives them, before placing any binding on the iterator. */
    Expr** args = malloc(sizeof(*args) * (argc + 1));
    args[0] = data;
    args[1] = expr_copy(a[1]);
    size_t n = 2;
    bool have_fill = false;
    for (size_t i = 2; i < argc; i++) {
        Expr* opt = eval_callback(a[i]);
        args[n++] = opt;
        if (!is_rule_arg(opt)) continue;
        Expr* key = opt->data.function.args[0];
        if (key->type != EXPR_SYMBOL || key->data.symbol.name != SYM_Filling) continue;
        have_fill = true;
        Expr* val = opt->data.function.args[1];
        if (val->type == EXPR_SYMBOL && val->data.symbol.name == SYM_Automatic) {
            expr_free(opt);
            n--;
            have_fill = false;
        }
    }
    if (!have_fill) {
        Expr* kv[2] = { expr_new_symbol(SYM_Filling), expr_new_symbol(SYM_Axis) };
        args[n++] = expr_new_function(expr_new_symbol(SYM_Rule), kv, 2);
    }
    Expr* call = expr_new_function(expr_copy(res->data.function.head), args, n);
    free(args);
    Expr* result = plot_datasets(call, points, nx);
    free(points);
    expr_free(call);
    expr_free(xs);
    return result;
}
