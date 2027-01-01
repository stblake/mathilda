/* graphics_init.c — registers the graphics engine's symbols.
 *
 * Primitives (Point, Line, Rectangle, Circle, Disk, Polygon, Text) and
 * style directives (RGBColor, GrayLevel, Opacity, Thickness, PointSize)
 * are, like in Mathematica, inert heads: they get no builtin C function,
 * so the evaluator leaves e.g. Point[{1,2}] unevaluated automatically.
 * Graphics[...] is the same -- nothing computes until Show[]/Plot[]
 * actually renders it. Only Show and Plot need real C logic. */

#include "graphics.h"
#include "graphics_layout.h"
#include "plotrange.h"
#include "symtab.h"
#include "attr.h"
#include "sym_names.h"
#include "eval.h"
#include "arithmetic.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Register a symbol as an inert, protected structural head with a
 * docstring but no builtin function -- mirrors how Rule/List/etc. are
 * "just data" in this codebase. */
static void register_inert(const char* name, const char* doc) {
    symtab_get_def(name)->attributes |= ATTR_PROTECTED;
    symtab_set_docstring(name, doc);
}

/* RGBColor[{r, g, b}] / RGBColor[{r, g, b, a}] is RGBColor[r, g, b(, a)]
 * (audit RGBColor#1): the list form normalises to the flat one, so the two
 * compare equal and every consumer reads one shape. */
/* The value 0..15 of hex digit c, or -1. */
static int hex_digit(char c) {
    if (c >= '0' && c <= '9') return c - '0';
    if (c >= 'a' && c <= 'f') return c - 'a' + 10;
    if (c >= 'A' && c <= 'F') return c - 'A' + 10;
    return -1;
}

/* RGBColor["#RRGGBB"] / "#RRGGBBAA" / "#RGB" / "#RGBA" (audit RGBColor#2):
 * the channels as machine reals in [0, 1]; NULL for any other string. */
static Expr* rgbcolor_from_hex(const char* s) {
    if (s[0] != '#') return NULL;
    size_t len = strlen(s + 1);
    size_t per = (len == 3 || len == 4) ? 1 : (len == 6 || len == 8) ? 2 : 0;
    if (!per) return NULL;
    size_t nch = len / per;
    Expr* a[4];
    for (size_t k = 0; k < nch; k++) {
        int v = 0;
        for (size_t j = 0; j < per; j++) {
            int d = hex_digit(s[1 + k * per + j]);
            if (d < 0) {
                for (size_t i = 0; i < k; i++) expr_free(a[i]);
                return NULL;
            }
            v = v * 16 + d;
        }
        if (per == 1) v = v * 17;            /* #F00 is #FF0000 */
        a[k] = expr_new_real((double)v / 255.0);
    }
    return expr_new_function(expr_new_symbol(SYM_RGBColor), a, nch);
}

static Expr* builtin_rgbcolor(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    const Expr* l = res->data.function.args[0];
    if (l->type == EXPR_STRING) return rgbcolor_from_hex(l->data.string);
    if (l->type != EXPR_FUNCTION || l->data.function.head->type != EXPR_SYMBOL
        || l->data.function.head->data.symbol.name != SYM_List) return NULL;
    size_t n = l->data.function.arg_count;
    if (n != 3 && n != 4) return NULL;
    Expr* a[4];
    for (size_t i = 0; i < n; i++) a[i] = expr_copy(l->data.function.args[i]);
    return expr_new_function(expr_new_symbol(SYM_RGBColor), a, n);
}

/* The reference's named color constants are themselves OwnValues that
 * evaluate to an RGBColor[...]/GrayLevel[...] literal -- not inert heads.
 * That's what makes them resolve anywhere a real color literal would: a
 * bare (non-Held) Graphics[]'s arguments evaluate normally, and Plot
 * (HoldAll) now evaluates each of its own option values once before
 * storing them (see plot.c's split_options), so e.g. `Epilog -> {Red, ...}`
 * sees `RGBColor[1, 0, 0]`, exactly as it would for a literal Graphics[]. */
static void register_color(const char* name, Expr* value) {
    Expr* sym = expr_new_symbol(name);
    symtab_add_own_value(name, sym, value);
    expr_free(sym);
    expr_free(value);
    symtab_get_def(name)->attributes |= ATTR_PROTECTED;
    /* Docstrings for the named colours live centrally in info.c (info_init),
     * mirroring CMYKColor; info_init runs before graphics_init. */
}

/* `v` exactly 0 or 1 prints as a plain integer (matching Mathematica's own
 * `FullForm[Red]` -> `RGBColor[1, 0, 0]`); anything else is a real. */
static Expr* color_component(double v) {
    if (v == 0.0) return expr_new_integer(0);
    if (v == 1.0) return expr_new_integer(1);
    return expr_new_real(v);
}

static Expr* rgb_color(double r, double g, double b) {
    Expr* a[3] = { color_component(r), color_component(g), color_component(b) };
    return expr_new_function(expr_new_symbol(SYM_RGBColor), a, 3);
}

static Expr* gray_color(double g) {
    Expr* a[1] = { color_component(g) };
    return expr_new_function(expr_new_symbol(SYM_GrayLevel), a, 1);
}

/* Named style directives (Dashed, Thick, ...) are OwnValues evaluating to
 * the directive they abbreviate, exactly like Mathematica's, so
 * `InputForm[Dashed]` is `Dashing[{Small, Small}]` and every back end only
 * has to understand the long forms. */
static void register_directive(const char* name, Expr* value, const char* doc) {
    Expr* sym = expr_new_symbol(name);
    symtab_add_own_value(name, sym, value);
    expr_free(sym);
    expr_free(value);
    symtab_get_def(name)->attributes |= ATTR_PROTECTED;
    symtab_set_docstring(name, doc);
}

/* head[size] -- e.g. Thickness[Large]. */
static Expr* sized(const char* head, const char* size) {
    Expr* a[1] = { expr_new_symbol(size) };
    return expr_new_function(expr_new_symbol(head), a, 1);
}

/* Dashing[{...}] over up to four named lengths; a NULL entry in the first
 * two slots is the literal 0 (a dot), and trailing NULLs end the list. */
static Expr* dashing2(const char* a, const char* b, const char* c, const char* d) {
    const char* names[4] = { a, b, c, d };
    Expr* items[4];
    size_t n = 0;
    for (size_t i = 0; i < 4; i++) {
        if (names[i]) items[n++] = expr_new_symbol(names[i]);
        else if (i < 2) items[n++] = expr_new_integer(0);
    }
    Expr* lst = expr_new_function(expr_new_symbol(SYM_List), items, n);
    Expr* arg[1] = { lst };
    return expr_new_function(expr_new_symbol(SYM_Dashing), arg, 1);
}

/* ---------------------------------------------------------------------------
 * Lighter / Darker (issue #194)
 *
 * Lighter[c, f] is c blended a fraction f of the way towards White, Darker[c, f]
 * towards Black; the one-argument forms take f = 1/3. The blend is done in the
 * colour's own space, with White/Black expressed in that space, so the head of
 * the result is the head of the input:
 *
 *   RGBColor[r, g, b]      White (1, 1, 1)           Black (0, 0, 0)
 *   GrayLevel[g]           White 1                   Black 0
 *   CMYKColor[c, m, y, k]  White (0, 0, 0, 0)        Black (0, 0, 0, 1)
 *   Hue[h, s, b]           White (h, 0, 1)           Black (h, s, 0)
 *
 * Every component x becomes x + f (t - x), with t the target's component.
 * Hue is the HSB cylinder: its hue h has no white/black counterpart and is
 * kept; Black keeps the saturation too (only brightness falls). A trailing
 * opacity channel is carried through unchanged.
 *
 * The arithmetic is exact when everything is exact (Darker[Blue] is
 * RGBColor[0, 0, 2/3]); when f or any component is an inexact real, every
 * component of the result is numericalised, so a 0 that the blend leaves
 * alone still reads 0. alongside its inexact siblings
 * (Darker[RGBColor[0, 0, 1], 0.5] is RGBColor[0., 0., 0.5]).
 *
 * A list of colours is mapped over. Anything else -- a symbolic colour or
 * fraction, an f outside [0, 1], a malformed colour -- stays unevaluated.
 * ------------------------------------------------------------------------- */

/* True for an explicit real number: Integer, Rational, machine or MPFR Real. */
static bool ld_is_real_number(const Expr* e) {
    switch (e->type) {
    case EXPR_INTEGER: case EXPR_BIGINT: case EXPR_REAL:
#ifdef USE_MPFR
    case EXPR_MPFR:
#endif
        return true;
    case EXPR_FUNCTION:
        return e->data.function.head->type == EXPR_SYMBOL
            && e->data.function.head->data.symbol.name == SYM_Rational
            && e->data.function.arg_count == 2;
    default:
        return false;
    }
}

static bool ld_is_inexact(const Expr* e) {
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    return e->type == EXPR_REAL;
}

/* Evaluate an owned expression and release it. */
static Expr* ld_eval_owned(Expr* e) {
    Expr* r = evaluate(e);
    expr_free(e);
    return r;
}

/* x + f (t - x), evaluated; `x` and `f` borrowed, `t` an integer target. */
static Expr* ld_blend_component(const Expr* x, const Expr* f, int64_t t) {
    Expr* neg[2] = { expr_new_integer(-1), expr_copy((Expr*)x) };
    Expr* diff_args[2] = { expr_new_integer(t),
                           expr_new_function(expr_new_symbol(SYM_Times), neg, 2) };
    Expr* diff = expr_new_function(expr_new_symbol(SYM_Plus), diff_args, 2);
    Expr* prod_args[2] = { expr_copy((Expr*)f), diff };
    Expr* sum_args[2] = { expr_copy((Expr*)x),
                          expr_new_function(expr_new_symbol(SYM_Times), prod_args, 2) };
    return ld_eval_owned(expr_new_function(expr_new_symbol(SYM_Plus), sum_args, 2));
}

/* The blended colour, or NULL when `c` is not an explicit colour with real
 * number components. `lighter` picks the White target, else Black. */
static Expr* ld_blend_color(const Expr* c, const Expr* f, bool lighter) {
    if (c->type != EXPR_FUNCTION || c->data.function.head->type != EXPR_SYMBOL) return NULL;
    const char* h = c->data.function.head->data.symbol.name;
    size_t n = c->data.function.arg_count;
    Expr* const* a = c->data.function.args;

    /* nblend leading channels are blended toward target[i]; target[i] < 0
     * marks a channel kept as is (Hue's h, and its s under Darker). A channel
     * past nblend is the opacity, kept as is. */
    int64_t target[4];
    size_t nblend;
    if (h == SYM_RGBColor && (n == 3 || n == 4)) {
        nblend = 3;
        for (size_t i = 0; i < 3; i++) target[i] = lighter ? 1 : 0;
    } else if (h == SYM_GrayLevel && (n == 1 || n == 2)) {
        nblend = 1;
        target[0] = lighter ? 1 : 0;
    } else if (h == SYM_CMYKColor && (n == 4 || n == 5)) {
        nblend = 4;
        for (size_t i = 0; i < 3; i++) target[i] = 0;
        target[3] = lighter ? 0 : 1;
    } else if (h == SYM_Hue && (n == 1 || n == 3 || n == 4)) {
        nblend = 3;
        target[0] = -1;
        target[1] = lighter ? 0 : -1;
        target[2] = lighter ? 1 : 0;
    } else {
        return NULL;
    }

    /* Hue[h] is Hue[h, 1, 1]: its implicit saturation and brightness are 1. */
    Expr* one = expr_new_integer(1);
    size_t nout = (h == SYM_Hue && n == 1) ? 3 : n;
    const Expr* in[5];
    for (size_t i = 0; i < nout; i++)
        in[i] = (h == SYM_Hue && n == 1) ? (i == 0 ? a[0] : one) : a[i];

    bool inexact = ld_is_inexact(f);
    for (size_t i = 0; i < nout; i++) {
        if (!ld_is_real_number(in[i])) { expr_free(one); return NULL; }
        if (ld_is_inexact(in[i])) inexact = true;
    }

    Expr* out[5];
    for (size_t i = 0; i < nout; i++) {
        Expr* v = (i < nblend && target[i] >= 0)
                      ? ld_blend_component(in[i], f, target[i])
                      : expr_copy((Expr*)in[i]);
        if (inexact && !ld_is_inexact(v)) {
            Expr* na[1] = { v };
            v = ld_eval_owned(expr_new_function(expr_new_symbol(SYM_N), na, 1));
        }
        out[i] = v;
    }
    expr_free(one);
    return expr_new_function(expr_new_symbol(h), out, nout);
}

/* Lighter/Darker over a colour or a list of colours; NULL if any is not one. */
static Expr* ld_apply(const Expr* c, const Expr* f, bool lighter) {
    if (c->type == EXPR_FUNCTION && c->data.function.head->type == EXPR_SYMBOL
        && c->data.function.head->data.symbol.name == SYM_List) {
        size_t n = c->data.function.arg_count;
        Expr** items = malloc((n ? n : 1) * sizeof(Expr*));
        if (!items) return NULL;
        for (size_t i = 0; i < n; i++) {
            items[i] = ld_apply(c->data.function.args[i], f, lighter);
            if (!items[i]) {
                for (size_t j = 0; j < i; j++) expr_free(items[j]);
                free(items);
                return NULL;
            }
        }
        Expr* r = expr_new_function(expr_new_symbol(SYM_List), items, n);
        free(items);
        return r;
    }
    return ld_blend_color(c, f, lighter);
}

static Expr* ld_builtin(Expr* res, bool lighter) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t n = res->data.function.arg_count;
    if (n != 1 && n != 2) return NULL;
    Expr* third = NULL;
    const Expr* f;
    if (n == 2) {
        f = res->data.function.args[1];
    } else {
        third = make_rational(1, 3);
        f = third;
    }
    Expr* out = NULL;
    if (ld_is_real_number(f)) {
        /* 0 <= f <= 1, decided exactly by the evaluator's own comparison. */
        Expr* cmp_args[3] = { expr_new_integer(0), expr_copy((Expr*)f), expr_new_integer(1) };
        Expr* cmp = ld_eval_owned(expr_new_function(expr_new_symbol(SYM_LessEqual), cmp_args, 3));
        bool in_range = cmp->type == EXPR_SYMBOL && cmp->data.symbol.name == SYM_True;
        expr_free(cmp);
        if (in_range) out = ld_apply(res->data.function.args[0], f, lighter);
    }
    if (third) expr_free(third);
    return out;
}

static Expr* builtin_lighter(Expr* res) { return ld_builtin(res, true); }
static Expr* builtin_darker(Expr* res)  { return ld_builtin(res, false); }

void graphics_init(void) {
    register_inert("Point",
        "Point[{x, y}]\n\tA graphics primitive: a single point.\n"
        "Point[{{x1,y1}, {x2,y2}, ...}]\n\tA list of points.");
    register_inert("Line",
        "Line[{{x1,y1}, {x2,y2}, ...}]\n\tA graphics primitive: a polyline "
        "through the given points.");
    register_inert("Rectangle",
        "Rectangle[{xmin,ymin}, {xmax,ymax}]\n\tA graphics primitive: an "
        "axis-aligned filled rectangle.");
    register_inert("Circle",
        "Circle[{x,y}, r]\n\tA graphics primitive: a circle outline of "
        "radius r centered at {x,y}. Circle[{x,y}] takes radius 1 and "
        "Circle[] is the unit circle at the origin.");
    register_inert("Disk",
        "Disk[{x,y}, r]\n\tA graphics primitive: a filled disk of radius r "
        "centered at {x,y}. Disk[{x,y}] takes radius 1 and Disk[] is the "
        "unit disk at the origin.");
    register_inert("Polygon",
        "Polygon[{{x1,y1}, {x2,y2}, ...}]\n\tA graphics primitive: a filled "
        "closed polygon through the given vertices.");
    register_inert("Text",
        "Text[expr, {x,y}]\n\tA graphics primitive: expr rendered as text "
        "centered at {x,y}.");

    register_inert("RGBColor",
        "RGBColor[r, g, b]\n\tA style directive: sets the color (each "
        "component in [0,1]) of subsequent primitives.\n"
        "RGBColor[r, g, b, a]\n\tWith opacity a. RGBColor[{r, g, b}] is RGBColor[r, g, b].\n"
        "RGBColor[\"#RRGGBB\"]\n\tThe hex color string (also #RRGGBBAA, #RGB, #RGBA).");
    symtab_add_builtin("RGBColor", builtin_rgbcolor);
    register_inert("GrayLevel",
        "GrayLevel[g]\n\tA style directive: sets the color of subsequent "
        "primitives to a shade of gray (g in [0,1]).\n"
        "GrayLevel[g, a]\n\tGray level g with opacity a.");
    register_inert("Hue",
        "Hue[h]\n\tA style directive: sets the color of subsequent "
        "primitives to the fully saturated hue h (in [0,1], wrapping).\n"
        "Hue[h, s, b]\n\tHue h, saturation s, brightness b (each in [0,1]).\n"
        "Hue[h, s, b, a]\n\tAs above, with opacity a.");
    register_inert("Opacity",
        "Opacity[a]\n\tA style directive: sets the opacity (a in [0,1]) of "
        "subsequent primitives.\n"
        "Opacity[a, color]\n\tUses the given color with opacity a.");
    /* CMYKColor is an inert, protected style directive like the colors above;
     * its docstring is set centrally in info.c (info_init). */
    symtab_get_def("CMYKColor")->attributes |= ATTR_PROTECTED;
    register_inert("Thickness",
        "Thickness[r]\n\tA style directive: draws subsequent lines r times "
        "the plot width thick. Thickness[Tiny|Small|Medium|Large] gives fixed "
        "widths; Thick is Thickness[Large] and Thin is Thickness[Tiny].");
    register_inert("AbsoluteThickness",
        "AbsoluteThickness[d]\n\tA style directive: draws subsequent lines d "
        "printer's points thick (one point is one pixel in a raster export).");
    register_inert("Dashing",
        "Dashing[{r1, r2, ...}]\n\tA style directive: draws subsequent lines "
        "dashed, alternating drawn and blank segments of lengths r1, r2, ... "
        "as fractions of the plot width (repeating cyclically).\n"
        "Dashing[r]\n\tEqual dashes and gaps of length r.\n"
        "Dashing[{}]\n\tSolid lines. The lengths may also be Tiny, Small, "
        "Medium or Large; Dashed, Dotted and DotDashed are shorthands.");
    register_inert("AbsoluteDashing",
        "AbsoluteDashing[{d1, d2, ...}]\n\tA style directive: like Dashing "
        "but with segment lengths in printer's points.");
    register_inert("AbsolutePointSize",
        "AbsolutePointSize[d]\n\tA style directive: draws subsequent points "
        "with diameter d printer's points.");
    register_inert("Directive",
        "Directive[g1, g2, ...]\n\tA single graphics directive combining the "
        "directives gi, e.g. PlotStyle -> Directive[Red, Dashed, Thick].");
    register_inert("Tiny",   "Tiny\n\tThe smallest named size, as in Thickness[Tiny] or PointSize[Tiny].");
    register_inert("Small",  "Small\n\tA small named size, as in Dashing[{Small, Small}] or PointSize[Small].");
    register_inert("Medium", "Medium\n\tA medium named size, as in Thickness[Medium] or PointSize[Medium].");
    register_inert("Large",  "Large\n\tA large named size, as in Thickness[Large] or PointSize[Large].");
    register_directive("Dashed", dashing2(SYM_Small, SYM_Small, NULL, NULL),
        "Dashed\n\tA graphics directive for dashed lines: Dashing[{Small, Small}].");
    register_directive("Dotted", dashing2(NULL, SYM_Small, NULL, NULL),
        "Dotted\n\tA graphics directive for dotted lines: Dashing[{0, Small}].");
    register_directive("DotDashed", dashing2(NULL, SYM_Small, SYM_Small, SYM_Small),
        "DotDashed\n\tA graphics directive for dot-dashed lines: "
        "Dashing[{0, Small, Small, Small}].");
    register_directive("Thick", sized(SYM_Thickness, SYM_Large),
        "Thick\n\tA graphics directive for thick lines: Thickness[Large].");
    register_directive("Thin", sized(SYM_Thickness, SYM_Tiny),
        "Thin\n\tA graphics directive for thin lines: Thickness[Tiny].");

    /* Named colour constants -> RGBColor[...]/GrayLevel[...] literals.
     * Black/White/Gray and the grey LightGray use GrayLevel; the rest use
     * RGBColor, matching Mathematica's own InputForm values. */
    register_color("Black",        gray_color(0));
    register_color("White",        gray_color(1));
    register_color("Gray",         gray_color(0.5));
    register_color("Red",          rgb_color(1, 0, 0));
    register_color("Green",        rgb_color(0, 1, 0));
    register_color("Blue",         rgb_color(0, 0, 1));
    register_color("Cyan",         rgb_color(0, 1, 1));
    register_color("Magenta",      rgb_color(1, 0, 1));
    register_color("Yellow",       rgb_color(1, 1, 0));
    register_color("Brown",        rgb_color(0.6, 0.4, 0.2));
    register_color("Orange",       rgb_color(1, 0.5, 0));
    register_color("Pink",         rgb_color(1, 0.5, 0.5));
    register_color("Purple",       rgb_color(0.5, 0, 0.5));
    register_color("LightRed",     rgb_color(1, 0.85, 0.85));
    register_color("LightGreen",   rgb_color(0.88, 1, 0.88));
    register_color("LightBlue",    rgb_color(0.87, 0.94, 1));
    register_color("LightGray",    gray_color(0.85));
    register_color("LightCyan",    rgb_color(0.9, 1, 1));
    register_color("LightMagenta", rgb_color(1, 0.9, 1));
    register_color("LightYellow",  rgb_color(1, 1, 0.85));
    register_color("LightBrown",   rgb_color(0.94, 0.91, 0.88));
    register_color("LightOrange",  rgb_color(1, 0.9, 0.8));
    register_color("LightPink",    rgb_color(1, 0.925, 0.925));
    register_color("LightPurple",  rgb_color(0.94, 0.88, 0.94));

    /* Lighter/Darker: colour blends toward White/Black (issue #194). */
    symtab_add_builtin("Lighter", builtin_lighter);
    symtab_get_def("Lighter")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Lighter",
        "Lighter[color]\n\tA lighter version of color: Lighter[color, 1/3].\n"
        "Lighter[color, f]\n\tcolor blended a fraction f (0 <= f <= 1) of the way to White, "
        "in the colour's own space: RGBColor, GrayLevel, CMYKColor or Hue (whose hue is kept). "
        "Opacity is carried through; exact input gives exact output. A list of colours is "
        "mapped over.");
    symtab_add_builtin("Darker", builtin_darker);
    symtab_get_def("Darker")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Darker",
        "Darker[color]\n\tA darker version of color: Darker[color, 1/3].\n"
        "Darker[color, f]\n\tcolor blended a fraction f (0 <= f <= 1) of the way to Black, "
        "in the colour's own space: RGBColor, GrayLevel, CMYKColor or Hue (whose hue and "
        "saturation are kept). Opacity is carried through; exact input gives exact output. "
        "A list of colours is mapped over.");
    register_inert("PointSize",
        "PointSize[d]\n\tA style directive: draws subsequent points as dots "
        "whose diameter is d times the plot width. PointSize[Tiny|Small|"
        "Medium|Large] gives fixed sizes.");

    register_inert("Graphics",
        "Graphics[primitives, opts...]\n\tA symbolic 2D graphics object. "
        "primitives is a (possibly nested) list of graphics primitives and "
        "style directives. Rendered on demand by Show[]. Prints as "
        "-Graphics-.");
    register_inert("Graphics3D",
        "Graphics3D[primitives, opts...]\n\tA symbolic 3D graphics object, "
        "as built by Plot3D[]. primitives is a (possibly nested) list of "
        "the same primitives Graphics[] uses (Polygon, Line, color "
        "directives, ...) but with 3-coordinate {x,y,z} points instead of "
        "2-coordinate {x,y}. Rendered on demand by Show[] in an orbit-"
        "camera window: drag to rotate, scroll to zoom, right-drag to pan, "
        "R to reset, S to save a screenshot. Prints as -Graphics3D-.");

    /* Internal: Plot embeds $PlotResample[var, {bodies}, {opts...}] inside
     * the Graphics it returns so the renderer can re-sample on zoom. HoldAll
     * keeps the bodies and held option values unevaluated through the
     * Graphics re-evaluation. */
    symtab_get_def("$PlotResample")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("$PlotResample",
        "$PlotResample[var, {f...}, {plotPoints, maxRecursion, maxPlotPoints, "
        "mesh, regionFunction, exclusions, colorFunction, "
        "colorFunctionScaling, filling, fillingStyle}]\n"
        "\tInternal Plot metadata used by the renderer to re-sample curves "
        "at the current zoom. Not intended for direct use.");

    /* Internal: Plot embeds $PlotLegendData[{color,label}, ...] when
     * PlotLegends is given, so the renderer's draw_legend() can show a
     * legend box matching each curve's actual drawn colour. */
    symtab_get_def("$PlotLegendData")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("$PlotLegendData",
        "$PlotLegendData[{color1, label1}, ...]\n"
        "\tInternal Plot metadata read by the renderer to draw a legend box. "
        "Not intended for direct use.");

    /* Internal: StreamPlot embeds $StreamColorBar[spd_min, spd_max] when
     * PlotLegends -> Automatic is set and speed-based coloring is active.
     * The renderer draws a vertical gradient color scale bar from spd_min
     * (dark blue-purple) to spd_max (bright yellow). */
    symtab_get_def("$StreamColorBar")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("$StreamColorBar",
        "$StreamColorBar[speed_min, speed_max]\n"
        "\tInternal StreamPlot metadata. Instructs the renderer to draw a "
        "vertical speed color scale bar (dark blue = slow, yellow = fast). "
        "Not intended for direct use.");

    symtab_add_builtin("Show", builtin_show);
    symtab_get_def("Show")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Show",
        "Show[graphics, opts...]\n\tDisplays graphics (a Graphics[...] "
        "object) and returns it, with the options opts overriding its own.\n"
        "Show[g1, g2, ..., opts...]\n\tCombines several graphics (Plot, "
        "ListPlot, Graphics, ... outputs) into one: their primitives are "
        "overlaid, each in its own style scope; options come from g1 unless "
        "given in opts; the plot range is the union of the inputs' ranges.\n"
        "Show[{g1, g2, ...}, opts...]\n\tThe same, for a list of graphics.");

    /* PlotRange[g], AbsoluteOptions and the layout heads read finished
     * graphics through the shared option layer (graphics_layout.c). */
    symtab_add_builtin("PlotRange", builtin_plotrange_of);
    symtab_get_def("PlotRange")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("PlotRange",
        "PlotRange\n\tA graphics option giving the range of coordinates drawn: Automatic, All, "
        "Full, s ({-s, s}; on a plot's dependent axis only), {min, max} (the last axis), or "
        "{{xmin, xmax}, {ymin, ymax}[, {zmin, zmax}]} with any axis Automatic/All/Full.\n"
        "PlotRange[g]\n\tThe range the Graphics or Graphics3D g is drawn over, every axis "
        "resolved to explicit numbers.");

    symtab_add_builtin("AbsoluteOptions", builtin_absoluteoptions);
    symtab_get_def("AbsoluteOptions")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("AbsoluteOptions",
        "AbsoluteOptions[expr]\n\tThe options of expr with their actual values: for a Graphics "
        "or Graphics3D, PlotRange is the range actually drawn (Automatic resolved).\n"
        "AbsoluteOptions[expr, name] / AbsoluteOptions[expr, {names...}]\n\tOnly the options "
        "named.");

    symtab_add_builtin("GraphicsRow", builtin_graphicsrow);
    symtab_get_def("GraphicsRow")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("GraphicsRow",
        "GraphicsRow[{g1, g2, ...}, opts...]\n\tA Graphics with the graphics gi side by side, "
        "each scaled into its own cell (shaped by its AspectRatio); Null or None leaves a cell "
        "empty. The options are those of the combined Graphics, so Show can redisplay and "
        "restyle it.");
    symtab_add_builtin("GraphicsColumn", builtin_graphicscolumn);
    symtab_get_def("GraphicsColumn")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("GraphicsColumn",
        "GraphicsColumn[{g1, g2, ...}, opts...]\n\tA Graphics with the graphics gi stacked "
        "top to bottom, each in its own cell; see GraphicsRow.");
    symtab_add_builtin("GraphicsGrid", builtin_graphicsgrid);
    symtab_get_def("GraphicsGrid")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("GraphicsGrid",
        "GraphicsGrid[{{g11, g12, ...}, ...}, opts...]\n\tA Graphics with the graphics gij "
        "laid out in a grid, each in its own cell (a row is as tall as its tallest cell); "
        "Null or None leaves a cell empty. Show accepts the result like any Graphics.");
    symtab_add_builtin("GraphicsArray", builtin_graphicsarray);
    symtab_get_def("GraphicsArray")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("GraphicsArray",
        "GraphicsArray[{g1, g2, ...}] / GraphicsArray[{{g11, ...}, ...}]\n\tObsolete: "
        "GraphicsRow for a list and GraphicsGrid for a matrix (with GraphicsArray::obs).");

    /* ListPlot's data must evaluate (ListPlot[Range[10]] / Table[...]), so —
     * unlike Plot — it is a plain protected builtin, not HoldAll. The option
     * keywords below are inert so they print and ?-document, but carry no
     * value of their own. */
    register_inert("Joined",
        "Joined\n\tA ListPlot option: True connects the points with a line "
        "instead of drawing markers (default False).");
    register_inert("DataRange",
        "DataRange\n\tA ListPlot option: the x-range {xmin, xmax} to assume "
        "for a list of heights (default Automatic = 1 to n). DataRange -> All "
        "reads a flat list of pairs as several height datasets.");
    register_inert("PlotMarkers",
        "PlotMarkers\n\tA ListPlot option naming the markers used for points "
        "(default None). Currently accepted but rendered with the default "
        "marker.");

    symtab_add_builtin("DiscretePlot", builtin_discreteplot);
    symtab_get_def("DiscretePlot")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("DiscretePlot",
        "DiscretePlot[f, {n, nmin, nmax, dn}, opts...]\n\tPlots f at discrete values of n. "
        "The step and lower bound default to 1. An explicit list {n, {x1, x2, ...}} "
        "gives the sample positions. A list of functions gives several series. "
        "Filling -> None removes the stems and Joined -> True connects adjacent samples. "
        "DiscretePlot[f] and DiscretePlot[f, n] (with or without options) choose the integer "
        "range with DiscretePlot`EstimatePlotRange.");

    symtab_add_builtin("ListPlot", builtin_listplot);
    symtab_get_def("ListPlot")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("ListPlot",
        "ListPlot[{y1, ..., yn}, opts...]\n\tPlots the values as points "
        "{i, yi} (a scatter/point plot). ListPlot[{{x1,y1}, ...}] plots the "
        "given coordinate pairs; ListPlot[{data1, data2, ...}] overlays each "
        "dataset in a distinct palette colour. Returns a Graphics[...] object. "
        "Options: Joined (connect points; default False), DataRange (x-range "
        "for heights), Filling (Axis/Bottom/Top/a number — draws stems), "
        "FillingStyle, PlotMarkers, PlotStyle, PlotLegends, and the Graphics "
        "options PlotRange, Axes (default True), AspectRatio (default "
        "1/GoldenRatio), Frame, AxesLabel, GridLines, ImageSize, Background, "
        "PlotLabel, Prolog, Epilog.");

    symtab_add_builtin("Plot", builtin_plot);
    symtab_get_def("Plot")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("Plot",
        "Plot[f, {x, xmin, xmax}, opts...]\n\tAdaptively samples f over "
        "[xmin, xmax], displays the resulting curve in an interactive "
        "window, and returns it as a Graphics[...] object. A list of "
        "functions Plot[{f1, f2, ...}, {x, xmin, xmax}] draws each on the "
        "same axes in a distinct palette colour. Options: "
        "PlotPoints (initial sample count, default 50), MaxRecursion "
        "(adaptive refinement depth, default 6), MaxPlotPoints (overall "
        "point cap, default Infinity), Mesh (All overlays the evaluation "
        "points as dots; default None), PlotRange, PlotRangePadding, "
        "AspectRatio, PlotStyle, Axes, AxesLabel, AxesOrigin, AxesStyle, "
        "TicksStyle, LabelStyle, Frame, FrameLabel, FrameStyle, FrameTicks, "
        "RotateLabel, GridLines, GridLinesStyle, Prolog, Epilog, PlotLabel, "
        "Background, ImageSize, ColorFunction (a function, or named ramp: "
        "\"Rainbow\"/\"CoolTones\"/\"WarmTones\"/\"Greyscale\"/\"Temperature\"), "
        "ColorFunctionScaling (default True), Filling (Axis/Bottom/Top/a "
        "number), FillingStyle, PlotLegends (Automatic/\"Expressions\"/an "
        "explicit list), RegionFunction, Exclusions. Plot[f], Plot[f, x] (and "
        "with options) choose the range automatically with "
        "Plot`EstimatePlotRange.");

    symtab_add_builtin("ParametricPlot", builtin_parametricplot);
    symtab_get_def("ParametricPlot")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("ParametricPlot",
        "ParametricPlot[{fx, fy}, {t, tmin, tmax}, opts...]\n"
        "\tAdaptively samples the parametric curve (fx(t), fy(t)) over "
        "[tmin, tmax] and returns a Graphics[...] object (auto-displayed). "
        "The body may be any expression that evaluates to a 2-element {x,y} "
        "list (not just a literal {fx,fy}). Multiple curves: "
        "ParametricPlot[{{fx1,fy1}, ...}, {t,...}]. Two-iterator (filled "
        "region) form: ParametricPlot[body, {t,...}, {r,...}] samples a "
        "PlotPoints x PlotPoints grid and emits Polygon[] quads. "
        "Default AspectRatio -> 1 (both axes equally important). "
        "Options: PlotPoints (default 50 for curves, 75 for the two-iterator "
        "region form), MaxRecursion (default 6), "
        "MaxPlotPoints, Mesh (All: dots for curves, grid lines for regions; "
        "n: n points equally spaced in t along a curve), "
        "PlotLegends (Automatic/\"Expressions\"/{labels...}: draws a legend), "
        "ColorFunction (\"Rainbow\", or f[x, y, t] for a curve / f[t, r] for a "
        "region, each argument scaled to [0, 1]), ColorFunctionScaling "
        "(default True), RegionFunction (f[x,y] mask), PlotStyle, "
        "AspectRatio, Axes, PlotRange, PlotRangePadding, AxesLabel, "
        "AxesOrigin, Frame, FrameLabel, GridLines, Prolog, Epilog, "
        "PlotLabel, Background, ImageSize (all passed through to Graphics). "
        "ParametricPlot[{fx, fy}], ParametricPlot[{fx, fy}, t] and "
        "ParametricPlot[{fx, fy}, u, v] (with or without options) choose the "
        "parameter ranges with ParametricPlot`EstimatePlotRange (one closing "
        "period of a closed curve).");

    symtab_add_builtin("ParametricPlot3D", builtin_parametricplot3d);
    symtab_get_def("ParametricPlot3D")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("ParametricPlot3D",
        "ParametricPlot3D[{fx, fy, fz}, {t, tmin, tmax}, opts...]\n"
        "\tAdaptively samples the parametric 3D space curve (fx(t), fy(t), fz(t)) "
        "over [tmin, tmax] and returns a Graphics3D[...] object (auto-displayed in "
        "an orbit-camera window). The body may be any expression that evaluates to "
        "a 3-element {x,y,z} list. Multiple curves: "
        "ParametricPlot3D[{{fx1,fy1,fz1}, ...}, {t,...}]. ParametricPlot3D[{fx, fy, fz}], "
        "[{fx, fy, fz}, t] and [{fx, fy, fz}, u, v] (with or without options) choose the "
        "parameter ranges with ParametricPlot3D`EstimatePlotRange.\n"
        "ParametricPlot3D[{fx, fy, fz}, {t, tmin, tmax}, {u, umin, umax}, opts...]\n"
        "\tTwo-iterator form: samples a PlotPoints x PlotPoints grid of (t,u) "
        "pairs, maps each to {x,y,z}, and emits Polygon[] quads — a parametric "
        "3D surface patch. Options: "
        "PlotPoints (initial sample count/grid size, default 25), "
        "MaxRecursion (adaptive refinement depth for curves, default 6), "
        "MaxPlotPoints (overall point cap, default Infinity), "
        "Mesh (All/True: overlays sample dots for curves or grid lines for "
        "surfaces; default None), "
        "PlotLegends (Automatic/\"Expressions\"/{labels...}), "
        "ColorFunction (\"Rainbow\" or f[x,y,z] receiving scaled spatial coords, "
        "or f[x,z] / f[z] for height-based coloring), "
        "ColorFunctionScaling (default True), "
        "RegionFunction (f[x,y,z] mask; falls back to f[x,y] forms), "
        "PlotStyle, Axes, PlotRange, AxesLabel, PlotLabel, Background, ImageSize "
        "(all passed through to Graphics3D). "
        "Lighting -> None disables shading (flat colors); default is Automatic "
        "(Lambertian shading, same as Plot3D).");

    symtab_add_builtin("RevolutionPlot3D", builtin_revolutionplot3d);
    symtab_get_def("RevolutionPlot3D")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("RevolutionPlot3D",
        "RevolutionPlot3D[f, {t, tmin, tmax}]\n"
        "\tRevolve {t, 0, f} about the z axis through a full turn. A pair gives {x, z}, "
        "a triple gives {x, y, z}. A list of profiles draws several surfaces.\n"
        "RevolutionPlot3D[f, {t, tmin, tmax}, {p, pmin, pmax}]\n"
        "\tUse the given angle range in radians. RevolutionAxis accepts \"X\", \"Y\", \"Z\" "
        "or a nonzero direction vector. Other options as for ParametricPlot3D.\n"
        "RevolutionPlot3D[f], RevolutionPlot3D[f, t] (with or without options)\n"
        "\tChoose the profile range with RevolutionPlot3D`EstimatePlotRange.");
    symtab_get_def("RevolutionAxis")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("RevolutionAxis",
        "RevolutionAxis\n\tAxis through the origin for RevolutionPlot3D. Default {0, 0, 1}.");

    symtab_add_builtin("SphericalPlot3D", builtin_sphericalplot3d);
    symtab_get_def("SphericalPlot3D")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("SphericalPlot3D",
        "SphericalPlot3D[r, {t, tmin, tmax}, {p, pmin, pmax}]\n"
        "\tPlot radius r at polar angle t from +z and azimuth p from +x toward +y. "
        "A list of radii gives several surfaces in one Graphics3D. "
        "Options and sampling as for ParametricPlot3D.\n"
        "SphericalPlot3D[r], SphericalPlot3D[r, t, p] (with or without options)\n"
        "\tUse the canonical ranges {t, 0, Pi}, {p, 0, 2 Pi} (SphericalPlot3D`EstimatePlotRange).");

    /* Lighting is an inert option keyword recognised by the renderer. */
    symtab_get_def("Lighting")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Lighting",
        "Lighting\n\tA Graphics3D / Plot3D / ParametricPlot3D option controlling "
        "surface shading. Lighting -> Automatic (default): per-face Lambertian "
        "(flat) shading with a fixed directional light; ambient 0.3, diffuse 0.7. "
        "Lighting -> None (or False): disables shading and draws surfaces in their "
        "raw PlotStyle/ColorFunction color.");

    symtab_add_builtin("RegionPlot", builtin_regionplot);
    symtab_get_def("RegionPlot")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    register_inert("BoundaryStyle",
        "BoundaryStyle\n\tStyle of the boundary of a plotted region. None suppresses it.");
    symtab_set_docstring("RegionPlot",
        "RegionPlot[pred, {x, xmin, xmax}, {y, ymin, ymax}, opts...]\n\t"
        "Draws the part of a rectangle where pred is True. A list of predicates "
        "overlays multiple regions in one Graphics. PlotStyle sets the fill, "
        "BoundaryStyle the outline. PlotPoints sets the sampling grid and "
        "MaxRecursion limits refinement of crossings. RegionPlot[pred] and "
        "RegionPlot[pred, x, y] (with or without options) choose both ranges with "
        "RegionPlot`EstimatePlotRange.");

    symtab_add_builtin("ContourPlot", builtin_contourplot);
    symtab_get_def("ContourPlot")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("ContourPlot",
        "ContourPlot[f, {x, xmin, xmax}, {y, ymin, ymax}, opts...]\n"
        "\tGenerates iso-contour lines of f(x,y) using the marching squares algorithm\n"
        "\tand returns a Graphics[...] object (auto-displayed). ContourPlot is HoldAll:\n"
        "\tf is held unevaluated until x and y are bound to numeric values.\n"
        "ContourPlot[f], ContourPlot[f, x, y] (also lhs == rhs and lists, with or\n"
        "\twithout options) choose both ranges with ContourPlot`EstimatePlotRange.\n"
        "\n"
        "\tOptions:\n"
        "\t  Contours         - Integer n (n evenly spaced auto levels, default 10), or\n"
        "\t                     {c1, c2, ...} (explicit contour values).\n"
        "\t  ContourStyle     - Style directive(s) for the contour lines. A single\n"
        "\t                     directive is applied to all levels; a List cycles through\n"
        "\t                     the levels. Automatic (default) colours by height.\n"
        "\t                     None/False suppresses lines (leaves only shading).\n"
        "\t  ContourLabels    - True: draw the z value at the midpoint of each level's\n"
        "\t                     first visible segment. Default False.\n"
        "\t  ContourShading   - True: fill each grid cell by its z value (via\n"
        "\t                     ColorFunction or the built-in thermal gradient).\n"
        "\t                     False/None: lines only. Automatic (default): shade when\n"
        "\t                     ColorFunction is set, otherwise lines only.\n"
        "\t  ColorFunction    - A function f[t] → color (t in [0,1] after scaling), or\n"
        "\t                     a named ramp string: \"Rainbow\", \"Temperature\",\n"
        "\t                     \"CoolTones\", \"WarmTones\", \"Greyscale\".\n"
        "\t                     Applied to shading and auto line colors.\n"
        "\t  ColorFunctionScaling - True (default): normalise z to [0,1] before calling\n"
        "\t                         ColorFunction. False: pass raw z.\n"
        "\t  PlotPoints       - Grid resolution per axis (default 75; increase for\n"
        "\t                     smoother contours).\n"
        "\t  RegionFunction   - f[x,y] mask: cells where the function is False are\n"
        "\t                     skipped (neither shaded nor contoured).\n"
        "\t  Standard Graphics options (Axes, AspectRatio, Frame, PlotRange,\n"
        "\t  AxesLabel, GridLines, ImageSize, Background, PlotLabel, Prolog,\n"
        "\t  Epilog, ...) pass through to the Graphics[...] result.");

    /* ContourStyle, Contours, ContourLabels, ContourShading are inert option
     * keywords that print and ?-document but carry no value of their own. */
    symtab_get_def("Contours")->attributes     |= ATTR_PROTECTED;
    symtab_set_docstring("Contours",
        "Contours\n\tContourPlot option: integer count of auto-levels or explicit "
        "list of contour values.");
    symtab_get_def("ContourStyle")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("ContourStyle",
        "ContourStyle\n\tContourPlot option: style directive(s) for contour lines. "
        "A list cycles through the levels; Automatic colours by height; None suppresses lines.");
    symtab_get_def("ContourLabels")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("ContourLabels",
        "ContourLabels\n\tContourPlot option: True draws z-value text labels at the "
        "first visible point of each contour level. Default False.");
    symtab_get_def("ContourShading")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("ContourShading",
        "ContourShading\n\tContourPlot option: True/False/Automatic — fills cells "
        "by z value using ColorFunction or the built-in blue-cyan-yellow-red thermal "
        "ramp. Automatic enables shading only when ColorFunction is set.");

    symtab_add_builtin("PolarPlot", builtin_polarplot);
    symtab_get_def("PolarPlot")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("PolarPlot",
        "PolarPlot[r, {theta, tmin, tmax}, opts...]\n"
        "\tPlots the polar curve r(theta) by converting to Cartesian\n"
        "\tcoordinates {r*Cos[theta], r*Sin[theta]} and sampling adaptively\n"
        "\tover [tmin, tmax]. Returns a Graphics[...] object (auto-displayed).\n"
        "PolarPlot[{r1, r2, ...}, {theta, tmin, tmax}, opts...]\n"
        "\tMultiple polar curves in distinct palette colours.\n"
        "PolarPlot[r], PolarPlot[r, theta] (with or without options)\n"
        "\tchoose the angle range with PolarPlot`EstimatePlotRange (one closing\n"
        "\tangle of a closed curve: Cos[3 theta] over {0, Pi}).\n"
        "\n"
        "\tNegative r values are plotted in the opposite direction (standard\n"
        "\tpolar convention). Default AspectRatio -> 1 (equal axes).\n"
        "\n"
        "\tOptions (same as ParametricPlot):\n"
        "\t  PlotPoints          - initial sample count per curve (default 75)\n"
        "\t  MaxRecursion        - adaptive refinement depth (default 6)\n"
        "\t  MaxPlotPoints       - total point cap (default Infinity)\n"
        "\t  Mesh                - All/True: overlay evaluation dots; None (default)\n"
        "\t  ColorFunction       - f[t] or \"Rainbow\" (sweeps scaled theta)\n"
        "\t  ColorFunctionScaling - True (default): normalise theta to [0,1]\n"
        "\t  RegionFunction      - f[x,y] mask\n"
        "\t  PlotStyle           - color/style directive(s)\n"
        "\t  PlotLegends         - Automatic / \"Expressions\" / label list\n"
        "\t  PolarAxes           - option keyword (accepted; polar grid overlay\n"
        "\t                        not yet rendered)\n"
        "\t  Standard Graphics options (AspectRatio, Axes, PlotRange,\n"
        "\t  AxesLabel, Frame, GridLines, PlotLabel, Background, ImageSize,\n"
        "\t  Prolog, Epilog) pass through to the Graphics[...] result.");

    /* PolarAxes is an inert option keyword -- recognised and documented but
     * actual polar grid overlay is not yet rendered. */
    symtab_get_def("PolarAxes")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("PolarAxes",
        "PolarAxes\n\tPolarPlot option: True requests a polar grid overlay\n"
        "\t(radial circles + angle labels). Currently accepted but not yet\n"
        "\trendered; Cartesian axes are drawn instead.");

    symtab_add_builtin("DensityPlot", builtin_densityplot);
    symtab_get_def("DensityPlot")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("DensityPlot",
        "DensityPlot[f, {x, xmin, xmax}, {y, ymin, ymax}, opts...]\n"
        "\tRenders f(x,y) as a heatmap: each grid cell is coloured by its\n"
        "\tfunction value via ColorFunction (default: thermal blue→yellow ramp).\n"
        "\tDensityPlot is HoldAll: f is held unevaluated until x and y are\n"
        "\tbound to numeric values. Returns a Graphics[...] object.\n"
        "\tDensityPlot[f], DensityPlot[f, x, y] (and with options) choose the\n"
        "\tranges with DensityPlot`EstimatePlotRange.\n"
        "\n"
        "\tOptions:\n"
        "\t  PlotPoints          grid resolution per axis (default 50)\n"
        "\t  ColorFunction       named ramp string or f[t]→color (t in [0,1]).\n"
        "\t                      Ramps: \"Rainbow\", \"CoolTones\", \"WarmTones\",\n"
        "\t                      \"Greyscale\", \"Temperature\" (all keyed to\n"
        "\t                      normalised z value, t∈[0,1])\n"
        "\t  ColorFunctionScaling True (default): normalise z to [0,1] before\n"
        "\t                       calling ColorFunction; False: pass raw z\n"
        "\t  RegionFunction      f[x,y] mask; excluded cells are not drawn\n"
        "\t  PlotLegends         Automatic: attach a vertical color scale bar\n"
        "\t  Standard Graphics options (Axes, AspectRatio→1, Frame, PlotRange,\n"
        "\t  AxesLabel, GridLines, ImageSize, Background, PlotLabel, …) pass\n"
        "\t  through to the Graphics[...] result.");

    symtab_add_builtin("ArrayPlot", builtin_arrayplot);
    symtab_get_def("ArrayPlot")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("ArrayPlot",
        "ArrayPlot[array, opts...]\n"
        "\tRenders a 2D array (nested List or NDArray) as a grid of coloured\n"
        "\tcells, one per array entry -- a discrete heatmap with no\n"
        "\tinterpolation between cells. Row 1 of array is drawn at the top,\n"
        "\tcolumn 1 at the left. Not HoldAll: array is an ordinary evaluated\n"
        "\texpression. Returns a Graphics[...] object (auto-displayed).\n"
        "\n"
        "\tArrayPlot[colorArray, opts...]\n"
        "\tIf a cell is already a colour literal (RGBColor/GrayLevel/Hue/\n"
        "\tCMYKColor), it paints that colour directly instead of one derived\n"
        "\tfrom ColorFunction -- ArrayPlot doubles as a raw pixel-grid\n"
        "\trenderer, e.g. ArrayPlot[{{Red, Blue}, {Blue, Red}}]. Numeric and\n"
        "\tcolour cells freely mix within the same array: ArrayPlot[{{1, 0,\n"
        "\tPink}, {0, 1, Red}}] calls out two cells explicitly while the rest\n"
        "\tstill follow the normal heatmap.\n"
        "\n"
        "\tOptions:\n"
        "\t  ColorFunction        named ramp string or f[t]->color (t in [0,1]).\n"
        "\t                      Ramps: \"Greyscale\" (default: white low, black\n"
        "\t                      high -- matches Mathematica's ArrayPlot),\n"
        "\t                      \"Rainbow\", \"Temperature\", \"CoolTones\",\n"
        "\t                      \"WarmTones\", all keyed to the normalised entry\n"
        "\t                      value. Only applies to numeric cells.\n"
        "\t  ColorFunctionScaling True (default): normalise entries to [0,1]\n"
        "\t                       before calling ColorFunction; False: raw value\n"
        "\t  ColorRules           {v1 -> c1, v2 -> c2, ...} (or a single v -> c):\n"
        "\t                      an explicit colour for numeric cells whose value\n"
        "\t                      exactly equals v, checked before ColorFunction.\n"
        "\t                      Cells matching no rule still get the normal\n"
        "\t                      scaled ColorFunction colour.\n"
        "\t  Mesh                 All/True: draw grey grid lines between cells;\n"
        "\t                      None (default): no lines\n"
        "\t  PlotLegends          Automatic: attach a vertical colour scale bar\n"
        "\t                      (only when at least one cell is numeric)\n"
        "\t  Standard Graphics options (Axes, AspectRatio -> rows/cols by\n"
        "\t  default, Frame, PlotRange, ImageSize, Background, PlotLabel, ...)\n"
        "\t  pass through to the Graphics[...] result.\n"
        "\n"
        "\tExamples:\n"
        "\t  ArrayPlot[{{1, 0, 1}, {0, 1, 0}, {1, 0, 1}}]\n"
        "\t  ArrayPlot[RandomReal[1, {20, 20}], ColorFunction -> \"Rainbow\"]\n"
        "\t  ArrayPlot[Table[Mod[i + j, 2], {i, 10}, {j, 10}], Mesh -> All]\n"
        "\t  ArrayPlot[{{1, 0}, {0, 1}}, ColorRules -> {1 -> Pink, 0 -> Yellow}]\n"
        "\t  ArrayPlot[{{1, 0, 0, Pink}, {1, 1, 0, Pink}, {1, 0, 1, Red}}]");

    symtab_add_builtin("ComplexPlot", builtin_complexplot);
    symtab_get_def("ComplexPlot")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("ComplexPlot",
        "ComplexPlot[f, {z, zmin, zmax}, opts...]\n"
        "\tDomain-colouring plot of the complex function f over the rectangular\n"
        "\tregion in the complex plane with corners zmin and zmax.  z is bound\n"
        "\tto Complex[x, y] at each grid point; f must return a complex or real\n"
        "\tnumber.  Each cell's hue encodes Arg(f(z)) on the cyclic \"Cyclic\"\n"
        "\tramp, and |f(z)| sets an HSL lightness: zeros fade to black, poles to\n"
        "\twhite.  ComplexPlot is HoldAll: f and the iterator spec are held\n"
        "\tunevaluated until z is given a numeric complex value.\n"
        "\tComplexPlot[f] and ComplexPlot[f, z] (with or without options) choose\n"
        "\tthe rectangle with ComplexPlot`EstimatePlotRange.\n"
        "\n"
        "\tOptions:\n"
        "\t  PlotPoints          grid resolution per axis (default 400)\n"
        "\t  ColorFunction       a named ramp string, or a function of the eight\n"
        "\t                      Mathematica arguments Re[z], Im[z], Abs[z],\n"
        "\t                      Arg[z], Re[f], Im[f], Abs[f], Arg[f] (so #8 is\n"
        "\t                      the phase of the value).  Named ramps:\n"
        "\t                      \"PhaseRings\" (hue=phase, brightness=log|w|\n"
        "\t                      rings — highlights poles and zeros), \"Cyclic\",\n"
        "\t                      \"Rainbow\", \"CoolTones\", \"WarmTones\",\n"
        "\t                      \"Greyscale\", \"Temperature\"\n"
        "\t  ColorFunctionScaling True (default): scale each of the eight\n"
        "\t                       arguments to [0,1] across the sampled domain\n"
        "\t                       before calling a custom ColorFunction\n"
        "\t  RegionFunction      f[x,y] mask; excluded cells are not drawn\n"
        "\t  PlotLegends         Automatic / True: attach a vertical phase color\n"
        "\t                      scale bar (thermal ramp, -π at bottom, π at top)\n"
        "\t  Standard Graphics options (Axes, AspectRatio→1, Frame, PlotRange,\n"
        "\t  AxesLabel, GridLines, ImageSize, Background, PlotLabel, …) pass\n"
        "\t  through to the Graphics[...] result.\n"
        "\n"
        "\tExamples:\n"
        "\t  ComplexPlot[z^2, {z, -2-2I, 2+2I}]\n"
        "\t  ComplexPlot[Sin[z], {z, -Pi-Pi*I, Pi+Pi*I}]\n"
        "\t  ComplexPlot[1/(z^2+1), {z, -2-2I, 2+2I}, PlotPoints->80]\n"
        "\t  ComplexPlot[(z^2+1)/(z^2-1), {z, -2-2I, 2+2I}, PlotLegends->Automatic]");

    symtab_add_builtin("ComplexPlot3D", builtin_complexplot3d);
    symtab_get_def("ComplexPlot3D")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("ComplexPlot3D",
        "ComplexPlot3D[f, {z, zmin, zmax}, opts...]\n"
        "ComplexPlot3D[{f1, f2, ...}, ...] overlays one surface per function.\n"
        "\tThree-dimensional surface plot of a complex function: height = |f(z)|,\n"
        "\tcolour = Arg(f(z)) on the cyclic \"Cyclic\" phase ramp.\n"
        "\tz is bound to Complex[x, y] at each grid point; the result is a\n"
        "\tGraphics3D[...] object rendered in an orbit-camera window, with\n"
        "\tBoxRatios -> {1, 1, 0.4} (as Plot3D) unless BoxRatios is given.\n"
        "\tThe automatic vertical range is Plot3D's: the full extent of |f|,\n"
        "\ttrimmed only at a spike that runs away (a pole, an essential\n"
        "\tsingularity), where the surface leaves through the top of the box.\n"
        "\tComplexPlot3D is HoldAll.  ComplexPlot3D[f] and ComplexPlot3D[f, z]\n"
        "\t(with or without options) choose the rectangle with\n"
        "\tComplexPlot3D`EstimatePlotRange.\n"
        "\n"
        "\tOptions:\n"
        "\t  PlotPoints          grid resolution per axis (default 200)\n"
        "\t  ColorFunction       a named ramp string, or a function of the eight\n"
        "\t                      arguments Re[z], Im[z], Abs[z], Arg[z], Re[f],\n"
        "\t                      Im[f], Abs[f], Arg[f] (see ComplexPlot);\n"
        "\t                      \"PhaseRings\" recommended\n"
        "\t  ColorFunctionScaling True (default): scale the eight args to [0,1]\n"
        "\t  RegionFunction      f[x,y] mask\n"
        "\t  PlotRange           Automatic (above); All or an explicit range\n"
        "\t                      shows the true heights\n"
        "\t  PlotLegends         Automatic / True: attach a vertical phase color\n"
        "\t                      scale bar (-π at bottom, π at top)\n"
        "\t  Lighting -> None    disables Lambertian shading (recommended for\n"
        "\t                      accurate phase colours; default Automatic)\n"
        "\t  Standard Graphics3D options pass through to the result.\n"
        "\n"
        "\tExamples:\n"
        "\t  ComplexPlot3D[z^2, {z, -2-2I, 2+2I}]\n"
        "\t  ComplexPlot3D[Sin[z], {z, -2-2I, 2+2I}, Lighting->None]\n"
        "\t  ComplexPlot3D[1/z, {z, -2-2I, 2+2I}, PlotLegends->Automatic, Lighting->None]");

    symtab_add_builtin("BarChart", builtin_barchart);
    symtab_get_def("BarChart")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("BarChart",
        "BarChart[{v1, v2, ..., vn}, opts...]\n"
        "\tDraws a vertical bar chart: n bars at x = 1..n with heights v1..vn.\n"
        "BarChart[{{v1,...}, {w1,...}, ...}, opts...]\n"
        "\tMultiple grouped datasets, each in a distinct palette colour.\n"
        "\n"
        "\tOptions:\n"
        "\t  ChartStyle    color/style list cycling through bars (default: palette)\n"
        "\t  ChartLabels   list of x-axis tick labels\n"
        "\t  BarSpacing    gap fraction of bar width (default 0.2)\n"
        "\t  Standard Graphics options (Axes, AspectRatio, Frame, PlotRange,\n"
        "\t  PlotLabel, Background, ImageSize, …) pass through.");

    symtab_add_builtin("Histogram", builtin_histogram);
    symtab_get_def("Histogram")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Histogram",
        "Histogram[data, opts...]\n"
        "\tBins the numeric values in data and draws a frequency histogram.\n"
        "\tBin count defaults to Sturges' rule: ceil(Log2[n]) + 1.\n"
        "Histogram[data, k, opts...]\n"
        "\tk equal-width bins.\n"
        "Histogram[data, {step}, opts...]\n"
        "\tBins of width step.\n"
        "Histogram[data, {min, max, step}, opts...]\n"
        "\tExplicit range and width.\n"
        "Histogram[data, bins, height, opts...]\n"
        "\tUse \"Count\" (default), \"Probability\" (fraction in each bin) or \"PDF\" (density).\n"
        "\n"
        "\tOptions:\n"
        "\t  ChartStyle   the fill colour of the bins (default the first palette colour)\n"
        "\t  Standard Graphics options pass through. The bins are contiguous.");

    /* Option keyword inerts for BarChart/Histogram. */
    symtab_get_def("BarSpacing")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("BarSpacing",
        "BarSpacing\n\tBarChart option: gap between bars as a fraction\n"
        "\tof bar width (default 0.2). 0 or None = touching bars; Automatic = the default.");
    symtab_get_def("ChartStyle")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("ChartStyle",
        "ChartStyle\n\tBarChart/Histogram option: color or list of colors cycling\n"
        "\tthrough bars. Defaults to the standard palette.");
    symtab_get_def("ChartLabels")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("ChartLabels",
        "ChartLabels\n\tBarChart option: list of label expressions drawn below\n"
        "\teach bar on the x-axis.");

    symtab_add_builtin("VectorPlot", builtin_vectorplot);
    symtab_get_def("VectorPlot")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("VectorPlot",
        "VectorPlot[{vx, vy}, {x, xmin, xmax}, {y, ymin, ymax}, opts...]\n"
        "\tDraws a grid of arrows showing the direction (and optionally\n"
        "\tmagnitude) of the vector field {vx, vy} at each grid point.\n"
        "\tVectorPlot is HoldAll: vx, vy are held unevaluated until x and y\n"
        "\tare bound to numeric values. Returns a Graphics[...] object.\n"
        "\tVectorPlot[{vx, vy}], VectorPlot[{vx, vy}, x, y] (and with options)\n"
        "\tchoose the ranges with VectorPlot`EstimatePlotRange.\n"
        "\n"
        "\tOptions:\n"
        "\t  VectorPoints   integer n → n×n grid (default 15); Automatic = 15\n"
        "\t  VectorScale    Automatic: equal-length arrows (direction only)\n"
        "\t                 None: proportional to magnitude\n"
        "\t                 real f: arrow length = f × grid spacing\n"
        "\t  VectorStyle    style directive(s) applied to all arrows\n"
        "\t  ColorFunction  named ramp string (keyed to speed) or\n"
        "\t                 f[vx,vy,speed]/f[speed]→color.\n"
        "\t                 Ramps: \"Rainbow\", \"CoolTones\", \"WarmTones\",\n"
        "\t                 \"Greyscale\", \"Temperature\"\n"
        "\t  ColorFunctionScaling  True (default): normalise speed to [0,1]\n"
        "\t  RegionFunction f[x,y] mask: skip grid points outside the region\n"
        "\t  Standard Graphics options (Axes, AspectRatio→1, Frame, PlotRange,\n"
        "\t  AxesLabel, GridLines, ImageSize, Background, PlotLabel, …) pass\n"
        "\t  through to the Graphics[...] result.");

    /* Option keyword inerts for VectorPlot. */
    symtab_get_def("VectorPoints")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("VectorPoints",
        "VectorPoints\n\tVectorPlot option: integer n specifies an n×n seed grid\n"
        "\t(default 15). Automatic also uses 15.");
    symtab_get_def("VectorScale")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("VectorScale",
        "VectorScale\n\tVectorPlot option: controls arrow length.\n"
        "\t  Automatic (default): all arrows drawn at equal length (direction only)\n"
        "\t  None: length proportional to field magnitude\n"
        "\t  real f: arrow length = f × grid spacing");
    symtab_get_def("VectorStyle")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("VectorStyle",
        "VectorStyle\n\tVectorPlot option: style directive(s) (RGBColor, Thickness, …)\n"
        "\tapplied globally to all arrows. Overrides per-arrow ColorFunction.");

    symtab_get_def("ScalingFunctions")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("ScalingFunctions",
        "ScalingFunctions\n"
        "\tOption for Plot, ListPlot, DensityPlot, ContourPlot, VectorPlot,\n"
        "\tStreamPlot: applies a coordinate transform to one or both axes.\n"
        "\n"
        "\tForms:\n"
        "\t  ScalingFunctions -> \"Log\"         both axes: natural log\n"
        "\t  ScalingFunctions -> \"Log10\"        both axes: log base 10\n"
        "\t  ScalingFunctions -> \"Log2\"         both axes: log base 2\n"
        "\t  ScalingFunctions -> \"Reverse\"      both axes: mirror (negate)\n"
        "\t  ScalingFunctions -> {\"Log\", None}  x-axis log, y-axis linear\n"
        "\t  ScalingFunctions -> {None, \"Log\"}  x-axis linear, y-axis log\n"
        "\t  ScalingFunctions -> None           identity (default)\n"
        "\t  ScalingFunctions -> Automatic      identity (default)\n"
        "\n"
        "\tWhen a log scale is active, tick labels show original data-space\n"
        "\tvalues (e.g. 1, 2, 5, 10, 20, …) at decade-based positions.\n"
        "\tNon-positive values on a log-scaled axis are suppressed (mapped to\n"
        "\t-1e30 in world space).");

    symtab_add_builtin("StreamPlot", builtin_streamplot);
    symtab_get_def("StreamPlot")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("StreamPlot",
        "StreamPlot[{vx, vy}, {x, xmin, xmax}, {y, ymin, ymax}, opts...]\n"
        "\tTraces evenly spaced streamlines of the 2-D vector field {vx, vy} by RK4\n"
        "\tintegration and returns a Graphics[...] object (auto-displayed) built from\n"
        "\tLine[...] dashes with small Polygon arrowheads showing the flow direction.\n"
        "\tThe result has Frame -> True and Axes -> False by default. StreamPlot is\n"
        "\tHoldAll: vx, vy, and the iterator specs are held unevaluated until x and y\n"
        "\tare given numeric values. StreamPlot[{vx, vy}], StreamPlot[{vx, vy}, x, y]\n"
        "\t(and with options) choose the ranges with StreamPlot`EstimatePlotRange.\n"
        "\n"
        "\tOptions:\n"
        "\t  StreamPoints  - Integer n: the line density (line spacing = smaller extent / n;\n"
        "\t                   default 25), or Automatic.\n"
        "\t  StreamScale   – Automatic or None (default: each line runs to its natural end\n"
        "\t                   at another line, the boundary or a critical point), or a\n"
        "\t                   real s: each line is at most s times the domain diagonal.\n"
        "\t  StreamStyle   – Style directive(s) applied to all streams.\n"
        "\t  StreamColorFunction / ColorFunction\n"
        "\t                 – f[x,y,vx,vy,speed] (or fewer args) returning a color,\n"
        "\t                   or a named ramp: \"Rainbow\", \"CoolTones\",\n"
        "\t                   \"WarmTones\", \"Greyscale\", \"Temperature\"\n"
        "\t                   (all keyed to scaled speed).\n"
        "\t  RegionFunction – f[x,y] mask; seeds outside the region are skipped.\n"
        "\t  PlotLegends   – Automatic / \"Expressions\" / explicit label list.\n"
        "\t  StreamAnimate  – True | False (default). When True, each streamline is\n"
        "\t                   emitted as AnimatedStreamline[...] instead of Line[...]:\n"
        "\t                   the shape is drawn identically, but an interactive\n"
        "\t                   window (Show, or embedded in Animate/Manipulate) also\n"
        "\t                   draws particles flowing along it in real time.\n"
        "\t  Standard Graphics options (PlotRange, Axes, AspectRatio, Frame, …)\n"
        "\t                   pass through to the Graphics[...] result.");

    register_inert("Arrow",
        "Arrow[{{x1,y1}, {x2,y2}, ...}]\n"
        "\tA graphics primitive: a directed polyline with an arrowhead at its\n"
        "\tlast point. Used by StreamPlot to draw streamlines.");

    register_inert("AnimatedStreamline",
        "AnimatedStreamline[{{x1,y1}, {x2,y2}, ...}]\n"
        "\tA graphics primitive: drawn identically to Line[...], but an\n"
        "\tinteractive window additionally animates particle dots flowing along\n"
        "\tit over time. Emitted by StreamPlot when StreamAnimate -> True.");

    symtab_add_builtin("Animate", builtin_animate);
    symtab_get_def("Animate")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("Animate",
        "Animate[expr, {t, tmin, tmax}, opts...]\n"
        "\tOpens an interactive animation window, evaluating expr at each\n"
        "\tframe with t bound to the current parameter value. Returns Null\n"
        "\tonce the window is closed. expr is typically a Graphics[...] or\n"
        "\tPlot[...] call that depends on t.\n"
        "\n"
        "\tOptions:\n"
        "\t  AnimationDirection    Forward (default) | Backward |\n"
        "\t                        ForwardBackward | BackwardForward\n"
        "\t  AnimationRate         parameter units per second (real > 0)\n"
        "\t  AnimationRepetitions  integer or Infinity (default Infinity)\n"
        "\t  AnimationRunning      True (default) | False (start paused)\n"
        "\t  AppearanceElements    All (default) | None |\n"
        "\t                        {\"PlayPauseButton\", \"ProgressSlider\",\n"
        "\t                         \"StepLeftButton\", \"StepRightButton\",\n"
        "\t                         \"DirectionButton\",\n"
        "\t                         \"FasterSlowerButtons\", \"ResetButton\"}\n"
        "\t  DefaultDuration       seconds for one full pass (default 1.0)\n"
        "\t  ControlPlacement      Bottom (default) | Top\n"
        "\t  RefreshRate           target display FPS (default 60)\n"
        "\n"
        "\tKeyboard controls: Space (play/pause), Arrow keys (step),\n"
        "\t  R (reset), Esc (close). Direction/speed buttons in the\n"
        "\t  control bar are clickable.");

    /* Inert option keywords for Animate. */
    register_inert("AnimationDirection",
        "AnimationDirection\n\tAnimate option: direction of parameter traversal.\n"
        "\tForward (default), Backward, ForwardBackward, BackwardForward.");
    register_inert("AnimationRate",
        "AnimationRate\n\tAnimate option: parameter units advanced per second.\n"
        "\tOverrides DefaultDuration when set.");
    register_inert("AnimationRepetitions",
        "AnimationRepetitions\n\tAnimate option: number of loop repetitions.\n"
        "\tInfinity (default) loops forever; an integer stops after that many passes.");
    register_inert("AnimationRunning",
        "AnimationRunning\n\tAnimate option: True (default) starts playing immediately;\n"
        "\tFalse opens the window paused.");
    register_inert("AppearanceElements",
        "AppearanceElements\n\tAnimate option: list of control elements to show.\n"
        "\tAll (default) shows all controls; None hides the control bar.\n"
        "\tNamed elements: \"PlayPauseButton\", \"ProgressSlider\",\n"
        "\t\"StepLeftButton\", \"StepRightButton\", \"DirectionButton\",\n"
        "\t\"FasterSlowerButtons\", \"ResetButton\", \"AnimationSlider\".");
    register_inert("DefaultDuration",
        "DefaultDuration\n\tAnimate option: seconds for one full parameter pass\n"
        "\t(default 1.0). Determines AnimationRate when Rate is not given.");
    register_inert("ControlPlacement",
        "ControlPlacement\n\tAnimate option: where the playback control bar appears.\n"
        "\tBottom (default) or Top.");
    register_inert("RefreshRate",
        "RefreshRate\n\tAnimate option: target display frames per second (default 60).");

    /* AnimationDirection values are inert symbolic constants. */
    register_inert("Forward",
        "Forward\n\tAnimate AnimationDirection value: parameter increases from tmin to tmax.");
    register_inert("Backward",
        "Backward\n\tAnimate AnimationDirection value: parameter decreases from tmax to tmin.");
    register_inert("ForwardBackward",
        "ForwardBackward\n\tAnimate AnimationDirection value: parameter pingpongs "
        "tmin→tmax→tmin→...");
    register_inert("BackwardForward",
        "BackwardForward\n\tAnimate AnimationDirection value: parameter pingpongs "
        "tmax→tmin→tmax→...");

    symtab_add_builtin("Manipulate", builtin_manipulate);
    symtab_get_def("Manipulate")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("Manipulate",
        "Manipulate[expr, {u, umin, umax}, ...]\n"
        "\tOpens an interactive window with one control per variable and\n"
        "\tre-evaluates expr with each variable bound to its current value\n"
        "\twhenever a control changes. Returns Null once the window is\n"
        "\tclosed. expr is typically a Graphics[...] or Plot[...] call that\n"
        "\tdepends on the control variables. Unlike Animate, every control\n"
        "\tis independently user-driven from the first frame -- there is no\n"
        "\tanimation phase or playback transport.\n"
        "\n"
        "\tControl specs (any number, one row each):\n"
        "\t  {u, umin, umax}              continuous slider, default = umin\n"
        "\t  {u, umin, umax, du}          continuous slider with step du\n"
        "\t  {{u, u0}, umin, umax}        continuous slider, explicit default u0\n"
        "\t  {{u, u0}, umin, umax, du}    continuous slider, default + step\n"
        "\t  {u, {v1, v2, ...}}           discrete button set, default = v1\n"
        "\t  {{u, u0}, {v1, v2, ...}}     discrete button set, explicit default u0\n"
        "\n"
        "\tClick-drag a slider handle or click a discrete button to change\n"
        "\tits value; click Reset to restore every control to its default.\n"
        "\tEsc closes the window.");

    symtab_add_builtin("ContourPlot3D", builtin_contourplot3d);
    symtab_get_def("ContourPlot3D")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("ContourPlot3D",
        "ContourPlot3D[f == g, {x, xmin, xmax}, {y, ymin, ymax}, {z, zmin, zmax}, opts...]\n\t"
        "Draws an implicit surface in a box. A scalar field uses Contours to select "
        "levels. A list overlays surfaces. Returns one Graphics3D. Options include "
        "PlotPoints, MaxRecursion, Mesh, ContourStyle, ColorFunction and BoxRatios. "
        "ContourPlot3D[f] and ContourPlot3D[f, x, y, z] (with or without options) choose "
        "the box with ContourPlot3D`EstimatePlotRange.");

    symtab_add_builtin("RegionPlot3D", builtin_regionplot3d);
    symtab_get_def("RegionPlot3D")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("RegionPlot3D",
        "RegionPlot3D[pred, {x, xmin, xmax}, {y, ymin, ymax}, {z, zmin, zmax}, opts...]\n\t"
        "Plots the boundary of the part of a box where pred is True. A list "
        "overlays regions in one Graphics3D. Options include PlotPoints, "
        "MaxRecursion, PlotStyle, Mesh, ColorFunction, BoxRatios and Lighting. "
        "RegionPlot3D[pred] and RegionPlot3D[pred, x, y, z] (with or without options) "
        "choose the box with RegionPlot3D`EstimatePlotRange.");

    symtab_add_builtin("Plot3D", builtin_plot3d);
    symtab_get_def("Plot3D")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("Plot3D",
        "Plot3D[f, {x, xmin, xmax}, {y, ymin, ymax}, opts...]\n\tSamples f "
        "over a uniform grid on [xmin,xmax] x [ymin,ymax], displays the "
        "resulting surface in an interactive orbit-camera window, and "
        "returns it as a Graphics3D[...] object. A list of functions "
        "Plot3D[{f1, f2, ...}, {x,...}, {y,...}] draws each surface in a "
        "distinct palette colour. Shares Plot's option semantics where "
        "they apply: PlotPoints (per-axis grid resolution, default 25), "
        "MaxRecursion (doubles the whole grid's resolution while a "
        "flatness check fails, default 2 -- a global, crack-free analogue "
        "of Plot's adaptive bisection), Mesh (overlay the grid wireframe; "
        "default True, unlike Plot's None), PlotStyle, ColorFunction (a "
        "function of scaled-x and z, or \"Rainbow\"), ColorFunctionScaling "
        "(default True), RegionFunction (f[x,y,z], or Plot's f[x,y]/f[x] "
        "forms), PlotRange (an explicit {zmin,zmax} z-band), Axes, "
        "PlotLabel, Background, ImageSize, "
        "Lighting (Automatic (default, Lambertian shading) or None to disable). "
        "Plot3D[f], Plot3D[f, x, y] (and with options) choose the ranges "
        "automatically with Plot3D`EstimatePlotRange.");

    symtab_add_builtin("Plot`EstimatePlotRange", builtin_plot_estimate_range);
    symtab_get_def("Plot`EstimatePlotRange")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("Plot`EstimatePlotRange",
        "Plot`EstimatePlotRange[f, x]\n\tA plot window {xmin, xmax} for f that shows "
        "its zeros, extrema, inflection points, cusps, poles and vertical "
        "asymptotes, jumps, domain endpoints and Piecewise switching points, or "
        "two periods of a periodic f; beyond the features, the approach to a "
        "finite limit. Plot`EstimatePlotRange[f] uses the single free variable "
        "of f (iterator variables are bound); a list {f1, f2, ...} gives the "
        "hull of the windows and of the curves' intersections. Uses Solve/NSolve over "
        "the Reals under time budgets, with sampling and root refinement as "
        "the fallback. The result is always finite, ordered, non-degenerate "
        "and at least 20% defined; the fallback is {-10, 10} or its domain-"
        "restricted part ({0, 10} for Log[x]). Used by Plot[f] and Plot[f, x].");

    symtab_add_builtin("Plot3D`EstimatePlotRange", builtin_plot3d_estimate_range);
    symtab_get_def("Plot3D`EstimatePlotRange")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("Plot3D`EstimatePlotRange",
        "Plot3D`EstimatePlotRange[f, x, y]\n\tA plot window {{xmin, xmax}, {ymin, ymax}} "
        "for f showing its critical points (maxima, minima, saddles), the "
        "bounding points of its zero, singular and domain-boundary curves, "
        "the features of sections through them, and two periods along a "
        "periodic or quasi-periodic direction; each axis is chosen "
        "independently, symmetric when f is even or odd in it. "
        "Plot3D`EstimatePlotRange[f] uses the two free variables of f in "
        "canonical order. Same safeguards and fallback ({-10, 10} per axis) "
        "as Plot`EstimatePlotRange. Used by Plot3D[f] and Plot3D[f, x, y].");

    symtab_add_builtin("ContourPlot`EstimatePlotRange", builtin_contour_estimate_range);
    symtab_get_def("ContourPlot`EstimatePlotRange")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("ContourPlot`EstimatePlotRange",
        "ContourPlot`EstimatePlotRange[f, x, y]\n\tA window {{xmin, xmax}, {ymin, ymax}} "
        "for ContourPlot: for a function f, the level sets of its surface, the window of "
        "Plot3D`EstimatePlotRange; for an equation lhs == rhs or a list of them, the implicit "
        "curves: their extremes in x and y, singular points, the points nearest the origin, "
        "axis crossings, intersections, with a 10% margin for bounded curves; an unbounded "
        "branch is shown until it has come close to its asymptote (x y == 1: {-3.5, 3.5}). "
        "ContourPlot`EstimatePlotRange[f] uses the two free variables of f in canonical "
        "order. Used by ContourPlot[f] and ContourPlot[f, x, y].");

    symtab_add_builtin("RegionPlot`EstimatePlotRange", builtin_region_estimate_range);
    symtab_get_def("RegionPlot`EstimatePlotRange")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("RegionPlot`EstimatePlotRange",
        "RegionPlot`EstimatePlotRange[ineq, x, y]\n\tA window {{xmin, xmax}, {ymin, ymax}} "
        "for RegionPlot: the features of the boundary curves (every comparison a < b gives "
        "a - b == 0) that lie on the region's boundary, their intersections, and the region "
        "on grids; a 10% margin for a bounded region; an unbounded one keeps a finite window "
        "shaped by its boundary and asymptotes. [ineq] uses the two free variables. Used by "
        "RegionPlot[ineq] and RegionPlot[ineq, x, y].");

    symtab_add_builtin("ParametricPlot`EstimatePlotRange", builtin_parametric_estimate_range);
    symtab_get_def("ParametricPlot`EstimatePlotRange")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("ParametricPlot`EstimatePlotRange",
        "ParametricPlot`EstimatePlotRange[{x, y}, t]\n\tA parameter interval {tmin, tmax} for "
        "the curve {x(t), y(t)}: one closing period {0, T} of a closed curve ({Cos[3 t], "
        "Sin[2 t]}: {0, 2 Pi}); two periods of the slowest component when they are "
        "incommensurate; otherwise the features of the components (axis crossings, vertical "
        "and horizontal tangents, poles, domain ends, jumps), widened by the distance from the "
        "origin (a spiral converging to it is followed), or about a lone feature the curve's "
        "own scale (four radii of curvature, {Sinh[t], Cosh[t]}: about {-2.1, 2.1}). "
        "ParametricPlot`EstimatePlotRange[{x, y}, u, v] gives {{umin, umax}, {vmin, vmax}} for a "
        "region (the Plot3D window of each component, unioned); [{x, y}] uses the free "
        "variables (one: a curve, two: a region); a list of curves gives the hull. Used by "
        "ParametricPlot[{x, y}] and ParametricPlot[{x, y}, t].");

    symtab_add_builtin("PolarPlot`EstimatePlotRange", builtin_polar_estimate_range);
    symtab_get_def("PolarPlot`EstimatePlotRange")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("PolarPlot`EstimatePlotRange",
        "PolarPlot`EstimatePlotRange[r, theta]\n\tAn angle interval {thetamin, thetamax} for "
        "the polar curve r(theta): one closing angle {0, T} of a closed curve (1 + Cos[theta]: "
        "{0, 2 Pi}; Cos[3 theta]: {0, Pi}; Cos[5 theta/3]: {0, 3 Pi}; 1/Cos[theta]: {0, Pi}); "
        "two turns of the slowest wave when it never closes; otherwise the features of r "
        "(passages through the origin, asymptotic directions, domain ends), or three turns "
        "from a lone feature (the spiral theta: {0, 6 Pi}). [r] uses the free variable; a "
        "list of radii gives the hull. Used by PolarPlot[r] and PolarPlot[r, theta].");

    symtab_add_builtin("DensityPlot`EstimatePlotRange", builtin_density_estimate_range);
    symtab_get_def("DensityPlot`EstimatePlotRange")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("DensityPlot`EstimatePlotRange",
        "DensityPlot`EstimatePlotRange[f, x, y]\n\tA window {{xmin, xmax}, {ymin, ymax}} for "
        "DensityPlot: a density plot shows the surface z = f(x, y) as colour, so its window is "
        "the surface's, Plot3D`EstimatePlotRange[f, x, y] (critical points, zero, singular and "
        "domain-boundary curves, two periods of a periodic direction). [f] uses the two free "
        "variables of f in canonical order; a list gives the hull. Used by DensityPlot[f] and "
        "DensityPlot[f, x, y].");

    symtab_add_builtin("VectorPlot`EstimatePlotRange", builtin_vector_estimate_range);
    symtab_get_def("VectorPlot`EstimatePlotRange")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("VectorPlot`EstimatePlotRange",
        "VectorPlot`EstimatePlotRange[{vx, vy}, x, y]\n\tA window {{xmin, xmax}, {ymin, ymax}} "
        "showing the phase portrait of the field: its equilibria, isolated singular points, the "
        "bounding points of its singular curves and bounded nullclines, its limit cycles and the "
        "separatrices that connect saddles to equilibria, with a margin of a quarter of the "
        "larger extent; two periods along a periodic direction; about a lone equilibrium the "
        "scale at which the direction field stops being self-similar (+-3 for a linear field). "
        "A field with none of these gets the surface windows of its components. [{vx, vy}] uses "
        "the two free variables in canonical order; a list of fields gives the hull. Used by "
        "VectorPlot[{vx, vy}] and VectorPlot[{vx, vy}, x, y].");

    symtab_add_builtin("StreamPlot`EstimatePlotRange", builtin_stream_estimate_range);
    symtab_get_def("StreamPlot`EstimatePlotRange")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("StreamPlot`EstimatePlotRange",
        "StreamPlot`EstimatePlotRange[{vx, vy}, x, y]\n\tThe window of "
        "VectorPlot`EstimatePlotRange (the phase portrait of the field: equilibria, singular "
        "points, limit cycles, separatrices); a list of fields gives the hull. [{vx, vy}] uses "
        "the two free variables. Used by StreamPlot[{vx, vy}] and StreamPlot[{vx, vy}, x, y].");
    symtab_add_builtin("DiscretePlot`EstimatePlotRange", builtin_discrete_estimate_range);
    symtab_get_def("DiscretePlot`EstimatePlotRange")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("DiscretePlot`EstimatePlotRange",
        "DiscretePlot`EstimatePlotRange[f, n]\n\tAn integer range {nmin, nmax} for the sequence "
        "f(n), read at the integers only: its domain (Prime[n], n! start at 1 and 0), sign "
        "changes and extrema of the sequence, two periods of a periodic sequence (Mod[n, 3]: "
        "{-3, 3}), the approach to a limit, and a growth faster than any power cut where |f| "
        "has grown 1000-fold (2^n, n!). [f] uses the free variable; a list gives the hull. "
        "Used by DiscretePlot[f] and DiscretePlot[f, n].");

    symtab_add_builtin("RevolutionPlot3D`EstimatePlotRange", builtin_revolution_estimate_range);
    symtab_get_def("RevolutionPlot3D`EstimatePlotRange")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("RevolutionPlot3D`EstimatePlotRange",
        "RevolutionPlot3D`EstimatePlotRange[f, t]\n\tA range {tmin, tmax} for the profile of a "
        "surface of revolution. A height f: t is the radius, {0, R} with R from the axial "
        "section f(|t|) of the surface ({-R, 0} when f is real only at negative t). A curve "
        "{x, z}: the ParametricPlot`EstimatePlotRange interval, halved when the profile is "
        "mirror-symmetric about the axis (the sphere {Cos[t], Sin[t]}: {-Pi/2, Pi/2}). The "
        "angle stays the full turn. [f] uses the free variable; several profiles give the "
        "hull. Used by RevolutionPlot3D[f] and RevolutionPlot3D[f, t].");

    symtab_add_builtin("SphericalPlot3D`EstimatePlotRange", builtin_spherical_estimate_range);
    symtab_get_def("SphericalPlot3D`EstimatePlotRange")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("SphericalPlot3D`EstimatePlotRange",
        "SphericalPlot3D`EstimatePlotRange[r, theta, phi]\n\t{{0, Pi}, {0, 2 Pi}} (machine reals), "
        "always: r is a function on the sphere of directions and these ranges cover every "
        "direction exactly once, so there is nothing to estimate (a narrower range drops part "
        "of the surface, a wider one repeats it). [r] accepts up to two free variables in "
        "canonical order. Used by SphericalPlot3D[r] and SphericalPlot3D[r, theta, phi].");
    symtab_add_builtin("ComplexPlot`EstimatePlotRange", builtin_complex_estimate_range);
    symtab_get_def("ComplexPlot`EstimatePlotRange")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("ComplexPlot`EstimatePlotRange",
        "ComplexPlot`EstimatePlotRange[f, z]\n\tA rectangle {zmin, zmax} of the complex plane "
        "(corners, as in the iterator {z, zmin, zmax}) that shows the features of a domain "
        "colouring of f: its zeros and poles, branch points, essential singularities, two "
        "periods of a periodic f (Sin[z]: {-2 Pi - 2 Pi I, 2 Pi + 2 Pi I}; Exp[z] along the "
        "imaginary direction), and for a lone feature the scale at which |f| passes through "
        "the readable band [1/2, 2] (z: {-2 - 2 I, 2 + 2 I}). The rectangle is square: the "
        "features' enclosing circle widened by half, cut down (or moved) where |f| grows faster "
        "than any power past 1000 times its level at the features (MathieuC[3, 1, z]: "
        "{-2.2 - 2.2 I, 2.2 + 2.2 I}). [f] uses the single free variable; a list "
        "{f1, ...} gives the hull. Used by ComplexPlot[f] and ComplexPlot[f, z].");

    symtab_add_builtin("ComplexPlot3D`EstimatePlotRange", builtin_complex3d_estimate_range);
    symtab_get_def("ComplexPlot3D`EstimatePlotRange")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("ComplexPlot3D`EstimatePlotRange",
        "ComplexPlot3D`EstimatePlotRange[f, z]\n\tThe rectangle {zmin, zmax} for the surface "
        "|f(z)| coloured by Arg[f]: the same window as ComplexPlot`EstimatePlotRange (the "
        "surface shows the same zeros, poles, cuts and periods). [f] and lists as there. Used "
        "by ComplexPlot3D[f] and ComplexPlot3D[f, z].");
    /* ContourPlot3D / RegionPlot3D / ParametricPlot3D`EstimatePlotRange and
     * their routines (plotrange_3d.c) */
    plotrange_3d_init();

    /* The feature routines behind the estimators (plotrange_features.c):
     * each finds one kind of feature from the same candidates the estimator
     * reads.  A point-set answer is a sorted list of machine reals; an
     * infinite set is <|"Points" -> representatives, "Infinite" -> True,
     * "Period" -> P (equally spaced), "AccumulatesAt" -> x0|>. */
    static const struct { const char* name; Expr* (*fn)(Expr*); const char* doc; } routines[] = {
        { "Plot`EstimatePlotRange`Zeros", builtin_pr_zeros,
          "Plot`EstimatePlotRange`Zeros[f, x]\n\tThe real zeros of f, sorted machine reals; "
          "an infinite set gives <|\"Points\" -> {...}, \"Infinite\" -> True, \"Period\" -> P "
          "or \"AccumulatesAt\" -> x0|>. [f] uses the free variable of f; a list "
          "{f1, f2, ...} gives the union." },
        { "Plot`EstimatePlotRange`Extrema", builtin_pr_extrema,
          "Plot`EstimatePlotRange`Extrema[f, x]\n\tThe local extrema of f (f continuous, "
          "f(x0) strictly above or below f on both sides), including corners such as "
          "Abs[x - 1] at 1. Same forms and infinite-set convention as Zeros." },
        { "Plot`EstimatePlotRange`InflectionPoints", builtin_pr_inflections,
          "Plot`EstimatePlotRange`InflectionPoints[f, x]\n\tThe points where f is "
          "continuous and f'' changes sign, stationary ones (x^3 at 0) included. Same "
          "forms and infinite-set convention as Zeros." },
        { "Plot`EstimatePlotRange`Cusps", builtin_pr_cusps,
          "Plot`EstimatePlotRange`Cusps[f, x]\n\tThe cusps and corners of f: f "
          "continuous, the one-sided slopes different or blowing up with opposite "
          "signs (Abs[x - 1] at 1, x^(2/3) at 0 read as a real root). Same forms and "
          "infinite-set convention as Zeros." },
        { "Plot`EstimatePlotRange`Jumps", builtin_pr_jumps,
          "Plot`EstimatePlotRange`Jumps[f, x]\n\tThe jump discontinuities of f: finite "
          "one-sided limits that differ (UnitStep, Floor, Piecewise breaks). Same forms "
          "and infinite-set convention as Zeros (Floor[x] is infinite, period 1)." },
        { "Plot`EstimatePlotRange`DomainBoundaries", builtin_pr_domain_boundaries,
          "Plot`EstimatePlotRange`DomainBoundaries[f, x]\n\tThe ends of the real domain "
          "of f: real on one side, not real on the other (Sqrt, Log, ArcSin, ...). Same "
          "forms and infinite-set convention as Zeros." },
        { "Plot`EstimatePlotRange`VerticalAsymptotes", builtin_pr_vertical_asymptotes,
          "Plot`EstimatePlotRange`VerticalAsymptotes[f, x]\n\tThe points where |f| grows "
          "without bound on at least one side (poles, Log[x] at 0, Tan). Same forms and "
          "infinite-set convention as Zeros." },
        { "Plot`EstimatePlotRange`Holes", builtin_pr_holes,
          "Plot`EstimatePlotRange`Holes[f, x]\n\tThe removable singularities of f: not "
          "defined at x0, with equal finite one-sided limits ((x^2 - 1)/(x + 1) at -1, "
          "Sin[x]/x at 0). Same forms and infinite-set convention as Zeros." },
        { "Plot`EstimatePlotRange`HorizontalAsymptotes", builtin_pr_horizontal_asymptotes,
          "Plot`EstimatePlotRange`HorizontalAsymptotes[f, x]\n\t{L(-Infinity), "
          "L(Infinity)}: each a machine real, Missing[\"Unbounded\"], "
          "Missing[\"Oscillating\"] or Missing[\"Undefined\"]. A list {f1, ...} gives a "
          "list of answers." },
        { "Plot`EstimatePlotRange`AsymptoticBehavior", builtin_pr_asymptotic_behavior,
          "Plot`EstimatePlotRange`AsymptoticBehavior[f, x]\n\t<|\"-Infinity\" -> desc, "
          "\"Infinity\" -> desc|>: how f behaves as x -> -Infinity and x -> Infinity. Each desc "
          "is <|\"Kind\" -> k, \"Leading\" -> term, \"Asymptote\" -> line, \"Oscillates\" -> "
          "True | False|>, k one of \"Constant\" (a finite limit), \"Linear\" (an oblique "
          "asymptote), \"Polynomial\", \"Exponential\", \"Logarithmic\", \"Oscillatory\", "
          "\"OscillatoryUnbounded\", \"Undefined\" (the domain ends first) or \"Unknown\"; the "
          "leading term is exact (x + 1/x: x; E^x + x: E^x) or Missing[\"Unknown\"]; the "
          "asymptote a x + b or the limit in machine reals, else None. From Limit, then f at "
          "+-10^4 .. 10^12 with 40-digit arguments. A list {f1, ...} gives a list." },
        { "Plot`EstimatePlotRange`DampedOscillation", builtin_pr_damped_oscillation,
          "Plot`EstimatePlotRange`DampedOscillation[f, x]\n\t<|\"-Infinity\" -> d, \"Infinity\" -> d|>: "
          "whether f is a pseudo-periodic oscillation under a monotone envelope toward each end. d is "
          "None, or <|\"PseudoPeriod\" -> 2 Pi/omega, \"Envelope\" -> env (exact, e.g. E^(-x/10), "
          "else Missing[\"Unknown\"]), \"Kind\" -> \"Exponential\" | \"Gaussian\" | \"Algebraic\" "
          "| \"Other\", \"Rate\" -> lambda (e-folding rate, coefficient of x^2, or power), "
          "\"Direction\" -> \"Decay\" | \"Growth\"|>. From f as an envelope times periodic factors, "
          "else from the heights of its swings along the tail. A list {f1, ...} gives a list." },
        { "Plot`EstimatePlotRange`Period", builtin_pr_period,
          "Plot`EstimatePlotRange`Period[f, x]\n\tThe period of f (a machine real), "
          "Missing[\"QuasiPeriodic\", P] for incommensurate waves (P the longest "
          "period), or None. A list {f1, ...} gives a list of answers." },
        { "Plot`EstimatePlotRange`Intersections", builtin_pr_intersections,
          "Plot`EstimatePlotRange`Intersections[{f1, f2, ...}, x]\n\tThe points where two "
          "of the curves meet (the zeros of the pairwise differences, at most 15 pairs), "
          "with the infinite-set convention of Zeros." },
        { "Plot`EstimatePlotRange`CurvatureRegions", builtin_pr_curvature_regions,
          "Plot`EstimatePlotRange`CurvatureRegions[f, x]\n\t<|\"High\" -> {{a, b}, ...}, "
          "\"Low\" -> {{c, d}, ...}, \"Peaks\" -> {x1, ...}|>: over the estimated window, "
          "the regions where the curvature of the graph as drawn (x scaled by the window, "
          "f by its range and the aspect ratio) is well above its median and tighter than "
          "a window width, the nearly straight regions (radius of curvature at least 20 "
          "widths), and the curvature maxima inside the high regions. A periodic f adds "
          "\"Infinite\" -> True and \"Period\" -> P." },
        { "ContourPlot`EstimatePlotRange`SingularPoints", builtin_prc_singular_points,
          "ContourPlot`EstimatePlotRange`SingularPoints[eq, {x, y}]\n\tThe singular points "
          "{x, y} of the curves lhs == rhs (h == h_x == h_y == 0 for h = lhs - rhs): crossings, "
          "cusps, isolated points. A non-equation f is read as f == 0, a list gives the union, "
          "[eq] uses the two free variables; a solution family gives <|\"Points\" -> ..., "
          "\"Infinite\" -> True|>." },
        { "ContourPlot`EstimatePlotRange`CurveExtremes", builtin_prc_curve_extremes,
          "ContourPlot`EstimatePlotRange`CurveExtremes[eq, {x, y}]\n\t<|\"XMin\" -> {{x, y}, ...}, "
          "\"XMax\" -> ..., \"YMin\" -> ..., \"YMax\" -> ...|>: the points where x or y is "
          "locally extreme along the curves (h == 0 with h_y == 0, resp. h_x == 0), each "
          "classified by following the curve to either side; singular points excluded." },
        { "ContourPlot`EstimatePlotRange`Asymptotes", builtin_prc_asymptotes,
          "ContourPlot`EstimatePlotRange`Asymptotes[eq, {x, y}]\n\tThe asymptotes of the "
          "unbounded branches, as y == m x + c or x == c (machine reals): each branch is "
          "followed on circles of radius 10^2 .. 10^8 and its chords settle on the line "
          "(x y == 1: {y == 0., x == 0.}); a branch that keeps turning (a parabola) has none." },
        { "ContourPlot`EstimatePlotRange`Intersections", builtin_prc_intersections,
          "ContourPlot`EstimatePlotRange`Intersections[{eq1, eq2, ...}, {x, y}]\n\tThe points "
          "where two of the curves meet (Solve, then NSolve on |x|, |y| < 100), sorted." },
        { "RegionPlot`EstimatePlotRange`Bounded", builtin_prr_bounded,
          "RegionPlot`EstimatePlotRange`Bounded[ineq, {x, y}]\n\tTrue when the region is "
          "bounded: none of its points on rings of radius 10^4, 10^5, 10^6 (3600 points each). "
          "An empty region is bounded." },
        { "ParametricPlot`EstimatePlotRange`ClosingPeriod", builtin_prp_closing_period,
          "ParametricPlot`EstimatePlotRange`ClosingPeriod[{x, y}, t]\n\tThe least T after which "
          "the curve repeats ({Cos[3 t], Sin[2 t]}: 2 Pi), Missing[\"QuasiPeriodic\", P] when the "
          "components' periods are incommensurate (P the longest), or None. [{x, y}] uses the "
          "free variable; a list of curves gives a list." },
        { "ParametricPlot`EstimatePlotRange`Cusps", builtin_prp_cusps,
          "ParametricPlot`EstimatePlotRange`Cusps[{x, y}, t]\n\tThe parameters where the "
          "curve's velocity vanishes (x' == y' == 0: {t^2, t^3} at 0, the cycloid at 2 Pi k), "
          "within one closing period [0, T) of a closed curve; an infinite set gives "
          "<|\"Points\" -> ..., \"Infinite\" -> True, \"Period\" -> P|>." },
        { "ParametricPlot`EstimatePlotRange`SelfIntersections", builtin_prp_self_intersections,
          "ParametricPlot`EstimatePlotRange`SelfIntersections[{x, y}, t]\n\tThe pairs {t1, t2}, "
          "t1 < t2, where the curve passes through the same point: within one closing period "
          "[0, T) of a closed curve, else within the estimated interval (crossings of the "
          "sampled curve refined by Newton's method)." },
        { "PolarPlot`EstimatePlotRange`ClosingAngle", builtin_prq_closing_angle,
          "PolarPlot`EstimatePlotRange`ClosingAngle[r, theta]\n\tThe least T over which the "
          "polar curve is drawn whole: r(theta + T) == r(theta) with T a multiple of 2 Pi, or "
          "r(theta + T) == -r(theta) with T an odd multiple of Pi (Cos[3 theta]: Pi; "
          "Cos[2 theta]: 2 Pi; Cos[5 theta/3]: 3 Pi); Missing[\"QuasiPeriodic\", P] or None "
          "when r is not periodic. [r] uses the free variable; a list gives a list." },
        { "PolarPlot`EstimatePlotRange`OriginPassages", builtin_prq_origin_passages,
          "PolarPlot`EstimatePlotRange`OriginPassages[r, theta]\n\tThe angles where the curve "
          "passes through the origin (the zeros of r), within one closing angle [0, T) of a "
          "closed curve (1 + Cos[theta]: {Pi}); otherwise with the infinite-set convention of "
          "Plot`EstimatePlotRange`Zeros." },
        { "ComplexPlot`EstimatePlotRange`Zeros", builtin_prz_zeros,
          "ComplexPlot`EstimatePlotRange`Zeros[f, z]\n\tThe zeros of f in the complex plane "
          "with their orders, {{z0, m}, ...} sorted by real then imaginary part (Solve over the "
          "complexes, then an argument-principle grid refined by Newton's method; each kept when "
          "the winding number of f on two small circles about it is m). A solution family gives "
          "<|\"Points\" -> ..., \"Infinite\" -> True, \"Period\" -> P, \"AccumulatesAt\" -> "
          "z1|> (Sin[z]: period 2 Pi; Sin[1/z]: accumulating at 0). [f] uses the free variable; "
          "a list gives a list." },
        { "ComplexPlot`EstimatePlotRange`Poles", builtin_prz_poles,
          "ComplexPlot`EstimatePlotRange`Poles[f, z]\n\tThe poles of f with their orders, "
          "{{z0, m}, ...}: from the denominator of Together[f], the pole arguments of Tan, Sec, "
          "Gamma, ... and the grid, each kept when f winds -m times on two small circles about "
          "it. Same forms and infinite-set convention as Zeros (Gamma[z]: infinite)." },
        { "ComplexPlot`EstimatePlotRange`BranchPoints", builtin_prz_branch_points,
          "ComplexPlot`EstimatePlotRange`BranchPoints[f, z]\n\tThe finite branch points of f: "
          "where the argument u of a multivalued head (Sqrt and fractional powers, Log, the "
          "inverse trigonometric and hyperbolic functions, ProductLog) takes a branch value and "
          "the head does branch there (Log: u - b of nonzero order; u^(p/q): order k with k p/q "
          "not an integer, so Sqrt[z^2] has none), confirmed by f being discontinuous on every "
          "small circle about the point. Same forms and infinite-set convention as Zeros." },
        { "ComplexPlot`EstimatePlotRange`BranchCuts", builtin_prz_branch_cuts,
          "ComplexPlot`EstimatePlotRange`BranchCuts[f, z]\n\tThe cuts of the principal branches "
          "in f: one <|\"Function\" -> h[u], \"Cut\" -> cond, \"Lines\" -> {Line[...], ...}|> per "
          "multivalued occurrence, cond the cut in its argument (Log, Sqrt: Im[u] == 0 && "
          "Re[u] < 0; ArcSin: Im[u] == 0 && Abs[Re[u]] >= 1; ArcTan: Re[u] == 0 && Abs[Im[u]] "
          ">= 1; ...), and the lines its preimage in the estimated window, traced where f "
          "jumps across it." },
        { "ComplexPlot`EstimatePlotRange`EssentialSingularities", builtin_prz_essential_singularities,
          "ComplexPlot`EstimatePlotRange`EssentialSingularities[f, z]\n\tThe finite points "
          "where f takes values both huge and tiny on every small circle (the spread of log |f| "
          "grows as the circle shrinks: Exp[1/z] at 0), candidates being the poles of the "
          "arguments of transcendental heads, and the accumulation points of zeros, poles or "
          "branch points (Tan[1/z] at 0). [f] uses the free variable; a list gives a list." },
        { "ComplexPlot`EstimatePlotRange`Period", builtin_prz_period,
          "ComplexPlot`EstimatePlotRange`Period[f, z]\n\tThe least period of f in the complex "
          "plane, a machine number (Sin[z]: 2 Pi; Tan[z]: Pi; Exp[z]: 2 Pi I; Sin[(1 + I) z]: "
          "Pi - Pi I, up to sign), or None: every occurrence of z inside a periodic head of a "
          "linear argument, the periods commensurate, verified at nine points and reduced to "
          "its least divisor. [f] uses the free variable; a list gives a list." },
        { "Plot3D`EstimatePlotRange`CriticalPoints", builtin_pr3_critical_points,
          "Plot3D`EstimatePlotRange`CriticalPoints[f, {x, y}]\n\t<|\"Maxima\" -> {{x, y}, ...}, "
          "\"Minima\" -> ..., \"Saddles\" -> ...|>: the critical points of f (Solve on the "
          "gradient, grid cells refined by Newton's method), classified by the Hessian or, "
          "when it is singular, by f on a small ring. Infinitely many add \"Infinite\" -> True "
          "(and \"Period\" -> {Px, Py}); [f] uses the two free variables of f." },
        { "Plot3D`EstimatePlotRange`ZeroCurves", builtin_pr3_zero_curves,
          "Plot3D`EstimatePlotRange`ZeroCurves[f, {x, y}]\n\tThe bounding points {x, y} of the "
          "curves f == 0 -- the extremes of x and of y on them -- as the estimator reads them; "
          "an unbounded curve or a family gives <|\"Points\" -> ..., \"Infinite\" -> True|>." },
        { "Plot3D`EstimatePlotRange`SingularCurves", builtin_pr3_singular_curves,
          "Plot3D`EstimatePlotRange`SingularCurves[f, {x, y}]\n\tThe bounding points of the "
          "curves where f blows up (denominators, pole arguments), with the convention of "
          "ZeroCurves." },
        { "Plot3D`EstimatePlotRange`Jumps", builtin_pr3_jumps,
          "Plot3D`EstimatePlotRange`Jumps[f, {x, y}]\n\tThe bounding points of the curves "
          "across which f jumps (step arguments, Piecewise conditions, grid jumps), with the "
          "convention of ZeroCurves." },
        { "Plot3D`EstimatePlotRange`DomainBoundaries", builtin_pr3_domain_boundaries,
          "Plot3D`EstimatePlotRange`DomainBoundaries[f, {x, y}]\n\tThe bounding points of the "
          "boundary of the real domain of f, with the convention of ZeroCurves." },
        { "Plot3D`EstimatePlotRange`Period", builtin_pr3_period,
          "Plot3D`EstimatePlotRange`Period[f, {x, y}]\n\t{Px, Py}: the period of f along each "
          "variable, each a machine real, Missing[\"QuasiPeriodic\", P] or None." },
        { "Plot3D`EstimatePlotRange`Symmetries", builtin_pr3_symmetries,
          "Plot3D`EstimatePlotRange`Symmetries[f, {x, y}]\n\tThe symmetries of f the estimator "
          "uses: \"EvenX\" or \"OddX\", \"EvenY\" or \"OddY\", and \"Swap\" for "
          "f(x, y) = f(y, x)." },
        { "Plot3D`EstimatePlotRange`CurvatureRegions", builtin_pr3_curvature_regions,
          "Plot3D`EstimatePlotRange`CurvatureRegions[f, {x, y}]\n\t<|\"High\" -> {{{x0, x1}, "
          "{y0, y1}}, ...}, \"Low\" -> ..., \"Peaks\" -> {{x, y}, ...}|>: over the estimated "
          "window, the bounding boxes of the regions where the larger principal curvature of "
          "the surface as drawn (box ratios {1, 1, 0.4}) is well above its median, of the "
          "nearly flat regions, and the curvature maxima inside the high regions." },
        { "VectorPlot`EstimatePlotRange`Equilibria", builtin_prv_equilibria,
          "VectorPlot`EstimatePlotRange`Equilibria[{vx, vy}, {x, y}]\n\tThe zeros of the field, "
          "sorted, each <|\"Point\" -> {x, y}, \"Type\" -> t, \"Eigenvalues\" -> {l1, l2}, "
          "\"Index\" -> i|>: t from the Jacobian's trace and determinant, \"Saddle\", "
          "\"StableNode\", \"UnstableNode\", \"StableFocus\", \"UnstableFocus\", \"Center\" "
          "(a linear centre whose orbits close; otherwise the weak focus it is) or \"Degenerate\" "
          "(index from the winding number). Infinitely many (a family, a periodic field): "
          "<|\"Points\" -> those in the estimated window, \"Infinite\" -> True, \"Period\" -> "
          "{Px, Py}|>. [{vx, vy}] uses the two free variables; a list of fields gives a list." },
        { "VectorPlot`EstimatePlotRange`Singularities", builtin_prv_singularities,
          "VectorPlot`EstimatePlotRange`Singularities[{vx, vy}, {x, y}]\n\t<|\"Points\" -> "
          "{<|\"Point\" -> {x, y}, \"Type\" -> t, \"Index\" -> i|>, ...}, \"Curves\" -> "
          "{{x, y}, ...}|>: the zeros of the components' denominators, isolated points classified "
          "by the field about them (\"Source\", \"Sink\", \"Vortex\", \"SpiralSource\", "
          "\"SpiralSink\", \"Saddle\", \"Other\"), and the bounding points of singular curves "
          "(<|\"Points\" -> ..., \"Infinite\" -> True|> when one is unbounded)." },
        { "VectorPlot`EstimatePlotRange`Nullclines", builtin_prv_nullclines,
          "VectorPlot`EstimatePlotRange`Nullclines[{vx, vy}, {x, y}]\n\t<|\"XNullcline\" -> "
          "pts, \"YNullcline\" -> pts|>: the bounding points (extremes in x and in y) of the "
          "curves vx == 0 (the flow is vertical) and vy == 0 (horizontal); an unbounded nullcline "
          "gives <|\"Points\" -> ..., \"Infinite\" -> True|>." },
        { "VectorPlot`EstimatePlotRange`LimitCycles", builtin_prv_limit_cycles,
          "VectorPlot`EstimatePlotRange`LimitCycles[{vx, vy}, {x, y}]\n\tThe isolated closed "
          "orbits about the equilibria and singular points of index +1 in the estimated window, "
          "each <|\"Around\" -> {x, y}, \"Point\" -> {x, y}, \"Extent\" -> {{x0, x1}, {y0, y1}}, "
          "\"Stability\" -> \"Stable\" | \"Unstable\"|>: sign changes of the Poincare return "
          "map along a ray, refined by bisection (semi-stable cycles are not detected)." },
        { "VectorPlot`EstimatePlotRange`Separatrices", builtin_prv_separatrices,
          "VectorPlot`EstimatePlotRange`Separatrices[{vx, vy}, {x, y}]\n\tThe four branches of "
          "the stable and unstable manifolds of each saddle in the estimated window, each "
          "<|\"Saddle\" -> {x, y}, \"Manifold\" -> \"Unstable\" | \"Stable\", \"To\" | "
          "\"From\" -> the equilibrium reached (a connection), Infinity, or "
          "Missing[\"Unresolved\"], \"Extent\" -> {{x0, x1}, {y0, y1}}|>, followed from the "
          "eigenvectors." },
        { "DiscretePlot`EstimatePlotRange`Domain", builtin_pd_domain,
          "DiscretePlot`EstimatePlotRange`Domain[f, n]\n\tThe integers where f is defined and "
          "real, as runs {{a, b}, ...} of consecutive integers (+-Infinity for a run that "
          "continues): every integer of [-64, 64] is read, then blocks at +-2^7 .. +-2^13, a "
          "change between them bisected to the integer (Prime[n]: {{1, Infinity}}; 1/n: "
          "{{-Infinity, -1}, {1, Infinity}})." },
        { "DiscretePlot`EstimatePlotRange`SignChanges", builtin_pd_sign_changes,
          "DiscretePlot`EstimatePlotRange`SignChanges[f, n]\n\tWhere the sequence f(n) changes "
          "sign: k + 1/2 for f(k), f(k + 1) of opposite signs, k for a zero f(k) == 0 (not one "
          "inside a run of zeros). Read at the integers only (Sin[Pi n]: none). An unending "
          "set gives <|\"Points\" -> ..., \"Infinite\" -> True, \"Period\" -> p|>." },
        { "DiscretePlot`EstimatePlotRange`Extrema", builtin_pd_extrema,
          "DiscretePlot`EstimatePlotRange`Extrema[f, n]\n\t<|\"Maxima\" -> {k, ...}, "
          "\"Minima\" -> {...}|>: the local extrema of the sequence (both neighbours defined; a "
          "plateau at both its ends), with \"Infinite\" -> True (and \"Period\" -> p) when they "
          "continue without end." },
        { "DiscretePlot`EstimatePlotRange`Period", builtin_pd_period,
          "DiscretePlot`EstimatePlotRange`Period[f, n]\n\tThe least integer p with f(n + p) == "
          "f(n) at the integers (Mod[n, 3]: 3; (-1)^n: 2; Sin[Pi n/6]: 12; a constant: 1), "
          "Missing[\"QuasiPeriodic\", P] for a wave whose period P has no integer multiple "
          "(Sin[n]), or None." },
        { "DiscretePlot`EstimatePlotRange`Growth", builtin_pd_growth,
          "DiscretePlot`EstimatePlotRange`Growth[f, n]\n\t<|\"-Infinity\" -> g, \"Infinity\" -> g|> "
          "with g = <|\"Kind\" -> \"Polynomial\", \"Degree\" -> p|>, <|\"Kind\" -> \"Exponential\", "
          "\"Base\" -> b|>, <|\"Kind\" -> \"Factorial\", \"Order\" -> c|> (log|f| ~ c n log n), "
          "\"Bounded\", \"Undefined\" or \"Unknown\": the regime of |f(n)| read from its largest "
          "values in blocks at n = +-2^10 .. +-2^13." },
        { "DiscretePlot`EstimatePlotRange`Limit", builtin_pd_limit,
          "DiscretePlot`EstimatePlotRange`Limit[f, n]\n\t<|\"-Infinity\" -> L, \"Infinity\" -> L|>: "
          "the limit of the sequence on each side (a machine real), from Limit of f when the "
          "integers approach it, else from the integers at 2^11 .. 2^13 settling; "
          "Missing[\"Unbounded\" | \"NotConvergent\" | \"Undefined\"] otherwise." },
        { "RevolutionPlot3D`EstimatePlotRange`MirrorSymmetry", builtin_rv_mirror_symmetry,
          "RevolutionPlot3D`EstimatePlotRange`MirrorSymmetry[{x, z}, t]\n\tThe parameters c "
          "about which the profile is mirror-symmetric, x(c + u) == -x(c - u) and z(c + u) == "
          "z(c - u): its two halves revolve to the same surface ({Cos[t], Sin[t]}: {Pi/2, "
          "3 Pi/2}). A height f gives {0.} when f is even, else {}." },
    };
    for (size_t i = 0; i < sizeof routines / sizeof routines[0]; i++) {
        symtab_add_builtin(routines[i].name, routines[i].fn);
        symtab_get_def(routines[i].name)->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
        symtab_set_docstring(routines[i].name, routines[i].doc);
    }
}
