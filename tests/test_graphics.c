/* Symbolic-construction tests for Graphics[]/Show[]/Plot[]. These never
 * call graphics_show()'s real Raylib path -- MATHILDA_NO_GRAPHICS_WINDOW
 * forces the windowing call to no-op regardless of how USE_GRAPHICS
 * resolved for this build, so the suite stays headless everywhere. */
#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"
#include "core.h"
#include "test_utils.h"
#include "plot_common.h"     /* gfx_*: the style sizes both back ends share */
#ifdef USE_GRAPHICS
#include "render.h"
#include "render_common.h"   /* frame_minor_divs: shared tick-spacing policy */
#include "graphics_export.h" /* graphics_render_rgba: offscreen raster */
#endif
#include <stdlib.h>
#include <stdio.h>
#include <math.h>

void test_graphics_literal_construction(void) {
    assert_eval_eq("FullForm[Graphics[{Point[{0,0}]}]]",
                    "Graphics[List[Point[List[0, 0]]]]", 0);
    assert_eval_eq("Head[Graphics[{Point[{0,0}]}]]", "Graphics", 0);
    assert_eval_eq("Graphics[{Point[{0,0}]}]", "-Graphics-", 0);
}

void test_plot_returns_graphics_head(void) {
    assert_eval_eq("Head[Plot[Sin[x], {x, 0, 2 Pi}]]", "Graphics", 0);
    assert_eval_eq("Head[Plot[x^2, {x, -1, 1}]]", "Graphics", 0);
}

void test_plot_invalid_args_stay_unevaluated(void) {
    assert_eval_eq("Plot[Sin[x], {x, a, b}]", "Plot[Sin[x], {x, a, b}]", 0);
    assert_eval_eq("Plot[Sin[x], {x, 0, 1}, PlotPoints -> 1]",
                    "Plot[Sin[x], {x, 0, 1}, PlotPoints -> 1]", 0);
}

void test_plot_honors_plot_points_option(void) {
    /* PlotPoints sets the *initial* sample count; MaxRecursion -> 0
     * disables all adaptive refinement, so the rendered Line[...] should
     * contain exactly that many points. */
    assert_eval_eq(
        "g = Plot[x, {x, 0, 1}, PlotPoints -> 7, MaxRecursion -> 0]; "
        "Length[g[[1]][[1]][[1]]]",
        "7", 0);
}

void test_show_requires_graphics_argument(void) {
    assert_eval_eq("Show[5]", "Show[5]", 0);
}

void test_export_graphics_pdf(void) {
    /* PDF export is the dependency-free, headless vector path, so it runs in
     * the suite (PNG/JPEG need a real GL context and are not exercised here).
     * Export returns the path on success and $Failed on a claimed-but-failed
     * write, so the returned path is itself proof the file was written. */
    assert_eval_eq(
        "StringQ[Export[\"/tmp/mathilda_test_gx.pdf\", Plot[Sin[x], {x, 0, 6}]]]",
        "True", 0);
    assert_eval_eq("FileExistsQ[\"/tmp/mathilda_test_gx.pdf\"]", "True", 0);
    assert_eval_eq(
        "FileExistsQ[Export[\"/tmp/mathilda_test_gx2.pdf\", "
        "Graphics[{Line[{{0, 0}, {1, 1}, {2, 0}}]}]]]",
        "True", 0);
    /* Graphics3D export is not supported yet -> $Failed. */
    assert_eval_eq(
        "Export[\"/tmp/mathilda_test_gx3.pdf\", Graphics3D[{Point[{0, 0, 0}]}]]",
        "$Failed", 0);
}

/* ---- Show[g1, g2, ...] and the export option/directive fixes ---------- */

/* Read a whole file into a NUL-terminated buffer (caller frees). The PDF
 * writer emits an uncompressed ASCII content stream, so its drawing
 * operators can be asserted on directly. */
static char* slurp_file(const char* path) {
    FILE* f = fopen(path, "rb");
    if (!f) return NULL;
    fseek(f, 0, SEEK_END);
    long n = ftell(f);
    fseek(f, 0, SEEK_SET);
    char* buf = malloc((size_t)n + 1);
    size_t got = fread(buf, 1, (size_t)n, f);
    buf[got] = '\0';
    fclose(f);
    return buf;
}

static size_t count_substr(const char* hay, const char* needle) {
    size_t c = 0, n = strlen(needle);
    for (const char* p = strstr(hay, needle); p; p = strstr(p + n, needle)) c++;
    return c;
}

/* Export `expr_src` (a Graphics expression) to `path` and return the PDF
 * text (caller frees). */
static char* export_pdf_text(const char* expr_src, const char* path) {
    char cmd[2048];
    snprintf(cmd, sizeof(cmd), "Export[\"%s\", %s]", path, expr_src);
    struct Expr* parsed = parse_expression(cmd);
    ASSERT(parsed != NULL);
    Expr* r = evaluate(parsed);
    expr_free(parsed);
    ASSERT(r && r->type == EXPR_STRING);
    expr_free(r);
    char* text = slurp_file(path);
    ASSERT(text != NULL);
    return text;
}

/* Bug: Show[g1, g2] stayed unevaluated -- Show accepted only one graphic. */
void test_show_combines_graphics(void) {
    assert_eval_eq("Show[Graphics[Line[{{0,0},{1,1}}]], Graphics[Point[{2,2}]]]",
                   "-Graphics-", 0);
    /* One List scope per input, so directives cannot leak between them. */
    assert_eval_eq("Show[Graphics[{Red, Line[{{0,0},{1,1}}]}], Graphics[Point[{2,2}]]][[1]]",
                   "{{RGBColor[1, 0, 0], Line[{{0, 0}, {1, 1}}]}, {Point[{2, 2}]}}", 0);
    /* The list form, nested lists included, is the same call. */
    assert_eval_eq("Show[{Graphics[Point[{0,0}]], {Graphics[Point[{1,1}]]}}] === "
                   "Show[Graphics[Point[{0,0}]], Graphics[Point[{1,1}]]]", "True", 0);
    assert_eval_eq("Show[{Graphics[Point[{0,0}]]}] === Graphics[Point[{0,0}]]", "True", 0);
    /* Options come from the first graphic... */
    assert_eval_eq("Cases[Show[Graphics[{}, Axes -> True], Graphics[{}, Frame -> True]],"
                   " (h:Axes|Frame -> v_) :> {h, v}]", "{{Axes, True}}", 0);
    /* ...unless Show overrides them. */
    assert_eval_eq("Cases[Show[Graphics[{}, Axes -> True], Graphics[{}], Axes -> False],"
                   " (Axes -> v_) :> v]", "{False}", 0);
    /* Two Plot outputs combine too (the reported case). */
    assert_eval_eq("Head[Show[Plot[Sin[x], {x, 0, 1}], Plot[Cos[x], {x, 0, 1}]]]",
                   "Graphics", 0);
    /* 2D and 3D do not mix; non-graphics arguments are rejected. */
    assert_eval_eq("Head[Show[Graphics[Point[{0,0}]], Graphics3D[Point[{0,0,0}]]]]",
                   "Show", 0);
    assert_eval_eq("Head[Show[Graphics[Point[{0,0}]], 5]]", "Show", 0);
    assert_eval_eq("Head[Show[Axes -> True]]", "Show", 0);
}

void test_show_merges_plot_range(void) {
    /* Union of an explicit range with another input's extent. */
    assert_eval_eq("Cases[Show[Graphics[Line[{{0,0},{1,1}}], PlotRange -> {{0,1},{0,1}}],"
                   " Graphics[Point[{2,3}]]], (PlotRange -> v_) :> v]",
                   "{{{0.0, 2.0}, {0.0, 3.0}}}", 0);
    /* Circle[] (unit circle by default) contributes its extent. */
    assert_eval_eq("Cases[Show[Graphics[Circle[]], Graphics[Disk[{3, 0}],"
                   " PlotRange -> {{2, 4}, {-1, 1}}]], (PlotRange -> v_) :> v]",
                   "{{{-1.0, 4.0}, {-1.0, 1.0}}}", 0);
    /* No input fixes a range: stays automatic (no PlotRange option). */
    assert_eval_eq("Cases[Show[Graphics[Point[{0,0}]], Graphics[Point[{1,1}]]],"
                   " (PlotRange -> _)]", "{}", 0);
    /* An explicit PlotRange in Show wins. */
    assert_eval_eq("Cases[Show[Graphics[Point[{0,0}]], Graphics[Point[{1,1}]],"
                   " PlotRange -> {{0, 5}, {0, 5}}], (PlotRange -> v_) :> v]",
                   "{{{0, 5}, {0, 5}}}", 0);
}

void test_show_keeps_each_plot_style(void) {
    /* A single-curve Plot is drawn in its PlotStyle option; Show keeps only
     * g1's options, so each input's style is baked into its own scope. */
    assert_eval_eq("g = Show[Plot[x, {x, 0, 1}, PlotStyle -> Red, PlotPoints -> 2,"
                   " MaxRecursion -> 0], Plot[x^2, {x, 0, 1}, PlotStyle -> Blue,"
                   " PlotPoints -> 2, MaxRecursion -> 0]]; {g[[1, 1, 1]], g[[1, 2, 1]]}",
                   "{RGBColor[1, 0, 0], RGBColor[0, 0, 1]}", 0);
    assert_eval_eq("Cases[g, (PlotStyle -> _)]", "{}", 0);
    /* $PlotResample would re-sample only g1's curves; it is dropped. */
    assert_eval_eq("FreeQ[g, $PlotResample]", "True", 0);
    /* Legends are concatenated. */
    assert_eval_eq("List @@ Select[List @@ Show[Plot[x, {x, 0, 1}, PlotLegends -> {\"a\"}],"
                   " Plot[x^2, {x, 0, 1}, PlotLegends -> {\"b\"}]],"
                   " Head[#] === $PlotLegendData &][[1, All, 2]]", "{\"a\", \"b\"}", 0);
}

/* Lighter/Darker (issue #194): blends toward White/Black in the colour's own
 * space; exact stays exact, inexact numericalises every component. */
void test_lighter_darker(void) {
    assert_eval_eq("Darker[Blue]", "RGBColor[0, 0, 2/3]", 0);
    assert_eval_eq("Darker[RGBColor[0, 0, 1], 0.5]", "RGBColor[0.0, 0.0, 0.5]", 0);
    assert_eval_eq("Lighter[Red]", "RGBColor[1, 1/3, 1/3]", 0);
    assert_eval_eq("Lighter[Red] === Lighter[Red, 1/3]", "True", 0);
    assert_eval_eq("Lighter[RGBColor[0, 1/2, 1, 1/4], 1/2]", "RGBColor[1/2, 3/4, 1, 1/4]", 0);
    assert_eval_eq("Darker[GrayLevel[3/4]]", "GrayLevel[1/2]", 0);
    assert_eval_eq("Lighter[Black, 1/4]", "GrayLevel[1/4]", 0);
    assert_eval_eq("Darker[GrayLevel[1, 0.5], 1/2]", "GrayLevel[0.5, 0.5]", 0);
    assert_eval_eq("Lighter[CMYKColor[1, 0, 0, 1/2], 1/2]", "CMYKColor[1/2, 0, 0, 1/4]", 0);
    assert_eval_eq("Darker[CMYKColor[1, 0, 0, 0], 1/2]", "CMYKColor[1/2, 0, 0, 1/2]", 0);
    assert_eval_eq("Lighter[Hue[0, 1, 1/2, 1/4], 1/2]", "Hue[0, 1/2, 3/4, 1/4]", 0);
    assert_eval_eq("Darker[Hue[1/3]]", "Hue[1/3, 1, 2/3]", 0);
    assert_eval_eq("Lighter[{Red, Blue}, 0]", "{RGBColor[1, 0, 0], RGBColor[0, 0, 1]}", 0);
    assert_eval_eq("Darker[{Red, White}, 1]", "{RGBColor[0, 0, 0], GrayLevel[0]}", 0);
    assert_eval_eq("Graphics[{Darker[Red], Point[{0, 0}]}][[1, 1]]", "RGBColor[2/3, 0, 0]", 0);
    /* Not a colour, symbolic or out-of-range fraction: unevaluated. */
    assert_eval_eq("Lighter[x]", "Lighter[x]", 0);
    assert_eval_eq("Darker[Red, t]", "Darker[RGBColor[1, 0, 0], t]", 0);
    assert_eval_eq("Darker[Red, 2]", "Darker[RGBColor[1, 0, 0], 2]", 0);
    assert_eval_eq("Lighter[{Red, x}]", "Lighter[{RGBColor[1, 0, 0], x}]", 0);
    assert_eval_eq("Attributes[Lighter]", "{Protected}", 0);
    assert_eval_eq("Attributes[Darker]", "{Protected}", 0);
}

void test_style_directive_symbols(void) {
    assert_eval_eq("Dashed", "Dashing[{Small, Small}]", 0);
    assert_eval_eq("Dotted", "Dashing[{0, Small}]", 0);
    assert_eval_eq("DotDashed", "Dashing[{0, Small, Small, Small}]", 0);
    assert_eval_eq("Thick", "Thickness[Large]", 0);
    assert_eval_eq("Thin", "Thickness[Tiny]", 0);
    assert_eval_eq("Directive[Red, Dashed]", "Directive[RGBColor[1, 0, 0], Dashing[{Small, Small}]]", 0);

    /* The shared size resolution both back ends use (plot width 500). */
    double v, d[GFX_MAX_DASH];
    int nd;
    Expr* e = evaluate(parse_expression("PointSize[0.1]"));
    ASSERT(gfx_point_radius_pts(e, 500.0, &v) && fabs(v - 25.0) < 1e-9);  /* diameter 50 */
    expr_free(e);
    e = evaluate(parse_expression("Thickness[0.01]"));
    ASSERT(gfx_thickness_pts(e, 500.0, &v) && fabs(v - 5.0) < 1e-9);
    expr_free(e);
    e = evaluate(parse_expression("AbsoluteThickness[2]"));
    ASSERT(gfx_thickness_pts(e, 500.0, &v) && fabs(v - 2.0) < 1e-9);
    expr_free(e);
    e = evaluate(parse_expression("Dashing[{1/100, 1/50}]"));
    ASSERT(gfx_dash_pts(e, 500.0, d, GFX_MAX_DASH, &nd) && nd == 2
           && fabs(d[0] - 5.0) < 1e-9 && fabs(d[1] - 10.0) < 1e-9);
    expr_free(e);
    e = evaluate(parse_expression("Dashing[{}]"));
    ASSERT(gfx_dash_pts(e, 500.0, d, GFX_MAX_DASH, &nd) && nd == 0);
    expr_free(e);
}

void test_plot_pole_range(void) {
    /* Adaptive samples cluster at the break. Keep the samples, but expose
     * a range representative of the visible branches to every front end. */
    assert_eval_eq("p = Plot[1/x,{x,-1,1}]; r = PlotRange[p][[2]];"
                   "-15 < First[r] < -8 && 8 < Last[r] < 15", "True", 0);
    assert_eval_eq("q = Plot[1/x,{x,-1,1},PlotRange->All];"
                   "p[[1]] === q[[1]] && Last[PlotRange[q][[2]]] > 1000", "True", 0);
    assert_eval_eq("f[t_] = 1/t; p = Quiet[Plot[f[x],{x,-1,1},PlotRange->Automatic]];"
                   "r = PlotRange[p][[2]]; -15 < First[r] < -8 && 8 < Last[r] < 15", "True", 0);
    assert_eval_eq("PlotRange[Plot[1/x,{x,-1,1},PlotRange->{-4,5}]][[2]]",
                   "{-4.0, 5.0}", 0);
    assert_eval_eq("Last[PlotRange[Plot[1/(x^2 + 0.0001),{x,-1,1}]][[2]]] > 9999", "True", 0);
    assert_eval_eq("r = PlotRange[Plot[{1/x,200 x},{x,-1,1}]][[2]]; r == {-200,200}", "True", 0);
    assert_eval_eq("Abs[Last[PlotRange[Plot[1/(x-0.17),{x,-1,1}]][[2]]]] < 25", "True", 0);
    assert_eval_eq("PlotRange[Plot[Sign[x],{x,-1,1}]][[2]]", "{-1.0, 1.0}", 0);
    /* A resolved narrow summit elsewhere on the same branch is real. */
    assert_eval_eq("r = PlotRange[Plot[1/x + 100 Exp[-1000 (x-0.5)^2],{x,-1,1}]][[2]];"
                   "90 < Last[r] < 110", "True", 0);
    assert_eval_leak_free("Plot[1/x,{x,-1,1},PlotRange->Automatic]");
    assert_eval_eq("Clear[f,p,q,r]", "Null", 0);
}

/* A one-sided super-polynomial blow-up (the essential singularity of
 * Exp[1/x] at 0+, which tends to 0 from the left) is trimmed like a pole,
 * both at an interior break and at an end of the range the curve stops short
 * of.  Before, only a break with a runaway on BOTH sides was trimmed, so the
 * 10^226 spike set the range and flattened the curve. */
void test_plot_essential_singularity_range(void) {
    assert_eval_eq("ok[f_, r_, lo_, hi_] := Module[{y = PlotRange[Plot[f, r]][[2]]},"
                   " lo[[1]] <= y[[1]] <= lo[[2]] && hi[[1]] <= y[[2]] <= hi[[2]]]", "Null", 0);
    assert_eval_eq("{ok[Exp[1/x], {x,-2,2}, {0,0}, {2,50}], ok[Exp[1/x], {x,-5,5}, {0,0}, {1.3,50}],"
                   " ok[Exp[1/x], {x,-1,1}, {0,0}, {2.8,50}], ok[Exp[1/x], {x,0,3}, {1.39,1.4}, {2,50}],"
                   " ok[x Exp[1/x], {x,-2,2}, {-1.3,-1.2}, {2,50}]}",
                   "{True, True, True, True, True}", 0);
    /* An open end with a pole (1/x stops short of 0) is trimmed too. */
    assert_eval_eq("ok[1/x, {x,0,3}, {0.33,0.34}, {1,50}]", "True", 0);
    /* Unchanged: genuine growth up to a sampled end, slow divergence (Log),
     * bounded curves, and two-sided poles. */
    assert_eval_eq("PlotRange[Plot[Exp[x], {x,0,10}]][[2]] == {1., Exp[10.]}", "True", 0);
    assert_eval_eq("ok[Log[x], {x,0,5}, {-7,-6}, {1.6,1.61}]", "True", 0);
    assert_eval_eq("PlotRange[Plot[x^2, {x,-2,2}]][[2]][[2]] == 4.", "True", 0);
    assert_eval_eq("{ok[Exp[-1/x^2], {x,-2,2}, {0,0}, {0.77,0.78}], ok[Sin[1/x], {x,-1,1}, {-1,-0.99}, {0.99,1}],"
                   " ok[Exp[1/x^2], {x,-2,2}, {1.28,1.29}, {10,12}], ok[Tan[x], {x,-5,5}, {-8,-5}, {5,8}],"
                   " ok[1/x, {x,-1,1}, {-15,-8}, {8,15}]}",
                   "{True, True, True, True, True}", 0);
    assert_eval_eq("Clear[ok]", "Null", 0);
}

/* Representatives of tools/plot_range_sweep.m (one per failure class found,
 * plus growth that must be shown in full). */
void test_plot_range_sweep_representatives(void) {
    assert_eval_eq("ok[f_, r_, lo_, hi_] := Module[{y = PlotRange[Plot[f, r]][[2]]},"
                   " lo[[1]] <= y[[1]] <= lo[[2]] && hi[[1]] <= y[[2]] <= hi[[2]]]", "Null", 0);
    /* a pole a sample lands on to within an ulp (Gamma at -0.9999999999999999
     * is -9.0*10^15; Tan at the range end -Pi/2 is -1.6*10^16): was BLOWN-UP */
    assert_eval_eq("{ok[Gamma[x], {x,-4,4}, {-10,-5}, {6,30}], ok[Tan[x], {x,-Pi/2,Pi/2}, {-10,-3}, {3,10}],"
                   " ok[Gamma[x] Gamma[1 - x], {x,-2,2}, {-50,-3}, {3,50}]}",
                   "{True, True, True}", 0);
    /* a pole no sample hits, odd and even order, no symbolic exclusion: was BLOWN-UP */
    assert_eval_eq("{ok[PolyGamma[0, x], {x,-3,3}, {-20,-2}, {1,20}], ok[Beta[x, 2], {x,-3,3}, {-10,-4}, {0.2,10}],"
                   " ok[Gamma[x]^2, {x,-3,3}, {0.78,0.79}, {12.5,40}]}",
                   "{True, True, True}", 0);
    /* a branch between two even-order poles bottoms out above the band, and a
     * machine kernel that declines x < 0 (left to the interpreter): the left
     * branches of the trigamma (minima near 9) were missing: was OVER-TRIMMED */
    assert_eval_eq("ok[PolyGamma[1, x], {x,-3,3}, {0.39,0.4}, {9.6,100}]", "True", 0);
    assert_eval_eq("Min[Cases[Plot[PolyGamma[1, x], {x,-3,3}], Line[l_] :> l[[All, 1]], Infinity]] < -2.9",
                   "True", 0);
    /* the interpreter's fallback is a silent probe: no overflow message */
    assert_eval_eq("Check[Plot[Exp[1/x^2], {x,-2,2}]; Plot[x^(-1/3), {x,0,2}]; True, False]", "True", 0);
    /* genuine growth up to a closed end is shown in full */
    assert_eval_eq("{PlotRange[Plot[x^10, {x,0,3}]][[2]] == {0., 59049.},"
                   " PlotRange[Plot[2^x, {x,0,20}]][[2]] == {1., 1048576.},"
                   " PlotRange[Plot[Exp[x^2], {x,-3,3}]][[2, 2]] == Exp[9.],"
                   " PlotRange[Plot[Sinh[x], {x,-5,5}]][[2]] == {-Sinh[5.], Sinh[5.]},"
                   " ok[Erfi[x], {x,-3,3}, {-1631,-1629}, {1629,1631}], ok[AiryBi[x], {x,-10,3}, {-0.5,-0.4}, {14,14.1}],"
                   " ok[Gamma[x], {x,0.5,6}, {0.88,0.89}, {120,120}], ok[x Sin[x], {x,0,20}, {-18,-17}, {17,19}]}",
                   "{True, True, True, True, True, True, True, True}", 0);
    assert_eval_eq("Clear[ok]", "Null", 0);
}

/* Issue #349: a point where an intermediate overflows a machine number
 * (E^(0.4 x) past x = 1774) has a perfectly ordinary value (1); the compiled
 * sampler declines it and the interpreter, whose arithmetic leaves the machine
 * range, answers it.  The curve ran to 1774 only. */
void test_plot_intermediate_overflow(void) {
    assert_eval_eq("xs[g_] := With[{l = Cases[g, Line[p_] :> p, Infinity]}, {Min[l[[All, All, 1]]], Max[l[[All, All, 1]]], Min[l[[All, All, 2]]], Max[l[[All, All, 2]]]}]",
                   "Null", 0);
    assert_eval_eq("h349[x_] = E^(0.4 x)/(E^(0.4 x) + 1); xs[Plot[h349[x], {x, 0, 4000}]]", "{0.0, 4000.0, 0.5, 1.0}", 0);
    assert_eval_eq("xs[Plot[E^(0.4 x)/(E^(0.4 x) + 1), {x, 0, 4000}]][[2]]", "4000.0", 0);
    assert_eval_eq("xs[Plot[E^x/(E^x + 1), {x, 0, 4000}]][[2]]", "4000.0", 0);
    assert_eval_eq("xs[Plot[2^x/(2^x + x), {x, 0, 4000}]][[2]]", "4000.0", 0);
    assert_eval_eq("xs[Plot[x^200/(x^200 + 1), {x, 0, 4000}]][[2]]", "4000.0", 0);
    assert_eval_eq("xs[Plot[1/(1 + E^(-x)), {x, -4000, 4000}]][[{1, 2}]]", "{-4000.0, 4000.0}", 0);
    assert_eval_eq("xs[Plot[Sinh[x]/Cosh[x], {x, 0, 2000}]][[2]]", "2000.0", 0);
    /* a declined point is a silent probe: no overflow message, Check sees none */
    assert_eval_eq("Check[Plot[h349[x], {x, 0, 4000}]; True, False]", "True", 0);
    assert_eval_eq("Clear[xs, h349]", "Null", 0);
}

/* Issue #354: a complex intermediate is no gap when the value is real:
 * Re[Sqrt[r]] is 0 for r < 0.  The compiled program reads Re of a Real as the
 * identity and declines Sqrt of a negative; the interpreter answers the point.
 * The curve started at 0, and the real parts of eigenvalues were empty. */
void test_plot_complex_intermediate(void) {
    assert_eval_eq("xr[g_] := With[{l = Cases[g, Line[p_] :> p, Infinity]}, {Min[l[[All, All, 1]]], Max[l[[All, All, 1]]]}]",
                   "Null", 0);
    assert_eval_eq("a354[r_] = Re[Sqrt[r]]; c354[r_] = Im[Sqrt[r]]; e354[r_] = Re[(1 + Sqrt[1 - r^2])/2]; "
                   "f354[r_] = Re[Log[r]]; ev354[r_] = Eigenvalues[{{0, 1}, {-1, r}}];", "Null", 0);
    assert_eval_eq("{xr[Plot[a354[r], {r, -2, 2}]], xr[Plot[c354[r], {r, -2, 2}]], xr[Plot[e354[r], {r, -2, 2}]]}",
                   "{{-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}}", 0);
    assert_eval_eq("{xr[Plot[f354[r], {r, -2, 2}]], xr[Plot[Re[ev354[r][[1]]], {r, -1, 4}]], xr[Plot[Re[Sqrt[r]], {r, -2, 2}]]}",
                   "{{-2.0, 2.0}, {-1.0, 4.0}, {-2.0, 2.0}}", 0);
    assert_eval_eq("xr[Plot[Re[ev354[r]], {r, -1, 4}]]", "{-1.0, 4.0}", 0);
    /* the values are the real ones: Re[Sqrt[r]] = 0 left of 0, Im[Sqrt[r]] = Sqrt[-r] */
    assert_eval_eq("With[{l = Cases[Plot[{a354[r], c354[r]}, {r, -2, 2}], Line[p_] :> p, Infinity]}, "
                   "{Max[Abs[Select[l[[1]], #[[1]] < 0 &][[All, 2]]]], "
                   "Max[Abs[(Sqrt[-#[[1]]] - #[[2]]) & /@ Select[l[[2]], #[[1]] < 0 &]]] < 10^-12}]",
                   "{0.0, True}", 0);
    /* only a final non-real value is a gap */
    assert_eval_eq("xr[Plot[Sqrt[r], {r, -2, 2}]][[1]] >= 0", "True", 0);
    assert_eval_eq("Clear[xr, a354, c354, e354, f354, ev354]", "Null", 0);
}

/* Issue #358: a Plot past the blow-up of an NDSolve solution.  The last
 * interval extrapolates to 10^163: such samples are gaps, so the curve ends at
 * the blow-up and the range is the solution's.  An ordinary extrapolation is
 * drawn to the end of the range, in one piece.  The time was $MessageList,
 * rebuilt at each of the 47000 dmval messages (11 s). */
void test_plot_past_blow_up(void) {
    assert_eval_eq("s358 = Quiet[NDSolve[{y'[t] == 0.23 y[t] (1 - y[t]/1300) - 100, y[0] == 1000}, y[t], {t, 0, 52}]];"
                   " f358[t_] = y[t] /. s358[[1]]; p358 = Plot[f358[t], {t, 0, 52}];"
                   " l358 = Cases[p358, Line[q_] :> q, Infinity];"
                   " {Length[l358], 34.5 < l358[[1, -1, 1]] < 34.69, l358[[1, 1]],"
                   " Min[Abs[Cases[p358, (PlotRange -> r_) :> r[[2, 1]], Infinity]]] < 10^4}",
                   "{1, True, {0.0, 1000.0}, True}", 0);
    assert_eval_eq("s358 = NDSolve[{y'[t] == -y[t], y[0] == 1}, y[t], {t, 0, 3}]; g358[t_] = y[t] /. s358[[1]];"
                   " l358 = Cases[Plot[g358[t], {t, 0, 6}], Line[q_] :> q, Infinity]; {Length[l358], l358[[1, -1, 1]]}",
                   "{1, 6.0}", 0);
}

/* Issue #360: small jumps open like large ones, also inside a definition. */
void test_plot_small_jumps_open(void) {
    assert_eval_eq("np360[g_] := Length[Cases[g, _Line, Infinity]]; f360[t_] = E^(-t/5) (t/2 - Floor[t/2]);"
                   " {np360[Plot[Mod[t, 2], {t, 0, 8}]], np360[Plot[Cos[Mod[t, 2]], {t, 0, 6}]],"
                   " np360[Plot[f360[t], {t, 0, 20}]], np360[Plot[E^(-t/5) (t/2 - Floor[t/2]), {t, 0, 20}]]}",
                   "{4, 3, 10, 10}", 0);
}

/* Issue #357: a smooth curve whose range is mostly a tiny tail keeps its
 * peak, in one piece.  The sampler's singularity test compared a one-ulp
 * difference with the displayed height, which the tail makes tiny, so the
 * slope near the peak read as a jump and the peak was trimmed away (the
 * highest point of E^(-x^2) on {-20, 20} was 1.1*10^-31, in 2 pieces).
 * hp[g] is {highest point of the drawn Lines, number of Line pieces}; bb[h]
 * hides h from the symbolic Exclusions, so a pole or jump inside it is seen
 * by the sampler's own test only. */
void test_plot_tiny_tail_keeps_peak(void) {
    assert_eval_eq("hp[g_] := With[{ls = Cases[g, Line[l_] :> l, Infinity]},"
                   " {Max[Flatten[ls, 1][[All, 2]]], Length[ls]}]; bb[h_][x_?NumericQ] := h[x]", "Null", 0);
    assert_eval_eq("in[{y_, n_}, {lo_, hi_}, m_] := lo <= y <= hi && n == m", "Null", 0);
    /* the issue's four cases */
    assert_eval_eq("{in[hp[Plot[E^(-x^2), {x, -20, 20}]], {0.999, 1}, 1],"
                   " in[hp[Plot[E^(-x), {x, 1, 100}, PlotRange -> All]], {0.3678, 0.3679}, 1],"
                   " in[hp[Plot[x^3 E^(-x), {x, 0, 100}]], {1.344, 1.345}, 1],"
                   " in[hp[Plot[E^(-(x - 10.)^2/(2 0.5^2))/(Sqrt[2 Pi] 0.5), {x, -0.4, 16.4}]], {0.7978, 0.7979}, 1]}",
                   "{True, True, True, True}", 0);
    /* the boundaries the reporter found (1 to 70 was right, 1 to 80 not;
     * +-12 right, +-14 not), and the hidden body (no symbolic Exclusions) */
    assert_eval_eq("{in[hp[Plot[E^(-x), {x, 1, 70}]], {0.3678, 0.3679}, 1],"
                   " in[hp[Plot[E^(-x), {x, 1, 80}]], {0.3678, 0.3679}, 1],"
                   " in[hp[Plot[E^(-x^2), {x, -12, 12}]], {0.999, 1}, 1],"
                   " in[hp[Plot[E^(-x^2), {x, -14, 14}]], {0.999, 1}, 1],"
                   " in[hp[Plot[bb[E^(-#^2) &][x], {x, -20, 20}]], {0.999, 1}, 1],"
                   " in[hp[Plot[E^(-x^2), {x, -20, 20}, Exclusions -> None]], {0.999, 1}, 1]}",
                   "{True, True, True, True, True, True}", 0);
    /* poles and jumps keep their breaks: symbolic, and hidden from Exclusions */
    assert_eval_eq("{in[hp[Plot[Tan[x], {x, -5, 5}]], {6, Infinity}, 5],"
                   " in[hp[Plot[bb[Tan][x], {x, -5, 5}]], {6, Infinity}, 5],"
                   " in[hp[Plot[1/x, {x, -1, 1}]], {10, Infinity}, 2],"
                   " in[hp[Quiet[Plot[bb[1/(# - 0.3001234567) &][x], {x, -1, 1}]]], {10, Infinity}, 2],"
                   " in[hp[Plot[Floor[x], {x, -3, 3}]], {2, 2}, 6],"
                   " in[hp[Plot[Sign[x], {x, -1, 1}]], {1, 1}, 2],"
                   " in[hp[Plot[UnitStep[x], {x, -1, 1}]], {1, 1}, 2]}",
                   "{True, True, True, True, True, True, True}", 0);
    /* the gamma and polygamma poles of c9c17fe29, hidden from Exclusions */
    assert_eval_eq("{in[hp[Plot[bb[Gamma][x], {x, -4, 4}]], {16, Infinity}, 5],"
                   " in[hp[Plot[bb[Gamma[#]^2 &][x], {x, -3, 3}]], {16, Infinity}, 4],"
                   " in[hp[Plot[bb[PolyGamma[0, #] &][x], {x, -3, 3}]], {8, Infinity}, 4],"
                   " in[hp[Plot[bb[PolyGamma[1, #] &][x], {x, -3, 3}]], {62, Infinity}, 4]}",
                   "{True, True, True, True}", 0);
    /* a pole and a peak with a tiny tail: the pole breaks, the peak stays */
    assert_eval_eq("{in[hp[Plot[1/(x - 1) + E^(-x^2), {x, -20, 20}]], {1, Infinity}, 2],"
                   " in[hp[Quiet[Plot[bb[1/(# - 1.0001234567) + E^(-#^2) &][x], {x, -20, 20}]]], {1, Infinity}, 2],"
                   " in[hp[Quiet[Plot[bb[E^(-#^2) + 10^-40/(# - 15.0001234567) &][x], {x, -20, 20}]]], {0.999, 1}, 2]}",
                   "{True, True, True}", 0);
    /* an oscillation under a tiny tail: its extrema scatter by ~45 ulps from
     * the rounding of x^2 and 50 x, at zero slope -- no break */
    assert_eval_eq("in[hp[Plot[E^(-x^2) Sin[50 x], {x, -20, 20}]], {0.96, 0.97}, 1]", "True", 0);
    /* steps taller than the displayed band: a break when the step is more
     * than 10^-9 of the values beside it (10^-12 on 0, 10^-6 on 1); 10^-12
     * on a background of 1 is below that resolution and stays joined, as
     * does a step that is itself the displayed height */
    assert_eval_eq("{hp[Plot[bb[10^-12 UnitStep[# - 0.3001234567] &][x], {x, -1, 1},"
                   " PlotRange -> {-10^-13, 10^-13}]][[2]],"
                   " hp[Plot[bb[1 + 10^-6 UnitStep[# - 0.3001234567] &][x], {x, -1, 1},"
                   " PlotRange -> {1 - 10^-7, 1 + 2 10^-7}]][[2]],"
                   " hp[Plot[bb[1 + 10^-12 UnitStep[# - 0.3001234567] &][x], {x, -1, 1},"
                   " PlotRange -> {1 - 10^-13, 1 + 2 10^-13}]][[2]],"
                   " hp[Plot[bb[1 + 10^-12 UnitStep[# - 0.3001234567] &][x], {x, -1, 1}]][[2]]}",
                   "{2, 2, 1, 1}", 0);
    assert_eval_eq("Clear[hp, bb, in]", "Null", 0);
}

void test_single_curve_styles(void) {
    assert_eval_eq("s = {Thickness[0.03], Red}; "
                   "a = ParametricPlot[{t, t}, {t,0,1}, PlotStyle -> s, PlotLegends -> {\"a\"}];"
                   "a[[1,1,1]]", "Directive[Thickness[0.03], RGBColor[1, 0, 0]]", 0);
    assert_eval_eq("a[[-1,1,1]]", "RGBColor[1, 0, 0]", 0);
    assert_eval_eq("b = Plot[x, {x,0,1}, PlotStyle -> {Blue, Thickness[0.01]}];"
                   "b[[1,1,1]]", "Directive[RGBColor[0, 0, 1], Thickness[0.01]]", 0);
    assert_eval_eq("Cases[Show[a,b][[1]], _Thickness, Infinity]",
                   "{Thickness[0.03], Thickness[0.01]}", 0);
    assert_eval_eq("ListPlot[{1,2,3}, PlotStyle -> {PointSize[0.02], Red}][[1,1,1]]",
                   "Directive[PointSize[0.02], RGBColor[1, 0, 0]]", 0);
    assert_eval_eq("Plot[x, {x,0,1}, PlotStyle -> {{Red, Thickness[0.02]}, Blue}][[1,1,1]]",
                   "Directive[RGBColor[1, 0, 0], Thickness[0.02]]", 0);
    assert_eval_eq("Plot[x, {x,0,1}, PlotStyle -> {Red, Blue}, PlotLegends -> Automatic][[-1,1,1]]",
                   "RGBColor[0, 0, 1]", 0);
    /* No first-curve thickness outside its scope in Show. */
    assert_eval_eq("p = Plot[{x,-x}, {x,0,1}, PlotStyle -> {Thickness[0.02], Blue}];"
                   "Count[Show[p,Graphics[{}]][[1]], _Thickness, Infinity]", "1", 0);
    assert_eval_leak_free("Show[Plot[x,{x,0,1},PlotStyle->{Red,Thick}],Graphics[{}]]");
    assert_eval_eq("Clear[a,b,p,s]", "Null", 0);
}

/* A single ParametricPlot curve or region put its PlotStyle itself in the
 * legend's colour slot: Automatic, {} or Thickness[Large] instead of a colour. */
void test_parametricplot_single_legend_colour(void) {
    assert_eval_eq("Table[ParametricPlot[{t, t^2}, {t,0,1}, PlotStyle -> s, PlotLegends -> {\"a\"}][[-1,1,1]],"
                   " {s, {Automatic, {}, None, Thick, {Thick}, Red, {Red}, {Thick, Red}}}]",
                   "{RGBColor[0.2, 0.4, 0.8], RGBColor[0.2, 0.4, 0.8], RGBColor[0.2, 0.4, 0.8], "
                   "RGBColor[0.2, 0.4, 0.8], RGBColor[0.2, 0.4, 0.8], RGBColor[1, 0, 0], "
                   "RGBColor[1, 0, 0], RGBColor[1, 0, 0]}", 0);
    assert_eval_eq("Table[ParametricPlot[{u, v}, {u,0,1}, {v,0,1}, PlotPoints -> 3, PlotStyle -> s,"
                   " PlotLegends -> {\"a\"}][[-1,1,1]], {s, {Automatic, Thick, {Red, Thick}, Directive[Thick, Blue]}}]",
                   "{RGBColor[0.2, 0.4, 0.8], RGBColor[0.2, 0.4, 0.8], RGBColor[1, 0, 0], RGBColor[0, 0, 1]}", 0);
    assert_eval_leak_free("ParametricPlot[{t, t^2}, {t,0,1}, PlotStyle -> Thick, PlotLegends -> Automatic]");
}

/* PlotStyle -> {s1, s2, ...} was ignored for multi-curve plots (palette
 * colours only); each style is now baked into its curve, non-colour styles in
 * their own List scope, and legends show the styled colours. */
void test_plot_style_per_curve(void) {
    assert_eval_eq("g = Plot[{x, 2 x}, {x, 0, 1}, PlotPoints -> 2, MaxRecursion -> 0,"
                   " PlotStyle -> {Red, Directive[Blue, Dashed]}]; g[[1, 1]]",
                   "RGBColor[1, 0, 0]", 0);
    assert_eval_eq("g[[1, 3, 1]]", "Directive[RGBColor[0, 0, 1], Dashing[{Small, Small}]]", 0);
    assert_eval_eq("Head[g[[1, 3, 2]]]", "Line", 0);
    /* A style without a colour keeps the curve's palette colour. */
    assert_eval_eq("Head[Plot[{x, 2 x}, {x, 0, 1}, PlotStyle -> {Thick, Dashed}][[1, 1, 1, 1]]]",
                   "RGBColor", 0);
    assert_eval_eq("List @@ Plot[{x, 2 x}, {x, 0, 1}, PlotStyle -> {Red, Blue},"
                   " PlotLegends -> {\"a\", \"b\"}][[-1, All, 1]]",
                   "{RGBColor[1, 0, 0], RGBColor[0, 0, 1]}", 0);
    assert_eval_eq("ListPlot[{{1, 2, 3}, {3, 4, 5}}, PlotStyle -> {Red, Blue}][[1, {1, 3}]]",
                   "{RGBColor[1, 0, 0], RGBColor[0, 0, 1]}", 0);
    assert_eval_eq("ListPlot[{{1, 2, 3}, {3, 4, 5}}, PlotStyle -> {Red, PointSize[Large]}][[1, 3, 1]]",
                   "Directive[RGBColor[0.880722, 0.611041, 0.142051], PointSize[Large]]", 0);
    assert_eval_eq("ParametricPlot[{{t, t}, {t, 2 t}}, {t, 0, 1},"
                   " PlotStyle -> {Green, Red}][[1, 1]]", "RGBColor[0, 1, 0]", 0);
}

/* Bug: Line[{{0,0},{1/2,1}}] was dropped from the PDF (the writer read only
 * Integer/Real coordinates). Every primitive now reads exact values too. */
void test_export_pdf_exact_coordinates(void) {
    char* t = export_pdf_text("Graphics[Line[{{0, 0}, {1/2, 1}}]]", "/tmp/mathilda_test_rat.pdf");
    ASSERT(count_substr(t, " m\n") == 1 && count_substr(t, " l\n") >= 1);
    free(t);
    /* Point/Disk/Circle/Polygon/Arrow/Text with Rational and Pi/Sqrt coordinates. */
    t = export_pdf_text("Graphics[{Point[{1/3, 2/3}], Disk[{Pi/4, 1/4}, 1/10],"
                        " Circle[{3/4, 3/4}, 1/8], Polygon[{{0, 1/2}, {1/4, 1/2}, {1/8, 3/4}}],"
                        " Arrow[{{0, 0}, {Sqrt[2]/2, 1/2}}], Text[\"hi\", {Pi/4, 1/2}]}]",
                        "/tmp/mathilda_test_rat2.pdf");
    ASSERT(count_substr(t, " c\n") >= 12);          /* point + disk + circle: 3 x 4 Beziers */
    ASSERT(count_substr(t, "h f\n") >= 2);          /* polygon + arrowhead */
    ASSERT(strstr(t, "(hi) Tj") != NULL);
    free(t);
    /* Circle[] is the unit circle. */
    t = export_pdf_text("Graphics[Circle[]]", "/tmp/mathilda_test_circ.pdf");
    ASSERT(count_substr(t, " c\n") == 4);
    free(t);
}

/* Bug: the PDF ignored PlotStyle, Epilog/Prolog, AxesLabel, PlotLabel,
 * PlotLegends and Dashing. */
void test_export_pdf_options_and_directives(void) {
    char* t = export_pdf_text("Plot[x, {x, 0, 1}, PlotStyle -> Red]", "/tmp/mathilda_test_ps.pdf");
    ASSERT(strstr(t, "1.0000 0.0000 0.0000 RG") != NULL);
    free(t);
    t = export_pdf_text("Plot[x, {x, 0, 1}, PlotStyle -> Directive[Dashed, AbsoluteThickness[3]]]",
                        "/tmp/mathilda_test_dash.pdf");
    ASSERT(strstr(t, "[4.000 4.000] 0 d") != NULL);
    ASSERT(strstr(t, "3.000 w") != NULL);
    free(t);
    t = export_pdf_text("Graphics[{Dotted, Line[{{0, 0}, {1, 1}}]}]", "/tmp/mathilda_test_dot.pdf");
    ASSERT(strstr(t, "[0.000 4.000] 0 d 1 J") != NULL);   /* dots need round caps */
    free(t);
    t = export_pdf_text("Graphics[{Line[{{0, 0}, {1, 1}}]}, Epilog -> {Green, Line[{{0, 1}, {1, 0}}]},"
                        " Prolog -> {Blue, Rectangle[{0, 0}, {1, 1}]}]", "/tmp/mathilda_test_epi.pdf");
    ASSERT(strstr(t, "0.0000 1.0000 0.0000 RG") != NULL);
    ASSERT(strstr(t, "0.0000 0.0000 1.0000 rg") != NULL);
    /* Prolog draws beneath the primitives, Epilog over them. */
    ASSERT(strstr(t, "0.0000 0.0000 1.0000 rg") < strstr(t, "0.0000 1.0000 0.0000 RG"));
    free(t);
    t = export_pdf_text("Plot[{x, x^2}, {x, 0, 1}, AxesLabel -> {\"xlab\", \"ylab\"},"
                        " PlotLabel -> \"Title\", PlotLegends -> {\"alpha\", \"beta\"}]",
                        "/tmp/mathilda_test_lbl.pdf");
    ASSERT(strstr(t, "(xlab) Tj") && strstr(t, "(ylab) Tj") && strstr(t, "(Title) Tj"));
    ASSERT(strstr(t, "(alpha) Tj") && strstr(t, "(beta) Tj"));
    free(t);
    /* A directive set inside a List does not leak past it. */
    t = export_pdf_text("Graphics[{{Dashed, Line[{{0, 0}, {1, 1}}]}, Line[{{0, 1}, {1, 0}}]}]",
                        "/tmp/mathilda_test_scope.pdf");
    ASSERT(strstr(t, "[] 0 d") != NULL);
    free(t);
    /* Show[g1, g2] exports both inputs, each in its own style. */
    t = export_pdf_text("Show[Plot[x, {x, 0, 1}, PlotStyle -> Red], Plot[1 - x, {x, 0, 1}, PlotStyle -> Green]]",
                        "/tmp/mathilda_test_show.pdf");
    ASSERT(strstr(t, "1.0000 0.0000 0.0000 RG") && strstr(t, "0.0000 1.0000 0.0000 RG"));
    free(t);
}

void test_graphics_options_registered(void) {
    /* Options[Graphics] must list the options the renderer honours, not {}. */
    assert_eval_eq("Length[Options[Graphics]] > 0", "True", 0);
    assert_eval_eq("Options[Graphics, Axes]", "{Axes -> False}", 0);
    assert_eval_eq("Options[Graphics, PlotRange]",
                    "{PlotRange -> All}", 0);
    assert_eval_eq("OptionValue[Graphics, Frame]", "False", 0);
}

void test_show_merges_options(void) {
    assert_eval_eq("Show[Graphics[{Point[{0,0}]}], Axes -> True][[2]]",
                    "Axes -> True", 0);
}

/* Extract the AspectRatio value Plot embeds in the returned Graphics. */
#define ASPECT(plot) \
    "First[Cases[" plot ", (AspectRatio -> v_) -> v]]"
#define IMGSIZE(plot) \
    "First[Cases[" plot ", (ImageSize -> v_) -> v]]"

void test_plot_aspect_ratio_default(void) {
    /* Plot defaults to AspectRatio -> 1/GoldenRatio, injected as a real. */
    assert_eval_eq(
        "Abs[" ASPECT("Plot[Sin[x], {x, 0, 1}]") " - N[1/GoldenRatio]] < 10^-6",
        "True", 0);
}

void test_plot_aspect_ratio_explicit_number(void) {
    /* An explicit ratio is numericalized to a real (integers and rationals
     * alike), so the renderer -- which has no evaluator -- gets a number. */
    assert_eval_eq(
        "Abs[" ASPECT("Plot[Sin[x], {x, 0, 1}, AspectRatio -> 2]") " - 2] < 10^-6",
        "True", 0);
    assert_eval_eq(
        "Abs[" ASPECT("Plot[Sin[x], {x, 0, 1}, AspectRatio -> 3/4]") " - 0.75] < 10^-6",
        "True", 0);
    assert_eval_eq(
        "Abs[" ASPECT("Plot[Sin[x], {x, 0, 1}, AspectRatio -> 0.4]") " - 0.4] < 10^-6",
        "True", 0);
}

void test_plot_aspect_ratio_symbolic_constant(void) {
    /* Symbolic-numeric ratios (1/GoldenRatio, GoldenRatio) resolve too. */
    assert_eval_eq(
        "Abs[" ASPECT("Plot[Sin[x], {x, 0, 1}, AspectRatio -> 1/GoldenRatio]")
        " - N[1/GoldenRatio]] < 10^-6", "True", 0);
    assert_eval_eq(
        "Abs[" ASPECT("Plot[Sin[x], {x, 0, 1}, AspectRatio -> GoldenRatio]")
        " - N[GoldenRatio]] < 10^-6", "True", 0);
}

void test_plot_aspect_ratio_symbol_settings(void) {
    /* Automatic and Full are interpreted by the renderer; they pass through
     * the option list verbatim rather than being numericalized. */
    assert_eval_eq(ASPECT("Plot[Sin[x], {x, 0, 1}, AspectRatio -> Automatic]"),
                    "Automatic", 0);
    assert_eval_eq(ASPECT("Plot[Sin[x], {x, 0, 1}, AspectRatio -> Full]"),
                    "Full", 0);
}

void test_plot_image_size_passthrough(void) {
    /* ImageSize is copied onto the Graphics unchanged for the renderer. */
    assert_eval_eq(IMGSIZE("Plot[Sin[x], {x, 0, 1}, ImageSize -> 600]"),
                    "600", 0);
    assert_eval_eq(IMGSIZE("Plot[Sin[x], {x, 0, 1}, ImageSize -> {400, 300}]"),
                    "{400, 300}", 0);
}

void test_show_merges_frame_option(void) {
    /* Frame, like Axes, is copied verbatim onto the Show'd Graphics. */
    assert_eval_eq("Show[Graphics[{Point[{0,0}]}], Frame -> True][[2]]",
                    "Frame -> True", 0);
}

void test_plot_frame_passthrough(void) {
    /* Frame and its companion options pass through to the Graphics intact. */
    assert_eval_eq(
        "First[Cases[Plot[Sin[x], {x, 0, 1}, Frame -> True], (Frame -> v_) -> v]]",
        "True", 0);
    assert_eval_eq(
        "First[Cases[Plot[Sin[x], {x, 0, 1}, Frame -> True, FrameTicks -> None],"
        " (FrameTicks -> v_) -> v]]",
        "None", 0);
}

void test_plot_frame_suppresses_axes_default(void) {
    /* A frame replaces the interior axes cross, so Plot's Axes -> True default
     * is withheld when Frame -> True is supplied (matching Wolfram). */
    assert_eval_eq(
        "Cases[Plot[Sin[x], {x, 0, 1}, Frame -> True], (Axes -> _)]",
        "{}", 0);
    /* But Frame -> False leaves the axes default in place. */
    assert_eval_eq(
        "First[Cases[Plot[Sin[x], {x, 0, 1}, Frame -> False], (Axes -> v_) -> v]]",
        "True", 0);
    /* And a plain plot keeps Axes -> True. */
    assert_eval_eq(
        "First[Cases[Plot[Sin[x], {x, 0, 1}], (Axes -> v_) -> v]]",
        "True", 0);
}

void test_axes_origin_passthrough(void) {
    /* Absent by default (the renderer auto-computes the origin then). */
    assert_eval_eq("Cases[Plot[Sin[x], {x, 0, 1}], (AxesOrigin -> _)]", "{}", 0);
    assert_eval_eq(
        "First[Cases[Plot[Sin[x], {x, 0, 1}, AxesOrigin -> {1, 2}], (AxesOrigin -> v_) -> v]]",
        "{1, 2}", 0);
}

void test_axes_style_and_ticks_style_passthrough(void) {
    assert_eval_eq(
        "First[Cases[Plot[Sin[x], {x, 0, 1}, AxesStyle -> RGBColor[1, 0, 0]],"
        " (AxesStyle -> v_) -> v]]",
        "RGBColor[1, 0, 0]", 0);
    assert_eval_eq(
        "First[Cases[Plot[Sin[x], {x, 0, 1}, TicksStyle -> GrayLevel[0.5]],"
        " (TicksStyle -> v_) -> v]]",
        "GrayLevel[0.5]", 0);
}

void test_frame_label_and_rotate_label_passthrough(void) {
    assert_eval_eq(
        "First[Cases[Plot[Sin[x], {x, 0, 1}, Frame -> True, FrameLabel -> {\"t\", \"y\"}],"
        " (FrameLabel -> v_) -> v]]",
        "{\"t\", \"y\"}", 0);
    /* RotateLabel defaults to absent (the renderer treats unset as True). */
    assert_eval_eq("Cases[Plot[Sin[x], {x, 0, 1}], (RotateLabel -> _)]", "{}", 0);
    assert_eval_eq(
        "First[Cases[Plot[Sin[x], {x, 0, 1}, RotateLabel -> False], (RotateLabel -> v_) -> v]]",
        "False", 0);
}

void test_plot_range_padding_passthrough(void) {
    assert_eval_eq(
        "First[Cases[Plot[Sin[x], {x, 0, 1}, PlotRangePadding -> None],"
        " (PlotRangePadding -> v_) -> v]]",
        "None", 0);
    assert_eval_eq(
        "First[Cases[Plot[Sin[x], {x, 0, 1}, PlotRangePadding -> 0.2],"
        " (PlotRangePadding -> v_) -> v]]",
        "0.2", 0);
    assert_eval_eq(
        "First[Cases[Plot[Sin[x], {x, 0, 1}, PlotRangePadding -> {0.1, 0.3}],"
        " (PlotRangePadding -> v_) -> v]]",
        "{0.1, 0.3}", 0);
}

void test_grid_lines_passthrough(void) {
    /* Absent (no grid) by default. */
    assert_eval_eq("Cases[Plot[Sin[x], {x, 0, 1}], (GridLines -> _)]", "{}", 0);
    assert_eval_eq(
        "First[Cases[Plot[Sin[x], {x, 0, 1}, GridLines -> Automatic], (GridLines -> v_) -> v]]",
        "Automatic", 0);
    assert_eval_eq(
        "First[Cases[Plot[Sin[x], {x, 0, 1}, GridLines -> {{0, 0.5, 1}, None}],"
        " (GridLines -> v_) -> v]]",
        "{{0, 0.5, 1}, None}", 0);
    assert_eval_eq(
        "First[Cases[Plot[Sin[x], {x, 0, 1}, GridLinesStyle -> GrayLevel[0.8]],"
        " (GridLinesStyle -> v_) -> v]]",
        "GrayLevel[0.8]", 0);
}

void test_prolog_epilog_passthrough(void) {
    assert_eval_eq("Cases[Plot[Sin[x], {x, 0, 1}], (Prolog -> _) | (Epilog -> _)]", "{}", 0);
    assert_eval_eq(
        "First[Cases[Plot[Sin[x], {x, 0, 1}, Prolog -> {GrayLevel[0.9], Disk[{0, 0}, 1]}],"
        " (Prolog -> v_) -> v]]",
        "{GrayLevel[0.9], Disk[{0, 0}, 1]}", 0);
    /* Plot evaluates each option's RHS once before storing it (it must,
     * since it's HoldAll), so a named color constant like Red resolves to
     * its RGBColor[...] value here -- same as it would for a non-Held
     * Graphics[]'s own arguments. */
    assert_eval_eq(
        "First[Cases[Plot[Sin[x], {x, 0, 1}, Epilog -> {Red, Point[{0, 0}]}],"
        " (Epilog -> v_) -> v]]",
        "{RGBColor[1, 0, 0], Point[{0, 0}]}", 0);
}

void test_plot_style_validation(void) {
    assert_eval_eq("Quiet[Plot[x,{x,0,1},PlotStyle->{Red,0.015}]] === Plot[x,{x,0,1}]", "True", 0);
    assert_eval_eq("Quiet[Plot[x,{x,0,1},PlotStyle->1/20]] === Plot[x,{x,0,1}]", "True", 0);
    assert_eval_eq("Quiet[ListPlot[{1,2},PlotStyle->{Blue,0.015}]] === ListPlot[{1,2}]", "True", 0);
    assert_eval_eq("Quiet[ParametricPlot[{x,x},{x,0,1},PlotStyle->{Red,0.015}]] === "
                   "ParametricPlot[{x,x},{x,0,1}]", "True", 0);
    assert_eval_eq("FreeQ[Plot[x,{x,0,1},PlotStyle->{Red,Thickness[0.015]}],_Thickness]", "False", 0);
    assert_eval_eq("FreeQ[ListPlot[{1,2},PlotStyle->{Blue,PointSize[0.03]}],_PointSize]", "False", 0);
    assert_eval_eq("Quiet[Plot[{x,x^2},{x,0,1},PlotStyle->{{Red,0.015},{Blue,0.015}},"
                   "PlotLegends->{\"a\",\"b\"}]] === Plot[{x,x^2},{x,0,1},PlotLegends->{\"a\",\"b\"}]", "True", 0);
    assert_eval_eq("Quiet[Plot[x,{x,0,1},PlotStyle->{{{Red,badPen}}}]] === Plot[x,{x,0,1}]", "True", 0);
    assert_eval_eq("Quiet[ListPlot[{1,2},PlotStyle->{Red,\"abc\"}]] === ListPlot[{1,2}]", "True", 0);
    assert_eval_eq("Quiet[ParametricPlot[{x,x},{x,0,1},PlotStyle->badPen[1]]] === "
                   "ParametricPlot[{x,x},{x,0,1}]", "True", 0);
    assert_eval_eq("Quiet[PolarPlot[1,{x,0,1},PlotStyle->badPen]] === PolarPlot[1,{x,0,1}]", "True", 0);
    assert_eval_eq("Quiet[ParametricPlot3D[{x,x,x},{x,0,1},PlotStyle->{{Red,1}}]] === "
                   "ParametricPlot3D[{x,x,x},{x,0,1}]", "True", 0);
    assert_eval_eq("s = Directive[Red,0.015,badPen,badPen[2],\"abc\",Directive[Thick,3]];"
                   "a = Plot[x,{x,0,1},PlotStyle->s,PlotLegends->{\"x\"}];"
                   "a === Plot[x,{x,0,1},PlotStyle->Directive[Red,Directive[Thick]],"
                   "PlotLegends->{\"x\"}]", "True", 0);
    assert_eval_eq("a[[-1,1,1]]", "RGBColor[1, 0, 0]", 0);
    assert_eval_eq("Length[s]", "6", 0);
    assert_eval_eq("Plot[x,{x,0,1},PlotStyle->Directive[Red,{badPen,Blue}]] === "
                   "Plot[x,{x,0,1},PlotStyle->Directive[Red,{Blue}]]", "True", 0);
    assert_eval_eq("Clear[s,a]", "Null", 0);
    assert_eval_leak_free("Quiet[Plot[x,{x,0,1},PlotStyle->{{Red,Thick},{Blue,badPen}}]]");
    assert_eval_leak_free("Plot[x,{x,0,1},PlotStyle->Directive[Red,0.015]]");
}

void test_named_color_constants_resolve(void) {
    /* Bare Graphics[] isn't Held, so named colors resolve at construction
     * time regardless of Plot's evaluate-once-in-split_options fix. */
    assert_eval_eq("FullForm[Red]", "RGBColor[1, 0, 0]", 0);
    assert_eval_eq("FullForm[Graphics[{Blue, Point[{0,0}]}]]",
                    "Graphics[List[RGBColor[0, 0, 1], Point[List[0, 0]]]]", 0);
    /* And inside a Plot option, via the evaluate-once fix. */
    assert_eval_eq(
        "First[Cases[Plot[Sin[x], {x, 0, 1}, PlotStyle -> Green], (PlotStyle -> v_) -> v]]",
        "RGBColor[0, 1, 0]", 0);
    assert_eval_eq(
        "First[Cases[Plot[Sin[x], {x, 0, 1}, Background -> LightGray], (Background -> v_) -> v]]",
        "GrayLevel[0.85]", 0);
    /* Black/White are grey levels, not RGB (matching WL's InputForm). */
    assert_eval_eq("FullForm[Black]", "GrayLevel[0]", 0);
    assert_eval_eq("FullForm[White]", "GrayLevel[1]", 0);
    /* The light variants resolve to their RGBColor[...] literals too. */
    assert_eval_eq("FullForm[LightRed]", "RGBColor[1, 0.85, 0.85]", 0);
    assert_eval_eq("FullForm[LightPurple]", "RGBColor[0.94, 0.88, 0.94]", 0);
    /* ?Red inspects the symbol, not its value (Information is HoldFirst). */
    assert_eval_eq("StringTake[Information[Red], 3]", "\"Red\"", 0);
    /* Docstrings are now sourced from info.c. */
    assert_eval_eq("StringTake[Information[LightOrange], 11]", "\"LightOrange\"", 0);
}

void test_hue_color_directive(void) {
    assert_eval_eq("Graphics[{Hue[0.5], Point[{0,0}]}]", "-Graphics-", 0);
    assert_eval_eq(
        "First[Cases[Plot[Sin[x], {x, 0, 1}, PlotStyle -> Hue[0.5]], (PlotStyle -> v_) -> v]]",
        "Hue[0.5]", 0);
}

void test_cmykcolor_directive(void) {
    /* CMYKColor is an inert, protected style head: it stays unevaluated and
     * carries the Protected attribute, with its docstring set in info.c. */
    assert_eval_eq("Attributes[CMYKColor]", "{Protected}", 0);
    assert_eval_eq("FullForm[CMYKColor[0.1, 0.2, 0.3, 0.4]]",
                    "CMYKColor[0.1, 0.2, 0.3, 0.4]", 0);
    assert_eval_eq("StringTake[Information[CMYKColor], 9]", "\"CMYKColor\"", 0);
    /* All its surface forms are accepted inside a Graphics[] without error. */
    assert_eval_eq("Head[Graphics[{CMYKColor[0, 1, 1, 0], Disk[]}]]", "Graphics", 0);
    assert_eval_eq("Head[Graphics[{CMYKColor[0, 1, 1], Disk[]}]]", "Graphics", 0);
    assert_eval_eq("Head[Graphics[{CMYKColor[0, 1, 1, 0, 0.5], Disk[]}]]", "Graphics", 0);
    assert_eval_eq("Head[Graphics[{CMYKColor[{0, 1, 1, 0}], Disk[]}]]", "Graphics", 0);
    assert_eval_eq("Head[Graphics[{CMYKColor[{0, 1, 1, 0, 0.5}], Disk[]}]]", "Graphics", 0);
    /* As a Plot directive it passes through verbatim (no auto RGB conversion). */
    assert_eval_eq(
        "First[Cases[Plot[Sin[x], {x, 0, 1}, PlotStyle -> CMYKColor[1, 0, 0, 0]],"
        " (PlotStyle -> v_) -> v]]",
        "CMYKColor[1, 0, 0, 0]", 0);
}

void test_color_function_builds_per_segment_colors(void) {
    /* Without ColorFunction, a smooth curve over a small range is a single
     * Line[] run. With it, each segment gets its own color directive +
     * 2-point Line[] pair, so the primitive count grows well past 1. */
    assert_eval_eq("Length[Plot[Sin[x], {x, 0, 1}][[1]]]", "1", 0);
    assert_eval_eq(
        "Length[Plot[Sin[x], {x, 0, 1}, ColorFunction -> \"Rainbow\"][[1]]] > 1",
        "True", 0);
    /* "Rainbow" resolves to a Hue[...] directive (the first primitive). */
    assert_eval_eq(
        "Head[Plot[Sin[x], {x, 0, 1}, ColorFunction -> \"Rainbow\"][[1]][[1]]]",
        "Hue", 0);
}

void test_filling_builds_polygon(void) {
    /* Default Filling -> Axis: Opacity[0.3], then the fill Polygon[], then
     * (since ColorFunction isn't also set) a colour restore, before the
     * curve's own Line[] outline. */
    assert_eval_eq("Head[Plot[Sin[x], {x, 0, 1}, Filling -> Axis][[1]][[1]]]", "Opacity", 0);
    assert_eval_eq("Head[Plot[Sin[x], {x, 0, 1}, Filling -> Axis][[1]][[2]]]", "Polygon", 0);
    /* No Filling -> no Polygon at all. */
    assert_eval_eq("Cases[Plot[Sin[x], {x, 0, 1}][[1]], Polygon[___]]", "{}", 0);
    /* An explicit FillingStyle is used directly (no Opacity bracketing). */
    assert_eval_eq(
        "Head[Plot[Sin[x], {x, 0, 1}, Filling -> Axis, FillingStyle -> Red][[1]][[1]]]",
        "RGBColor", 0);
}

/* Regression test for a real bug: a fill segment that crosses the baseline
 * (e.g. one sample point just above Filling -> Axis's y=0, the next just
 * below) used to become a single self-intersecting "bowtie" quad, which
 * render.c's triangle-fan Polygon fill turned into a stray sliver right at
 * the crossing (visible as a small misplaced triangle in an actual
 * screenshot). build_fill_quads now splits any baseline-crossing segment
 * into two plain triangles instead of one quad. */
void test_filling_splits_at_baseline_crossing(void) {
    /* x in [-0.1, 0.1] straddles Sin's zero at x=0: with just 2 plot
     * points (one negative y, one positive y) and recursion disabled, the
     * single sampled segment crosses the baseline, so it must become two
     * 3-vertex triangles, not one 4-vertex quad. */
    assert_eval_eq(
        "Cases[Plot[Sin[x], {x, -0.1, 0.1}, Filling -> Axis, MaxRecursion -> 0,"
        " PlotPoints -> 2][[1]], Polygon[pts_] :> Length[pts]]",
        "{3, 3}", 0);
    /* x in [0.1, 0.3] stays entirely positive: the single segment doesn't
     * cross the baseline, so it's the plain 4-vertex quad. */
    assert_eval_eq(
        "Cases[Plot[Sin[x], {x, 0.1, 0.3}, Filling -> Axis, MaxRecursion -> 0,"
        " PlotPoints -> 2][[1]], Polygon[pts_] :> Length[pts]]",
        "{4}", 0);
}

void test_plot_legends_metadata(void) {
    /* Absent by default. */
    assert_eval_eq("Cases[Plot[Sin[x], {x, 0, 1}], $PlotLegendData[___]]", "{}", 0);
    /* "Expressions": label derived from the function itself. */
    assert_eval_eq(
        "Cases[Plot[Sin[x], {x, 0, 1}, PlotLegends -> \"Expressions\"], $PlotLegendData[___]]",
        "{$PlotLegendData[{RGBColor[0.2, 0.4, 0.8], \"Sin[x]\"}]}", 0);
    /* An explicit label list is used as given, paired with the palette
     * colors for a multi-curve plot. */
    assert_eval_eq(
        "Cases[Plot[{Sin[x], Cos[x]}, {x, 0, 1}, PlotLegends -> {\"s\", \"c\"}], $PlotLegendData[___]]",
        "{$PlotLegendData[{RGBColor[0.368417, 0.506779, 0.709798], \"s\"},"
        " {RGBColor[0.880722, 0.611041, 0.142051], \"c\"}]}", 0);
}

/* ColorFunctionScaling -> False must hand the colour function the RAW value.
 *
 * The clamp that belongs to the scaling branch used to be applied to both, so
 * every cell below 0 (or above 1) got the colour of the nearest endpoint. A
 * signed field then renders as a uniform block -- which looks exactly like a
 * correct plot of a field that really is constant, so nothing about the picture
 * gives the mistake away. */
void test_densityplot_unscaled_color_function_gets_raw_value(void) {
    assert_eval_eq(
        "Union[Cases[DensityPlot[-0.5, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 2,"
        " ColorFunctionScaling -> False,"
        " ColorFunction -> Function[z, RGBColor[0., 0., -z]]],"
        " RGBColor[__], Infinity]]",
        "{RGBColor[0.0, 0.0, 0.5]}", 0);
    /* Above 1 is raw too, not pinned to the top of the ramp. */
    assert_eval_eq(
        "Union[Cases[DensityPlot[3.0, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 2,"
        " ColorFunctionScaling -> False,"
        " ColorFunction -> Function[z, GrayLevel[z/4]]],"
        " GrayLevel[_], Infinity]]",
        "{GrayLevel[0.75]}", 0);
    /* Default (scaling on) still normalises: a constant field maps to t = 0. */
    assert_eval_eq(
        "Union[Cases[DensityPlot[-0.5, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 2,"
        " ColorFunction -> Function[z, RGBColor[0., 0., z]]],"
        " RGBColor[__], Infinity]]",
        "{RGBColor[0.0, 0.0, 0.0]}", 0);
}

/* ArrayPlot: default ColorFunction is the shared "Greyscale" ramp (white at
 * the minimum, black at the maximum) -- Mathematica's own ArrayPlot default,
 * reusing named_color_ramp rather than a bespoke palette. */
void test_arrayplot_returns_graphics_head(void) {
    assert_eval_eq("Head[ArrayPlot[{{1,2},{3,4}}]]", "Graphics", 0);
}

void test_blue_green_yellow(void) {
    /* Plot primitives and the legend use different interfaces to one ramp. */
    const double samples[][4] = {
        {0.0, 0.122103, 0.00901808, 0.398260},
        {0.2, 0.0867346, 0.3233424, 0.5177146},
        {0.5, 0.175507, 0.652273, 0.528496},
        {1.0, 0.914809, 0.897673, 0.350652}
    };
    for (size_t i = 0; i < sizeof samples / sizeof samples[0]; i++) {
        double rgb[3];
        ASSERT(resolve_ramp_to_rgb("BlueGreenYellow", samples[i][0], rgb, rgb + 1, rgb + 2));
        Expr* c = named_color_ramp("BlueGreenYellow", samples[i][0]);
        ASSERT(c && c->type == EXPR_FUNCTION && c->data.function.arg_count == 3);
        for (int j = 0; j < 3; j++) {
            double v;
            ASSERT(expr_to_real_double(c->data.function.args[j], &v));
            ASSERT(fabs(rgb[j] - samples[i][j+1]) < 1e-10 && fabs(v - rgb[j]) < 1e-10);
        }
        expr_free(c);
    }
    assert_eval_eq("Length[Union[Cases[RegionPlot3D[x < 0, {x,-1,1}, {y,-1,1}, {z,2,5},"
                   " PlotPoints -> 4, ColorFunction -> \"BlueGreenYellow\"][[1]], _RGBColor, Infinity]]] > 2",
                   "True", 0);
}

void test_arrayplot_default_greyscale_color(void) {
    assert_eval_eq(
        "Union[Cases[ArrayPlot[{{1,2},{3,4}}], GrayLevel[__], Infinity]]",
        "{GrayLevel[0.0], GrayLevel[0.333333], GrayLevel[0.666667], GrayLevel[1.0]}", 0);
}

/* A matrix whose entries are already colour literals paints each cell that
 * colour directly, in row-major order, instead of deriving one from
 * ColorFunction -- lets ArrayPlot double as a raw pixel-grid renderer. */
void test_arrayplot_color_matrix_passthrough(void) {
    assert_eval_eq(
        "Cases[ArrayPlot[{{Red, Blue}, {Blue, Red}}], RGBColor[__], Infinity]",
        "{RGBColor[1, 0, 0], RGBColor[0, 0, 1], RGBColor[0, 0, 1], RGBColor[1, 0, 0]}", 0);
}

/* Numeric and colour cells freely mix within the same array: a cell that is
 * already a colour literal paints directly (bypassing ColorFunction) while
 * the rest of the array still follows the normal greyscale heatmap. */
void test_arrayplot_mixed_numeric_and_color_cells(void) {
    assert_eval_eq(
        "Union[Cases[ArrayPlot[{{1, 0, Pink}, {0, 1, Red}}], RGBColor[__], Infinity]]",
        "{RGBColor[1, 0, 0], RGBColor[1, 0.5, 0.5]}", 0);
    assert_eval_eq(
        "Union[Cases[ArrayPlot[{{1, 0, Pink}, {0, 1, Red}}], GrayLevel[__], Infinity]]",
        "{GrayLevel[0.0], GrayLevel[1.0]}", 0);
}

void test_arrayplot_invalid_args_stay_unevaluated(void) {
    assert_eval_eq("ArrayPlot[foo]", "ArrayPlot[foo]", 0);
    /* A cell that is neither numeric nor a colour literal leaves the whole
     * call unevaluated, matching the "can't evaluate this" convention. */
    assert_eval_eq("ArrayPlot[{{1, 2, foo}}]", "ArrayPlot[{{1, 2, foo}}]", 0);
}

/* Mesh -> All draws (rows+1) horizontal + (cols+1) vertical grid Lines. */
void test_arrayplot_mesh_option(void) {
    assert_eval_eq(
        "Length[Cases[ArrayPlot[{{1,2},{3,4}}, Mesh -> All], Line[__], Infinity]]",
        "6", 0);
}

/* AspectRatio defaults to rows/cols so cells render square, unless the
 * caller overrides it. */
void test_arrayplot_aspect_ratio_matches_dimensions(void) {
    assert_eval_eq(
        "Cases[ArrayPlot[{{1,2,3},{4,5,6}}], Rule[AspectRatio, r_] :> r]",
        "{0.666667}", 0);
}

/* ColorRules gives an explicit colour to cells matching a named value,
 * checked before ColorFunction; cells matching no rule still fall through
 * to the normal scaled ColorFunction colour (not left grey/uncoloured). */
void test_arrayplot_color_rules_override_matching_cells(void) {
    assert_eval_eq(
        "Union[Cases[ArrayPlot[{{1,0},{0,1}}, ColorRules -> {1 -> Pink, 0 -> Yellow}],"
        " RGBColor[__], Infinity]]",
        "{RGBColor[1, 0.5, 0.5], RGBColor[1, 1, 0]}", 0);
    /* A value with no matching rule keeps the default greyscale mapping. */
    assert_eval_eq(
        "Union[Cases[ArrayPlot[{{1,0,0.5},{0,1,0.5}}, ColorRules -> {1 -> Pink, 0 -> Yellow}],"
        " GrayLevel[__], Infinity]]",
        "{GrayLevel[0.5]}", 0);
    /* ColorRules -> None is equivalent to omitting the option. */
    assert_eval_eq(
        "ArrayPlot[{{1,2},{3,4}}, ColorRules -> None] === ArrayPlot[{{1,2},{3,4}}]",
        "True", 0);
}

void test_region_function_and_exclusions_split_domain(void) {
    /* RegionFunction excludes the middle band -- two disjoint runs. */
    assert_eval_eq(
        "Length[Plot[Sin[x], {x, -3, 3}, RegionFunction -> (Abs[#1] > 1 &)][[1]]]",
        "2", 0);
    /* Exclusions forces a break at x=0 even though Sin is perfectly smooth
     * there. */
    assert_eval_eq(
        "Length[Plot[Sin[x], {x, -3, 3}, Exclusions -> {0}][[1]]]",
        "2", 0);
    /* Exclusions -> {x == a} (an equation) is accepted too. */
    assert_eval_eq(
        "Length[Plot[Sin[x], {x, -3, 3}, Exclusions -> {x == 0}][[1]]]",
        "2", 0);
}

void test_label_style_passthrough(void) {
    assert_eval_eq(
        "First[Cases[Plot[Sin[x], {x, 0, 1}, LabelStyle -> Red], (LabelStyle -> v_) -> v]]",
        "RGBColor[1, 0, 0]", 0);
    /* An explicit AxesStyle still passes through distinctly -- the
     * fallback-vs-override resolution itself happens in render.c at draw
     * time, not in this structural passthrough. */
    assert_eval_eq(
        "First[Cases[Plot[Sin[x], {x, 0, 1}, LabelStyle -> Red, AxesStyle -> Blue],"
        " (AxesStyle -> v_) -> v]]",
        "RGBColor[0, 0, 1]", 0);
}

/* ---- ListPlot: symbolic Graphics[...] construction ---- */

void test_listplot_returns_graphics_head(void) {
    assert_eval_eq("Head[ListPlot[{1, 4, 9}]]", "Graphics", 0);
    /* A non-list / all-missing argument leaves ListPlot unevaluated. */
    assert_eval_eq("ListPlot[x]", "ListPlot[x]", 0);
    assert_eval_eq("ListPlot[{}]", "ListPlot[{}]", 0);
    assert_eval_eq("ListPlot[{a, b, c}]", "ListPlot[{a, b, c}]", 0);
}

void test_listplot_heights_form(void) {
    /* {y1,...,yn} -> points {i, yi}. */
    assert_eval_eq("FullForm[ListPlot[{1, 4, 9}][[1]]]",
        "List[Point[List[List[1.0, 1.0], List[2.0, 4.0], List[3.0, 9.0]]]]", 0);
    /* Data is evaluated (ListPlot is not HoldAll), so Table works. */
    assert_eval_eq("Length[ListPlot[Table[i^2, {i, 1, 5}]][[1, 1, 1]]]", "5", 0);
    /* A non-numeric height is missing; its index slot is skipped. */
    assert_eval_eq("FullForm[ListPlot[{1, x, 3}][[1]]]",
        "List[Point[List[List[1.0, 1.0], List[3.0, 3.0]]]]", 0);
}

void test_listplot_pairs_form(void) {
    /* {{x,y},...} -> the given points (one Point primitive). */
    assert_eval_eq("FullForm[ListPlot[{{0, 0}, {1, 1}, {2, 4}}][[1]]]",
        "List[Point[List[List[0.0, 0.0], List[1.0, 1.0], List[2.0, 4.0]]]]", 0);
}

void test_listplot_datarange_maps_heights(void) {
    /* DataRange -> {xmin, xmax} spreads heights uniformly across the range. */
    assert_eval_eq("FullForm[ListPlot[{1, 4, 9}, DataRange -> {0, 1}][[1]]]",
        "List[Point[List[List[0.0, 1.0], List[0.5, 4.0], List[1.0, 9.0]]]]", 0);
}

void test_listplot_joined_emits_line(void) {
    /* Joined -> True draws a Line polyline instead of a Point cloud. */
    assert_eval_eq("Head[ListPlot[{{1, 1}, {2, 4}}, Joined -> True][[1, 1]]]",
        "Line", 0);
    assert_eval_eq("Head[ListPlot[{{1, 1}, {2, 4}}][[1, 1]]]", "Point", 0);
}

void test_listplot_multiple_datasets_get_palette(void) {
    /* A list of sublists that aren't 2-pairs is several datasets, each
     * prefixed by a distinct palette colour directive. */
    assert_eval_eq(
        "Cases[ListPlot[{{1, 2, 3}, {4, 5, 6}}][[1]], RGBColor[___]]",
        "{RGBColor[0.368417, 0.506779, 0.709798],"
        " RGBColor[0.880722, 0.611041, 0.142051]}", 0);
    /* DataRange -> All forces a flat list of pairs to be read as datasets. */
    assert_eval_eq(
        "Length[Cases[ListPlot[{{1, 1}, {2, 4}}, DataRange -> All][[1]], Point[___]]]",
        "2", 0);
}

void test_listplot_filling_builds_stems(void) {
    /* Filling -> Axis draws one vertical stem Line per point to y = 0,
     * wrapped in Opacity, then restores the curve colour before the points. */
    assert_eval_eq(
        "Length[Cases[ListPlot[{1, 4, 9}, Filling -> Axis][[1]], Line[___]]]",
        "3", 0);
    assert_eval_eq(
        "MemberQ[ListPlot[{1, 4, 9}, Filling -> Axis][[1]], Opacity[0.3]]",
        "True", 0);
}

void test_listplot_joined_filling_builds_polygons(void) {
    /* Joined -> True with Filling fills the continuous region under the
     * connecting curve with Polygon[] quads (one per segment), not isolated
     * per-point stem Lines -- so there are no fill Lines, only the single
     * joined curve Line, and at least one Polygon. */
    assert_eval_eq(
        "Length[Cases[ListPlot[{0, 1, 2, 3}, Joined -> True, Filling -> Axis][[1]],"
        " Polygon[___]]] >= 1", "True", 0);
    /* Three points -> one connecting Line, and no stem Lines were emitted. */
    assert_eval_eq(
        "Length[Cases[ListPlot[{0, 1, 2, 3}, Joined -> True, Filling -> Axis][[1]],"
        " Line[___]]]", "1", 0);
    /* A segment crossing the baseline (y: 1 -> -1) splits into two triangles. */
    assert_eval_eq(
        "Length[Cases[ListPlot[{1, -1}, Joined -> True, Filling -> Axis][[1]],"
        " Polygon[pts_] :> Length[pts]]]", "2", 0);
}

void test_listplot_default_options_injected(void) {
    /* ListPlot injects Axes -> True and AspectRatio -> 1/GoldenRatio. */
    assert_eval_eq("First[Cases[ListPlot[{1, 2, 3}], (Axes -> v_) -> v]]", "True", 0);
    assert_eval_eq(
        "Abs[First[Cases[ListPlot[{1, 2, 3}], (AspectRatio -> v_) -> v]]"
        " - N[1/GoldenRatio]] < 10^-6", "True", 0);
    /* An explicit PlotStyle is passed through and suppresses the default. */
    assert_eval_eq(
        "First[Cases[ListPlot[{1, 2}, PlotStyle -> Red], (PlotStyle -> v_) -> v]]",
        "RGBColor[1, 0, 0]", 0);
}

void test_listplot_options_registered(void) {
    assert_eval_eq("Options[ListPlot, Joined]", "{Joined -> False}", 0);
    assert_eval_eq("Options[ListPlot, DataRange]", "{DataRange -> Automatic}", 0);
}

void test_listplot_legends_metadata(void) {
    assert_eval_eq("Cases[ListPlot[{1, 2, 3}], $PlotLegendData[___]]", "{}", 0);
    assert_eval_eq(
        "Cases[ListPlot[{{1, 2, 3}, {4, 5, 6}}, PlotLegends -> {\"a\", \"b\"}],"
        " $PlotLegendData[___]]",
        "{$PlotLegendData[{RGBColor[0.368417, 0.506779, 0.709798], \"a\"},"
        " {RGBColor[0.880722, 0.611041, 0.142051], \"b\"}]}", 0);
}

#ifdef USE_GRAPHICS
/* The frame minor-tick subdivision policy frame_minor_divs() lives in
 * render.c; exercise it directly. A "nice" step (1/2/5 x 10^k) chooses round
 * minor spacings: 1 -> fifths, 2 -> quarters, 5 -> fifths, across magnitudes. */
void test_frame_minor_divs_policy(void) {
    ASSERT(frame_minor_divs(1.0)   == 5);
    ASSERT(frame_minor_divs(2.0)   == 4);
    ASSERT(frame_minor_divs(5.0)   == 5);
    ASSERT(frame_minor_divs(10.0)  == 5);
    ASSERT(frame_minor_divs(20.0)  == 4);
    ASSERT(frame_minor_divs(50.0)  == 5);
    ASSERT(frame_minor_divs(0.1)   == 5);
    ASSERT(frame_minor_divs(0.2)   == 4);
    ASSERT(frame_minor_divs(0.5)   == 5);
    ASSERT(frame_minor_divs(0.0)   == 5); /* degenerate guard */
}

/* The window-shaping policy gfx_window_height() lives in render.c, which is
 * only compiled with a live Raylib; exercise it directly here. data_w/data_h
 * model a wide, short curve (Sin over a wide x-range). */
void test_window_height_policy(void) {
    const double dw = 12.0, dh = 2.0; /* data extent: ratio 1/6 */

    /* Explicit ratio shapes the window: height = round(width * a). */
    ASSERT(gfx_window_height(800, 600, 1.0, false, false, dw, dh) == 800);
    ASSERT(gfx_window_height(800, 600, 0.5, false, false, dw, dh) == 400);
    ASSERT(gfx_window_height(1000, 600, 0.618034, false, false, dw, dh) == 618);

    /* Automatic (aspect <= 0) follows the data ratio data_h/data_w. */
    ASSERT(gfx_window_height(1200, 600, -1.0, false, false, dw, dh) == 200);

    /* Full keeps the ImageSize box untouched (data stretches to fill it). */
    ASSERT(gfx_window_height(800, 600, 0.75, true, false, dw, dh) == 600);

    /* A pinned height (ImageSize -> {w,h}) wins over AspectRatio. */
    ASSERT(gfx_window_height(400, 400, 2.0, false, true, dw, dh) == 400);

    /* Extreme ratios clamp to the screen-friendly [100, 2000] band. */
    ASSERT(gfx_window_height(800, 600, 0.01, false, false, dw, dh) == 100);
    ASSERT(gfx_window_height(800, 600, 50.0, false, false, dw, dh) == 2000);
}

/* Regression test for a real bug (reported via screenshot): ArrayPlot's
 * default AspectRatio -> rows/cols, combined with Frame's fixed-pixel
 * margins (not proportional between width and height), made the coloured
 * grid letterbox inside its own frame instead of filling it edge-to-edge.
 * gfx_window_height alone sizes the *window* to match the aspect ratio;
 * gfx_window_height_fit_region additionally corrects for the margins so
 * the *region* the data actually renders into hits it. */
void test_window_height_fit_region_no_letterbox(void) {
    const double dw = 20.0, dh = 8.0;   /* an 8-row x 20-col ArrayPlot */
    double a = dh / dw;                 /* AspectRatio -> rows/cols = 0.4 */
    long width = 640;

    long naive_h = gfx_window_height(width, 480, a, false, false, dw, dh);
    long fit_h   = gfx_window_height_fit_region(width, naive_h, a, false, false,
                                                dw, dh, /*frame=*/true, /*axes=*/false,
                                                /*frame_label=*/false);

    float mL, mR, mT, mB;
    gfx_horizontal_margins((float)width, true, false, false, &mL, &mR);
    double reg_w = width - mL - mR;

    /* The corrected height's region matches the target ratio closely. */
    gfx_vertical_margins((float)fit_h, true, false, false, &mT, &mB);
    double reg_h = fit_h - mT - mB;
    ASSERT(fabs(reg_h / reg_w - a) < 0.01);

    /* The naive (pre-fix) height's region does not -- confirms this case
     * actually exercises the bug rather than one margins already got right. */
    gfx_vertical_margins((float)naive_h, true, false, false, &mT, &mB);
    double naive_reg_h = naive_h - mT - mB;
    ASSERT(fabs(naive_reg_h / reg_w - a) > 0.05);

    /* height_pinned / aspect_full: no-op, matching gfx_window_height. */
    ASSERT(gfx_window_height_fit_region(width, 480, a, true, false, dw, dh, true, false, false) == 480);
    ASSERT(gfx_window_height_fit_region(width, 480, a, false, true, dw, dh, true, false, false) == 480);

    /* Neither Frame nor Axes: nothing to correct for. */
    ASSERT(gfx_window_height_fit_region(width, naive_h, a, false, false, dw, dh, false, false, false) == naive_h);
}

/* Regression test for a real bug (reported via screenshot): raster export
 * (Export["f.png", ArrayPlot[...]]/DensityPlot) sized the offscreen canvas to
 * a fixed 4:3 shape, ignoring the plot's AspectRatio, so graphics_render_in_region
 * letterboxed every square/aspect-driven plot with wide left/right padding
 * while the top and bottom filled -- the "horizontal padding far too large"
 * report. graphics_raster_dims now sizes the canvas from AspectRatio exactly as
 * the on-screen window does, so the margin-reduced DATA REGION matches the data
 * aspect and the plot fills its frame edge-to-edge. */
void test_raster_dims_no_letterbox(void) {
    /* A square 3x3 ArrayPlot: Frame -> True, Axes -> False, AspectRatio -> 1
     * (rows/cols), PlotRange -> {{0,3},{0,3}}. */
    struct Expr* parsed = parse_expression("ArrayPlot[{{1,2,3},{4,5,6},{7,8,9}}]");
    ASSERT(parsed != NULL);
    Expr* g = evaluate(parsed);
    expr_free(parsed);
    ASSERT(g != NULL && g->type == EXPR_FUNCTION);

    int w = 0, h = 0;
    graphics_raster_dims(g, &w, &h);
    ASSERT(w > 0 && h > 0);

    /* The margin-reduced region (same Frame margins the renderer uses) must
     * match the data aspect of 1 -- i.e. no horizontal (or vertical) padding. */
    float mL, mR, mT, mB;
    gfx_horizontal_margins((float)w, /*frame=*/true, /*axes=*/false, /*label=*/false, &mL, &mR);
    gfx_vertical_margins((float)h, /*frame=*/true, /*axes=*/false, /*label=*/false, &mT, &mB);
    double reg_w = (double)w - mL - mR;
    double reg_h = (double)h - mT - mB;
    ASSERT(reg_w > 0 && reg_h > 0);
    ASSERT(fabs(reg_h / reg_w - 1.0) < 0.02);

    expr_free(g);

    /* A pinned ImageSize -> {w,h} must win over AspectRatio (the user asked for
     * that exact box), matching Mathematica. */
    parsed = parse_expression(
        "ArrayPlot[{{1,2,3},{4,5,6},{7,8,9}}, ImageSize -> {400, 300}]");
    ASSERT(parsed != NULL);
    g = evaluate(parsed);
    expr_free(parsed);
    graphics_raster_dims(g, &w, &h);
    ASSERT(w == 400 && h == 300);
    expr_free(g);
}

/* Regression test for a real bug: Polygon[] silently rendered nothing for
 * a clockwise vertex list (e.g. {{0,0},{0,1},{1,1},{1,0}}, the natural
 * reading order for a square's corners) because raylib's DrawTriangleFan
 * requires counter-clockwise winding, while Mathematica's Polygon[]
 * imposes no winding convention on the caller. polygon_signed_area's sign
 * is what the renderer checks to decide whether to reverse the vertex
 * list before drawing -- confirmed by an actual screenshot during
 * development (a un-reversed clockwise square rendered as a blank
 * window), not just reasoned about. */
void test_polygon_signed_area_winding_detection(void) {
    /* Coordinates here are post-y-negation draw space (what render.c
     * actually feeds polygon_signed_area), matching the exact failing case:
     * Polygon[{{0,0},{0,1},{1,1},{1,0}}] -- the natural reading order for a
     * unit square's corners -- becomes (0,0),(0,-1),(1,-1),(1,0) in draw
     * space, which has positive signed area (the renderer reverses it). */
    double cw_x[4] = { 0, 0, 1, 1 };
    double cw_y[4] = { 0, -1, -1, 0 };
    ASSERT(polygon_signed_area(cw_x, cw_y, 4) > 0.0);

    /* The reverse vertex ordering of the same square: negative area --
     * already correctly wound, the renderer leaves it alone. */
    double ccw_x[4] = { 1, 1, 0, 0 };
    double ccw_y[4] = { 0, -1, -1, 0 };
    ASSERT(polygon_signed_area(ccw_x, ccw_y, 4) < 0.0);

    /* A degenerate (zero-area) "polygon" -- e.g. all points collinear --
     * is neither winding; must not crash or loop. */
    double line_x[3] = { 0, 1, 2 };
    double line_y[3] = { 0, 0, 0 };
    ASSERT(polygon_signed_area(line_x, line_y, 3) == 0.0);
}

/* The CMYK->RGB conversion cmyk_to_rgb() lives in render.c (USE_GRAPHICS only);
 * exercise the subtractive-model math and the [0,1] input clipping directly. */
void test_cmyk_to_rgb_conversion(void) {
    double r, g, b;
    /* Pure black ink (k=1) is black regardless of c/m/y. */
    cmyk_to_rgb(0, 0, 0, 1, &r, &g, &b);
    ASSERT(r == 0.0 && g == 0.0 && b == 0.0);
    /* No ink at all is white. */
    cmyk_to_rgb(0, 0, 0, 0, &r, &g, &b);
    ASSERT(r == 1.0 && g == 1.0 && b == 1.0);
    /* Full cyan -> pure red's complement: (0,1,1) in RGB. */
    cmyk_to_rgb(1, 0, 0, 0, &r, &g, &b);
    ASSERT(r == 0.0 && g == 1.0 && b == 1.0);
    /* Full magenta -> (1,0,1); full yellow -> (1,1,0). */
    cmyk_to_rgb(0, 1, 0, 0, &r, &g, &b);
    ASSERT(r == 1.0 && g == 0.0 && b == 1.0);
    cmyk_to_rgb(0, 0, 1, 0, &r, &g, &b);
    ASSERT(r == 1.0 && g == 1.0 && b == 0.0);
    /* Half black darkens an otherwise white pixel by half. */
    cmyk_to_rgb(0, 0, 0, 0.5, &r, &g, &b);
    ASSERT(r == 0.5 && g == 0.5 && b == 0.5);
    /* Out-of-range inputs clip to [0,1] (negative c -> 0, k>1 -> 1 -> black). */
    cmyk_to_rgb(-1, 0, 0, 0, &r, &g, &b);
    ASSERT(r == 1.0 && g == 1.0 && b == 1.0);
    cmyk_to_rgb(0, 0, 0, 2, &r, &g, &b);
    ASSERT(r == 0.0 && g == 0.0 && b == 0.0);
}

/* Render `src` offscreen at w x h; NULL (test skipped) unless opted in.
 * Opt-in (MATHILDA_TEST_RASTER=1) rather than automatic: Raylib's InitWindow
 * segfaults inside GLFW when the session exists but no monitor is usable
 * (display asleep or locked), which gui_session_available() cannot detect,
 * and that would take the whole suite down on such a machine. */
static unsigned char* render_src(const char* src, int w, int h, int* ow, int* oh) {
    const char* opt = getenv("MATHILDA_TEST_RASTER");
    if (!opt || !opt[0] || !gui_session_available()) return NULL;
    struct Expr* parsed = parse_expression(src);
    ASSERT(parsed != NULL);
    Expr* g = evaluate(parsed);
    expr_free(parsed);
    unsigned char* px = graphics_render_rgba(g, w, h, ow, oh);
    expr_free(g);
    return px;
}

/* Bug: the raster renderer read PointSize[d] as a RADIUS IN PLOT
 * COORDINATES, so over a large coordinate range (0..2000 here) PointSize[0.1]
 * was a 0.02-pixel dot and vanished from PNG exports, while the PDF (reading
 * it as a fraction of the plot width) drew it. Both now use Mathematica's
 * meaning: the diameter as a fraction of the plot width. */
void test_raster_point_size_fraction_of_width(void) {
    int w = 0, h = 0;
    unsigned char* px = render_src(
        "Graphics[{Red, PointSize[0.1], Point[{1000, 1000}]},"
        " PlotRange -> {{0, 2000}, {0, 2000}}]", 200, 200, &w, &h);
    if (!px) { printf("  (skipped: set MATHILDA_TEST_RASTER=1 with a live display)\n"); return; }
    /* Diameter 0.1 x 200 px = 20 px: the centre and a point 6 px off it are red. */
    const unsigned char* c = px + ((size_t)(h / 2) * w + w / 2) * 4;
    ASSERT(c[0] > 200 && c[1] < 80 && c[2] < 80);
    c = px + ((size_t)(h / 2) * w + w / 2 + 6) * 4;
    ASSERT(c[0] > 200 && c[1] < 80 && c[2] < 80);
    free(px);
}

/* Dashing reaches the raster renderer: a dashed horizontal line alternates
 * ink and paper along its row. */
void test_raster_dashing(void) {
    int w = 0, h = 0;
    unsigned char* px = render_src(
        "Graphics[{Black, AbsoluteThickness[3], AbsoluteDashing[{10, 10}],"
        " Line[{{0, 1}, {10, 1}}]}, PlotRange -> {{0, 10}, {0, 2}}]", 300, 100, &w, &h);
    if (!px) { printf("  (skipped: set MATHILDA_TEST_RASTER=1 with a live display)\n"); return; }
    int runs = 0, prev = -1;
    for (int x = 10; x < w - 10; x++) {
        const unsigned char* c = px + ((size_t)(h / 2) * w + x) * 4;
        int ink = c[0] < 128;
        if (ink != prev) { runs++; prev = ink; }
    }
    ASSERT(runs >= 10);            /* ~14 dashes + gaps across 280 px */
    free(px);
}
#endif

int main(void) {
    setenv("MATHILDA_NO_GRAPHICS_WINDOW", "1", 1);
    symtab_init();
    core_init();

    TEST(test_graphics_literal_construction);
    TEST(test_plot_returns_graphics_head);
    TEST(test_plot_invalid_args_stay_unevaluated);
    TEST(test_plot_honors_plot_points_option);
    TEST(test_show_requires_graphics_argument);
    TEST(test_export_graphics_pdf);
    TEST(test_show_combines_graphics);
    TEST(test_show_merges_plot_range);
    TEST(test_show_keeps_each_plot_style);
    TEST(test_style_directive_symbols);
    TEST(test_lighter_darker);
    TEST(test_plot_pole_range);
    TEST(test_plot_essential_singularity_range);
    TEST(test_plot_range_sweep_representatives);
    TEST(test_plot_tiny_tail_keeps_peak);
    TEST(test_plot_past_blow_up);
    TEST(test_plot_small_jumps_open);
    TEST(test_plot_intermediate_overflow);
    TEST(test_plot_complex_intermediate);
    TEST(test_single_curve_styles);
    TEST(test_parametricplot_single_legend_colour);
    TEST(test_plot_style_per_curve);
    TEST(test_export_pdf_exact_coordinates);
    TEST(test_export_pdf_options_and_directives);
    TEST(test_graphics_options_registered);
    TEST(test_show_merges_options);
    TEST(test_show_merges_frame_option);
    TEST(test_plot_frame_passthrough);
    TEST(test_plot_frame_suppresses_axes_default);
    TEST(test_plot_aspect_ratio_default);
    TEST(test_plot_aspect_ratio_explicit_number);
    TEST(test_plot_aspect_ratio_symbolic_constant);
    TEST(test_plot_aspect_ratio_symbol_settings);
    TEST(test_plot_image_size_passthrough);
    TEST(test_axes_origin_passthrough);
    TEST(test_axes_style_and_ticks_style_passthrough);
    TEST(test_frame_label_and_rotate_label_passthrough);
    TEST(test_plot_range_padding_passthrough);
    TEST(test_grid_lines_passthrough);
    TEST(test_prolog_epilog_passthrough);
    TEST(test_plot_style_validation);
    TEST(test_named_color_constants_resolve);
    TEST(test_hue_color_directive);
    TEST(test_cmykcolor_directive);
    TEST(test_color_function_builds_per_segment_colors);
    TEST(test_filling_builds_polygon);
    TEST(test_filling_splits_at_baseline_crossing);
    TEST(test_plot_legends_metadata);
    TEST(test_densityplot_unscaled_color_function_gets_raw_value);
    TEST(test_arrayplot_returns_graphics_head);
    TEST(test_blue_green_yellow);
    TEST(test_arrayplot_default_greyscale_color);
    TEST(test_arrayplot_color_matrix_passthrough);
    TEST(test_arrayplot_mixed_numeric_and_color_cells);
    TEST(test_arrayplot_invalid_args_stay_unevaluated);
    TEST(test_arrayplot_mesh_option);
    TEST(test_arrayplot_aspect_ratio_matches_dimensions);
    TEST(test_arrayplot_color_rules_override_matching_cells);
    TEST(test_region_function_and_exclusions_split_domain);
    TEST(test_label_style_passthrough);
    TEST(test_listplot_returns_graphics_head);
    TEST(test_listplot_heights_form);
    TEST(test_listplot_pairs_form);
    TEST(test_listplot_datarange_maps_heights);
    TEST(test_listplot_joined_emits_line);
    TEST(test_listplot_multiple_datasets_get_palette);
    TEST(test_listplot_filling_builds_stems);
    TEST(test_listplot_joined_filling_builds_polygons);
    TEST(test_listplot_default_options_injected);
    TEST(test_listplot_options_registered);
    TEST(test_listplot_legends_metadata);
#ifdef USE_GRAPHICS
    TEST(test_frame_minor_divs_policy);
    TEST(test_window_height_policy);
    TEST(test_window_height_fit_region_no_letterbox);
    TEST(test_raster_dims_no_letterbox);
    TEST(test_polygon_signed_area_winding_detection);
    TEST(test_cmyk_to_rgb_conversion);
    TEST(test_raster_point_size_fraction_of_width);
    TEST(test_raster_dashing);
#endif

    printf("All graphics tests passed!\n");
    symtab_clear();
    return 0;
}
