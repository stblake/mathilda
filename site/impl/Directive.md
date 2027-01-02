---
source: src/graphics/render.c
---
**What it is.** `Directive` is an inert, protected head registered by `register_inert` in
`src/graphics/graphics_init.c`. Its arguments evaluate normally, so `Red` inside it becomes
`RGBColor[1, 0, 0]`, and the wrapper stays.

**Who reads it.** In `src/graphics/render.c`, `draw_primitive` applies each argument in the current
style scope, unlike a `List`, which opens a new scope and restores the old style at its end.
`apply_directive` in `graphics_export.c` does the same for PDF output and `apply_style_2d` in
`graphics_json.c` for the notebook figure. The plot functions resolve `PlotStyle` entries with
`plot_curve_style` and `plot_series_style` in `plot_common.c`, which take a `Directive` as one
entry and cycle through the members of a list.
