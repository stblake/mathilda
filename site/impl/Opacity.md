---
source: src/graphics/render.c
---
**What it is.** `Opacity` is an inert, protected directive registered by `register_inert` in
`src/graphics/graphics_init.c`. It has no evaluation rule.

**Who reads it.** `draw_primitive` in `src/graphics/render.c` stores the number as the alpha channel of
the current colour, so later lines and fills both use it; with a second argument it resolves that
colour first. The PDF writer in `graphics_export.c` keeps a separate opacity in its style state and
applies it to filled shapes only. `graphics_json.c` uses it as the fill opacity of the notebook
figure. `bake_node` in `render3d.c` reads it for three-dimensional polygons.

**Generated use.** `Filling` in the plot functions emits `Opacity[0.3]` before its polygons unless
`FillingStyle` gives another style.
