---
source: src/graphics/plot_common.c
---
**What it is.** `Thickness` is an inert, protected directive registered by `register_inert` in
`src/graphics/graphics_init.c`. `Thick` and `Thin` evaluate to `Thickness[Large]` and
`Thickness[Tiny]`.

**Who reads it.** `gfx_thickness_pts` in `src/graphics/plot_common.c` turns it into points: a number is
multiplied by the plot width, a size name is looked up by `gfx_named_size` (0.5, 1, 2 and 3 points).
The window renderer (`render.c`), the PDF writer (`apply_directive` in `graphics_export.c`) and the
notebook writer (`apply_style_2d` in `graphics_json.c`) all call this one function, so the three
agree. The PDF writer never strokes thinner than 0.4 points.
