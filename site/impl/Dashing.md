---
source: src/graphics/plot_common.c
---
**What it is.** `Dashing` is an inert, protected directive registered by `register_inert` in
`src/graphics/graphics_init.c`. `Dashed`, `Dotted` and `DotDashed` evaluate to it.

**Who reads it.** `gfx_dash_pts` in `src/graphics/plot_common.c` converts the lengths to points. A
number is a fraction of the plot width; a size name comes from `gfx_named_size`. It doubles a list of
odd length, treats an empty or all-zero list as a solid line, keeps at most 64 lengths and rejects a
negative one. The window splits each line with `draw_polyline` (`render.c`), the PDF writer emits a
native dash array with round caps when a zero length is present (`set_stroke` in
`graphics_export.c`), and `graphics_json.c` writes the pattern for the notebook figure.
