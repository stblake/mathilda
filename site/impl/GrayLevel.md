---
source: src/graphics/render.c
---
**What it is.** `GrayLevel` is an inert, protected colour head registered by `register_inert` in
`src/graphics/graphics_init.c`. It has no evaluation rule, so `GrayLevel[g]` stays as written.

**Who reads it.** `resolve_color` in `src/graphics/render.c` uses the one number for all three
channels when a picture is drawn in a window; an optional second number becomes the opacity. The PDF
writer (`graphics_export.c`) and the notebook writer (`graphics_json.c`) read the same form.
`eval_color_function` and `eval_color_function3` in `plot_common.c` accept it as the value of a
`ColorFunction`, and use `GrayLevel[0.5]` themselves when a colour function returns something that is
not a colour. `ld_blend_color` blends it towards 1 for `Lighter` and towards 0 for `Darker`.
