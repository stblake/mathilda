---
source: src/graphics/graphics_export.c
---
**What it is.** `Text` is an inert, protected primitive registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** The PDF writer (`draw_prim` in `src/graphics/graphics_export.c`) turns the content
into characters with `text_string`, which passes anything but strings and numbers to the ordinary
printer. It measures the width with `graphics_helvetica_width`, from the standard Helvetica table, to
centre the label or apply the offset, and reads size and colour from a `Style` wrapper. The window
renderer (`draw_primitive` in `render.c`) centres the label at the point in the current colour.
`gfx_prims_extent` in `graphics_options.c` counts the position, not the width of the label, for the plot
range. `graphics_json.c` skips it.
