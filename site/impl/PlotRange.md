---
source: src/graphics/graphics_options.c
---
**What it is.** `PlotRange` is an option name; the symbol has no value of its own.

**Who reads it.** `gfx_plot_range_resolve` in `src/graphics/graphics_options.c` turns every accepted form
into one numeric pair per axis. A number or a single pair applies to the last axis, `All` and
`Automatic` fall back to the extent of the data, and equal ends are moved apart by 1 each way.
`gfx_plot_range_rule` rejects other values with `General::prng`. The plot functions call it when they
build their result and `gfx_store_plot_range` writes the numbers into the graphic together with a
padding. The data extent comes from `gfx_prims_extent`, or for curves from a robust band that
ignores runaway samples. The renderers in `render.c`, `render3d.c`, `graphics_export.c` and
`graphics_json.c` then clip to the stored numbers, and `AbsoluteOptions` reports them.
