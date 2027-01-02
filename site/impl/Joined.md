---
source: src/graphics/listplot.c
---
**What it is.** `Joined` is an inert, protected option name registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** `split_options` in `src/graphics/listplot.c`, for `ListPlot` and `DiscretePlot`. It sets one
flag, which is on only for the value `True`. `emit_dataset` then writes each data set as a single `Line`
instead of a single `Point`. With `Filling`, a joined data set is filled by `Polygon` strips below the line,
while separate points get one vertical line each.
