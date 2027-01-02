---
source: src/graphics/listplot.c
---
**What it is.** `PlotMarkers` is an inert, protected option name registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** `split_options` in `src/graphics/listplot.c` recognises the option for `ListPlot` and
`DiscretePlot` and records only whether it was given with a value other than `None`. No drawing code uses
that flag: `emit_dataset` always writes one `Point` primitive for the data set, which the renderers draw as
disks. The option is accepted so that input which contains it still produces a plot.
