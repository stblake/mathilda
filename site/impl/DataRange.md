---
source: src/graphics/listplot.c
---
**What it is.** `DataRange` is an inert, protected option name registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** Only the option reader of `src/graphics/listplot.c`, `split_options`, which is shared by
`ListPlot` and `DiscretePlot`. A pair of numbers sets the first and last x value, and the data reader places
the n heights at equal steps between them. `All` changes how the first argument is read: a flat list of
pairs becomes a list of data sets with the x values 1, 2, 3 and so on. Any other value sends
`ListPlot::drng`, and the plot is not made.
