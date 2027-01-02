---
source: src/graphics/listplot.c
---
**Algorithm.** `builtin_discreteplot` in `src/graphics/listplot.c` checks the iterator, then
`discrete_values` evaluates `Table[{n, f}, iterator]` for each function, so the variable is local and takes
exactly the listed values. Pairs whose value is not a real number are dropped. The pairs are sorted by the
variable and passed to `plot_datasets`, the routine behind `ListPlot`, where `split_options` reads the
options and `emit_dataset` writes the primitives. The default `Filling -> Axis` makes one two-point `Line`
for each value; with `Joined -> True` the area under the line is made of `Polygon` strips instead.

**Data structures.** Each sequence is an array of machine `(x, y)` pairs. The output is a `Graphics` object with one
multi-point `Point` or one `Line` per sequence, after its filling. Several sequences take their colours from the
fixed palette of ten, and a sequence without any value keeps its place in it.

**Complexity / limits.** One evaluation of `f` for each value of the variable. There is no adaptive sampling.
A bad iterator gives `DiscretePlot::eitr` or `DiscretePlot::iterb` and the call stays unevaluated.
