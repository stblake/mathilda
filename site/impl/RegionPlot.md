---
source: src/graphics/contourplot.c
---
**Algorithm.** `builtin_regionplot` in `src/graphics/contourplot.c` rewrites each predicate as
`If[pred, 1., 0.]` and samples it on a grid with `contour_grid`, the sampler shared with `ContourPlot`.
`region_primitives` then works cell by cell. A cell with all four corners inside is joined with its
neighbours in the row into one wide rectangle. A cell with mixed corners goes to `region_cell`, which
finds the crossing on each edge by repeated halving (`region_cut`), `MaxRecursion` times, and emits the
inside part as a polygon and the cut as a piece of the outline. The fill is drawn with opacity 0.3 unless a
colour is given, and the outline with `AbsoluteThickness[2]`.

**Data structures.** An array of `(nx + 1)(ny + 1)` machine numbers for each predicate, compiled sampling
functions where the predicate allows it, and an options record with the style, outline, mesh and legend
settings. `region_style` picks the style for each region. The result is a `Graphics` object made of
`Polygon` and `Line`.

**Complexity / limits.** Each predicate is evaluated about `nx ny` times, 5776 at the default 75 cells, plus a few
times per boundary cell. Detail within one cell is lost. When the region holds only two opposite corners of
a cell, they are drawn as two separate triangles.
