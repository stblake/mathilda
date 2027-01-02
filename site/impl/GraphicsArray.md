---
source: src/graphics/graphics_layout.c
---
**Algorithm.** `builtin_graphicsarray` in `src/graphics/graphics_layout.c` sends the message
`GraphicsArray::obs` and looks at the first argument. If its elements are lists it calls
`layout_matrix`, the routine behind `GraphicsGrid`; otherwise it calls `layout_list` for a row, as
`GraphicsRow` does. Both end in `layout_grid`, which gives every cell width 1, sets each row height to the
tallest picture, and places the pictures with `place_cell` and `map_prims`.

**Data structures.** The same as for the other layout functions: each cell is a `Graphics` expression, and
the result is one `Graphics` with a sublist of rescaled primitives for each cell, a computed `PlotRange`
and the options of the call.

**Complexity / limits.** Linear in the number of primitives. The gap between cells is fixed at 0.1. The
limits are those of `GraphicsGrid`: two-dimensional cells only, axes shown as plain lines, no legends or
tick labels.
