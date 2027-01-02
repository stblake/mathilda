---
source: src/graphics/graphics_layout.c
---
**Algorithm.** `GraphicsColumn` uses `layout_list` in `src/graphics/graphics_layout.c`, which turns the
list into a grid with one cell per row, and then the shared `layout_grid`. Every cell is 1 wide. The
height of a row is the aspect ratio of the picture in it, limited to 0.05 to 20, and rows are
separated by `LAYOUT_GAP`, 0.1. The first picture is placed at the top. `place_cell` reads the plot range
of each picture, and `map_prims` rescales all its coordinates.

**Data structures.** Ordinary `Graphics` expressions. Each cell becomes its own sublist of primitives in
the result, followed by the total `PlotRange`, `AspectRatio -> Automatic` and the caller's options.

**Complexity / limits.** Linear in the number of primitives. The axes of a cell are drawn as grey lines
without ticks, and legends and labels of the cells are dropped. Three-dimensional graphics, symbols
and an empty list leave the call unevaluated.
