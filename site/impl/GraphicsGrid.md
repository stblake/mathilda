---
source: src/graphics/graphics_layout.c
---
**Algorithm.** `layout_matrix` in `src/graphics/graphics_layout.c` checks that the argument is a list of
rows, pads short rows with empty cells, and calls `layout_grid`. Every cell has width 1. Its height
is the aspect ratio of its picture, limited to 0.05 to 20, and each row takes the largest height in it.
`place_cell` reads the plot range with `gfx_graphic_range`, draws axes or a frame as `GrayLevel[0.4]`
lines, and centres the picture; `map_prims` copies the primitives with their coordinates mapped
into the cell.

**Data structures.** Ordinary `Graphics` expressions throughout. The output holds one sublist per cell, so
colours and line styles stay inside their cell, and adds `PlotRange`, `AspectRatio -> Automatic` and the
options of the call.

**Complexity / limits.** Linear in the number of primitives of all cells. Cells are separated by 0.1
(`LAYOUT_GAP`). Tick labels, legends and plot labels of the cells are not carried over. A cell that is
neither a two-dimensional graphic nor empty makes the call return `NULL`.
