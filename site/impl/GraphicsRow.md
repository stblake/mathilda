---
source: src/graphics/graphics_layout.c
---
**Algorithm.** `layout_list` in `src/graphics/graphics_layout.c` reads the list of cells as one row and
calls `layout_grid`, the routine shared with `GraphicsColumn` and `GraphicsGrid`. Each cell gets width
1, and its height is the aspect ratio of its picture, limited to the range 0.05 to 20; the row is as
high as its tallest cell. `place_cell` finds the plot range of a cell with `gfx_graphic_range`, and
`map_prims` rewrites every coordinate into the cell by a linear map. Axes or a frame of the cell are
drawn as `GrayLevel[0.4]` lines.

**Data structures.** The input and the output are ordinary `Graphics` expressions. The result is a new
list with one sublist per cell, so styles do not leak from one picture to the next, together with a
computed `PlotRange`, `AspectRatio -> Automatic` and the options given by the caller.

**Complexity / limits.** Linear in the number of primitives. Cells are separated by a fixed
`LAYOUT_GAP` of 0.1. Tick labels, plot labels and legends of the cells are not carried over. A cell
that is not a two-dimensional graphic, or an empty list, makes the call return `NULL`.
