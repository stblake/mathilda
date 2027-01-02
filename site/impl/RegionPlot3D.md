---
source: src/graphics/implicit3d.c
---
**Algorithm.** `builtin_regionplot3d` in `src/graphics/implicit3d.c` first turns the predicate into a signed
function with `iso_signed`: an inequality becomes the difference of its sides, `And` the maximum and `Or` the
minimum of the parts, and `Not` changes the sign. The solid is where the function is negative, so its surface is
the level 0. Any other predicate becomes plus or minus 1. The routines of `ContourPlot3D` then do the work:
`iso_sample` fills the grid, `iso_extract` cuts each cube into six tetrahedra, `iso_tetra` emits the faces and
`iso_cut` refines each crossing by bisection. `iso_cap` closes the solid on the walls of the box, and
`iso_rim_lines` draws the edges there.

**Data structures.** An array of `nx ny nz` machine numbers and the `IsoGrid` record with growing lists of
faces and lines. The output is a `Graphics3D` object.

**Complexity / limits.** About `nx ny nz` evaluations plus the bisections; the number of faces grows with the square of
`PlotPoints`. Sharp edges where two conditions meet are cut off at the size of a cell, since the surface is flat
inside each tetrahedron. Parts thinner than a cell can be missed.
