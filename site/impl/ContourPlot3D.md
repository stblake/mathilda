---
source: src/graphics/implicit3d.c
---
**Algorithm.** `builtin_contourplot3d` in `src/graphics/implicit3d.c` turns an equation into the difference of its
sides with level 0, or picks levels for a plain function, and calls `implicit_plot`. `iso_sample`
evaluates the compiled function on the full grid. `iso_extract` divides each cube into six tetrahedra; in
a tetrahedron the surface can only cut off one corner or separate two from two, so `iso_tetra` emits a triangle
or a quadrilateral without ambiguous cases. `iso_cut` locates each crossing on an edge by bisection with the
function itself. `iso_emit` orients the face, applies `RegionFunction` and `ColorFunction` at its centre and passes it
to `iso_mesh`, which cuts it with the mesh planes. `iso_rim_lines` draws the edges on the box.

**Data structures.** One array of `nx ny nz` machine numbers, the `IsoGrid` record with the box, the
options and the growing lists of faces and lines, and `IsoPoint` vertices. The result is a `Graphics3D`
object of `Polygon` and `Line` primitives.

**Complexity / limits.** About `nx ny nz` evaluations, 15625 at the default 25 points, plus a bisection for
each crossing. The number of faces grows with the square of `PlotPoints`. There is no adaptive refinement. A value of
`Contours` that cannot be read gives the message `ContourPlot3D::ctrs`.
