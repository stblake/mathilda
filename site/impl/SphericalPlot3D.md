---
source: src/graphics/parametricplot3d.c
---
**Algorithm.** `builtin_sphericalplot3d` in `src/graphics/parametricplot3d.c` rewrites the radius as Cartesian
coordinates with `spherical_profile`, `r {Sin[t] Cos[p], Sin[t] Sin[p], Cos[t]}`, for each radius in a list. When
the angles are given as plain symbols it uses 0 to Pi and 0 to 2 Pi. `coordinate_surface` then calls the
surface sampler of `ParametricPlot3D`, which evaluates the coordinates on a uniform grid, compiled when
possible, and turns every cell with four real corners into a `Polygon`.

**Data structures.** The rewritten body is an ordinary expression. Samples are an `n1` by `n2` array of machine
points. The result is a `Graphics3D` object; with several radii each surface has its own sublist and
palette colour.

**Complexity / limits.** `n1 n2` evaluations of the three coordinates for each surface, 625 at the default 25
points per angle, without refinement. The equal steps in angle make small cells near the poles and large
ones at the equator. All options are those of `ParametricPlot3D`; `MaxRecursion` has no effect on surfaces.
