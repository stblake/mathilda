---
source: src/graphics/parametricplot3d.c
---
**Algorithm.** `builtin_revolutionplot3d` in `src/graphics/parametricplot3d.c` first brings the profile to the
form `{x, y, z}`: a single function `f` becomes `{x, 0, f}` and a pair becomes `{fx, 0, fz}`. `rotate_profile`
multiplies it by the symbolic matrix `RotationMatrix[p, axis]`, which gives a surface with the two parameters
t and p. `coordinate_surface` passes this to the sampler of `ParametricPlot3D`, which evaluates the
three coordinates on a uniform grid, with compiled functions when possible, and makes one four-sided `Polygon`
for each cell whose corners are all real. `revolution_axis` reads the axis.

**Data structures.** The rotated profile is an ordinary expression. The samples are an array of machine
points, `n1` by `n2`. The result is a `Graphics3D` object with the faces and the mesh lines.

**Complexity / limits.** `n1 n2` evaluations of the three coordinates, 625 at the default 25 points per
direction, without refinement. Cells with a corner that is not real are left out, so the edge of a
domain can look ragged. An axis that cannot be read gives `RevolutionPlot3D::axis` and the z axis is used.
