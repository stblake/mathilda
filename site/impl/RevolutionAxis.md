---
source: src/graphics/parametricplot3d.c
---
**What it is.** `RevolutionAxis` is a protected option name. Its description is set in
`src/graphics/graphics_init.c`, and its default in `src/options_builtin.c`.

**Who reads it.** `revolution_axis` in `src/graphics/parametricplot3d.c`, called by
`builtin_revolutionplot3d`. The three letters are replaced by unit vectors. A list of three must have
numeric entries that are not all zero. For any other value the function sends
`RevolutionPlot3D::axis` and returns the z direction.

**Effect.** `rotate_profile` builds `RotationMatrix[p, axis]` and multiplies the profile by it, so the
angle p runs about that direction. The option is removed before the remaining ones are passed to
the `ParametricPlot3D` sampler.
