# RevolutionAxis

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`RevolutionAxis`**

Axis through the origin for RevolutionPlot3D. Default {0, 0, 1}.

## Examples (4)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (4)

Turned about the x axis: a closed spindle

```mathematica
In[1]:= RevolutionPlot3D[Sin[x], {x, 0, Pi}, RevolutionAxis -> "X", PlotPoints -> 13]
Out[1]= -Graphics-
```

About the z axis, the default: a ring-shaped hill

```mathematica
In[2]:= RevolutionPlot3D[Sin[x], {x, 0, Pi}, RevolutionAxis -> "Z", PlotPoints -> 13]
Out[2]= -Graphics-
```

Any direction vector: a cone about a slanted axis

```mathematica
In[3]:= RevolutionPlot3D[{x, 0}, {x, 1, 2}, RevolutionAxis -> {1, 0, 1}, PlotPoints -> 13]
Out[3]= -Graphics-
```

A cone along the x axis

```mathematica
In[4]:= AbsoluteOptions[RevolutionPlot3D[x, {x, 0, 1}, RevolutionAxis -> "X", PlotPoints -> 21], PlotRange]
Out[4]= {PlotRange -> {{0.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}}}
```

## Implementation notes

**What it is.** `RevolutionAxis` is a protected option name. Its description is set in
`src/graphics/graphics_init.c`, and its default in `src/options_builtin.c`.

**Who reads it.** `revolution_axis` in `src/graphics/parametricplot3d.c`, called by
`builtin_revolutionplot3d`. The three letters are replaced by unit vectors. A list of three must have
numeric entries that are not all zero. For any other value the function sends
`RevolutionPlot3D::axis` and returns the z direction.

**Effect.** `rotate_profile` builds `RotationMatrix[p, axis]` and multiplies the profile by it, so the
angle p runs about that direction. The option is removed before the remaining ones are passed to
the `ParametricPlot3D` sampler.

**Attributes:** `Protected`.

## References

- Source: [`src/graphics/parametricplot3d.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/parametricplot3d.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)

## Notes & additional examples

### Notes

`RevolutionAxis` is an option of `RevolutionPlot3D`: the axis about which the curve is turned. It always passes
through the origin.

- `"X"`, `"Y"` and `"Z"` name the coordinate axes.
- `{a, b, c}` is a direction. Its length does not matter, but it must not be zero.
- The default is `{0, 0, 1}`, the z axis.

Another value gives the message `RevolutionPlot3D::axis`, and the z axis is used. A curve given as
`f` lies in the x-z plane, so turning it about `"Y"` only rotates it within that plane.
