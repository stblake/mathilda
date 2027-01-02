# BoundaryStyle

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`BoundaryStyle`**

Style of the boundary of a plotted region. None suppresses it.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

The outline of a region

```mathematica
In[1]:= RegionPlot[x^2 + y^2 < 1, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 20, BoundaryStyle -> Directive[Red, Thick]]
Out[1]= -Graphics-
```

The fill alone

```mathematica
In[2]:= RegionPlot[x^2 + y^2 < 1, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 20, BoundaryStyle -> None]
Out[2]= -Graphics-
```

No boundary lines are made

```mathematica
In[3]:= Count[RegionPlot[x < y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 5, BoundaryStyle -> None], _Line, Infinity]
Out[3]= 0
```

The edge of a surface

```mathematica
In[4]:= Plot3D[Sqrt[1 - x^2 - y^2], {x, -1, 1}, {y, -1, 1}, PlotPoints -> 15, MaxRecursion -> 0, BoundaryStyle -> Directive[Red, Thick]]
Out[4]= -Graphics-
```

The edges where a solid meets the box

```mathematica
In[5]:= RegionPlot3D[x + y + z < 1, {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, PlotPoints -> 7, Mesh -> None, BoundaryStyle -> Blue]
Out[5]= -Graphics-
```

## Implementation notes

**What it is.** `BoundaryStyle` is an inert, protected option name registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** In `RegionPlot` the option reader of `src/graphics/contourplot.c` stores it and
`region_style` resolves it for each region; `region_primitives` writes the outline as `Line` pieces after
`AbsoluteThickness[2]`, or leaves them out for `None`. `plot3d_split_options` in `plot3d.c` reads it for
`Plot3D`, `ContourPlot3D` and `RegionPlot3D`. In the last two, `iso_rim_lines` in `implicit3d.c` draws the
edges on the walls of the box, in `GrayLevel[0]` for `Automatic`. `split_options_param3d` in
`parametricplot3d.c` reads it for surfaces with two parameters.

**Attributes:** `Protected`.

## References

- Source: [`src/graphics/contourplot.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/contourplot.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)

## Notes & additional examples

### Notes

`BoundaryStyle` is an option for the style of the edge of a region or surface. It accepts `None` for no
edge, `Automatic` for the default style, or any colour, thickness, dashing or `Directive`.

| used in | `Automatic` means |
|---|---|
| `RegionPlot` | the colour of the region, 2 points wide |
| `RegionPlot3D`, `ContourPlot3D` | black lines where the solid or surface meets the plot box |

`Plot3D` draws the edge where a surface leaves the real numbers or its `RegionFunction`, and
`ParametricPlot3D` accepts the option for surfaces.
