### Worked examples

```mathematica
In[1]:= RegionPlot[x^2 + y^2 < 1, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 20, BoundaryStyle -> Directive[Red, Thick]]  (* the outline of a region *)
In[1]:= RegionPlot[x^2 + y^2 < 1, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 20, BoundaryStyle -> None]  (* the fill alone *)
In[1]:= Count[RegionPlot[x < y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 5, BoundaryStyle -> None], _Line, Infinity]  (* no boundary lines are made *)
In[1]:= Plot3D[Sqrt[1 - x^2 - y^2], {x, -1, 1}, {y, -1, 1}, PlotPoints -> 15, MaxRecursion -> 0, BoundaryStyle -> Directive[Red, Thick]]  (* the edge of a surface *)
In[1]:= RegionPlot3D[x + y + z < 1, {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, PlotPoints -> 7, Mesh -> None, BoundaryStyle -> Blue]  (* the edges where a solid meets the box *)
```

### Notes

`BoundaryStyle` is an option for the style of the edge of a region or surface. It accepts `None` for no
edge, `Automatic` for the default style, or any colour, thickness, dashing or `Directive`.

| used in | `Automatic` means |
|---|---|
| `RegionPlot` | the colour of the region, 2 points wide |
| `RegionPlot3D`, `ContourPlot3D` | black lines where the solid or surface meets the plot box |

`Plot3D` draws the edge where a surface leaves the real numbers or its `RegionFunction`, and
`ParametricPlot3D` accepts the option for surfaces.
