# Polygon

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Polygon[{{x1,y1}, {x2,y2}, ...}]`**

A graphics primitive: a filled closed polygon through the given vertices.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

A filled triangle

```mathematica
In[1]:= Graphics[Polygon[{{0, 0}, {2, 0}, {1, 1.5}}]]
Out[1]= -Graphics-
```

A regular hexagon

```mathematica
In[2]:= Graphics[{Orange, Polygon[Table[{Cos[2. Pi k/6], Sin[2. Pi k/6]}, {k, 0, 5}]]}]
Out[2]= -Graphics-
```

Each polygon takes the colour before it

```mathematica
In[3]:= Graphics[{Red, Polygon[{{0, 0}, {1, 0}, {1, 1}, {0, 1}}], Blue, Polygon[{{1, 0}, {2, 0}, {2, 1}}]}]
Out[3]= -Graphics-
```

A triangle in space

```mathematica
In[4]:= Graphics3D[{Green, Polygon[{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}]}]
Out[4]= -Graphics-
```

A tetrahedron from its four faces

```mathematica
In[5]:= Graphics3D[{RGBColor[0.3, 0.6, 0.9], Map[Polygon, {{{1, 1, 1}, {1, -1, -1}, {-1, 1, -1}}, {{1, 1, 1}, {1, -1, -1}, {-1, -1, 1}}, {{1, 1, 1}, {-1, 1, -1}, {-1, -1, 1}}, {{1, -1, -1}, {-1, 1, -1}, {-1, -1, 1}}}]}]
Out[5]= -Graphics-
```

A surface plot on a 5 by 5 grid has 4 by 4 faces

```mathematica
In[6]:= Count[Plot3D[x y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 5, MaxRecursion -> 0], _Polygon, Infinity]
Out[6]= 16
```

## Implementation notes

**What it is.** `Polygon` is an inert, protected primitive registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** `draw_primitive` in `src/graphics/render.c` fixes the direction of the corners and
draws a triangle fan from the first one, which is exact for convex shapes only. The PDF writer
(`draw_prim` in `graphics_export.c`) writes the outline as one filled path. `graphics_json.c` writes a
filled trace in two dimensions and a mesh in three. In the 3D window `bake_node` in `render3d.c` also
splits each face into a triangle fan and lights it by its normal.

**Generated use.** `Plot3D`, `ParametricPlot3D`, `ContourPlot3D` and `RegionPlot3D` build surfaces from
it; `Filling`, `RegionPlot` and the two-parameter `ParametricPlot` use it in the plane.

**Attributes:** `Protected`.

## References

- Source: [`src/graphics/render.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/render.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_audit_geometry.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_geometry.c)
- Tests: [`tests/test_audit_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_graphics.c)
- Tests: [`tests/test_autocompile.c`](https://github.com/stblake/mathilda/blob/main/tests/test_autocompile.c)
- Tests: [`tests/test_discrete_region_plot.c`](https://github.com/stblake/mathilda/blob/main/tests/test_discrete_region_plot.c)

## Notes & additional examples

### Notes

`Polygon[{p1, ..., pn}]` fills the region with the given corners; the last corner is joined to the first.
In `Graphics3D` the corners have three coordinates and should lie in one plane.

Use convex polygons for the plot window: a polygon with an inward corner should be split into convex
pieces. Draw a `Line` through the corners to add an outline.
