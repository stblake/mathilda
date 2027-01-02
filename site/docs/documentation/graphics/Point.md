# Point

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Point[{x, y}]`**

A graphics primitive: a single point.

**`Point[{{x1,y1}, {x2,y2}, ...}]`**

A list of points.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

A single point

```mathematica
In[1]:= Graphics[Point[{0, 0}]]
Out[1]= -Graphics-
```

A list of points: the squares modulo 11

```mathematica
In[2]:= Graphics[{Red, Point[Table[{k, Mod[k^2, 11]}, {k, 0, 10}]]}]
Out[2]= -Graphics-
```

Marking the corners of a line

```mathematica
In[3]:= Graphics[{Line[{{0, 0}, {1, 2}, {2, 1}}], Red, Point[{{0, 0}, {1, 2}, {2, 1}}]}]
Out[3]= -Graphics-
```

ListPlot produces Point primitives

```mathematica
In[4]:= ListPlot[{1, 4, 9}][[1]]
Out[4]= {Point[{{1.0, 1.0}, {2.0, 4.0}, {3.0, 9.0}}]}
```

Points on a helix in three dimensions

```mathematica
In[5]:= Graphics3D[{Blue, Point[Table[{Cos[t], Sin[t], t/10}, {t, 0., 12., 0.4}]]}]
Out[5]= -Graphics-
```

Points set the plot range by their coordinates

```mathematica
In[6]:= AbsoluteOptions[Graphics[Point[{{1, 2}, {5, 3}}]], PlotRange]
Out[6]= {PlotRange -> {{1.0, 5.0}, {2.0, 3.0}}}
```

## Implementation notes

**What it is.** `Point` is an inert, protected graphics primitive registered by `register_inert` in
`src/graphics/graphics_init.c`. It is only interpreted when a `Graphics` or `Graphics3D` object is
drawn.

**Who reads it.** `draw_primitive` in `src/graphics/render.c` draws each point as a filled disk with the
radius set by `gfx_point_radius_pts`. The PDF writer (`draw_prim` in `graphics_export.c`) fills the
same disk as four Bezier arcs. `draw_prim_2d` in `graphics_json.c` collects all coordinates of one
`Point` into a single marker trace for notebook figures. `gfx_prims_extent` in `graphics_options.c`
adds the coordinates to the automatic plot range.

**Generated use.** `ListPlot`, `DiscretePlot` and the `Mesh` option of the curve plots emit one
multi-point `Point` for each data set.

**Attributes:** `Protected`.

## References

- Source: [`src/graphics/render.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/render.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_audit_geometry.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_geometry.c)
- Tests: [`tests/test_audit_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_graphics.c)
- Tests: [`tests/test_discrete_region_plot.c`](https://github.com/stblake/mathilda/blob/main/tests/test_discrete_region_plot.c)
- Tests: [`tests/test_geometry.c`](https://github.com/stblake/mathilda/blob/main/tests/test_geometry.c)

## Notes & additional examples

### Notes

`Point[{x, y}]` draws one point and `Point[{p1, p2, ...}]` draws many with one primitive, which is much
lighter than a separate `Point` for each. In `Graphics3D` the coordinates have three numbers.

`PointSize` or `AbsolutePointSize` sets the size in a window or a PDF file, and any colour directive
before the point sets its colour.
