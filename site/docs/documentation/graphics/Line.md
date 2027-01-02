# Line

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Line[{{x1,y1}, {x2,y2}, ...}]`**

A graphics primitive: a polyline through the given points.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

Straight pieces through the points in order

```mathematica
In[1]:= Graphics[Line[{{0, 0}, {1, 1}, {2, 0}, {3, 1}}]]
Out[1]= -Graphics-
```

Repeat the first point to close the path

```mathematica
In[2]:= Graphics[{Thick, Red, Line[{{0, 0}, {4, 0}, {4, 3}, {0, 0}}]}]
Out[2]= -Graphics-
```

Eleven straight lines outline a curve

```mathematica
In[3]:= Graphics[Table[Line[{{k, 0}, {0, 10 - k}}], {k, 0, 10}]]
Out[3]= -Graphics-
```

A plotted curve is a Line through its samples

```mathematica
In[4]:= Cases[Plot[x, {x, 0, 1}, PlotPoints -> 3, MaxRecursion -> 0], _Line, Infinity]
Out[4]= {Line[{{0.0, 0.0}, {0.5, 0.5}, {1.0, 1.0}}]}
```

One Line for each side of the pole

```mathematica
In[5]:= Length[Cases[Plot[1/x, {x, -1, 1}], _Line, Infinity]]
Out[5]= 2
```

A helix in three dimensions

```mathematica
In[6]:= Graphics3D[Line[Table[{Cos[t], Sin[t], t/5}, {t, 0., 12., 0.2}]]]
Out[6]= -Graphics-
```

## Implementation notes

**What it is.** `Line` is an inert, protected graphics primitive registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** `draw_primitive` in `src/graphics/render.c` converts the points to pixels and passes
them to `draw_polyline`, which applies the current thickness and dash pattern along the whole path.
`draw_prim` in `graphics_export.c` writes a PDF path and strokes it. `draw_prim_2d` in
`graphics_json.c` makes one line trace. In three dimensions `bake_node` in `render3d.c` stores the
segments for the window.

**Generated use.** `Plot` and the other curve plots emit one `Line` for each unbroken run of samples;
contour plots emit one two-point `Line` per cell crossing, and the surface plots draw their mesh with it.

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

`Line[{p1, p2, ...}]` joins the points in order with straight pieces. In `Graphics3D` each point has three
coordinates. `Thickness`, `Dashing` and colours set its style.

To draw several separate lines, use one `Line` for each. `Polygon` is the filled counterpart and `Arrow`
adds an arrow head at the end.
