# Rectangle

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Rectangle[{xmin,ymin}, {xmax,ymax}]`**

A graphics primitive: an axis-aligned filled rectangle.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

Lower left and upper right corners

```mathematica
In[1]:= Graphics[Rectangle[{0, 0}, {3, 2}]]
Out[1]= -Graphics-
```

Later shapes cover earlier ones

```mathematica
In[2]:= Graphics[{Gray, Rectangle[{0, 0}, {4, 4}], Yellow, Rectangle[{1, 1}, {3, 3}]}]
Out[2]= -Graphics-
```

A bar chart from four rectangles

```mathematica
In[3]:= Graphics[MapIndexed[{Hue[#2[[1]]/6.], Rectangle[{#2[[1]], 0}, {#2[[1]] + 0.8, #1}]} &, {3, 5, 2, 4}]]
Out[3]= -Graphics-
```

A chess board

```mathematica
In[4]:= Graphics[Table[{If[EvenQ[i + j], Black, LightGray], Rectangle[{i, j}, {i + 1, j + 1}]}, {i, 0, 7}, {j, 0, 7}]]
Out[4]= -Graphics-
```

The corners set the plot range

```mathematica
In[5]:= AbsoluteOptions[Graphics[Rectangle[{1, 2}, {4, 8}]], PlotRange]
Out[5]= {PlotRange -> {{1.0, 4.0}, {2.0, 8.0}}}
```

## Implementation notes

**What it is.** `Rectangle` is an inert, protected primitive registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** `draw_primitive` in `src/graphics/render.c` converts the two corners to pixels and
fills the box between them with the current colour and opacity. The PDF writer (`draw_prim` in
`graphics_export.c`) writes a PDF rectangle and `draw_prim_2d` in `graphics_json.c` a closed filled
trace. `gfx_prims_extent` in `graphics_options.c` adds both corners to the plot range.

**Generated use.** `ContourPlot` and `DensityPlot` colour their cells with one `Rectangle` each, which
is why shading with many `PlotPoints` makes a large graphic.

**Attributes:** `Protected`.

## References

- Source: [`src/graphics/render.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/render.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_audit_geometry.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_geometry.c)
- Tests: [`tests/test_audit_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_graphics.c)
- Tests: [`tests/test_audit_numerical_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_numerical_calculus.c)
- Tests: [`tests/test_fem.c`](https://github.com/stblake/mathilda/blob/main/tests/test_fem.c)

## Notes & additional examples

### Notes

`Rectangle[{x1, y1}, {x2, y2}]` is a filled rectangle with sides parallel to the axes, given by two opposite
corners. Draw a `Line` through the four corners for an outline, and use `Polygon` for a rotated rectangle.
