# PointSize

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PointSize[d]`**

A style directive: draws subsequent points as dots whose diameter is d times the plot width. PointSize\[Tiny|Small|Medium|Large\] gives fixed sizes.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= Graphics[{RGBColor[1, 0, 0], Point[{0, 0}], Line[{{0,0},{1,1}}]}]
Out[1]= -Graphics-

In[2]:= Graphics[{GrayLevel[0.3], Disk[{0, 0}], GrayLevel[0.8], Disk[{2, 0}]}]
Out[2]= -Graphics-

In[3]:= Graphics[{Blue, Opacity[0.5], Polygon[{{0,0},{1,0},{0.5,1}}], Red,  Opacity[0.5], Polygon[{{0.5,0},{1.5,0},{1,1}}]}]
Out[3]= -Graphics-
```

### Applications (4)

An inert directive; a named size stays as written

```mathematica
In[4]:= PointSize[Medium]
Out[4]= PointSize[Medium]
```

Two points, the second twice as large, drawn to a PDF file

```mathematica
In[5]:= Export["/tmp/mathilda_PointSize.pdf", Graphics[{PointSize[0.05], Point[{0, 0}], PointSize[0.1], Point[{1, 0}]}]]
Out[5]= "/tmp/mathilda_PointSize.pdf"
```

As part of a plot style

```mathematica
In[6]:= Cases[ListPlot[{1, 4, 9}, PlotStyle -> Directive[Red, PointSize[Large]]], _PointSize, Infinity]
Out[6]= {PointSize[Large]}
```

The size of a point does not change the plot range

```mathematica
In[7]:= AbsoluteOptions[Graphics[{PointSize[0.5], Point[{{0, 0}, {1, 2}}]}], PlotRange]
Out[7]= {PlotRange -> {{0.0, 1.0}, {0.0, 2.0}}}
```

## Implementation notes

**What it is.** `PointSize` is an inert, protected directive registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** `gfx_point_radius_pts` in `src/graphics/plot_common.c` reads the number as a
diameter, multiplies it by the plot width and returns half of it as the radius in points. A size name
goes through `gfx_named_size`, which gives 2, 3, 5 and 8 points for `Tiny`, `Small`, `Medium` and
`Large`. The window renderer (`draw_primitive` in `render.c`) and the PDF writer (`apply_directive` in
`graphics_export.c`) use it. The notebook writer `graphics_json.c` does not: it draws all points with a
fixed marker of size 6.

**Attributes:** `Protected`.

## References

**See also:** [RGBColor](../../graphics/RGBColor/), [GrayLevel](../../graphics/GrayLevel/), [Opacity](../../graphics/Opacity/), [Thickness](../../graphics/Thickness/), [Hue](../../graphics/Hue/), [CMYKColor](../../graphics/CMYKColor/), [Dashing](../../graphics/Dashing/), [AbsoluteThickness](../../graphics/AbsoluteThickness/)

- Source: [`src/graphics/plot_common.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/plot_common.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics.c)
- Tests: [`tests/test_parametricplot.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parametricplot.c)

## Notes & additional examples

### Notes

`PointSize[d]` draws points with diameter `d` times the width of the plot. `PointSize[Tiny]`, `Small`,
`Medium` and `Large` are fixed diameters of 2, 3, 5 and 8 points. `AbsolutePointSize[d]` gives the
diameter directly in points.

The size is used in the plot window and in PDF files. The web figures on these pages draw every point
with one fixed marker size.
