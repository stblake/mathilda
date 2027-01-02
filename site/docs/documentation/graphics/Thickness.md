# Thickness

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Thickness[r]`**

A style directive: draws subsequent lines r times the plot width thick. Thickness\[Tiny|Small|Medium|Large\] gives fixed widths; Thick is Thickness\[Large\] and Thin is Thickness\[Tiny\].

## Examples (9)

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

### Applications (6)

The two named line widths are Thickness values

```mathematica
In[4]:= {Thick, Thin}
Out[4]= {Thickness[Large], Thickness[Tiny]}
```

Widths as a fraction of the plot width

```mathematica
In[5]:= Graphics[{Thickness[0.02], Line[{{0, 0}, {1, 1}}], Thickness[0.005], Line[{{0, 1}, {1, 0}}]}]
Out[5]= -Graphics-
```

Circles with growing line width

```mathematica
In[6]:= Graphics[Table[{Thickness[0.004 k], Circle[{0, 0}, k]}, {k, 1, 5}]]
Out[6]= -Graphics-
```

A wide curve

```mathematica
In[7]:= Plot[Sin[x], {x, 0, 2 Pi}, PlotStyle -> Thickness[0.01]]
Out[7]= -Graphics-
```

Named widths for two curves

```mathematica
In[8]:= Plot[{Sin[x], Sin[x]^3}, {x, 0, 2 Pi}, PlotStyle -> {Thickness[Large], Thickness[Tiny]}]
Out[8]= -Graphics-
```

The style is stored in the graphic

```mathematica
In[9]:= Cases[Plot[x, {x, 0, 1}, PlotStyle -> Directive[Red, Thickness[0.01]]], _Thickness, Infinity]
Out[9]= {Thickness[0.01]}
```

## Implementation notes

**What it is.** `Thickness` is an inert, protected directive registered by `register_inert` in
`src/graphics/graphics_init.c`. `Thick` and `Thin` evaluate to `Thickness[Large]` and
`Thickness[Tiny]`.

**Who reads it.** `gfx_thickness_pts` in `src/graphics/plot_common.c` turns it into points: a number is
multiplied by the plot width, a size name is looked up by `gfx_named_size` (0.5, 1, 2 and 3 points).
The window renderer (`render.c`), the PDF writer (`apply_directive` in `graphics_export.c`) and the
notebook writer (`apply_style_2d` in `graphics_json.c`) all call this one function, so the three
agree. The PDF writer never strokes thinner than 0.4 points.

**Attributes:** `Protected`.

## References

**See also:** [RGBColor](../../graphics/RGBColor/), [GrayLevel](../../graphics/GrayLevel/), [Opacity](../../graphics/Opacity/), [PointSize](../../graphics/PointSize/), [Hue](../../graphics/Hue/), [CMYKColor](../../graphics/CMYKColor/), [Dashing](../../graphics/Dashing/), [AbsoluteThickness](../../graphics/AbsoluteThickness/)

- Source: [`src/graphics/plot_common.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/plot_common.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_audit_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_graphics.c)
- Tests: [`tests/test_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics.c)
- Tests: [`tests/test_graphics_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics_options.c)
- Tests: [`tests/test_graphplot.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphplot.c)

## Notes & additional examples

### Notes

`Thickness[r]` draws lines with a width of `r` times the width of the plot, so the line scales with the
picture. `Thickness[Tiny]`, `Small`, `Medium` and `Large` are fixed widths of 0.5, 1, 2 and 3 points.
`AbsoluteThickness[d]` gives the width directly in points.

It is a directive: inside a list it applies to the lines, circles and arrows after it.
