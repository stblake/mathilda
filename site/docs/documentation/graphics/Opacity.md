# Opacity

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Opacity[a]`**

A style directive: sets the opacity (a in \[0,1\]) of subsequent primitives.

**`Opacity[a, color]`**

Uses the given color with opacity a.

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

The overlap of two translucent disks shows both colours

```mathematica
In[4]:= Graphics[{Opacity[0.4], Red, Disk[{0, 0}, 1], Blue, Disk[{1, 0}, 1]}]
Out[4]= -Graphics-
```

A later Opacity replaces the earlier one

```mathematica
In[5]:= Graphics[{Opacity[0.9], Green, Disk[{0, 0}, 1], Opacity[0.2], Disk[{1.5, 0}, 1]}]
Out[5]= -Graphics-
```

A stronger fill under a curve

```mathematica
In[6]:= Plot[Sin[x], {x, 0, 2 Pi}, Filling -> Axis, FillingStyle -> Opacity[0.7]]
Out[6]= -Graphics-
```

The default fill opacity

```mathematica
In[7]:= Cases[Plot[Sin[x], {x, 0, Pi}, Filling -> Axis], _Opacity, Infinity]
Out[7]= {Opacity[0.3], Opacity[1]}
```

A see-through surface

```mathematica
In[8]:= Plot3D[x^2 - y^2, {x, -1, 1}, {y, -1, 1}, PlotStyle -> Opacity[0.5], PlotPoints -> 9, MaxRecursion -> 0]
Out[8]= -Graphics-
```

An opacity stored inside a colour is kept

```mathematica
In[9]:= Lighter[RGBColor[1, 0, 0, 0.5], 1/2]
Out[9]= RGBColor[1.0, 0.5, 0.5, 0.5]
```

## Implementation notes

**What it is.** `Opacity` is an inert, protected directive registered by `register_inert` in
`src/graphics/graphics_init.c`. It has no evaluation rule.

**Who reads it.** `draw_primitive` in `src/graphics/render.c` stores the number as the alpha channel of
the current colour, so later lines and fills both use it; with a second argument it resolves that
colour first. The PDF writer in `graphics_export.c` keeps a separate opacity in its style state and
applies it to filled shapes only. `graphics_json.c` uses it as the fill opacity of the notebook
figure. `bake_node` in `render3d.c` reads it for three-dimensional polygons.

**Generated use.** `Filling` in the plot functions emits `Opacity[0.3]` before its polygons unless
`FillingStyle` gives another style.

**Attributes:** `Protected`.

## References

**See also:** [RGBColor](../../graphics/RGBColor/), [GrayLevel](../../graphics/GrayLevel/), [Thickness](../../graphics/Thickness/), [PointSize](../../graphics/PointSize/), [Hue](../../graphics/Hue/), [CMYKColor](../../graphics/CMYKColor/), [Dashing](../../graphics/Dashing/), [AbsoluteThickness](../../graphics/AbsoluteThickness/)

- Source: [`src/graphics/render.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/render.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_audit_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_graphics.c)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)
- Tests: [`tests/test_discrete_region_plot.c`](https://github.com/stblake/mathilda/blob/main/tests/test_discrete_region_plot.c)
- Tests: [`tests/test_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics.c)

## Notes & additional examples

### Notes

`Opacity[a]` sets how solid the following primitives are: 0 is invisible and 1 is opaque.
`Opacity[a, colour]` sets the colour at the same time. Like every directive it lasts until the end of
the list it is in.

An opacity can also be written as the last argument of a colour, as in `RGBColor[1, 0, 0, 0.5]`.
In a PDF export, `Opacity` acts on filled shapes (disks, rectangles and polygons); lines and points stay solid.
