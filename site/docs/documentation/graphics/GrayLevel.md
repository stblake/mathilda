# GrayLevel

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`GrayLevel[g]`**

A style directive: sets the color of subsequent primitives to a shade of gray (g in \[0,1\]).

**`GrayLevel[g, a]`**

Gray level g with opacity a.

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

The named greys are GrayLevel values

```mathematica
In[4]:= {Black, Gray, White}
Out[4]= {GrayLevel[0], GrayLevel[0.5], GrayLevel[1]}
```

A quarter of the way to white

```mathematica
In[5]:= Lighter[GrayLevel[0], 1/4]
Out[5]= GrayLevel[1/4]
```

The default step is one third of the way to black

```mathematica
In[6]:= Darker[GrayLevel[1/2]]
Out[6]= GrayLevel[1/3]
```

A ramp from black to light grey

```mathematica
In[7]:= Graphics[Table[{GrayLevel[k/8.], Rectangle[{k, 0}, {k + 1, 1}]}, {k, 0, 7}]]
Out[7]= -Graphics-
```

Two curves for black and white printing

```mathematica
In[8]:= Plot[{Sin[x], Sin[2 x]}, {x, 0, 2 Pi}, PlotStyle -> {GrayLevel[0], GrayLevel[0.6]}]
Out[8]= -Graphics-
```

Height shown as brightness

```mathematica
In[9]:= Plot3D[x y, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 9, MaxRecursion -> 0, ColorFunction -> Function[{x, y, z}, GrayLevel[z]]]
Out[9]= -Graphics-
```

## Implementation notes

**What it is.** `GrayLevel` is an inert, protected colour head registered by `register_inert` in
`src/graphics/graphics_init.c`. It has no evaluation rule, so `GrayLevel[g]` stays as written.

**Who reads it.** `resolve_color` in `src/graphics/render.c` uses the one number for all three
channels when a picture is drawn in a window; an optional second number becomes the opacity. The PDF
writer (`graphics_export.c`) and the notebook writer (`graphics_json.c`) read the same form.
`eval_color_function` and `eval_color_function3` in `plot_common.c` accept it as the value of a
`ColorFunction`, and use `GrayLevel[0.5]` themselves when a colour function returns something that is
not a colour. `ld_blend_color` blends it towards 1 for `Lighter` and towards 0 for `Darker`.

**Attributes:** `Protected`.

## References

**See also:** [RGBColor](../../graphics/RGBColor/), [Opacity](../../graphics/Opacity/), [Thickness](../../graphics/Thickness/), [PointSize](../../graphics/PointSize/), [Hue](../../graphics/Hue/), [CMYKColor](../../graphics/CMYKColor/), [Dashing](../../graphics/Dashing/), [AbsoluteThickness](../../graphics/AbsoluteThickness/)

- Source: [`src/graphics/render.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/render.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_audit_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_graphics.c)
- Tests: [`tests/test_audit_image_processing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_image_processing.c)
- Tests: [`tests/test_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics.c)
- Tests: [`tests/test_image.c`](https://github.com/stblake/mathilda/blob/main/tests/test_image.c)

## Notes & additional examples

### Notes

`GrayLevel[g]` is a shade of grey: 0 is black and 1 is white. `GrayLevel[g, a]` adds an opacity
`a` from 0 to 1. It is a directive, so inside a list it colours the primitives after it. The named
colours `Black`, `Gray` and `White` are `GrayLevel[0]`, `GrayLevel[0.5]` and `GrayLevel[1]`.

The value is not clipped or checked when it is written. `Lighter` and `Darker` accept a `GrayLevel`
and return a `GrayLevel`.
