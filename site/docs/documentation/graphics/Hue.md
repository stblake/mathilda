# Hue

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Hue[h]`**

A style directive: sets the color of subsequent primitives to the fully saturated hue h (in \[0,1\], wrapping).

**`Hue[h, s, b]`**

Hue h, saturation s, brightness b (each in \[0,1\]).

**`Hue[h, s, b, a]`**

As above, with opacity a.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

An inert colour: hue 0.6 is blue

```mathematica
In[1]:= Hue[0.6]
Out[1]= Hue[0.6]
```

Lighter lowers the saturation

```mathematica
In[2]:= Lighter[Hue[0.6, 1, 1], 1/2]
Out[2]= Hue[0.6, 0.5, 1.0]
```

Darker lowers the brightness

```mathematica
In[3]:= Darker[Hue[0.6, 1, 1], 1/2]
Out[3]= Hue[0.6, 1.0, 0.5]
```

The colour wheel in twelve steps

```mathematica
In[4]:= Graphics[Table[{Hue[k/12.], Disk[{Cos[2. Pi k/12], Sin[2. Pi k/12]}, 0.24]}, {k, 0, 11}]]
Out[4]= -Graphics-
```

Saturation from 0 (white) to 1

```mathematica
In[5]:= Graphics[Table[{Hue[0.6, s/5., 1], Rectangle[{s, 0}, {s + 1, 1}]}, {s, 0, 5}]]
Out[5]= -Graphics-
```

Brightness from 0 (black) to 1

```mathematica
In[6]:= Graphics[Table[{Hue[0.1, 1, b/5.], Rectangle[{b, 0}, {b + 1, 1}]}, {b, 0, 5}]]
Out[6]= -Graphics-
```

One hue for each curve of a family

```mathematica
In[7]:= Plot[Table[Sin[x + k/3], {k, 0, 5}], {x, 0, 2 Pi}, PlotStyle -> Table[Hue[k/6.], {k, 0, 5}]]
Out[7]= -Graphics-
```

Hue from the scaled x coordinate

```mathematica
In[8]:= ParametricPlot[{Cos[t], Sin[t]}, {t, 0, 2 Pi}, ColorFunction -> Function[{x, y}, Hue[0.7 x]]]
Out[8]= -Graphics-
```

## Implementation notes

**What it is.** `Hue` is an inert, protected colour head registered by `register_inert` in
`src/graphics/graphics_init.c`; the expression is stored as written.

**Who reads it.** `resolve_color` in `src/graphics/render.c` converts it when drawing, through
`rgba_from_hue`: the hue keeps only its fractional part (so it wraps), saturation and brightness are
clamped to 0 to 1, and the usual six-sector formula gives the red, green and blue channels. Missing
saturation and brightness count as 1. The PDF and notebook writers convert it the same way.

**Other uses.** `named_color_ramp` in `plot_common.c` returns `Hue[0.8 t]` for the `"Rainbow"` ramp.
`ld_blend_color` handles `Lighter` (saturation towards 0, brightness towards 1) and `Darker`
(brightness towards 0 only).

**Attributes:** `Protected`.

## References

**See also:** [RGBColor](../../graphics/RGBColor/), [GrayLevel](../../graphics/GrayLevel/), [FrameStyle](../../graphics/FrameStyle/)

- Source: [`src/graphics/render.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/render.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_audit_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_graphics.c)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)
- Tests: [`tests/test_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics.c)
- Tests: [`tests/test_parametricplot.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parametricplot.c)

## Notes & additional examples

### Notes

`Hue[h]` runs once around the colour wheel as `h` goes from 0 to 1: 0 is red, 1/3 green, 2/3 blue and
1 red again. Values outside 0 to 1 wrap around. `Hue[h, s, b]` also sets saturation and brightness,
and `Hue[h, s, b, a]` adds an opacity. `Hue[h]` means `Hue[h, 1, 1]`.

Equal steps in hue make distinct categories but not an even lightness scale. For heights, a named ramp
such as `ColorFunction -> "Viridis"` is easier to read.
