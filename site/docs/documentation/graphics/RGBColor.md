# RGBColor

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RGBColor[r, g, b]`**

A style directive: sets the color (each component in \[0,1\]) of subsequent primitives.

**`RGBColor[r, g, b, a]`**

With opacity a. RGBColor\[{r, g, b}\] is RGBColor\[r, g, b\].

**`RGBColor["#RRGGBB"]`**

The hex color string (also #RRGGBBAA, #RGB, #RGBA).

## Examples (14)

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

### Applications (11)

A colour stays as written

```mathematica
In[4]:= RGBColor[1, 0.5, 0]
Out[4]= RGBColor[1, 0.5, 0]
```

The named colours are stored as RGBColor values

```mathematica
In[5]:= Red
Out[5]= RGBColor[1, 0, 0]
```

A list of channels is accepted

```mathematica
In[6]:= RGBColor[{0.2, 0.4, 0.8}]
Out[6]= RGBColor[0.2, 0.4, 0.8]
```

Six hex digits, two for each channel

```mathematica
In[7]:= RGBColor["#ff8000"]
Out[7]= RGBColor[1.0, 0.501961, 0.0]
```

Three hex digits: each digit is doubled

```mathematica
In[8]:= RGBColor["#f80"]
Out[8]= RGBColor[1.0, 0.533333, 0.0]
```

Eight digits add an opacity

```mathematica
In[9]:= RGBColor["#ff800080"]
Out[9]= RGBColor[1.0, 0.501961, 0.0, 0.501961]
```

A string that is not a hex code stays unevaluated

```mathematica
In[10]:= RGBColor["orange"]
Out[10]= RGBColor["orange"]
```

Half way to white, in exact arithmetic

```mathematica
In[11]:= Lighter[RGBColor[1/2, 0, 0], 1/2]
Out[11]= RGBColor[3/4, 1/2, 1/2]
```

Each colour applies to the shapes after it

```mathematica
In[12]:= Graphics[{RGBColor[0.9, 0.3, 0.1], Disk[{0, 0}, 1], RGBColor[0.1, 0.4, 0.8], Disk[{1.5, 0}, 1]}]
Out[12]= -Graphics-
```

Hex colours as plot styles

```mathematica
In[13]:= Plot[{Sin[x], Cos[x]}, {x, 0, 2 Pi}, PlotStyle -> {RGBColor["#d62728"], RGBColor["#1f77b4"]}]
Out[13]= -Graphics-
```

Colour computed from the scaled height

```mathematica
In[14]:= Plot[Sin[x], {x, 0, 2 Pi}, ColorFunction -> Function[{x, y}, RGBColor[y, 0.2, 1 - y]]]
Out[14]= -Graphics-
```

## Algorithm

graphics_init.c — registers the graphics engine's symbols.

Primitives (Point, Line, Rectangle, Circle, Disk, Polygon, Text) and style directives (RGBColor, GrayLevel, Opacity, Thickness, PointSize) are, like in Mathematica, inert heads: they get no builtin C function, so the evaluator leaves e.g. Point[{1,2}] unevaluated automatically. Graphics[...] is the same -- nothing computes until Show[]/Plot[] actually renders it. Only Show and Plot need real C logic.

## Implementation notes

**Algorithm.** `builtin_rgbcolor` only normalises its input. A single list argument of three or four
elements becomes the flat form. A single string starting with `#` is read by `rgbcolor_from_hex`,
which accepts 3, 4, 6 or 8 hex digits, doubles the digits of the short forms and divides each byte by
255. Every other call returns `NULL`, so `RGBColor[r, g, b]` stays as an inert expression. The named
colours (`Red`, `Orange`, ...) are protected own-values registered by `register_color`.

**Data structures.** A colour is an ordinary function node with three or four numeric arguments. The
renderers turn it into a pixel colour: `resolve_color` in `src/graphics/render.c` for the window, and
matching readers in `graphics_export.c` (PDF) and `graphics_json.c` (notebook and web figures).

**Complexity / limits.** The work is constant. The channels are not range checked: a value outside 0
to 1 is stored as given, and the window renderer multiplies it by 255 without clamping.

**Attributes:** `Protected`.

## References

**See also:** [GrayLevel](../../graphics/GrayLevel/), [Opacity](../../graphics/Opacity/), [Thickness](../../graphics/Thickness/), [PointSize](../../graphics/PointSize/), [Hue](../../graphics/Hue/), [CMYKColor](../../graphics/CMYKColor/), [Dashing](../../graphics/Dashing/), [AbsoluteThickness](../../graphics/AbsoluteThickness/)

- Source: [`src/graphics/graphics_init.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/graphics_init.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_audit_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_graphics.c)
- Tests: [`tests/test_audit_image_processing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_image_processing.c)
- Tests: [`tests/test_discrete_region_plot.c`](https://github.com/stblake/mathilda/blob/main/tests/test_discrete_region_plot.c)
- Tests: [`tests/test_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics.c)

## Notes & additional examples

### Notes

`RGBColor[r, g, b]` gives the red, green and blue channels as numbers from 0 to 1.
`RGBColor[r, g, b, a]` adds an opacity `a`, where 0 is transparent and 1 is opaque.
Keep the channels inside 0 to 1: the function does not clip them.

- The list form `RGBColor[{r, g, b}]` and the hex strings `"#RGB"`, `"#RGBA"`, `"#RRGGBB"` and `"#RRGGBBAA"` rewrite to the plain channel form.
- A colour is a directive. Inside a list it applies to the primitives after it, up to the end of that list.
- `Lighter` and `Darker` compute related colours. `GrayLevel` and `Hue` are the other colour heads.
