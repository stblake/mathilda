# Darker

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Darker[color]`**

A darker version of color: Darker\[color, 1/3\].

**`Darker[color, f]`**

color blended a fraction f (0 \<= f \<= 1) of the way to Black, in the colour's own space: RGBColor, GrayLevel, CMYKColor or Hue (whose hue and saturation are kept). Opacity is carried through; exact input gives exact output. A list of colours is mapped over.

## Examples (15)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= Darker[Blue]
Out[1]= RGBColor[0, 0, 2/3]

In[2]:= Darker[RGBColor[0, 0, 1], 0.5]
Out[2]= RGBColor[0.0, 0.0, 0.5]

In[3]:= Lighter[Red]
Out[3]= RGBColor[1, 1/3, 1/3]

In[4]:= Lighter[{GrayLevel[1/2], Hue[0, 1, 1/2, 1/4]}, 1/2]
Out[4]= {GrayLevel[3/4], Hue[0, 1/2, 3/4, 1/4]}
```

### Applications (11)

One third of the way to black

```mathematica
In[5]:= Darker[Red]
Out[5]= RGBColor[2/3, 0, 0]
```

Choose the fraction

```mathematica
In[6]:= Darker[Green, 1/2]
Out[6]= RGBColor[0, 1/2, 0]
```

The two ends: unchanged, and black

```mathematica
In[7]:= {Darker[Orange, 0], Darker[Orange, 1]}
Out[7]= {RGBColor[1.0, 0.5, 0.0], RGBColor[0.0, 0.0, 0.0]}
```

3/4 (1 - 1/3)

```mathematica
In[8]:= Darker[GrayLevel[3/4], 1/3]
Out[8]= GrayLevel[1/2]
```

Only the brightness changes

```mathematica
In[9]:= Darker[Hue[1/3, 1, 1], 1/4]
Out[9]= Hue[1/3, 1, 3/4]
```

The opacity is not changed

```mathematica
In[10]:= Darker[RGBColor[1, 1, 0, 1/2], 1/2]
Out[10]= RGBColor[1/2, 1/2, 0, 1/2]
```

Nested lists keep their shape

```mathematica
In[11]:= Darker[{Red, {Green, Blue}}, 1/2]
Out[11]= {RGBColor[1/2, 0, 0], {RGBColor[0, 1/2, 0], RGBColor[0, 0, 1/2]}}
```

A fraction outside 0 to 1 stays unevaluated

```mathematica
In[12]:= Darker[Red, -1]
Out[12]= Darker[RGBColor[1, 0, 0], -1]
```

Not the inverse of Lighter: some white remains

```mathematica
In[13]:= Darker[Lighter[RGBColor[0, 0, 1], 1/2], 1/2]
Out[13]= RGBColor[1/4, 1/4, 1/2]
```

A shape with an outline in a darker shade

```mathematica
In[14]:= Graphics[{Lighter[Green, 0.3], Disk[{0, 0}, 1], Darker[Green, 0.5], Thick, Circle[{0, 0}, 1]}]
Out[14]= -Graphics-
```

Shades of one colour

```mathematica
In[15]:= Plot[{x, x^2, x^3}, {x, 0, 1}, PlotStyle -> {Blue, Darker[Blue, 0.4], Darker[Blue, 0.8]}]
Out[15]= -Graphics-
```

## Algorithm

graphics_init.c — registers the graphics engine's symbols.

Primitives (Point, Line, Rectangle, Circle, Disk, Polygon, Text) and style directives (RGBColor, GrayLevel, Opacity, Thickness, PointSize) are, like in Mathematica, inert heads: they get no builtin C function, so the evaluator leaves e.g. Point[{1,2}] unevaluated automatically. Graphics[...] is the same -- nothing computes until Show[]/Plot[] actually renders it. Only Show and Plot need real C logic.

## Implementation notes

**Algorithm.** `builtin_darker` shares `ld_builtin` with `Lighter`, with black as the target. The
fraction defaults to 1/3; anything that is not a real number from 0 to 1 makes the call return `NULL`.
`ld_apply` walks nested lists, and `ld_blend_color` moves each channel `x` to `x + f (t - x)` by
`ld_blend_component`. The target is 0 for `RGBColor` and `GrayLevel`. For `CMYKColor` black is the ink
vector `(0, 0, 0, 1)`. For `Hue` only the brightness moves to 0, so hue and saturation are kept.
An opacity argument is copied unchanged.

**Data structures.** Plain expression trees. The blend uses the evaluator's arithmetic, so exact
channels give exact results; one inexact channel or an inexact fraction makes every channel a machine
number.

**Complexity / limits.** Linear in the number of colours. An argument that is not one of the four
colour heads stays unevaluated. `Darker[c, 1]` is always black, and the original colour cannot be
recovered from it.

**Attributes:** `Protected`.

## References

**See also:** [Lighter](../../graphics/Lighter/), [Protected](../../expression-information/Protected/), [RGBColor](../../graphics/RGBColor/)

- Source: [`src/graphics/graphics_init.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/graphics_init.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_context.c`](https://github.com/stblake/mathilda/blob/main/tests/test_context.c)
- Tests: [`tests/test_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics.c)

## Notes & additional examples

### Notes

`Darker[c]` blends the colour `c` with black, and `Darker[c, f]` sets the share `f` of black, a real
number from 0 to 1 (default 1/3). It works on `RGBColor`, `GrayLevel`, `Hue` and `CMYKColor`, returns
the same kind of colour, and maps over lists.

For `RGBColor` the result is every channel times `1 - f`. `Darker` does not undo `Lighter`, because the
two blend with different end colours.
