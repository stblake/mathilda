# Lighter

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Lighter[color]`**

A lighter version of color: Lighter\[color, 1/3\].

**`Lighter[color, f]`**

color blended a fraction f (0 \<= f \<= 1) of the way to White, in the colour's own space: RGBColor, GrayLevel, CMYKColor or Hue (whose hue is kept). Opacity is carried through; exact input gives exact output. A list of colours is mapped over.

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

One third of the way to white

```mathematica
In[5]:= Lighter[Red]
Out[5]= RGBColor[1, 1/3, 1/3]
```

A named colour is an RGBColor

```mathematica
In[6]:= Lighter[RGBColor[1, 0, 0]] === Lighter[Red]
Out[6]= True
```

Choose the fraction

```mathematica
In[7]:= Lighter[Red, 1/2]
Out[7]= RGBColor[1, 1/2, 1/2]
```

The two ends: unchanged, and white

```mathematica
In[8]:= {Lighter[Blue, 0], Lighter[Blue, 1]}
Out[8]= {RGBColor[0, 0, 1], RGBColor[1, 1, 1]}
```

Grey stays grey: 1/4 + 1/3 (1 - 1/4)

```mathematica
In[9]:= Lighter[GrayLevel[1/4], 1/3]
Out[9]= GrayLevel[1/2]
```

Saturation goes to 0, brightness to 1

```mathematica
In[10]:= Lighter[Hue[1/3, 1, 1/2], 1/2]
Out[10]= Hue[1/3, 1/2, 3/4]
```

The opacity is not changed

```mathematica
In[11]:= Lighter[RGBColor[1, 0, 0, 1/4], 1/2]
Out[11]= RGBColor[1, 1/2, 1/2, 1/4]
```

A list of colours

```mathematica
In[12]:= Lighter[{Red, Green, Blue}, 1/2]
Out[12]= {RGBColor[1, 1/2, 1/2], RGBColor[1/2, 1, 1/2], RGBColor[1/2, 1/2, 1]}
```

A fraction outside 0 to 1 stays unevaluated

```mathematica
In[13]:= Lighter[Red, 3/2]
Out[13]= Lighter[RGBColor[1, 0, 0], 3/2]
```

Tints of one colour

```mathematica
In[14]:= Graphics[Table[{Lighter[Blue, k/6.], Rectangle[{k, 0}, {k + 1, 1}]}, {k, 0, 5}]]
Out[14]= -Graphics-
```

A related colour for a related curve

```mathematica
In[15]:= Plot[{Sin[x], Sin[x]/2}, {x, 0, 2 Pi}, PlotStyle -> {Red, Lighter[Red, 0.6]}]
Out[15]= -Graphics-
```

## Algorithm

graphics_init.c — registers the graphics engine's symbols.

Primitives (Point, Line, Rectangle, Circle, Disk, Polygon, Text) and style directives (RGBColor, GrayLevel, Opacity, Thickness, PointSize) are, like in Mathematica, inert heads: they get no builtin C function, so the evaluator leaves e.g. Point[{1,2}] unevaluated automatically. Graphics[...] is the same -- nothing computes until Show[]/Plot[] actually renders it. Only Show and Plot need real C logic.

## Implementation notes

**Algorithm.** `builtin_lighter` calls the shared `ld_builtin` with white as the target. The fraction
defaults to 1/3 and must be a real number from 0 to 1, otherwise the call returns `NULL` and stays
unevaluated. `ld_apply` maps over nested lists and hands each colour to `ld_blend_color`, which
replaces every channel `x` by `x + f (t - x)` through `ld_blend_component`. The target `t` depends on
the colour head: 1 for `RGBColor` and `GrayLevel`, 0 for the four inks of `CMYKColor`, and for `Hue`
saturation 0 and brightness 1 with the hue itself left alone. `Hue[h]` is first read as
`Hue[h, 1, 1]`. A trailing opacity argument is copied through.

**Data structures.** Ordinary expressions; channels are combined by the evaluator's own arithmetic, so
integers and rationals stay exact. If any channel or the fraction is inexact, all channels are
converted to machine numbers.

**Complexity / limits.** Linear in the number of colours. Blending is done channel by channel in the
colour's own space, not in a perceptual space, so equal fractions are not equal visual steps.

**Attributes:** `Protected`.

## References

**See also:** [Darker](../../graphics/Darker/), [Protected](../../expression-information/Protected/), [RGBColor](../../graphics/RGBColor/)

- Source: [`src/graphics/graphics_init.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/graphics_init.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics.c)

## Notes & additional examples

### Notes

`Lighter[c]` blends the colour `c` with white, and `Lighter[c, f]` sets the share `f` of white, a real
number from 0 to 1 (default 1/3). It works on `RGBColor`, `GrayLevel`, `Hue` and `CMYKColor`, returns
the same kind of colour, and maps over lists.

Exact channels with an exact fraction give exact results. One inexact number makes the whole colour
numeric. `Darker` is the same operation towards black.
