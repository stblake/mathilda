# Darker

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Darker[color]`**

A darker version of color: Darker\[color, 1/3\].

**`Darker[color, f]`**

color blended a fraction f (0 \<= f \<= 1) of the way to Black, in the colour's own space: RGBColor, GrayLevel, CMYKColor or Hue (whose hue and saturation are kept). Opacity is carried through; exact input gives exact output. A list of colours is mapped over.

## Examples (4)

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

## Algorithm

graphics_init.c — registers the graphics engine's symbols.

Primitives (Point, Line, Rectangle, Circle, Disk, Polygon, Text) and style directives (RGBColor, GrayLevel, Opacity, Thickness, PointSize) are, like in Mathematica, inert heads: they get no builtin C function, so the evaluator leaves e.g. Point[{1,2}] unevaluated automatically. Graphics[...] is the same -- nothing computes until Show[]/Plot[] actually renders it. Only Show and Plot need real C logic.

## Implementation notes

**Attributes:** `Protected`.

## References

**See also:** [Lighter](../../graphics/Lighter/)

- Source: [`src/graphics/graphics_init.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/graphics_init.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_context.c`](https://github.com/stblake/mathilda/blob/main/tests/test_context.c)
- Tests: [`tests/test_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics.c)
