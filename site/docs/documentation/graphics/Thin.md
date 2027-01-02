# Thin

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Thin`**

A graphics directive for thin lines: Thickness\[Tiny\].

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= Thick
Out[1]= Thickness[Large]

In[2]:= Thin
Out[2]= Thickness[Tiny]
```

### Applications (4)

A name for a Thickness value

```mathematica
In[3]:= Thin
Out[3]= Thickness[Tiny]
```

A light grid

```mathematica
In[4]:= Graphics[{Thin, Table[Line[{{0, k}, {4, k}}], {k, 0, 4}], Table[Line[{{k, 0}, {k, 4}}], {k, 0, 4}]}]
Out[4]= -Graphics-
```

Fine lines keep a crowded plot readable

```mathematica
In[5]:= Plot[Evaluate[Table[Sin[k x], {k, 1, 4}]], {x, 0, Pi}, PlotStyle -> Thin]
Out[5]= -Graphics-
```

Fine contour lines

```mathematica
In[6]:= ContourPlot[x y, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 20, Contours -> 6, ContourStyle -> Directive[Gray, Thin]]
Out[6]= -Graphics-
```

## Implementation notes

**What it is.** `Thin` is a protected symbol whose own-value `Thickness[Tiny]` is set by
`register_directive` in `src/graphics/graphics_init.c`. Evaluating a graphic replaces the name, so the
stored object contains `Thickness[Tiny]`.

**Effect.** `gfx_named_size` in `src/graphics/plot_common.c` gives 0.5 points for `Tiny` used as a
thickness, and `gfx_thickness_pts` hands that width to the window, PDF and notebook renderers. It does
not change with the plot size. A screen may still draw the line one pixel wide, since a pixel is the
smallest mark it can show.

- Inert, `Protected` heads; `Thick`/`Thin` are `Protected` OwnValues.

**Attributes:** `Protected`.

## References

**See also:** [AbsoluteThickness](../../graphics/AbsoluteThickness/), [AbsolutePointSize](../../graphics/AbsolutePointSize/), [Thick](../../graphics/Thick/), [Protected](../../expression-information/Protected/)

- Source: [`src/graphics/graphics_init.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/graphics_init.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)

## Notes & additional examples

### Notes

`Thin` evaluates to `Thickness[Tiny]`, a line 0.5 points wide. `Thick` is the opposite. For another width
use `Thickness[r]` or `AbsoluteThickness[d]`.
