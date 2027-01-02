# AbsoluteThickness

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`AbsoluteThickness[d]`**

A style directive: draws subsequent lines d printer's points thick (one point is one pixel in a raster export).

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= Thick
Out[1]= Thickness[Large]

In[2]:= Thin
Out[2]= Thickness[Tiny]
```

### Applications (5)

Lines 1 to 8 points wide

```mathematica
In[3]:= Graphics[Table[{AbsoluteThickness[k], Line[{{0, k}, {1, k}}]}, {k, 1, 8}]]
Out[3]= -Graphics-
```

A 5 point curve, whatever the size of the plot

```mathematica
In[4]:= Plot[Cos[x], {x, 0, 2 Pi}, PlotStyle -> AbsoluteThickness[5]]
Out[4]= -Graphics-
```

A thin and a heavy curve

```mathematica
In[5]:= Plot[{x, x^2}, {x, 0, 1}, PlotStyle -> {Directive[Blue, AbsoluteThickness[1]], Directive[Red, AbsoluteThickness[4]]}]
Out[5]= -Graphics-
```

RegionPlot outlines its region with 2 point lines

```mathematica
In[6]:= Cases[RegionPlot[x < y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 5], _AbsoluteThickness, Infinity]
Out[6]= {AbsoluteThickness[2.0], AbsoluteThickness[2.0]}
```

A named size is allowed: 3 points, as in Thickness[Large]

```mathematica
In[7]:= AbsoluteThickness[Large]
Out[7]= AbsoluteThickness[Large]
```

## Implementation notes

**What it is.** `AbsoluteThickness` is an inert, protected directive registered by `register_inert` in
`src/graphics/graphics_init.c`. It never evaluates to anything else.

**Who reads it.** `gfx_thickness_pts` in `src/graphics/plot_common.c` returns its number unchanged as a
width in points, where `Thickness` multiplies by the plot width. Names go through `gfx_named_size`.
The function serves the window (`render.c`), PDF (`graphics_export.c`) and notebook
(`graphics_json.c`) renderers.

**Generated use.** `RegionPlot` (`region_primitives` in `contourplot.c`) emits `AbsoluteThickness[2]`
before the boundary lines so that the outline does not depend on the size of the figure.

- Inert, `Protected` heads; `Thick`/`Thin` are `Protected` OwnValues.

**Attributes:** `Protected`.

## References

**See also:** [AbsolutePointSize](../../graphics/AbsolutePointSize/), [Thick](../../graphics/Thick/), [Thin](../../graphics/Thin/), [Protected](../../expression-information/Protected/)

- Source: [`src/graphics/plot_common.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/plot_common.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics.c)
- Tests: [`tests/test_graphics_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics_options.c)
- Tests: [`tests/test_plot3d_styles.c`](https://github.com/stblake/mathilda/blob/main/tests/test_plot3d_styles.c)

## Notes & additional examples

### Notes

`AbsoluteThickness[d]` sets the line width to `d` points (1/72 inch), independent of the size of the
plot. Use `Thickness[r]` for a width that scales with the plot. The size names `Tiny`, `Small`,
`Medium` and `Large` mean 0.5, 1, 2 and 3 points in both.
