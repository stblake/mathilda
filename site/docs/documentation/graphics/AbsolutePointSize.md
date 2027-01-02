# AbsolutePointSize

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`AbsolutePointSize[d]`**

A style directive: draws subsequent points with diameter d printer's points.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= Thick
Out[1]= Thickness[Large]

In[2]:= Thin
Out[2]= Thickness[Tiny]
```

### Applications (3)

An inert directive: a diameter of 10 points

```mathematica
In[3]:= AbsolutePointSize[10]
Out[3]= AbsolutePointSize[10]
```

Five growing points, drawn to a PDF file

```mathematica
In[4]:= Export["/tmp/mathilda_AbsolutePointSize.pdf", Graphics[Table[{AbsolutePointSize[3 k], Point[{k, 0}]}, {k, 1, 5}]]]
Out[4]= "/tmp/mathilda_AbsolutePointSize.pdf"
```

As part of a plot style

```mathematica
In[5]:= Cases[ListPlot[{1, 4, 9}, PlotStyle -> Directive[Red, AbsolutePointSize[8]]], _AbsolutePointSize, Infinity]
Out[5]= {AbsolutePointSize[8]}
```

## Implementation notes

**What it is.** `AbsolutePointSize` is an inert, protected directive registered by `register_inert` in
`src/graphics/graphics_init.c`. It has no evaluation rule.

**Who reads it.** `gfx_point_radius_pts` in `src/graphics/plot_common.c` returns half its number as the
radius in points; `PointSize` goes through the same function but is first multiplied by the plot width.
The names `Tiny`, `Small`, `Medium` and `Large` give diameters of 2, 3, 5 and 8 points through
`gfx_named_size`. The window (`render.c`) and PDF (`graphics_export.c`) renderers apply it to `Point`.
The notebook writer `graphics_json.c` ignores it and uses a fixed marker size.

- Inert, `Protected` heads; `Thick`/`Thin` are `Protected` OwnValues.

**Attributes:** `Protected`.

## References

**See also:** [AbsoluteThickness](../../graphics/AbsoluteThickness/), [Thick](../../graphics/Thick/), [Thin](../../graphics/Thin/), [Protected](../../expression-information/Protected/)

- Source: [`src/graphics/plot_common.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/plot_common.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)

## Notes & additional examples

### Notes

`AbsolutePointSize[d]` draws points with a diameter of `d` points (1/72 inch), whatever the size of the
plot. `PointSize[r]` gives the diameter as a fraction of the plot width instead.

The size is used in the plot window and in PDF files. The web figures on these pages draw every point
with one fixed marker size.
