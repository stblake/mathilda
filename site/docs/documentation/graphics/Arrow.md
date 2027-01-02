# Arrow

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Arrow[{{x1,y1}, {x2,y2}, ...}]`**

A graphics primitive: a directed polyline with an arrowhead at its last point. Used by StreamPlot to draw streamlines.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

An inert primitive pointing from the first to the last point

```mathematica
In[1]:= Arrow[{{0, 0}, {1, 1}}]
Out[1]= Arrow[{{0, 0}, {1, 1}}]
```

It takes part in the plot range like a Line

```mathematica
In[2]:= AbsoluteOptions[Graphics[Arrow[{{0, 0}, {3, 1}}]], PlotRange]
Out[2]= {PlotRange -> {{0.0, 3.0}, {0.0, 1.0}}}
```

Two vectors, drawn to a PDF file

```mathematica
In[3]:= Export["/tmp/mathilda_Arrow1.pdf", Graphics[{Blue, Arrow[{{0, 0}, {1, 0}}], Red, Arrow[{{0, 0}, {1, 1}}]}]]
Out[3]= "/tmp/mathilda_Arrow1.pdf"
```

The second argument keeps both ends 0.3 away from the points

```mathematica
In[4]:= Export["/tmp/mathilda_Arrow2.pdf", Graphics[{Disk[{0, 0}, 0.2], Disk[{2, 0}, 0.2], Arrow[{{0, 0}, {2, 0}}, 0.3]}]]
Out[4]= "/tmp/mathilda_Arrow2.pdf"
```

An arrow along a curve, with the range given

```mathematica
In[5]:= Export["/tmp/mathilda_Arrow3.pdf", Graphics[Arrow[BezierCurve[{{0, 0}, {1, 2}, {2, 0}}]], PlotRange -> {{0, 2}, {0, 1.2}}]]
Out[5]= "/tmp/mathilda_Arrow3.pdf"
```

Pointing at a place on a plot

```mathematica
In[6]:= Export["/tmp/mathilda_Arrow4.pdf", Plot[x^2, {x, 0, 2}, Epilog -> {Red, Arrow[{{0.5, 3}, {1, 1}}]}]]
Out[6]= "/tmp/mathilda_Arrow4.pdf"
```

## Implementation notes

**What it is.** `Arrow` is an inert, protected primitive registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** In the PDF writer (`src/graphics/graphics_export.c`), `arrow_data_points` reads the
path: a list of points, or a `BezierCurve` sampled at 32 points per segment by de Casteljau's rule.
`polyline_setback` cuts the requested length off each end, and returns nothing when the two gaps use up
the whole line. The shaft is then stroked and a filled triangle is drawn at the end, its size set by
`Arrowheads`. The window renderer (`draw_primitive` in `render.c`) draws the shaft with the current
thickness and a head no longer than 40 percent of the last segment. `gfx_prims_extent` in
`graphics_options.c` counts the points for the plot range. `graphics_json.c` has no case for it.

**Attributes:** `Protected`.

## References

- Source: [`src/graphics/graphics_export.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/graphics_export.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_audit_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_graphics.c)
- Tests: [`tests/test_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics.c)
- Tests: [`tests/test_graphplot.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphplot.c)
- Tests: [`tests/test_implicit3d.c`](https://github.com/stblake/mathilda/blob/main/tests/test_implicit3d.c)

## Notes & additional examples

### Notes

`Arrow[{p1, ..., pn}]` is a `Line` with an arrow head at `pn`. `Arrow[pts, s]` leaves a gap of length `s`
at both ends, and `Arrow[pts, {s1, s2}]` sets the two gaps separately. These gaps, `BezierCurve` paths and
the `Arrowheads` directive for the size of the head are used in PDF output. Give a `PlotRange` with a
`BezierCurve`: its points do not set the range by themselves.

Arrows appear in the plot window and in PDF files. The web figures on these pages do not include them,
so the examples write PDF files.
