# Circle

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Circle[{x,y}, r]`**

A graphics primitive: a circle outline of radius r centered at {x,y}. Circle\[{x,y}\] takes radius 1 and Circle\[\] is the unit circle at the origin.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

Centre {0, 0} and radius 1 by default

```mathematica
In[1]:= Graphics[Circle[]]
Out[1]= -Graphics-
```

Two overlapping circles

```mathematica
In[2]:= Graphics[{Circle[{0, 0}, 1], Circle[{1, 0}, 1]}]
Out[2]= -Graphics-
```

Concentric circles, one colour each

```mathematica
In[3]:= Graphics[Table[{Hue[r/6.], Circle[{0, 0}, r]}, {r, 1, 5}]]
Out[3]= -Graphics-
```

A Disk with its outline

```mathematica
In[4]:= Graphics[{LightBlue, Disk[{0, 0}, 1], Blue, Thick, Circle[{0, 0}, 1]}]
Out[4]= -Graphics-
```

The range covers the whole circle

```mathematica
In[5]:= AbsoluteOptions[Graphics[Circle[{1, 2}, 3]], PlotRange]
Out[5]= {PlotRange -> {{-2.0, 4.0}, {-1.0, 5.0}}}
```

## Implementation notes

**What it is.** `Circle` is an inert, protected primitive registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** `draw_primitive` in `src/graphics/render.c` draws the outline with the current colour,
thickness and dashing; a missing centre counts as `{0, 0}` and a missing radius as 1. In the PDF
writer, `path_circle` in `graphics_export.c` builds the circle from four cubic Bezier arcs.
`draw_prim_2d` in `graphics_json.c` samples it as a closed polyline for the notebook figure, and a
graphic that contains circles or disks at the top level is shown there without axes and with equal
scales. `gfx_prims_extent` in `graphics_options.c` adds the centre plus and minus the radius to the plot
range.

**Attributes:** `Protected`.

## References

- Source: [`src/graphics/render.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/render.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_audit_geometry.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_geometry.c)
- Tests: [`tests/test_geometry.c`](https://github.com/stblake/mathilda/blob/main/tests/test_geometry.c)
- Tests: [`tests/test_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics.c)
- Tests: [`tests/test_graphics_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics_options.c)

## Notes & additional examples

### Notes

`Circle[{x, y}, r]` draws a circular outline. `Circle[{x, y}]` has radius 1 and `Circle[]` is the unit
circle at the origin. `Thickness`, `Dashing` and colour directives set the style of the line. `Disk` is the
filled form.

Write a radius such as `Sqrt[2]` in decimals, `Sqrt[2.]`: the web figures only read plain numbers.
