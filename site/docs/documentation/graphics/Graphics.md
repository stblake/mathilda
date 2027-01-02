# Graphics

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Graphics[primitives, opts...]`**

A symbolic 2D graphics object. primitives is a (possibly nested) list of graphics primitives and style directives. Rendered on demand by Show\[\]. Prints as -Graphics-.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= Graphics[{Point[{0, 0}]}]
Out[1]= -Graphics-

In[2]:= Options[Graphics, {Axes, PlotRange}]
Out[2]= {Axes -> False, PlotRange -> All}

In[3]:= FullForm[Graphics[{Point[{0, 0}]}]]
Out[3]= Graphics[List[Point[List[0, 0]]]]
```

### Applications (9)

A list of directives and shapes, drawn in order

```mathematica
In[4]:= Graphics[{Red, Disk[{0, 0}, 1], Blue, Rectangle[{1, -1}, {3, 1}]}]
Out[4]= -Graphics-
```

A directive ends with the list it is in

```mathematica
In[5]:= Graphics[{{Red, Disk[{0, 0}, 1]}, Disk[{2, 0}, 1]}]
Out[5]= -Graphics-
```

Options follow the primitives

```mathematica
In[6]:= Graphics[{Thick, Line[{{0, 0}, {1, 2}, {3, 1}}], Red, Point[{{0, 0}, {1, 2}, {3, 1}}]}, PlotLabel -> "path"]
Out[6]= -Graphics-
```

A spiral from computed points

```mathematica
In[7]:= Graphics[Line[Table[{t Cos[t], t Sin[t]}, {t, 0., 20., 0.1}]]]
Out[7]= -Graphics-
```

A wider range leaves a margin

```mathematica
In[8]:= Graphics[Table[{Hue[k/12.], Line[{{0, 0}, {Cos[Pi k/6.], Sin[Pi k/6.]}}]}, {k, 12}], PlotRange -> 1.2]
Out[8]= -Graphics-
```

The object is ordinary data and can be taken apart

```mathematica
In[9]:= InputForm[Graphics[{Red, Disk[]}]]
Out[9]= Graphics[{RGBColor[1, 0, 0], Disk[]}]
```

The areas of its disks

```mathematica
In[10]:= Cases[Graphics[{Disk[{0, 0}, 1], Disk[{3, 0}, 2]}], Disk[_, r_] :> Pi r^2, Infinity]
Out[10]= {Pi, 4 Pi}
```

Show puts drawings on top of plots

```mathematica
In[11]:= Show[Plot[Sqrt[1 - x^2], {x, -1, 1}], Graphics[{Red, Point[{0, 1}]}]]
Out[11]= -Graphics-
```

A vector PDF file

```mathematica
In[12]:= Export["/tmp/mathilda_Graphics.pdf", Graphics[{Circle[{0, 0}, 2], Text["r = 2", {0, 0}]}, AspectRatio -> Automatic, PlotLabel -> "circle"]]
Out[12]= "/tmp/mathilda_Graphics.pdf"
```

## Implementation notes

**Algorithm.** `Graphics` is an inert, protected head registered by `register_inert` in
`src/graphics/graphics_init.c`. Its arguments evaluate normally, so named colours and `Table` calls
inside it are expanded, and the result stays as data. Drawing starts only when a finished result is
displayed or exported. Three renderers walk the same tree. `draw_primitive` in `render.c` draws in a
window, with the options read by `gfx_options_parse`. `graphics_export_pdf` in `graphics_export.c`
writes vector PDF. `graphics_to_plotly_json` in `graphics_json.c` produces the figure for notebooks and
web pages.

**Data structures.** The first argument is a primitive or a nested list; the other arguments are rules.
A `List` opens a style scope: colour, opacity, thickness, point size and dash pattern are saved at the
start and restored at its end, and `Directive` applies its members in the current scope. Sizes are
resolved by `gfx_thickness_pts`, `gfx_point_radius_pts` and `gfx_dash_pts` in `plot_common.c`. The plot
functions also store metadata nodes such as `$PlotLegendData` among the options.

**Complexity / limits.** Drawing is linear in the number of primitives. The automatic range comes from
`gfx_prims_extent` in `graphics_options.c`, one pass over the tree. Unknown primitives and options are
ignored by the renderers without a message. PDF output covers two-dimensional graphics only.

- `Protected`.
- Prints as `-Graphics-` (use `FullForm[]` to inspect the underlying
  expression).
- `Options[Graphics]` reports the rendering options the engine honours (the
  set read by the renderer's `gfx_options_parse`): `AspectRatio`, `Axes`,
  `AxesLabel`, `AxesOrigin`, `AxesStyle`, `Background`, `Epilog`, `Frame`,
  `FrameLabel`, `FrameStyle`, `FrameTicks`, `GridLines`, `GridLinesStyle`,
  `ImageSize`, `LabelStyle`, `PlotLabel`, `PlotRange`, `PlotRangePadding`,
  `PlotStyle`, `Prolog`, `RotateLabel`, `TicksStyle`. See `Show` below for
  each option's effect.

**Attributes:** `Protected`.

## References

**See also:** [FrameStyle](../../graphics/FrameStyle/), [Show](../../graphics/Show/), [Point](../../graphics/Point/), [Line](../../graphics/Line/), [Protected](../../expression-information/Protected/), [AspectRatio](../../graphics/AspectRatio/), [Frame](../../graphics/Frame/), [FrameTicks](../../graphics/FrameTicks/)

- Source: [`src/graphics/graphics_init.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/graphics_init.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_audit_file_io.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_file_io.c)
- Tests: [`tests/test_audit_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_graphics.c)
- Tests: [`tests/test_audit_image_processing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_image_processing.c)
- Tests: [`tests/test_discrete_region_plot.c`](https://github.com/stblake/mathilda/blob/main/tests/test_discrete_region_plot.c)

## Notes & additional examples

### Options

| option | default | meaning |
|---|---|---|
| `AspectRatio` | `Automatic` | height divided by width of the plot area: `Automatic` keeps equal units on both axes, `Full` fills the picture, or a positive number |
| `Axes` | `False` | `True` draws axes |
| `AxesLabel` | `None` | `{xlabel, ylabel}` |
| `AxesOrigin` | `Automatic` | `{x, y}`, the point where the axes cross |
| `AxesStyle` | `{}` | a colour for the axes |
| `Background` | `None` | a colour behind the picture |
| `Epilog` | `{}` | primitives drawn on top of everything else |
| `Frame` | `False` | `True` or `All`, `False` or `None`, or `{{left, right}, {bottom, top}}` with `True` or `False` for each side |
| `FrameLabel` | `None` | `{xlabel, ylabel}` |
| `FrameStyle` | `{}` | a colour for the frame |
| `FrameTicks` | `Automatic` | `Automatic` or `True`, `None` or `False`, or `{{left, right}, {bottom, top}}` |
| `GridLines` | `None` | `None`, `Automatic`, or `{xlines, ylines}`, where each part is `None`, `Automatic` or a list of positions |
| `GridLinesStyle` | `{}` | a colour for the grid lines |
| `ImageSize` | `Automatic` | a width in pixels, `{width, height}`, or (notebook and web figures) `Tiny`, `Small`, `Medium`, `Large` |
| `LabelStyle` | `{}` | a colour for the labels |
| `PlotLabel` | `None` | a title above the picture |
| `PlotRange` | `All` | `All`, `Automatic`, a number `s`, `{ymin, ymax}` or `{{xmin, xmax}, {ymin, ymax}}`; see [`PlotRange`](PlotRange.md) |
| `PlotRangePadding` | `Automatic` | margin around the range: `Automatic`, `None`, a number, or `{px, py}` |
| `PlotStyle` | `Automatic` | the starting style of the primitives; set by the plot functions |
| `Prolog` | `{}` | primitives drawn below everything else |
| `RotateLabel` | `True` | whether the label of the left frame side is turned by 90 degrees |
| `TicksStyle` | `{}` | a colour for the tick marks and their labels |

### Notes

`Graphics[prims, opts]` represents a two-dimensional drawing. The primitives are `Point`, `Line`, `Arrow`,
`Circle`, `Disk`, `Polygon`, `Rectangle` and `Text`. Colours, `Opacity`, `Thickness`, `Dashing`, `PointSize`
and `Directive` change the style of what follows them in the same list.

A `Graphics` result prints as `-Graphics-`. In an interactive session it opens a window; in a notebook it is
drawn in place. `InputForm` shows the contents. The full set of style options acts in the plot window;
notebook and web figures use `PlotLabel`, `PlotRange`, `AspectRatio`, `ImageSize`, `Frame` and the axis
labels. In a PDF export, write `AspectRatio -> Automatic` when circles must come out round.
