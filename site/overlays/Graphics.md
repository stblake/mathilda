### Worked examples

```mathematica
In[1]:= Graphics[{Red, Disk[{0, 0}, 1], Blue, Rectangle[{1, -1}, {3, 1}]}]  (* a list of directives and shapes, drawn in order *)
In[1]:= Graphics[{{Red, Disk[{0, 0}, 1]}, Disk[{2, 0}, 1]}]  (* a directive ends with the list it is in *)
In[1]:= Graphics[{Thick, Line[{{0, 0}, {1, 2}, {3, 1}}], Red, Point[{{0, 0}, {1, 2}, {3, 1}}]}, PlotLabel -> "path"]  (* options follow the primitives *)
```

```mathematica
In[1]:= Graphics[Line[Table[{t Cos[t], t Sin[t]}, {t, 0., 20., 0.1}]]]  (* a spiral from computed points *)
In[1]:= Graphics[Table[{Hue[k/12.], Line[{{0, 0}, {Cos[Pi k/6.], Sin[Pi k/6.]}}]}, {k, 12}], PlotRange -> 1.2]  (* a wider range leaves a margin *)
In[1]:= InputForm[Graphics[{Red, Disk[]}]]  (* the object is ordinary data and can be taken apart *)
In[1]:= Cases[Graphics[{Disk[{0, 0}, 1], Disk[{3, 0}, 2]}], Disk[_, r_] :> Pi r^2, Infinity]  (* the areas of its disks *)
```

```mathematica
In[1]:= Show[Plot[Sqrt[1 - x^2], {x, -1, 1}], Graphics[{Red, Point[{0, 1}]}]]  (* Show puts drawings on top of plots *)
In[1]:= Export["/tmp/mathilda_Graphics.pdf", Graphics[{Circle[{0, 0}, 2], Text["r = 2", {0, 0}]}, AspectRatio -> Automatic, PlotLabel -> "circle"]]  (* a vector PDF file *)
```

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
