### Worked examples

```mathematica
In[1]:= Plot[Sin[x], {x, 0, 2 Pi}]  (* one function *)
In[1]:= Plot[{Sin[x], Cos[x], Sin[2 x]}, {x, 0, 2 Pi}]  (* several functions, each in its own colour *)
In[1]:= Plot[Tan[x], {x, -2 Pi, 2 Pi}]  (* the curve breaks at each pole, and the height is limited *)
In[1]:= Plot[Evaluate[D[Sin[x]^2, x]], {x, 0, 3}]  (* Evaluate computes the derivative before x gets numbers *)
```

```mathematica
In[1]:= Plot[{Sin[x], Cos[x]}, {x, 0, 2 Pi}, PlotStyle -> {Red, Directive[Blue, Dashed]}, PlotLegends -> {"sin", "cos"}]  (* styles and labels; the legend is drawn in the plot window and in PDF files *)
In[1]:= Plot[{x, x^2}, {x, 0, 1}, Filling -> {1 -> {2}}]  (* fill between the two curves *)
In[1]:= Plot[x^3 - x, {x, -1.5, 1.5}, Filling -> Axis, FillingStyle -> LightBlue]  (* fill down to the axis *)
In[1]:= Plot[Sin[x], {x, 0, 2 Pi}, Mesh -> 11, MeshStyle -> Red]  (* eleven points, equally spaced in x *)
In[1]:= Plot[Sin[x]/x, {x, -20, 20}, PlotRange -> All, ColorFunction -> "Rainbow"]  (* the full height, coloured along x *)
In[1]:= Plot[x^2, {x, 1, 1000}, ScalingFunctions -> {"Log10", "Log10"}]  (* a power is a straight line on logarithmic axes *)
In[1]:= Plot[Sin[x], {x, 0, 6}, Frame -> True, FrameLabel -> {"t", "u"}, PlotLabel -> "wave"]  (* frame, labels and title *)
```

```mathematica
In[1]:= Length[Cases[Plot[Floor[x], {x, 0, 3}, Exclusions -> {1, 2}], _Line, Infinity]]  (* excluded points cut the curve: three pieces *)
In[1]:= Length[Cases[Plot[Floor[x], {x, 0, 3}, Exclusions -> None], _Line, Infinity]]  (* without exclusions the jumps are joined *)
In[1]:= Length[Cases[Plot[Sqrt[x], {x, -1, 1}], _Line, Infinity]]  (* the part x < 0 has no real value and is left out *)
```

### Options

| option | default | meaning |
|---|---|---|
| `AspectRatio` | `1/GoldenRatio` | height divided by width: `Automatic` keeps equal units on both axes, `Full` fills the picture, or a positive number |
| `Axes` | `True` | `True` or `False` |
| `ColorFunction` | `Automatic` | a function of the x and y values that returns a colour, or a ramp name: `"Viridis"`, `"Magma"`, `"Plasma"`, `"Inferno"`, `"Cividis"`, `"Haze"`, `"Jet"`, `"Cyclic"`, `"Rainbow"`, `"Temperature"`, `"CoolTones"`, `"WarmTones"`, `"Greyscale"`, `"BlueGreenYellow"` |
| `ColorFunctionScaling` | `True` | `True` passes values scaled to 0 to 1 to the colour function, `False` passes the actual values |
| `Exclusions` | `Automatic` | places where the curve is broken: `Automatic` finds jumps and poles, `None` joins everything, or a value, an equation `x == a`, or a list of these |
| `Filling` | `None` | `None`, `Axis`, `Bottom`, `Top`, a height `y`, or rules such as `{1 -> Axis}` or `{1 -> {2}}` for single curves |
| `FillingStyle` | `Automatic` | a colour, `Opacity` or `Directive`; `Automatic` uses the curve colour with opacity 0.3 |
| `Frame` | `False` | `True`, `False`, or `{{left, right}, {bottom, top}}` with `True` or `False` for each side |
| `MaxPlotPoints` | `Infinity` | largest number of samples, a positive integer or `Infinity` |
| `MaxRecursion` | `6` | how often an interval may be halved where the curve bends: an integer from 0 to 15, or `Automatic` |
| `Mesh` | `None` | points on the curve: `None` or `Automatic` for none, `All` for the sample points, `Full` for the first samples, a number `n` of equally spaced points, or a list of x values `{x1, x2, ...}` |
| `MeshStyle` | `Automatic` | style of the mesh points: a colour or `Directive`; `Automatic` uses the colour of the curve |
| `PlotLegends` | `None` | `Automatic` or `"Expressions"` for the plotted expressions, or a list of labels |
| `PlotPoints` | `50` | number of first samples, an integer of at least 2 |
| `PlotRange` | `Automatic` | `Automatic`, `All`, a number `s`, `{ymin, ymax}` or `{{xmin, xmax}, {ymin, ymax}}`; see [`PlotRange`](PlotRange.md) |
| `PlotStyle` | `Automatic` | a colour or `Directive`, or a list with one entry for each curve, used in turn |
| `RegionFunction` | `None` | a test `f[x, y]`; only points where it gives `True` are drawn |
| `ScalingFunctions` | `None` | `"Log"`, `"Log2"`, `"Log10"`, `"Reverse"` or `None` for both axes, or `{sx, sy}` for each |

Any other option is passed to the resulting [`Graphics`](Graphics.md), for example `AxesLabel`, `FrameLabel`,
`PlotLabel`, `GridLines`, `ImageSize` or `Epilog`.

### Notes

`Plot[f, {x, xmin, xmax}]` draws `f` for real `x`. `Plot` holds its first argument and evaluates it for each
number, so wrap a function that must be computed first, such as a derivative or a `Table` of curves, in
`Evaluate`.

The curve is sampled at `PlotPoints` places and refined where it bends. Where `f` is not a real number, and
at jumps and poles, the curve is broken into separate lines. A narrow spike between two samples can be missed:
raise `PlotPoints` to find it. In the plot window, zooming samples the visible part again.

Several functions take the colours of a fixed palette of ten. The result is a `Graphics` object, so `Show`
can combine it with other plots and drawings.
