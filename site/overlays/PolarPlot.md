### Worked examples

```mathematica
In[1]:= PolarPlot[1, {t, 0, 2 Pi}]  (* constant radius: the unit circle *)
In[1]:= PolarPlot[Sin[2 t], {t, 0, 2 Pi}]  (* a rose with four petals *)
In[1]:= PolarPlot[1 + Cos[t], {t, 0, 2 Pi}]  (* a cardioid *)
In[1]:= PolarPlot[t, {t, 0, 4 Pi}, ColorFunction -> "Rainbow"]  (* a spiral, coloured along the angle *)
```

```mathematica
In[1]:= PolarPlot[{1, 2}, {t, 0, 2 Pi}, PlotStyle -> {Blue, Red}]  (* two curves *)
In[1]:= PolarPlot[Evaluate[Table[1 + k Cos[t], {k, 0, 2}]], {t, 0, 2 Pi}]  (* a family of limacons; Evaluate makes the table first *)
In[1]:= PolarPlot[1/(1 + 0.6 Cos[t]), {t, 0, 2 Pi}, Mesh -> 11, MeshStyle -> Red]  (* an ellipse about its focus, with points at equal angles *)
In[1]:= PolarPlot[Cos[5 t], {t, 0, Pi}, PlotRange -> 1.2, Frame -> True]  (* a margin and a frame *)
```

```mathematica
In[1]:= AbsoluteOptions[PolarPlot[2, {t, 0, Pi}], PlotRange]  (* a half circle of radius 2 *)
In[1]:= PolarPlot[1, {t, 0, Pi}][[1]] === ParametricPlot[{Cos[t], Sin[t]}, {t, 0, Pi}, PlotPoints -> 75][[1]]  (* the same curve as ParametricPlot *)
```

### Options

| option | default | meaning |
|---|---|---|
| `AspectRatio` | `Automatic` | height divided by width: `Automatic` keeps equal units on both axes, `Full` fills the picture, or a positive number |
| `Axes` | `True` | `True` or `False` |
| `ColorFunction` | `Automatic` | a function of x, y and the parameter that returns a colour, or a ramp name: `"Viridis"`, `"Magma"`, `"Plasma"`, `"Inferno"`, `"Cividis"`, `"Haze"`, `"Jet"`, `"Cyclic"`, `"Rainbow"`, `"Temperature"`, `"CoolTones"`, `"WarmTones"`, `"Greyscale"`, `"BlueGreenYellow"`. A ramp follows the parameter |
| `ColorFunctionScaling` | `True` | `True` passes values scaled to 0 to 1 to the colour function, `False` passes the actual values |
| `MaxPlotPoints` | `Infinity` | largest number of samples, a positive integer or `Infinity` |
| `MaxRecursion` | `6` | how often an interval may be halved where the curve bends: an integer from 0 to 15, or `Automatic` |
| `Mesh` | `None` | points on the curve: `None`, `Automatic` (none), `All`, `Full`, a number or angles `{{t1, t2, ...}}` |
| `MeshStyle` | `Automatic` | style of the mesh points: a colour or `Directive`; `Automatic` uses the colour of the curve |
| `PlotLegends` | `None` | `Automatic` or `"Expressions"` for the plotted expressions, or a list of labels |
| `PlotPoints` | `75` | number of first samples, an integer of at least 2 |
| `PlotRange` | `Automatic` | `Automatic`, `All`, a number `s`, `{ymin, ymax}` or `{{xmin, xmax}, {ymin, ymax}}`; see [`PlotRange`](PlotRange.md) |
| `PlotStyle` | `Automatic` | a colour or `Directive`, or a list with one entry for each curve, used in turn |
| `PolarAxes` | `False` | accepted; the polar grid is not drawn |
| `RegionFunction` | `None` | a test `f[x, y, t]` or `f[x, y]`; only points where it gives `True` are drawn |

Any other option is passed to the resulting [`Graphics`](Graphics.md), for example `Frame`, `PlotLabel` or
`ImageSize`.

### Notes

`PolarPlot[r, {t, tmin, tmax}]` draws the curve at distance `r` from the origin in the direction of the angle `t`,
in radians, measured from the positive x axis. A negative `r` puts the point on the opposite side, which
is why `Sin[2 t]` has four petals.

It rewrites the radius as the point `{r Cos[t], r Sin[t]}` and calls `ParametricPlot`, so sampling and options are
the same, with more first samples. Both axes have the same unit, so circles look round.
