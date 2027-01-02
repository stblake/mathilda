### Worked examples

```mathematica
In[1]:= DiscretePlot[Prime[n], {n, 20}]  (* the first 20 primes, each with a line down to the axis *)
In[1]:= DiscretePlot[PDF[BinomialDistribution[20, 1/2], k], {k, 0, 20}]  (* a probability distribution *)
In[1]:= DiscretePlot[Sin[t], {t, 0, 6, 0.25}]  (* a step other than 1 *)
In[1]:= DiscretePlot[EulerPhi[n], {n, {1, 2, 4, 8, 16, 32}}]  (* a list of values for the variable *)
```

```mathematica
In[1]:= DiscretePlot[{n, n^2/10}, {n, 0, 10}]  (* two sequences *)
In[1]:= DiscretePlot[1/(n - 3), {n, 1, 5}][[1, -1]]  (* a value that is not a number is left out *)
In[1]:= DiscretePlot[DivisorSigma[1, n], {n, 1, 30}, Joined -> True]  (* joined by a line *)
In[1]:= DiscretePlot[(-1)^n/n, {n, 1, 15}, Filling -> None, PlotStyle -> Red]  (* points without lines *)
In[1]:= DiscretePlot[PartitionsP[n], {n, 0, 12}, FillingStyle -> Directive[Gray, Dashed], PlotStyle -> Blue]  (* a style for the vertical lines *)
In[1]:= DiscretePlot[n^2, {n, a}]  (* the limit must be a number: stays unevaluated *)
```

### Options

| option | default | meaning |
|---|---|---|
| `AspectRatio` | `1/GoldenRatio` | height divided by width: `Automatic` keeps equal units on both axes, `Full` fills the picture, or a positive number |
| `Axes` | `True` | `True` or `False` |
| `Filling` | `Automatic` | `Automatic` or `Axis` draws lines down to the axis; `None`, `Bottom`, `Top` or a height `y` |
| `FillingStyle` | `Automatic` | a colour, `Opacity` or `Directive`; `Automatic` uses the curve colour with opacity 0.3 |
| `Frame` | `False` | `True`, `False`, or `{{left, right}, {bottom, top}}` with `True` or `False` for each side |
| `Joined` | `Automatic` | `True` connects the values with a line; `Automatic` or `False` shows separate points |
| `PlotLegends` | `None` | `Automatic` for the labels 1, 2, ..., or a list of labels |
| `PlotMarkers` | `None` | accepted; points are always drawn as dots |
| `PlotRange` | `Automatic` | `Automatic`, `All`, a number `s`, `{ymin, ymax}` or `{{xmin, xmax}, {ymin, ymax}}`; see [`PlotRange`](PlotRange.md) |
| `PlotStyle` | `Automatic` | a colour or `Directive`, or a list with one entry for each sequence, used in turn |

Options of [`Graphics`](Graphics.md), such as `PlotLabel` and `ImageSize`, are accepted too. An unknown option
gives the message `DiscretePlot::optx` and the call stays unevaluated.

### Notes

`DiscretePlot[f, {n, nmin, nmax}]` evaluates `f` at each integer from `nmin` to `nmax` and draws the values as
points. The range may also be `{n, nmax}` (from 1), `{n, nmin, nmax, step}` or `{n, {n1, n2, ...}}`.

Unlike `Plot` it never evaluates `f` between the given values, so it suits functions defined only for
integers. For data that is already in a list use `ListPlot`.
