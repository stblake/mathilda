# DiscretePlot

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`DiscretePlot[f, {n, nmin, nmax, dn}, opts...]`**

Plots f at discrete values of n. The step and lower bound default to 1. An explicit list {n, {x1, x2, ...}} gives the sample positions. A list of functions gives several series. Filling -\> None removes the stems and Joined -\> True connects adjacent samples. DiscretePlot\[f\] and DiscretePlot\[f, n\] (with or without options) choose the integer range with DiscretePlot\`EstimatePlotRange.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

The first 20 primes, each with a line down to the axis

```mathematica
In[1]:= DiscretePlot[Prime[n], {n, 20}]
Out[1]= -Graphics-
```

A probability distribution

```mathematica
In[2]:= DiscretePlot[PDF[BinomialDistribution[20, 1/2], k], {k, 0, 20}]
Out[2]= -Graphics-
```

A step other than 1

```mathematica
In[3]:= DiscretePlot[Sin[t], {t, 0, 6, 0.25}]
Out[3]= -Graphics-
```

A list of values for the variable

```mathematica
In[4]:= DiscretePlot[EulerPhi[n], {n, {1, 2, 4, 8, 16, 32}}]
Out[4]= -Graphics-
```

Two sequences

```mathematica
In[5]:= DiscretePlot[{n, n^2/10}, {n, 0, 10}]
Out[5]= -Graphics-
```

A value that is not a number is left out

```mathematica
In[6]:= DiscretePlot[1/(n - 3), {n, 1, 5}][[1, -1]]
Out[6]= Point[{{1.0, -0.5}, {2.0, -1.0}, {4.0, 1.0}, {5.0, 0.5}}]
```

Joined by a line

```mathematica
In[7]:= DiscretePlot[DivisorSigma[1, n], {n, 1, 30}, Joined -> True]
Out[7]= -Graphics-
```

Points without lines

```mathematica
In[8]:= DiscretePlot[(-1)^n/n, {n, 1, 15}, Filling -> None, PlotStyle -> Red]
Out[8]= -Graphics-
```

A style for the vertical lines

```mathematica
In[9]:= DiscretePlot[PartitionsP[n], {n, 0, 12}, FillingStyle -> Directive[Gray, Dashed], PlotStyle -> Blue]
Out[9]= -Graphics-
```

The limit must be a number: stays unevaluated

```mathematica
In[10]:= DiscretePlot[n^2, {n, a}]
Out[10]= DiscretePlot[n^2, {n, a}]
```

## Algorithm

listplot.c — ListPlot[data, opts...].

Unlike Plot (which is HoldAll because its function body must stay symbolic while x is unbound), ListPlot's data is concrete and must be evaluated (so ListPlot[Table[i^2, {i, 5}]] / ListPlot[Range[10]] work), so ListPlot is a plain protected builtin. Its arguments — the data and the option values — therefore arrive already evaluated (named colours like Red are RGBColor[...] by the time we see them, exactly as a bare Graphics[]'s own arguments would be).

The work is purely constructive: classify the data into one or more datasets, turn each into Point[...] (or Line[...] when Joined) primitives, and wrap them in a Graphics[...] carrying the passthrough options. The existing renderer (render.c) interprets PlotRange/Axes/AspectRatio/Frame/ PlotStyle/PlotLegends, so ListPlot inherits all of them for free. Sampler helpers numericize_bound/palette_color are shared from plot.c (see plot.h).

## Implementation notes

**Algorithm.** `builtin_discreteplot` in `src/graphics/listplot.c` checks the iterator, then
`discrete_values` evaluates `Table[{n, f}, iterator]` for each function, so the variable is local and takes
exactly the listed values. Pairs whose value is not a real number are dropped. The pairs are sorted by the
variable and passed to `plot_datasets`, the routine behind `ListPlot`, where `split_options` reads the
options and `emit_dataset` writes the primitives. The default `Filling -> Axis` makes one two-point `Line`
for each value; with `Joined -> True` the area under the line is made of `Polygon` strips instead.

**Data structures.** Each sequence is an array of machine `(x, y)` pairs. The output is a `Graphics` object with one
multi-point `Point` or one `Line` per sequence, after its filling. Several sequences take their colours from the
fixed palette of ten, and a sequence without any value keeps its place in it.

**Complexity / limits.** One evaluation of `f` for each value of the variable. There is no adaptive sampling.
A bad iterator gives `DiscretePlot::eitr` or `DiscretePlot::iterb` and the call stays unevaluated.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [Table](../../lists-and-iteration/Table/), [Graphics](../../graphics/Graphics/)

- Source: [`src/graphics/listplot.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/listplot.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_discrete_region_plot.c`](https://github.com/stblake/mathilda/blob/main/tests/test_discrete_region_plot.c)
- Tests: [`tests/test_graphics_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics_options.c)
- Tests: [`tests/test_plot_range_discrete.c`](https://github.com/stblake/mathilda/blob/main/tests/test_plot_range_discrete.c)

## Notes & additional examples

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
