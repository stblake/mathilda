# Histogram

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Histogram[data, opts...]`**

Bins the numeric values in data and draws a frequency histogram. Bin count defaults to Sturges' rule: ceil(Log2\[n\]) + 1.

**`Histogram[data, k, opts...]`**

k equal-width bins.

**`Histogram[data, {step}, opts...]`**

Bins of width step.

**`Histogram[data, {min, max, step}, opts...]`**

Explicit range and width. Options: ChartStyle   the fill colour of the bins (default the first palette colour) Standard Graphics options pass through. The bins are contiguous.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (5)

```mathematica
In[1]:= Histogram[Table[RandomReal[], {200}]]
Out[1]= -Graphics-

In[2]:= data = Table[RandomReal[], {200}]
Out[2]= {0.309741, 0.396982, 0.884215, 0.63151, 0.161559, 0.317241, 0.701513, 0.487206, 0.221112, 0.909745, 0.559795, 0.496521, 0.83903, 0.881843, 0.510062, 0.628559, 0.800741, 0.795282, 0.175592, 0.126856, 0.564106, 0.810494, 0.578571, 0.811344, 0.0689653, 0.095967, 0.741361, 0.766312, 0.767347, 0.0633585, 0.371792, 0.21013, 0.0942314, 0.241115, 0.258292, 0.7037, 0.881851, 0.654691, 0.110057, 0.222155, 0.639182, 0.663776, 0.38945, 0.186286, 0.748453, 0.830529, 0.728497, 0.210899, 0.847124, 0.276125, 0.553976, 0.920999, 0.279246, 0.380851, 0.504375, 0.820674, 0.935001, 0.0947229, 0.641462, 0.922868, 0.10954, 0.154073, 0.868648, 0.803668, 0.922231, 0.753326, 0.619796, 0.450662, 0.266288, 0.0494905, 0.482302, 0.676956, 0.833699, 0.809637, 0.360492, 0.574243, 0.968436, 0.316934, 0.395172, 0.277385, 0.0655892, 0.29205, 0.765764, 0.0442236, 0.819431, 0.771276, 0.24647, 0.398786, 0.420824, 0.739178, 0.526281, 0.228609, 0.764527, 0.734996, 0.75892, 0.607691, 0.0254536, 0.942586, 0.883638, 0.716771, 0.74352, 0.566765, 0.70701, 0.315404, 0.132978, 0.0362133, 0.592173, 0.176012, 0.518216, 0.645623, 0.896041, 0.917452, 0.170633, 0.122122, 0.196202, 0.18067, 0.134133, 0.160488, 0.610897, 0.571475, 0.625031, 0.801752, 0.60041, 0.176439, 0.586184, 0.910279, 0.631645, 0.965801, 0.7571, 0.233007, 0.144029, 0.19746, 0.484487, 0.201412, 0.542675, 0.105948, 0.501354, 0.902709, 0.957937, 0.59838, 0.028601, 0.923836, 0.689377, 0.580252, 0.584545, 0.308134, 0.132513, 0.246651, 0.632892, 0.502909, 0.806135, 0.974874, 0.538767, 0.30609, 0.801679, 0.0913834, 0.438656, 0.737199, 0.712766, 0.872933, 0.813759, 0.0825197, 0.801904, 0.0938027, 0.128569, 0.683545, 0.290306, 0.0131581, 0.82484, 0.660449, 0.371232, 0.329898, 0.945881, 0.0307235, 0.528682, 0.240915, 0.868481, 0.249685, 0.607951, 0.641366, 0.734446, 0.638808, 0.610045, 0.551112, 0.992102, 0.9788, 0.132758, 0.357619, 0.259739, 0.184432, 0.968052, 0.0531128, 0.868235, 0.183173, 0.258986, 0.828663, 0.4686, 0.818194, 0.933709, 0.394539}

In[3]:= Histogram[data, 20]
Out[3]= -Graphics-

In[4]:= Histogram[data, {0.1}]
Out[4]= -Graphics-

In[5]:= Histogram[data, {0, 1, 0.05}]
Out[5]= -Graphics-
```

### Applications (5)

```mathematica
In[6]:= Histogram[{1, 2, 2, 3, 3, 3, 4, 4, 4, 4}]
Out[6]= -Graphics-

In[7]:= Histogram[Range[100], 10]
Out[7]= -Graphics-

In[8]:= Histogram[Range[100], {25}]
Out[8]= -Graphics-

In[9]:= Histogram[Range[100], {0, 100, 25}]
Out[9]= -Graphics-

In[10]:= Length[Cases[Histogram[Range[100], 10], _Rectangle, Infinity]]
Out[10]= 10
```

## Algorithm

barchart.c — BarChart[data, opts...] and Histogram[data, opts...]

BarChart renders a vertical bar chart from explicit heights. Histogram bins numeric data and renders a frequency histogram. Both return Graphics[...] objects auto-displayed by the REPL.

BarChart[{v1,...,vn}, opts...]

```text
  n bars at x = 1..n with heights v1..vn, coloured via ChartStyle or
  the default palette.
```

BarChart[{{v1,...}, {w1,...}, ...}, opts...]

```text
  Multiple grouped datasets, each dataset in a distinct palette colour.
```

Histogram[data, opts...]

```text
Histogram[data, k, opts...]          k equal-width bins
Histogram[data, {step}, opts...]     bins of given width
```

Histogram[data, {min,max,step}, opts...] explicit range + width

Options (both):

```text
  ChartStyle   — color/style list cycling through bars
  ChartLabels  — label list for x-axis ticks
  BarSpacing   — gap fraction of bar width (default 0.2)
  PlotLabel, standard Graphics options pass through 
```

## Implementation notes

**Algorithm.** `builtin_histogram` lives alongside `BarChart` in `barchart.c` and
shares its `split_chart_options` and `emit_bar` machinery. It is a plain
`Protected` builtin (**not** `HoldAll`): the data is evaluated and coerced to
reals. `histogram_parse_bins` reads the bin specification —
`Histogram[data]` uses **Sturges' rule** `n_bins = ceil(log2 n) + 1` clamped to
`[2, 50]`; `Histogram[data, k]` gives `k` bins; `Histogram[data, {step}]` gives
`ceil((dmax - dmin)/step)` bins over the data range; `Histogram[data, {min, max,
step}]` fixes the range and gives `ceil((max - min)/step)` bins. Counting: with
`bin_w = (bin_max - bin_min)/n_bins`, each value lands in bin
`(int)((v - bin_min)/bin_w)` clamped to `[0, n_bins-1]`, accumulated into an
`int` count array. Empty bins are skipped (no zero-height rectangle). Each
populated bin is drawn by the shared `emit_bar` as a 5-primitive bar over
`[x0, x0 + bin_w] x [0, count]`, coloured by `bar_color` indexed by the bin.
The result is an inert `Graphics[prims, opts...]` with `PlotRange` x = the bin
range and y = `[0, max_count*1.06 + 0.5]`.

**Data structures.** `ChartOpts`; a `calloc`'d `int counts[n_bins]`; `Expr**
prims` sized by the populated-bin count.

**Complexity / limits.** `O(n_vals + n_bins)`. Uniform-width bins only; Sturges'
count is hard-capped at 50; frequency counts only (no density/PDF
normalisation). Defaults `Axes -> True`, `AspectRatio -> 0.618` (`BarSpacing` is
parsed but unused in the histogram layout).

**Attributes:** `Protected`.

## References

**See also:** [Pi](../../mathematical-constants/Pi/), [E](../../mathematical-constants/E/), [ChartStyle](../../other-advanced/ChartStyle/), [BarSpacing](../../other-advanced/BarSpacing/)

- H. A. Sturges, *The Choice of a Class Interval*, J. Amer. Statist. Assoc. **21** (1926) 65-66 — the default bin count.
- Source: [`src/graphics/barchart.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/barchart.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_audit_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_graphics.c)

## Notes & additional examples

### Notes

`Histogram` lives alongside `BarChart` and shares its bar-drawing machinery; it is
`Protected` but **not** `HoldAll`. The bin specification is flexible:
`Histogram[data]` uses **Sturges' rule** (`ceil(log2 n) + 1` bins, clamped to
`[2, 50]`); `Histogram[data, k]` gives `k` bins; `Histogram[data, {step}]` fixes the
bin width; `Histogram[data, {min, max, step}]` fixes the range and width.

Each value is dropped into its bin and the bin counts become bar heights; empty
bins are skipped (no zero-height rectangle). Only equal-width frequency bins are
supported — there is no density/PDF normalisation. Defaults are `Axes -> True`,
`AspectRatio -> 0.618`.
