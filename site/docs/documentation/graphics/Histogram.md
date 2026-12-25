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

Explicit range and width.

**`Histogram[data, bins, height, opts...]`**

Use "Count" (default), "Probability" (fraction in each bin) or "PDF" (density). Options: ChartStyle   the fill colour of the bins (default the first palette colour) Standard Graphics options pass through. The bins are contiguous.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (5)

```mathematica
In[1]:= Histogram[Table[RandomReal[], {200}]]
Out[1]= -Graphics-

In[2]:= data = Table[RandomReal[], {200}]
Out[2]= {0.558705, 0.916414, 0.592824, 0.594953, 0.736888, 0.329947, 0.402338, 0.996001, 0.358094, 0.928984, 0.0479272, 0.319267, 0.0953874, 0.676626, 0.173137, 0.644819, 0.209567, 0.632365, 0.830146, 0.0149535, 0.00310176, 0.776585, 0.621667, 0.914342, 0.271139, 0.0671998, 0.488314, 0.000322969, 0.713629, 0.638618, 0.797697, 0.226065, 0.603252, 0.576705, 0.96395, 0.985277, 0.512145, 0.0719079, 0.902061, 0.316223, 0.403116, 0.0693683, 0.5454, 0.66488, 0.885381, 0.649387, 0.825682, 0.799067, 0.10732, 0.188279, 0.709991, 0.33951, 0.161321, 0.278679, 0.510399, 0.0983825, 0.611889, 0.0515748, 0.935228, 0.164452, 0.535672, 0.170294, 0.78889, 0.824746, 0.982559, 0.692172, 0.974447, 0.41265, 0.0655147, 0.71902, 0.484743, 0.549417, 0.442293, 0.785695, 0.644493, 0.463851, 0.626129, 0.28949, 0.543792, 0.429971, 0.954142, 0.682674, 0.316073, 0.829982, 0.17713, 0.340688, 0.296789, 0.257545, 0.0435995, 0.476751, 0.279606, 0.202258, 0.645235, 0.968752, 0.0133281, 0.970271, 0.512373, 0.421701, 0.300645, 0.627645, 0.453609, 0.427118, 0.716789, 0.747747, 0.0444778, 0.544825, 0.120168, 0.383341, 0.974373, 0.910086, 0.329196, 0.275374, 0.32459, 0.590276, 0.813889, 0.542358, 0.990705, 0.52875, 0.395521, 0.840631, 0.814338, 0.928769, 0.793238, 0.737965, 0.733689, 0.196283, 0.985327, 0.869241, 0.711099, 0.62572, 0.388855, 0.304717, 0.029215, 0.888768, 0.208964, 0.405583, 0.70286, 0.0978918, 0.16839, 0.629101, 0.58415, 0.934966, 0.547533, 0.0965705, 0.304377, 0.175629, 0.801561, 0.583234, 0.227728, 0.34083, 0.439834, 0.152443, 0.814018, 0.916287, 0.154445, 0.536853, 0.867117, 0.882127, 0.057889, 0.739523, 0.0562458, 0.417352, 0.508351, 0.0453303, 0.521675, 0.752079, 0.464105, 0.884491, 0.161099, 0.285943, 0.462541, 0.175809, 0.922969, 0.793219, 0.244095, 0.209812, 0.446008, 0.942919, 0.304748, 0.546853, 0.483143, 0.267012, 0.843198, 0.274054, 0.699145, 0.948748, 0.961446, 0.183552, 0.978874, 0.169332, 0.414632, 0.182812, 0.134296, 0.146124, 0.606438, 0.216748, 0.76076, 0.927903, 0.0806514, 0.43707}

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
- Tests: [`tests/test_graphics_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics_options.c)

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
