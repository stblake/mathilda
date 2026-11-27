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
Out[2]= {0.0841609, 0.364205, 0.388541, 0.137808, 0.629472, 0.764869, 0.692784, 0.130914, 0.726134, 0.796626, 0.251244, 0.750061, 0.441863, 0.70918, 0.336587, 0.329717, 0.742651, 0.0257752, 0.813755, 0.798582, 0.924242, 0.148417, 0.83184, 0.516061, 0.813098, 0.352493, 0.782843, 0.213674, 0.868677, 0.692413, 0.476498, 0.347392, 0.327468, 0.0448279, 0.103913, 0.52616, 0.583596, 0.350459, 0.833275, 0.0628693, 0.371687, 0.20408, 0.0720529, 0.702746, 0.174987, 0.467726, 0.93511, 0.876716, 0.448719, 0.0905351, 0.589482, 0.353601, 0.802967, 0.402118, 0.719826, 0.43238, 0.10603, 0.48554, 0.914768, 0.143436, 0.653262, 0.578301, 0.306683, 0.0451353, 0.995031, 0.131039, 0.967236, 0.0384407, 0.599253, 0.0913932, 0.519241, 0.472926, 0.970321, 0.435777, 0.353545, 0.103662, 0.0169451, 0.277196, 0.148063, 0.689848, 0.525088, 0.992214, 0.920785, 0.273026, 0.911084, 0.667609, 0.120702, 0.24627, 0.971543, 0.671692, 0.478336, 0.818188, 0.524101, 0.462052, 0.833624, 0.151325, 0.877835, 0.981326, 0.0999959, 0.872575, 0.542356, 0.65116, 0.769666, 0.927401, 0.078922, 0.602405, 0.06566, 0.0580575, 0.539503, 0.448624, 0.878859, 0.510107, 0.92746, 0.0314828, 0.80771, 0.28663, 0.177269, 0.833357, 0.938453, 0.0666098, 0.29102, 0.933364, 0.105174, 0.224994, 0.0974947, 0.299242, 0.0962349, 0.411559, 0.951319, 0.0516199, 0.146754, 0.335449, 0.464913, 0.886444, 0.870637, 0.253733, 0.975427, 0.604018, 0.318154, 0.754176, 0.924613, 0.619605, 0.347277, 0.400295, 0.0859248, 0.771645, 0.823728, 0.898426, 0.992117, 0.297028, 0.779224, 0.0471167, 0.415624, 0.196978, 0.98369, 0.517072, 0.42457, 0.664955, 0.640868, 0.268316, 0.323858, 0.752858, 0.214408, 0.782866, 0.331831, 0.735607, 0.0943855, 0.545837, 0.0281525, 0.0719782, 0.692232, 0.642431, 0.158499, 0.863154, 0.644743, 0.651863, 0.471634, 0.39573, 0.280928, 0.14462, 0.350119, 0.590889, 0.612927, 0.627128, 0.807073, 0.384575, 0.286452, 0.636026, 0.936085, 0.533573, 0.730178, 0.0618632, 0.958919, 0.0243147, 0.904519, 0.0654407, 0.945556, 0.814218, 0.284161, 0.452403}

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
