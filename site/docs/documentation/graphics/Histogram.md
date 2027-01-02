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
Out[2]= {0.66771, 0.0238053, 0.493337, 0.696536, 0.740773, 0.846344, 0.962247, 0.555137, 0.890141, 0.436203, 0.252688, 0.881777, 0.367198, 0.538762, 0.820495, 0.290829, 0.102284, 0.176485, 0.390469, 0.211422, 0.983292, 0.252822, 0.891694, 0.989322, 0.753583, 0.825911, 0.632512, 0.372823, 0.816704, 0.299194, 0.254929, 0.471928, 0.522961, 0.327674, 0.709028, 0.798361, 0.165596, 0.30219, 0.852333, 0.902456, 0.48178, 0.559857, 0.619835, 0.641901, 0.695664, 0.941707, 0.660576, 0.168444, 0.89248, 0.18461, 0.051481, 0.0822556, 0.625886, 0.163789, 0.315289, 0.834951, 0.176962, 0.2047, 0.426371, 0.739495, 0.253001, 0.155128, 0.669911, 0.99844, 0.300307, 0.140056, 0.82665, 0.85714, 0.123306, 0.0873256, 0.266205, 0.610793, 0.667402, 0.440979, 0.60572, 0.368655, 0.252643, 0.51584, 0.325729, 0.342089, 0.208691, 0.885422, 0.305151, 0.280547, 0.97892, 0.543275, 0.887297, 0.379288, 0.618383, 0.679635, 0.287671, 0.826438, 0.806827, 0.532379, 0.787687, 0.093957, 0.512208, 0.530083, 0.883102, 0.127198, 0.952525, 0.708036, 0.917978, 0.571512, 0.426111, 0.372905, 0.500157, 0.413434, 0.206048, 0.631042, 0.504121, 0.452415, 0.433939, 0.526596, 0.206536, 0.324684, 0.182544, 0.07019, 0.911947, 0.284977, 0.361271, 0.302446, 0.638259, 0.787385, 0.84257, 0.76814, 0.605894, 0.240137, 0.693337, 0.314924, 0.309076, 0.113672, 0.51814, 0.579558, 0.868973, 0.985922, 0.734769, 0.67908, 0.856465, 0.308047, 0.878171, 0.362028, 0.188938, 0.690458, 0.915407, 0.721709, 0.164257, 0.123049, 0.399914, 0.552868, 0.0907269, 0.912861, 0.143251, 0.918872, 0.248696, 0.5062, 0.131753, 0.44113, 0.462517, 0.656549, 0.0939358, 0.552451, 0.32689, 0.679025, 0.460521, 0.244603, 0.833492, 0.69861, 0.00097142, 0.480618, 0.666609, 0.207247, 0.837211, 0.13634, 0.344204, 0.65563, 0.854026, 0.505669, 0.360057, 0.363589, 0.643777, 0.442477, 0.922721, 0.194113, 0.491737, 0.398645, 0.808504, 0.0197956, 0.312101, 0.195211, 0.515446, 0.92508, 0.32794, 0.872019, 0.377707, 0.917918, 0.00239298, 0.269398, 0.109432, 0.97536}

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

**See also:** [Pi](../../mathematical-constants/Pi/), [E](../../mathematical-constants/E/), [ChartStyle](../../graphics/ChartStyle/), [Graphics](../../graphics/Graphics/), [BarSpacing](../../graphics/BarSpacing/)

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
