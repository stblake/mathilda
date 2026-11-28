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
Out[2]= {0.287175, 0.14703, 0.987234, 0.875404, 0.402647, 0.735052, 0.263058, 0.287951, 0.396656, 0.263252, 0.255914, 0.37933, 0.386175, 0.519107, 0.0231027, 0.827466, 0.270699, 0.380625, 0.836927, 0.414085, 0.389578, 0.889748, 0.282457, 0.685119, 0.633115, 0.50112, 0.822213, 0.303493, 0.648482, 0.00665832, 0.538336, 0.568069, 0.639472, 0.799532, 0.0529669, 0.837711, 0.967452, 0.987469, 0.563714, 0.984266, 0.247844, 0.320909, 0.309995, 0.120034, 0.935934, 0.223881, 0.971833, 0.267404, 0.593295, 0.774161, 0.799294, 0.693499, 0.0499392, 0.991864, 0.00203905, 0.122319, 0.881415, 0.315917, 0.511359, 0.639798, 0.104212, 0.640439, 0.695722, 0.406518, 0.418438, 0.963473, 0.578227, 0.510967, 0.393417, 0.39043, 0.817166, 0.293885, 0.633495, 0.371888, 0.823095, 0.938042, 0.122124, 0.824396, 0.255502, 0.14144, 0.813991, 0.345396, 0.680881, 0.740035, 0.714634, 0.22779, 0.146556, 0.613775, 0.903104, 0.222667, 0.930676, 0.84534, 0.666814, 0.775626, 0.190185, 0.200158, 0.467902, 0.463111, 0.162927, 0.305825, 0.0746399, 0.805734, 0.353963, 0.965628, 0.550434, 0.243145, 0.407171, 0.946708, 0.165415, 0.54032, 0.250371, 0.962283, 0.441404, 0.242285, 0.459444, 0.556475, 0.0765524, 0.705937, 0.855377, 0.621637, 0.0844265, 0.585086, 0.89078, 0.117282, 0.411394, 0.926654, 0.28679, 0.551544, 0.205715, 0.13887, 0.86214, 0.753045, 0.127469, 0.477302, 0.170526, 0.65642, 0.815117, 0.28228, 0.0197823, 0.526519, 0.753488, 0.359576, 0.704875, 0.595163, 0.568013, 0.468024, 0.29586, 0.100655, 0.0695462, 0.216001, 0.123017, 0.818651, 0.928099, 0.944307, 0.352577, 0.496142, 0.41477, 0.0247138, 0.685028, 0.704708, 0.400503, 0.648441, 0.204279, 0.336573, 0.174655, 0.155252, 0.245693, 0.57794, 0.957561, 0.277579, 0.39331, 0.0771845, 0.144729, 0.279281, 0.745449, 0.126428, 0.702625, 0.152597, 0.97229, 0.0611943, 0.874395, 0.608571, 0.928878, 0.898834, 0.517483, 0.267462, 0.518907, 0.876937, 0.37501, 0.952207, 0.490236, 0.918023, 0.0325323, 0.939193, 0.972582, 0.471233, 0.12723, 0.511063, 0.716972, 0.536095}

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
