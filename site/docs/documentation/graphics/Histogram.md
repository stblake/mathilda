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
Out[2]= {0.860907, 0.727313, 0.252314, 0.970093, 0.105417, 0.359093, 0.703325, 0.389071, 0.794014, 0.167438, 0.469296, 0.547523, 0.855737, 0.673042, 0.970874, 0.0426425, 0.237423, 0.738642, 0.671008, 0.882446, 0.298432, 0.327381, 0.357041, 0.590167, 0.922585, 0.221094, 0.534778, 0.224409, 0.854375, 0.424194, 0.401789, 0.332949, 0.334544, 0.12821, 0.0191125, 0.308489, 0.330817, 0.549953, 0.741164, 0.708036, 0.083317, 0.0244929, 0.698194, 0.784065, 0.687363, 0.186505, 0.171702, 0.275347, 0.27427, 0.459728, 0.898279, 0.844305, 0.101707, 0.95701, 0.619725, 0.542557, 0.767189, 0.822462, 0.877468, 0.46456, 0.294986, 0.138841, 0.572714, 0.302715, 0.289299, 0.403313, 0.0382043, 0.11707, 0.568458, 0.290533, 0.80266, 0.918533, 0.73461, 0.360824, 0.0324213, 0.167296, 0.673929, 0.397667, 0.395893, 0.00496995, 0.190225, 0.0532087, 0.278323, 0.0913623, 0.979241, 0.997872, 0.909271, 0.220015, 0.721361, 0.338614, 0.88732, 0.510737, 0.922458, 0.854567, 0.836623, 0.296707, 0.573692, 0.703598, 0.350279, 0.76266, 0.41177, 0.0426066, 0.13292, 0.557504, 0.51179, 0.919227, 0.460214, 0.339521, 0.873564, 0.356014, 0.869318, 0.881729, 0.471289, 0.117765, 0.487776, 0.859499, 0.834259, 0.647719, 0.620941, 0.0990059, 0.866726, 0.276305, 0.765655, 0.247151, 0.748359, 0.753919, 0.602366, 0.700387, 0.780212, 0.320789, 0.248842, 0.875188, 0.91667, 0.372768, 0.264695, 0.52527, 0.781298, 0.999807, 0.543052, 0.28162, 0.574578, 0.253767, 0.0485227, 0.699943, 0.790749, 0.647539, 0.820471, 0.975485, 0.27464, 0.964445, 0.306851, 0.670077, 0.760709, 0.116881, 0.633194, 0.714824, 0.104121, 0.155402, 0.286179, 0.202607, 0.724858, 0.556713, 0.644766, 0.232767, 0.62597, 0.587349, 0.747023, 0.178605, 0.534894, 0.585093, 0.349066, 0.598142, 0.540167, 0.18441, 0.381443, 0.991513, 0.07494, 0.903641, 0.368593, 0.461466, 0.806505, 0.955774, 0.503016, 0.16778, 0.360953, 0.0351202, 0.150493, 0.433589, 0.759724, 0.0766485, 0.312576, 0.71324, 0.867269, 0.222748, 0.474075, 0.528837, 0.215615, 0.174792, 0.780858, 0.329555}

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
