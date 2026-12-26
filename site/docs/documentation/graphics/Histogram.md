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
Out[2]= {0.437146, 0.29083, 0.202872, 0.117376, 0.657117, 0.216948, 0.70953, 0.414057, 0.963259, 0.463002, 0.945702, 0.683711, 0.186891, 0.996909, 0.144398, 0.652185, 0.812626, 0.0353559, 0.106997, 0.0191744, 0.472247, 0.874428, 0.924149, 0.783995, 0.916364, 0.373753, 0.824063, 0.290905, 0.896742, 0.880973, 0.30517, 0.833646, 0.591405, 0.0599698, 0.908357, 0.522658, 0.970652, 0.387086, 0.015748, 0.161718, 0.759026, 0.865698, 0.474215, 0.47672, 0.648207, 0.852124, 0.359346, 0.13372, 0.204887, 0.887978, 0.178551, 0.0277416, 0.325401, 0.540653, 0.869521, 0.728075, 0.188775, 0.145093, 0.180791, 0.610182, 0.445864, 0.4074, 0.0404496, 0.156098, 0.388691, 0.121378, 0.597475, 0.0838897, 0.674382, 0.785942, 0.227457, 0.462475, 0.32612, 0.277821, 0.103079, 0.287218, 0.673893, 0.933507, 0.0155703, 0.631074, 0.575386, 0.66495, 0.101654, 0.688767, 0.744544, 0.313003, 0.00158864, 0.4871, 0.855768, 0.257677, 0.318466, 0.550013, 0.899603, 0.732302, 0.61106, 0.841691, 0.381282, 0.145634, 0.530814, 0.767099, 0.0261564, 0.346479, 0.245248, 0.493268, 0.304151, 0.226541, 0.106821, 0.473679, 0.340585, 0.866868, 0.286227, 0.433102, 0.719226, 0.19441, 0.216117, 0.964186, 0.406477, 0.850626, 0.200033, 0.545144, 0.00013232, 0.10219, 0.737463, 0.185283, 0.83282, 0.765677, 0.325236, 0.773721, 0.430308, 0.737738, 0.445519, 0.995591, 0.644581, 0.146846, 0.00323608, 0.906697, 0.148192, 0.264257, 0.58055, 0.549885, 0.978636, 0.478504, 0.369911, 0.101507, 0.546345, 0.418508, 0.683844, 0.419619, 0.937856, 0.0507758, 0.721133, 0.375246, 0.789528, 0.0337156, 0.00902625, 0.712759, 0.578342, 0.886574, 0.222021, 0.0506833, 0.918362, 0.574077, 0.819855, 0.590912, 0.117957, 0.931762, 0.648335, 0.630334, 0.268565, 0.0869864, 0.116313, 0.938481, 0.12112, 0.915962, 0.797381, 0.204683, 0.870301, 0.752653, 0.726692, 0.191705, 0.787693, 0.915762, 0.831331, 0.30445, 0.158862, 0.429625, 0.514868, 0.216304, 0.899061, 0.964114, 0.653023, 0.764436, 0.226402, 0.49409, 0.458136, 0.233894, 0.784011, 0.120386, 0.275802, 0.396635}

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
