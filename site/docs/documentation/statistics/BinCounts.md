# BinCounts

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BinCounts[data]`**

counts the elements of data in unit bins \[k, k+1) covering the data.

**`BinCounts[data, dx]`**

uses width-dx bins at multiples of dx covering the data.

**`BinCounts[data, {min, max, dx}]`**

counts in the bins \[min + k dx, min + (k+1) dx); {min, max} has dx = 1.

**`BinCounts[data, {{b1, b2, ...}}]`**

uses the bins \[b\_i, b\_{i+1}).

**`BinCounts[{{x1, y1, ...}, ...}, xspec, yspec, ...]`**

gives the array of counts of multidimensional data. Elements outside the bins and non-real elements are not counted.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

Unit bins covering the data; the first bin is [0, 1)

```mathematica
In[1]:= BinCounts[{1, 2, 2, 3, 5}]
Out[1]= {0, 1, 2, 1, 0, 1}
```

Unit bins from 1 to 5

```mathematica
In[2]:= BinCounts[{1.2, 1.7, 2.5, 3.1, 3.9, 4.0}, {1, 5}]
Out[2]= {2, 1, 2, 1}
```

Bins of width 2

```mathematica
In[3]:= BinCounts[{1.2, 1.7, 2.5, 3.1, 3.9, 4.0}, {1, 5, 2}]
Out[3]= {3, 3}
```

Width 2, at multiples of 2 that cover the data

```mathematica
In[4]:= BinCounts[{1, 2, 3, 4, 5, 6}, 2]
Out[4]= {1, 2, 2, 1}
```

Explicit edges go in a double list

```mathematica
In[5]:= BinCounts[{1, 5, 12, 40, 150}, {{0, 10, 100, 1000}}]
Out[5]= {2, 2, 1}
```

The outer edges can be infinite

```mathematica
In[6]:= BinCounts[{-5, 0, 3, 99}, {{-Infinity, 0, 10, Infinity}}]
Out[6]= {1, 2, 1}
```

Bins are closed on the left and open on the right, so 2 is not counted

```mathematica
In[7]:= BinCounts[{0, 1, 2}, {0, 2, 1}]
Out[7]= {1, 1}
```

Elements that are not real numbers are skipped

```mathematica
In[8]:= BinCounts[{1/3, 2/3, x, 1 + I}, {0, 1, 1/3}]
Out[8]= {0, 1, 1}
```

Points in the plane: one binning for each coordinate, giving a matrix

```mathematica
In[9]:= BinCounts[{{1, 1}, {1, 2}, {3, 2}}, {1, 4, 1}, {1, 3, 1}]
Out[9]= {{1, 1}, {0, 0}, {0, 1}}
```

Application: a histogram of normal data

```mathematica
In[10]:= SeedRandom[1]; BinCounts[RandomVariate[NormalDistribution[], 1000], {-3, 3, 1}]
Out[10]= {23, 144, 330, 334, 146, 20}
```

For integers with no gaps, unit bins agree with Counts

```mathematica
In[11]:= BinCounts[{3, 1, 3, 2}, {1, 4}] == Values[KeySort[Counts[{3, 1, 3, 2}]]]
Out[11]= True
```

## Implementation notes

**Algorithm.** `builtin_bincounts` parses one specification per coordinate with `bc_parse_dim`, makes a flat array of counters and passes over the data once. `bc_bin` finds the bin of a value. Explicit edges are searched by bisection. Uniform bins are computed by division: in 64-bit integers when the data and the bins are exact, through `Floor` in exact arithmetic if that would overflow, and in `double` for machine data. In the last case the bin found is compared with the computed edges, so a value equal to an edge goes into the bin that this edge opens.

With a width alone, `bc_range` finds the smallest and largest value, and the bins run from `dx (Ceiling[min/dx] - 1)` to `dx (Floor[max/dx] + 1)`.

**Data structures.** One `BcDim` record per coordinate and an `int64_t` counter for each cell. Packed data is read from its buffer without making a list.

**Complexity / limits.** Time is linear in the number of points, with a factor `log m` for `m` explicit edges. At most 10^8 cells are allowed. Explicit edges and arbitrary-precision data are compared in machine precision. Messages: `BinCounts::bins`, `BinCounts::step`, `BinCounts::dims`. `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [Infinity](../../mathematical-constants/Infinity/), [Floor](../../arithmetic/Floor/), [SparseArray](../../data-structures/SparseArray/), [Protected](../../expression-information/Protected/)

- Source: [`src/stats/means_extra.c`](https://github.com/stblake/mathilda/blob/main/src/stats/means_extra.c)
- Specification: [`docs/spec/builtins/statistics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/statistics.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

The second argument sets the bins:

- a number `dx`: width `dx`, with edges at multiples of `dx`, covering all the data;
- `{min, max}` or `{min, max, dx}`: bins from `min`; a last bin that would pass `max` is left out;
- `{{b1, b2, ...}}`: increasing edges given one by one;
- `Automatic`, or nothing: unit bins.

Each bin contains its left edge and not its right edge. Data outside the bins is not counted. For points with `k` coordinates, give `k` specifications or none. A count array with at least 100 cells, of which at most one in ten is nonzero, is returned as a `SparseArray`.

See also: `Counts`, `Tally`, `Histogram`.
