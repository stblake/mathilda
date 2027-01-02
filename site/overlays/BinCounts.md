### Worked examples

```mathematica
In[1]:= BinCounts[{1, 2, 2, 3, 5}]  (* Unit bins covering the data; the first bin is [0, 1) *)
In[2]:= BinCounts[{1.2, 1.7, 2.5, 3.1, 3.9, 4.0}, {1, 5}]  (* Unit bins from 1 to 5 *)
In[3]:= BinCounts[{1.2, 1.7, 2.5, 3.1, 3.9, 4.0}, {1, 5, 2}]  (* Bins of width 2 *)
In[4]:= BinCounts[{1, 2, 3, 4, 5, 6}, 2]  (* Width 2, at multiples of 2 that cover the data *)
In[5]:= BinCounts[{1, 5, 12, 40, 150}, {{0, 10, 100, 1000}}]  (* Explicit edges go in a double list *)
In[6]:= BinCounts[{-5, 0, 3, 99}, {{-Infinity, 0, 10, Infinity}}]  (* The outer edges can be infinite *)
```

```mathematica
In[1]:= BinCounts[{0, 1, 2}, {0, 2, 1}]  (* Bins are closed on the left and open on the right, so 2 is not counted *)
In[2]:= BinCounts[{1/3, 2/3, x, 1 + I}, {0, 1, 1/3}]  (* Elements that are not real numbers are skipped *)
In[3]:= BinCounts[{{1, 1}, {1, 2}, {3, 2}}, {1, 4, 1}, {1, 3, 1}]  (* Points in the plane: one binning for each coordinate, giving a matrix *)
```

```mathematica
In[1]:= SeedRandom[1]; BinCounts[RandomVariate[NormalDistribution[], 1000], {-3, 3, 1}]  (* Application: a histogram of normal data *)
In[2]:= BinCounts[{3, 1, 3, 2}, {1, 4}] == Values[KeySort[Counts[{3, 1, 3, 2}]]]  (* For integers with no gaps, unit bins agree with Counts *)
```

### Notes

The second argument sets the bins:

- a number `dx`: width `dx`, with edges at multiples of `dx`, covering all the data;
- `{min, max}` or `{min, max, dx}`: bins from `min`; a last bin that would pass `max` is left out;
- `{{b1, b2, ...}}`: increasing edges given one by one;
- `Automatic`, or nothing: unit bins.

Each bin contains its left edge and not its right edge. Data outside the bins is not counted. For points with `k` coordinates, give `k` specifications or none. A count array with at least 100 cells, of which at most one in ten is nonzero, is returned as a `SparseArray`.

See also: `Counts`, `Tally`, `Histogram`.
