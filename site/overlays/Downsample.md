### Worked examples

```mathematica
In[1]:= Downsample[Range[10], 3]  (* every third element, starting with the first *)
```

```mathematica
In[1]:= Downsample[Range[10], 3, 2]  (* a third argument picks the starting offset *)
```

```mathematica
In[1]:= Downsample[{{1, 2, 3}, {4, 5, 6}, {7, 8, 9}}, 2]  (* a single step applies to every level of a rectangular array *)
```

```mathematica
In[1]:= Downsample[{{1, 2, 3, 4}, {5, 6, 7, 8}, {9, 10, 11, 12}}, {1, 2}]  (* one step per level: every row, every second column *)
```

```mathematica
In[1]:= Downsample[{a, b, c, d, e}, 2]  (* the operation is structural, so symbolic elements are fine *)
```

```mathematica
In[1]:= Downsample[NDArray[Range[10], DataType -> "int64"], 4]  (* an int64 buffer is strided without unpacking and stays exact *)
```

```mathematica
In[1]:= Downsample[Upsample[{a, b, c}, 4], 4]  (* the pair round-trips: decimating an upsampled list recovers it *)
```

```mathematica
In[1]:= cd = Compile[{{v, _Real, 1}}, Downsample[v, 2]]; cd[{1., 2., 3., 4., 5.}]  (* the head lowers inside Compile *)
```

### Notes

- `Downsample[array, n, k]` keeps elements `k, k + n, k + 2n, …` (1-based); `k` must lie in
  `1 .. n` (`::offset`). This is numpy slicing `x[k-1::n]` and MATLAB's
  `downsample(x, n, k-1)`; there is no anti-alias filter (use `Decimate` for that).
- `n` and `k` may be lists, one per level; levels beyond the list keep step 1. A scalar
  applies to every level of the deepest rectangular depth.
- Any element type: exact and symbolic data stay as they are. A packed or `NDArray` buffer of
  any dtype is copied without unpacking (the head is on the `INT64_OK` list), and the form
  `H[v, n]`, `H[v, n, k]` and literal per-level lists compile.
- See also: `Upsample`, `Decimate`, `PolyphaseFilter`, `Take`.
