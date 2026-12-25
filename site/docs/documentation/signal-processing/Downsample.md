# Downsample

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Downsample[array, n]`**

keeps every n-th element of array, starting with the first; Downsample\[array, n, k\] starts with the k-th. n and k may be lists, one per level; a single n applies to every level of a rectangular array.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

Every third element, starting with the first

```mathematica
In[1]:= Downsample[Range[10], 3]
Out[1]= {1, 4, 7, 10}
```

A third argument picks the starting offset

```mathematica
In[2]:= Downsample[Range[10], 3, 2]
Out[2]= {2, 5, 8}
```

A single step applies to every level of a rectangular array

```mathematica
In[3]:= Downsample[{{1, 2, 3}, {4, 5, 6}, {7, 8, 9}}, 2]
Out[3]= {{1, 3}, {7, 9}}
```

One step per level: every row, every second column

```mathematica
In[4]:= Downsample[{{1, 2, 3, 4}, {5, 6, 7, 8}, {9, 10, 11, 12}}, {1, 2}]
Out[4]= {{1, 3}, {5, 7}, {9, 11}}
```

The operation is structural, so symbolic elements are fine

```mathematica
In[5]:= Downsample[{a, b, c, d, e}, 2]
Out[5]= {a, c, e}
```

An int64 buffer is strided without unpacking and stays exact

```mathematica
In[6]:= Downsample[NDArray[Range[10], DataType -> "int64"], 4]
Out[6]= NDArray[{1, 5, 9}]
```

The pair round-trips: decimating an upsampled list recovers it

```mathematica
In[7]:= Downsample[Upsample[{a, b, c}, 4], 4]
Out[7]= {a, b, c}
```

The head lowers inside Compile

```mathematica
In[8]:= cd = Compile[{{v, _Real, 1}}, Downsample[v, 2]]; cd[{1., 2., 3., 4., 5.}]
Out[8]= {1.0, 3.0, 5.0}
```

## Implementation notes

**Algorithm.** `builtin_downsample` calls the shared `updown(res, false)`. For a List, `list_depth` measures the nesting along first elements, and `rect_check` lowers that rank until the array is rectangular to that depth. `parse_steps` reads the step `n` and the optional offset `k`, each a positive integer or a list with one entry per level; missing levels default to 1. An offset larger than its step gives `::offset`. `down_rec` then builds `List`s recursively, keeping indices `k - 1 + j n` at each level, and `expr_copy`s the leaves (a reference-count bump), so exact and symbolic elements pass through untouched.

A visible `NDArray` or packed buffer goes to `nd_updown`, which never boxes. It sizes each level as `(d - k)/n + 1`. A rank-1 array of 8- or 16-byte elements is one strided copy of `uint64` words (complex values move as word pairs). Any other rank or dtype uses a multi-index walk with one `memcpy` of `ndt_elem_size(dtype)` bytes per element. `expr_new_ndarray_like` keeps the dtype, so an `int64` array stays exact.

**Data structures.** Boxed `List` trees for the symbolic path, and a raw byte buffer of the input's dtype for the buffer path. On allocation failure the call falls back to `ndarray_delist_and_reeval`. The head is on `pack.c`'s `AWARE` and `INT64_OK` lists. `Compile[]` rows `vi`, `vii`, `vk`, `vkk` keep the element type (`'S'`).

**Complexity / limits.** `O(output size)` time and memory; no arithmetic is done. There is no anti-alias filter; that is `Decimate`. A ragged List is processed only to its rectangular depth.

**Attributes:** `Protected`.

## References

**See also:** [Upsample](../../signal-processing/Upsample/)

- R. E. Crochiere and L. R. Rabiner, *Multirate Digital Signal Processing* (Prentice Hall, 1983).
- P. P. Vaidyanathan, *Multirate Systems and Filter Banks* (Prentice Hall, 1993).
- Source: [`src/signal/resample.c`](https://github.com/stblake/mathilda/blob/main/src/signal/resample.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_resample.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_resample.c)

## Notes & additional examples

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
