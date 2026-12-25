# Upsample

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Upsample[array, n]`**

inserts n - 1 zeros after each element of array; Upsample\[array, n, k\] puts each element at position k of its block of n. n and k may be lists, one per level.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

Two zeros after each element

```mathematica
In[1]:= Upsample[{1, 2, 3}, 3]
Out[1]= {1, 0, 0, 2, 0, 0, 3, 0, 0}
```

Each element at position 2 of its block of 3

```mathematica
In[2]:= Upsample[{1, 2, 3}, 3, 2]
Out[2]= {0, 1, 0, 0, 2, 0, 0, 3, 0}
```

When every element is approximate the inserted zero is 0.

```mathematica
In[3]:= Upsample[{1., 2., 3.}, 2]
Out[3]= {1.0, 0.0, 2.0, 0.0, 3.0, 0.0}
```

A single factor applies to every level of a matrix

```mathematica
In[4]:= Upsample[{{1, 2}, {3, 4}}, 2]
Out[4]= {{1, 0, 2, 0}, {0, 0, 0, 0}, {3, 0, 4, 0}, {0, 0, 0, 0}}
```

The operation is structural: symbolic elements are kept

```mathematica
In[5]:= Upsample[{a, b}, 2]
Out[5]= {a, 0, b, 0}
```

An int64 buffer stays an exact int64 buffer

```mathematica
In[6]:= Upsample[NDArray[{1, 2, 3}, DataType -> "int64"], 2]
Out[6]= NDArray[{1, 0, 2, 0, 3, 0}]
```

Zero-stuffing followed by a triangular kernel interpolates linearly

```mathematica
In[7]:= ListConvolve[{0.5, 1, 0.5}, Upsample[{1., 2., 3.}, 2], {1, -1}, 0]
Out[7]= {0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 1.5, 0.0}
```

The head lowers inside Compile

```mathematica
In[8]:= cu = Compile[{{v, _Real, 1}}, Upsample[v, 2]]; cu[{1., 2., 3.}]
Out[8]= {1.0, 0.0, 2.0, 0.0, 3.0, 0.0}
```

## Implementation notes

**Algorithm.** `builtin_upsample` calls `updown(res, true)`, sharing the argument handling of `Downsample`: `list_depth`/`rect_check` find the rectangular rank, and `parse_steps` reads `n` and the offset `k` (scalars or per-level lists, `1 <= k <= n`). For a List, `up_rec` makes `d·n` slots per level, puts the recursively upsampled element at slot `k - 1` of each block, and fills the rest with `zero_rec` sub-blocks. `all_inexact` scans the leaves first, so the filler is `0.` when every element is a `Real`, MPFR or inexact `Complex`, and the exact `0` otherwise.

For an `NDArray` or packed buffer, `nd_updown` `calloc`s the output, so the zeros come free for every dtype. It scatters each input element to index `i·n + k - 1` per level: a strided word copy for rank 1, a multi-index walk otherwise. `expr_new_ndarray_like` keeps the dtype.

**Data structures.** Boxed `List` trees, or one zero-initialised buffer of the input's dtype. The head is on `pack.c`'s `AWARE` and `INT64_OK` lists. `Compile[]` rows `vi`, `vii`, `vk`, `vkk` keep the element type (`'S'`).

**Complexity / limits.** `O(Π n_i · size)` for the output, most of it zeros. `PolyphaseFilter` and `RationalResample` avoid forming the zeros when upsampling is followed by filtering.

**Attributes:** `Protected`.

## References

**See also:** [Downsample](../../signal-processing/Downsample/)

- R. E. Crochiere and L. R. Rabiner, *Multirate Digital Signal Processing* (Prentice Hall, 1983).
- P. P. Vaidyanathan, *Multirate Systems and Filter Banks* (Prentice Hall, 1993).
- Source: [`src/signal/resample.c`](https://github.com/stblake/mathilda/blob/main/src/signal/resample.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_resample.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_resample.c)

## Notes & additional examples

### Notes

- `Upsample[array, n, k]` has `n` times as many elements along each level; each input
  element sits at position `k` (1-based, `1 <= k <= n`) of its block. This is MATLAB's
  `upsample(x, n, k-1)`; no interpolation filter is applied (`PolyphaseFilter` does the
  zero-stuffing and filtering in one pass without forming the zeros).
- `n` and `k` may be lists, one per level. The zero is `0.` when every element is an
  approximate number and the exact `0` otherwise.
- A packed or `NDArray` buffer of any dtype is written directly (`INT64_OK`); the forms
  `Upsample[v, n]` and `Upsample[v, n, k]` compile.
- See also: `Downsample`, `PolyphaseFilter`, `RationalResample`, `ArrayPad`.
