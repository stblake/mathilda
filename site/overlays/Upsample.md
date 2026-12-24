### Worked examples

```mathematica
In[1]:= Upsample[{1, 2, 3}, 3]  (* two zeros after each element *)
```

```mathematica
In[1]:= Upsample[{1, 2, 3}, 3, 2]  (* each element at position 2 of its block of 3 *)
```

```mathematica
In[1]:= Upsample[{1., 2., 3.}, 2]  (* when every element is approximate the inserted zero is 0. *)
```

```mathematica
In[1]:= Upsample[{{1, 2}, {3, 4}}, 2]  (* a single factor applies to every level of a matrix *)
```

```mathematica
In[1]:= Upsample[{a, b}, 2]  (* the operation is structural: symbolic elements are kept *)
```

```mathematica
In[1]:= Upsample[NDArray[{1, 2, 3}, DataType -> "int64"], 2]  (* an int64 buffer stays an exact int64 buffer *)
```

```mathematica
In[1]:= ListConvolve[{0.5, 1, 0.5}, Upsample[{1., 2., 3.}, 2], {1, -1}, 0]  (* zero-stuffing followed by a triangular kernel interpolates linearly *)
```

```mathematica
In[1]:= cu = Compile[{{v, _Real, 1}}, Upsample[v, 2]]; cu[{1., 2., 3.}]  (* the head lowers inside Compile *)
```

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
