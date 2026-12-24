### Worked examples

```mathematica
In[1]:= PolyphaseFilter[{1, 1, 1}, {1, 2, 3, 4}, {1, 1}]  (* with p = q = 1 it is the full convolution *)
```

```mathematica
In[1]:= ListConvolve[{1, 1, 1}, {1, 2, 3, 4}, {1, -1}, 0]  (* the same values from the full ListConvolve *)
```

```mathematica
In[1]:= PolyphaseFilter[{1, 1}, {1, 2, 3}, {2, 1}]  (* upsampling by 2 through a two-tap box is a zero-order hold *)
```

```mathematica
In[1]:= PolyphaseFilter[{0.5, 1, 0.5}, {1., 2., 3.}, {2, 1}]  (* a triangular kernel interpolates linearly *)
```

```mathematica
In[1]:= PolyphaseFilter[{1, 1, 1}, {1, 2, 3, 4, 5, 6}, {1, 2}]  (* filter, then keep every second output *)
```

```mathematica
In[1]:= PolyphaseFilter[{1, 1}, {1, 2, 3, 4}, {3, 2}]  (* a rational rate change of 3/2 in one pass *)
```

```mathematica
In[1]:= PolyphaseFilter[{1., 1.}, {{1., 10.}, {2., 20.}}, {1, 1}]  (* a matrix is time x channels: each column is filtered *)
```

```mathematica
In[1]:= Length[PolyphaseFilter[Range[5], Range[100.], {3, 7}]] == Floor[((100 - 1) 3 + 5 - 1)/7] + 1  (* the output length formula *)
```

```mathematica
In[1]:= cp = Compile[{{h, _Real, 1}, {v, _Real, 1}}, PolyphaseFilter[h, v, {2, 1}]]; cp[{0.5, 1., 0.5}, {1., 2., 3.}]  (* the kernel and the signal as compiled array arguments *)
```

### Notes

- `PolyphaseFilter[h, x, {p, q}]` is `scipy.signal.upfirdn(h, x, p, q)` and MATLAB's
  `upfirdn`: conceptually `Downsample[ListConvolve[h, Upsample[x, p], {1, -1}, 0], q]`, but the
  zeros are never formed. The kernel is split into its `p` polyphase branches, so each output
  costs about `Length[h]/p` multiply-adds.
- The result has `Floor[((Length[x] - 1) p + Length[h] - 1)/q] + 1` samples: the whole
  ("full") convolution, starting at the first input sample.
- A matrix `x` is time x channels. Complex `h` or `x` gives a complex result. Machine
  precision; exact input is numericalised.
- Surfaces: plain, packed and `NDArray` signals. `Compile[]` lowers the call when the kernel
  and signal are both array arguments of the compiled function (a literal kernel list is not
  lowered).
- `RationalResample` and `Decimate` (with `Method -> "FIR"`) are built on this engine.
