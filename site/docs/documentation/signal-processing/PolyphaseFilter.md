# PolyphaseFilter

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PolyphaseFilter[h, x, {p, q}]`**

upsamples x by p, filters it with the FIR kernel h and downsamples by q, in one polyphase pass (scipy.signal.upfirdn, MATLAB upfirdn). The result has Floor\[((Length\[x\] - 1) p + Length\[h\] - 1)/q\] + 1 samples. A matrix x is time x channels. Machine precision.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

With p = q = 1 it is the full convolution

```mathematica
In[1]:= PolyphaseFilter[{1, 1, 1}, {1, 2, 3, 4}, {1, 1}]
Out[1]= {1.0, 3.0, 6.0, 9.0, 7.0, 4.0}
```

The same values from the full ListConvolve

```mathematica
In[2]:= ListConvolve[{1, 1, 1}, {1, 2, 3, 4}, {1, -1}, 0]
Out[2]= {1, 3, 6, 9, 7, 4}
```

Upsampling by 2 through a two-tap box is a zero-order hold

```mathematica
In[3]:= PolyphaseFilter[{1, 1}, {1, 2, 3}, {2, 1}]
Out[3]= {1.0, 1.0, 2.0, 2.0, 3.0, 3.0}
```

A triangular kernel interpolates linearly

```mathematica
In[4]:= PolyphaseFilter[{0.5, 1, 0.5}, {1., 2., 3.}, {2, 1}]
Out[4]= {0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 1.5}
```

Filter, then keep every second output

```mathematica
In[5]:= PolyphaseFilter[{1, 1, 1}, {1, 2, 3, 4, 5, 6}, {1, 2}]
Out[5]= {1.0, 6.0, 12.0, 11.0}
```

A rational rate change of 3/2 in one pass

```mathematica
In[6]:= PolyphaseFilter[{1, 1}, {1, 2, 3, 4}, {3, 2}]
Out[6]= {1.0, 0.0, 2.0, 3.0, 0.0, 4.0}
```

A matrix is time x channels: each column is filtered

```mathematica
In[7]:= PolyphaseFilter[{1., 1.}, {{1., 10.}, {2., 20.}}, {1, 1}]
Out[7]= {{1.0, 10.0}, {3.0, 30.0}, {2.0, 20.0}}
```

The output length formula

```mathematica
In[8]:= Length[PolyphaseFilter[Range[5], Range[100.], {3, 7}]] == Floor[((100 - 1) 3 + 5 - 1)/7] + 1
Out[8]= True
```

The kernel and the signal as compiled array arguments

```mathematica
In[9]:= cp = Compile[{{h, _Real, 1}, {v, _Real, 1}}, PolyphaseFilter[h, v, {2, 1}]]; cp[{0.5, 1., 0.5}, {1., 2., 3.}]
Out[9]= {0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 1.5}
```

## Implementation notes

**Algorithm.** `builtin_polyphase_filter` reads `{p, q}` with `parse_pq`, which also accepts the pair as a packed int64 vector. It reads the kernel with `sig_vector_cplx` and ingests the signal as rank 1 or rank 2 (time x channels). `upfirdn_run` computes `y[j] = Sum[h[k] u[j q - k]]`, where `u` is `x` upsampled by `p`. Only the taps of one polyphase branch meet nonzero samples, so `upfirdn_real` first stores the `p` branches `g_r[m] = h[r + m p]` contiguously. For each output it advances the phase `r = (j q) mod p` and the base index `i0 = (j q) div p` incrementally, with no division per output. It then evaluates one branch-free dot product over the clamped tap range. The summation order is that of the strided textbook loop, so the values do not depend on this rewrite. Each real channel is read and written in place at stride `nch`. Complex kernels or data go through `upfirdn_cplx` on a copied line. The output length is `upfirdn_len = ((nx - 1) p + nh - 1)/q + 1`, scipy's `upfirdn`. A `keep_from`/`keep_n` window lets `RationalResample` and `Decimate` take only the outputs they need.

**Data structures.** A contiguous branch table `g` with per-branch offsets and lengths. Results are emitted by `sig_emit` in the signal's presentation (`NDArray` in, `NDArray` out). `Compile[]` rows `avk` (kernel and signal as array registers, `{p, q}` as a literal) and `kvk` (a literal kernel that is no compiled vector, such as `{0.5, 1, 0.5}`, passed as the interpreter sees it).

**Complexity / limits.** About `nh/p` multiply-adds per output, so `O(ny · nh/p)` per channel. The direct sum is used throughout; there is no FFT path. Machine precision; exact input is numericalised. A bad rate pair gives `::rate`, an empty kernel `::kern`.

**Attributes:** `Protected`.

## References

- R. E. Crochiere and L. R. Rabiner, *Multirate Digital Signal Processing* (Prentice Hall, 1983), ch. 3 (polyphase structures).
- P. P. Vaidyanathan, *Multirate Systems and Filter Banks* (Prentice Hall, 1993), ch. 4.
- Source: [`src/signal/resample.c`](https://github.com/stblake/mathilda/blob/main/src/signal/resample.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_compiledfunction.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compiledfunction.c)
- Tests: [`tests/test_signal_resample.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_resample.c)

## Notes & additional examples

### Notes

- `PolyphaseFilter[h, x, {p, q}]` is `scipy.signal.upfirdn(h, x, p, q)` and MATLAB's
  `upfirdn`: conceptually `Downsample[ListConvolve[h, Upsample[x, p], {1, -1}, 0], q]`, but the
  zeros are never formed. The kernel is split into its `p` polyphase branches, so each output
  costs about `Length[h]/p` multiply-adds.
- The result has `Floor[((Length[x] - 1) p + Length[h] - 1)/q] + 1` samples: the whole
  ("full") convolution, starting at the first input sample.
- A matrix `x` is time x channels. Complex `h` or `x` gives a complex result. Machine
  precision; exact input is numericalised.
- Surfaces: plain, packed and `NDArray` signals. `Compile[]` lowers the call with the kernel as
  an array argument of the compiled function or as a literal list, such as `{0.5, 1, 0.5}`.
- `RationalResample` and `Decimate` (with `Method -> "FIR"`) are built on this engine.
