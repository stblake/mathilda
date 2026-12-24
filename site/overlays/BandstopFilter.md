### Worked examples

```mathematica
In[1]:= data = Table[Sin[0.2 k] + Sin[1.0 k] + Sin[2.5 k], {k, 0, 15}];  (* three tones: slow, middle and fast *)
```

```mathematica
In[1]:= Round[BandstopFilter[data, {0.6, 1.5}], 0.01]  (* the default kernel suppresses the middle tone *)
```

```mathematica
In[1]:= BandstopFilter[UnitVector[7, 4], {0.6, 1.5}, 5, Padding -> 0]  (* with a kernel length of 5 an impulse shows the kernel: an impulse minus the bandpass kernel *)
```

```mathematica
In[1]:= Round[BandstopFilter[data, {0.6, 1.5}, 9, KaiserWindow], 0.01]  (* a window head as the fourth argument *)
```

```mathematica
In[1]:= Round[BandstopFilter[data, {0.6, 1.5}, 9, Padding -> "Reflected"], 0.01]  (* mirrored ends instead of the default edge replication *)
```

```mathematica
In[1]:= Dimensions[BandstopFilter[ConstantArray[1., {4, 5, 6}], {1.0, 2.0}, 3, Padding -> None]]  (* without padding every level loses n - 1 samples *)
```

```mathematica
In[1]:= Round[BandstopFilter[{{1, 2}, {3, 4}}, {1.0, 2.0}, 3], 0.001]  (* a matrix is filtered separably, along both levels *)
```

```mathematica
In[1]:= sig = Table[Sin[0.2 k] + Sin[1.0 k] + Sin[2.5 k], {k, 0, 199}];  (* a longer packed version of the three tones *)
```

```mathematica
In[1]:= Round[Max[Abs[Take[BandstopFilter[sig, {0.6, 1.5}, 41], {50, 150}] - Table[Sin[0.2 k] + Sin[2.5 k], {k, 49, 149}]]], 0.001]  (* a 41-tap kernel removes the middle tone and passes the other two *)
```

```mathematica
In[1]:= BandstopFilter[NDArray[{1., 2., 3., 4.}], {1.0, 2.0}, 3]  (* an NDArray is filtered on its buffer and stays an NDArray *)
```

### Notes

- Band edges `{w1, w2}` are in radians per sample with `0 < w1 < w2 < Pi` (else `::freq`), or divided by `SampleRate` when that option is set.
- The kernel is `(Sin[Pi t] - Sin[w2 t] + Sin[w1 t])/(Pi t)` at `t = k - (n-1)/2` (an impulse minus the bandpass kernel for odd `n`), times the window (default `HammingWindow`, the 25/46 Hamming; a window head, a function, or `n` values). It is not rescaled, so a short kernel can have a DC gain well below 1 (about 0.59 for the 5-tap kernel above).
- The default length is about `2 Pi/d`, `d` the smallest of `w1`, `Pi - w2` and `w2 - w1`, capped at the data length.
- Output has the length of the data. `Padding`: `"Fixed"` (default), `"Reflected"`, `"Periodic"`, a constant, or `None` (each level shortened by `n - 1`).
- scipy: `firwin(n, [w1, w2]/Pi)` (a band stop, `pass_zero=True`) with `convolve(..., mode='same')`; `WindowedFilterKernel[{"Bandstop", {w1, w2}}, n]` gives that kernel, scaled to unit DC gain.
- Real or complex arrays of any rank, packed and `NDArray` input on the buffer, and `Compile[]` support. Machine precision only.
