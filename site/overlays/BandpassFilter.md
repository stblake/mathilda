### Worked examples

```mathematica
In[1]:= data = Table[Sin[0.2 k] + Sin[1.0 k] + Sin[2.5 k], {k, 0, 15}];  (* three tones: slow, middle and fast *)
```

```mathematica
In[1]:= Round[BandpassFilter[data, {0.6, 1.5}], 0.01]  (* the default kernel keeps mostly the middle tone *)
```

```mathematica
In[1]:= BandpassFilter[UnitVector[7, 4], {0.6, 1.5}, 5, Padding -> 0]  (* with a kernel length of 5 an impulse shows the kernel: centre tap (w2 - w1)/Pi *)
```

```mathematica
In[1]:= BandpassFilter[UnitVector[7, 4], {0.6, 1.5}, 5, {1, 1, 1, 1, 1}, Padding -> 0]  (* a list of n window values; all ones is the plain truncated ideal response *)
```

```mathematica
In[1]:= Round[BandpassFilter[data, {0.6, 1.5}, 9, BlackmanWindow], 0.01]  (* a window head as the fourth argument *)
```

```mathematica
In[1]:= Round[BandpassFilter[data, {0.6, 1.5}, 9, Padding -> "Periodic"], 0.01]  (* the Padding option sets how the ends are extended *)
```

```mathematica
In[1]:= Length[BandpassFilter[data, {0.6, 1.5}, 11, Padding -> None]]  (* with no padding a 16-sample list and an 11-tap kernel leave 6 outputs *)
```

```mathematica
In[1]:= Round[BandpassFilter[{{0, 1, 0, 1}, {1, 0, 1, 0}, {0, 1, 0, 1}, {1, 0, 1, 0}}, {1.0, 2.0}, 3], 0.001]  (* a matrix is filtered separably, along both levels *)
```

```mathematica
In[1]:= sig = Table[Sin[0.2 k] + Sin[1.0 k] + Sin[2.5 k], {k, 0, 199}];  (* a longer packed version of the three tones *)
```

```mathematica
In[1]:= Round[Max[Abs[Take[BandpassFilter[sig, {0.6, 1.5}, 41], {50, 150}] - Table[Sin[1.0 k], {k, 49, 149}]]], 0.001]  (* a 41-tap kernel isolates the middle tone *)
```

```mathematica
In[1]:= BandpassFilter[sig, {6., 15.}, 41, SampleRate -> 10] == BandpassFilter[sig, {0.6, 1.5}, 41]  (* with SampleRate the band edges are in radians per second *)
```

### Notes

- Band edges `{w1, w2}` are in radians per sample with `0 < w1 < w2 < Pi` (else `::freq`), or divided by `SampleRate` when that option is set.
- The kernel is `(Sin[w2 t] - Sin[w1 t])/(Pi t)` at `t = k - (n-1)/2`, times the window sampled at `k/(n-1) - 1/2` (default `HammingWindow`, the 25/46 Hamming; a window head, a function of one argument, or `n` values). It is not rescaled, so the passband gain is close to, not exactly, 1.
- The default length is about `2 Pi/d` with `d` the smallest of `w1`, `Pi - w2` and `w2 - w1`, capped at the data length: a narrow band needs a long kernel.
- Output has the length of the data. `Padding`: `"Fixed"` (edge replication, default), `"Reflected"`, `"Periodic"`, a constant, or `None`.
- scipy: `firwin(n, [w1, w2]/Pi, pass_zero=False)` with `convolve(..., mode='same')` is the nearest equivalent; `WindowedFilterKernel[{"Bandpass", {w1, w2}}, n]` gives that kernel, scaled to unit gain at the band centre.
- Real or complex arrays of any rank, packed and `NDArray` input on the buffer, and `Compile[]` support. Machine precision only.
