### Worked examples

```mathematica
In[1]:= data = Table[Sin[0.3 k] + 0.5 (-1)^k, {k, 0, 11}];  (* a slow sine plus an alternation at the Nyquist frequency *)
```

```mathematica
In[1]:= Round[HighpassFilter[data, 2.0], 0.001]  (* the default kernel keeps the alternation and removes the sine *)
```

```mathematica
In[1]:= HighpassFilter[UnitVector[7, 4], 2.0, 5, Padding -> 0]  (* with a kernel length of 5 an impulse shows the kernel: centre tap 1 - wc/Pi, times the window *)
```

```mathematica
In[1]:= Chop[HighpassFilter[UnitVector[7, 4], 2.0, 5, BlackmanWindow, Padding -> 0]]  (* a fourth argument replaces the default Hamming window *)
```

```mathematica
In[1]:= Table[Round[HighpassFilter[{1, 2, 3, 4, 5, 6}, 1.5, 5, Padding -> p], 0.001], {p, {"Fixed", "Reflected", "Periodic", 0}}]  (* the Padding option decides what the kernel sees beyond each end *)
```

```mathematica
In[1]:= Round[HighpassFilter[data, 2.0, 9, Padding -> None], 0.001]  (* with no padding only the n - 8 fully overlapped outputs remain *)
```

```mathematica
In[1]:= Round[HighpassFilter[{{1, 2, 1}, {2, 4, 2}, {1, 2, 1}}, 2.0, 3], 0.0001]  (* a matrix is filtered separably, along both levels *)
```

```mathematica
In[1]:= sig = Table[Sin[0.2 k] + Sin[2.5 k], {k, 0, 199}];  (* a packed two-tone signal *)
```

```mathematica
In[1]:= Round[Max[Abs[Take[HighpassFilter[sig, 1.75, 41], {50, 150}] - Table[Sin[2.5 k], {k, 49, 149}]]], 0.001]  (* a 41-tap kernel isolates the fast tone *)
```

```mathematica
In[1]:= Round[Total[HighpassFilter[UnitVector[41, 21], 1.75, 41, Padding -> 0]], 0.0001]  (* the kernel is not renormalised, so a little DC leaks through a finite window *)
```

### Notes

- Frequencies are in radians per sample (`0 < wc < Pi`), or divided by `SampleRate` when that option is set.
- The kernel is the ideal response `(Sin[Pi t] - Sin[wc t])/(Pi t)` at `t = k - (n-1)/2` times the window (default `HammingWindow`, the 25/46 Hamming; also a window head, a function, or `n` values). Unlike `LowpassFilter`'s, it is not rescaled.
- Output has the length of the data; `Padding` is `"Fixed"` (default), `"Reflected"`, `"Periodic"`, a constant, or `None`. The default length is about `2 Pi/d` (`d` the distance of `wc` from 0 and `Pi`), capped at the data length.
- scipy: `firwin(n, wc/Pi, pass_zero=False)` with `convolve(..., mode='same')` is the nearest equivalent (`firwin` scales its kernel to unit gain at Nyquist; `WindowedFilterKernel[{"Highpass", wc}, n]` reproduces it).
- Real or complex arrays of any rank, packed and `NDArray` input on the buffer, and `Compile[]` support. Machine precision only.
