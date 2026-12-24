### Worked examples

```mathematica
In[1]:= data = Table[Sin[0.3 k] + 0.5 (-1)^k, {k, 0, 11}];  (* a slow sine plus an alternation at the Nyquist frequency *)
```

```mathematica
In[1]:= Round[LowpassFilter[data, 1.0], 0.001]  (* the default kernel (9 taps here) removes the alternation and keeps the sine *)
```

```mathematica
In[1]:= LowpassFilter[{1, 2, 3, 4, 5, 4, 3, 2, 1, 0}, 1.0, 5]  (* a third argument fixes the kernel length *)
```

```mathematica
In[1]:= LowpassFilter[UnitVector[9, 5], 1.0, 5, Padding -> 0]  (* an impulse with zero padding shows the kernel itself: a Hamming-windowed sinc that sums to 1 *)
```

```mathematica
In[1]:= Chop[LowpassFilter[UnitVector[9, 5], 1.0, 5, BlackmanWindow, Padding -> 0]]  (* a fourth argument replaces the window *)
```

```mathematica
In[1]:= Table[LowpassFilter[{1, 2, 3, 4, 5}, 1.0, 3, Padding -> p], {p, {"Fixed", "Reflected", "Periodic", 0}}]  (* the Padding option decides what the kernel sees beyond each end *)
```

```mathematica
In[1]:= LowpassFilter[{1, 2, 3, 4, 5, 4, 3, 2, 1, 0}, 1.0, 5, Padding -> None]  (* with no padding only the n - 4 fully overlapped outputs remain *)
```

```mathematica
In[1]:= Round[LowpassFilter[{{1, 2, 3}, {4, 5, 6}, {7, 8, 9}}, 1.0, 3], 0.0001]  (* a matrix is filtered separably, along both levels *)
```

```mathematica
In[1]:= sig = Table[Sin[0.2 k] + Sin[2.5 k], {k, 0, 199}];  (* a packed two-tone signal *)
```

```mathematica
In[1]:= Round[Max[Abs[Take[LowpassFilter[sig, 0.6, 41], {50, 150}] - Table[Sin[0.2 k], {k, 49, 149}]]], 0.001]  (* a 41-tap kernel recovers the slow tone to within a few thousandths *)
```

```mathematica
In[1]:= LowpassFilter[{1, 2, 3, 4, 5}, 10.0, 3, SampleRate -> 10] == LowpassFilter[{1, 2, 3, 4, 5}, 1.0, 3]  (* with SampleRate the cutoff is given in radians per second *)
```

```mathematica
In[1]:= LowpassFilter[NDArray[{1., 2., 3., 4., 5.}], 1.0, 3]  (* an NDArray is filtered on its buffer and stays an NDArray *)
```

### Notes

- Frequencies are in radians per sample (`0 < wc`, Nyquist at `Pi`), or in radians per unit time divided by `SampleRate` when that option is set. A cutoff of `Pi` or more returns the data unchanged.
- The kernel is the ideal response `Sin[wc t]/(Pi t)` at `t = k - (n-1)/2`, times the window sampled at `k/(n-1) - 1/2` (default `HammingWindow`, the 25/46 Hamming), then scaled to unit DC gain. The window may be a window head, any function of one argument, or a list of `n` values. The default length is about `2 Pi/d` (`d` the distance of `wc` from 0 and `Pi`), capped at the data length.
- Output has the length of the data. `Padding` is `"Fixed"` (edge replication, the default), `"Reflected"` (mirror without repeating the edge), `"Periodic"`, a constant, or `None`. An even kernel sits half a sample late.
- The nearest scipy equivalent is `firwin` followed by `convolve(..., mode='same')`; note `firwin`'s Hamming is 0.54/0.46 (use `WindowedFilterKernel` for that kernel exactly).
- Real or complex arrays of any rank; packed and `NDArray` input run on the buffer, and the call compiles (`Compile[{{v, _Real, 1}}, LowpassFilter[v, wc, n]]`). Machine precision only; non-numeric data leaves the call unevaluated.
