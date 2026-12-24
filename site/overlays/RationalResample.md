### Worked examples

```mathematica
In[1]:= s = N[Sin[2 Pi Range[0, 39]/20]];  (* two periods of a sine, 20 samples per period *)
```

```mathematica
In[1]:= Length[RationalResample[s, {3, 2}]]  (* the result has Ceiling[Length[s] p/q] samples *)
```

```mathematica
In[1]:= Max[Abs[RationalResample[s, {2, 1}][[11 ;; 70]] - N[Sin[2 Pi Range[10, 69]/40]]]]  (* away from the edges the doubled-rate sine is accurate to a few thousandths *)
```

```mathematica
In[1]:= RationalResample[{1., 2., 3., 4., 5., 6.}, {2, 1}]  (* the zero-padded ends show as ringing at the edges, exactly as in scipy *)
```

```mathematica
In[1]:= RationalResample[s, {4, 6}] == RationalResample[s, {2, 3}]  (* the factor is reduced by its gcd before the filter is designed *)
```

```mathematica
In[1]:= RationalResample[s, {3, 3}] == s  (* a factor of 1 returns the signal unchanged *)
```

```mathematica
In[1]:= Dimensions[RationalResample[Transpose[{s, -s}], {3, 2}]]  (* a matrix is time x channels *)
```

```mathematica
In[1]:= cr = Compile[{{v, _Real, 1}}, RationalResample[v, {3, 2}]]; Length[cr[s]]  (* the head lowers inside Compile *)
```

### Notes

- This is `scipy.signal.resample_poly(x, p, q)` with its defaults: the factor is reduced by its
  gcd; the anti-aliasing filter is a Kaiser-windowed (β = 5) low-pass FIR of
  `20 Max[p, q] + 1` taps with cutoff `1/Max[p, q]` (of Nyquist), scaled by `p`; the edges
  are zero-padded (`padtype='constant'`); the filter delay is removed so the output is
  aligned with the input. The values agree with scipy's.
- MATLAB's `resample` designs a different (least-squares) filter, so its values differ slightly.
- The work is one `PolyphaseFilter` pass, so the cost is about `20 Max[p, q]/p`
  multiply-adds per output sample.
- A matrix is time x channels; complex data gives a complex result. Machine precision.
- Surfaces: plain, packed and `NDArray` signals; compiles as `RationalResample[v, {p, q}]`.
- See also: `FourierResample` (periodic, spectral), `ArrayResample` (interpolation),
  `Decimate`.
