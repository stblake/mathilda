### Worked examples

```mathematica
In[1]:= SavitzkyGolayFilter[N[Range[8]^2], 2, 2]  (* a quadratic passes unchanged, ends included *)
```

```mathematica
In[1]:= SavitzkyGolayFilter[N[Range[8]^2], 2, 2, 1]  (* a fourth argument gives the derivative: 2 t per sample *)
```

```mathematica
In[1]:= SavitzkyGolayFilter[N[Range[8]^2], 2, 2, 1, SamplingPeriod -> 0.5]  (* the sample spacing scales a d-th derivative by 1/h^d *)
```

```mathematica
In[1]:= Round[SavitzkyGolayFilter[{1., 3., 2., 5., 4., 6., 5., 8.}, 1, 1], 0.0001]  (* by default the end windows are fitted and evaluated off-centre, as scipy's mode='interp' *)
```

```mathematica
In[1]:= Round[SavitzkyGolayFilter[{1., 3., 2., 5., 4., 6., 5., 8.}, 1, 1, Padding -> "Reflected"], 0.0001]  (* a mirror extension changes only the end values *)
```

```mathematica
In[1]:= Round[SavitzkyGolayFilter[{1., 3., 2., 5., 4., 6., 5., 8.}, 1, 1, Padding -> "Periodic"], 0.0001]  (* a periodic extension *)
```

```mathematica
In[1]:= v = N[Range[10]^3]; Max[Abs[SavitzkyGolayFilter[v, 2, 2][[3 ;; -3]] - ListCorrelate[SavitzkyGolayMatrix[{2}, 2], v]]] < 10^-10  (* the interior is a correlation with SavitzkyGolayMatrix *)
```

```mathematica
In[1]:= SavitzkyGolayFilter[NDArray[N[Range[6]^2]], 1, 1]  (* an NDArray in gives an NDArray out *)
```

```mathematica
In[1]:= csg = Compile[{{v, _Real, 1}}, SavitzkyGolayFilter[v, 2, 2]]; csg[N[Range[6]^2]]  (* the head lowers inside Compile *)
```

### Notes

- `SavitzkyGolayFilter[x, r, n, d]` is `scipy.signal.savgol_filter(x, 2r+1, n, d)` and MATLAB's
  `sgolayfilt`. It uses windows of `2r + 1` samples, polynomials of degree `n`, and derivative
  order `d` (default 0), with `0 <= d <= n < 2r + 1`.
- Ends: `Padding -> Automatic` (default) is scipy's `mode='interp'`, and needs at least
  `2r + 1` samples (`::len`). The other settings extend the signal: `"Reflected"`
  (`'mirror'`), `"Fixed"` (`'nearest'`), `"Periodic"` (`'wrap'`) or a number (`'constant'`).
  Interior values agree with scipy's.
- `SamplingPeriod -> h` is scipy's `delta`. A matrix is time x channels. Real data, machine
  precision.
- Surfaces: plain, packed and `NDArray` input; the three- and four-argument forms compile,
  with or without option rules.
