### Worked examples

```mathematica
In[1]:= Detrend[{1., 3., 2., 4., 3., 5.}]  (* the least-squares straight line is removed *)
```

```mathematica
In[1]:= Detrend[{2., 4., 6., 4.}, 0]  (* degree 0 removes the mean *)
```

```mathematica
In[1]:= Round[Detrend[N[Range[8]^2], 1], 0.0001]  (* a straight line leaves the curvature of a quadratic behind *)
```

```mathematica
In[1]:= Chop[Detrend[N[Range[8]^2], 2]]  (* degree 2 removes a quadratic trend completely *)
```

```mathematica
In[1]:= Chop[Detrend[{1., 2., 3., 10., 20., 30.}, 1, {4}]]  (* a breakpoint at position 4 fits [1, 4) and [4, 6] separately *)
```

```mathematica
In[1]:= Round[Detrend[{{1., 10.}, {2., 30.}, {3., 20.}}], 0.0001]  (* a matrix is time x channels: each column is detrended *)
```

```mathematica
In[1]:= Detrend[NDArray[{1., 3., 2., 4.}]]  (* an NDArray in gives an NDArray out *)
```

```mathematica
In[1]:= cdt = Compile[{{v, _Real, 1}}, Detrend[v, 0]]; cdt[{2., 4., 6., 4.}]  (* the head lowers inside Compile *)
```

### Notes

- This is `scipy.signal.detrend` (`type='linear'`, and `'constant'` for degree 0) and MATLAB's
  `detrend(x, n)` for higher degrees. The values agree with scipy's.
- `Detrend[x, n, {b1, b2, …}]` fits each segment `[1, b1)`, `[b1, b2)`, … on its own. The
  breakpoints are strictly increasing **1-based** positions (scipy's `bp`, which is 0-based).
  MATLAB instead makes the fit continuous across breakpoints, so its values differ.
- The fit is a Householder-QR least-squares solve on an abscissa scaled to `[-1, 1]`, so high
  degrees stay well conditioned. A segment with fewer points than coefficients is
  interpolated, so it detrends to zero.
- Real data only, machine precision; a matrix is time x channels.
- Surfaces: plain, packed and `NDArray` input; `Detrend[v]`, `[v, n]` and `[v, n, bp]` compile.
