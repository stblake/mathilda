### Worked examples

```mathematica
In[1]:= Round[WienerFilter[{1., 2., 9., 2., 1., 2., 1.}, 1], 0.0001]  (* a 3-sample window; the noise power defaults to the mean local variance *)
```

```mathematica
In[1]:= WienerFilter[{1., 2., 9., 2., 1., 2., 1.}, 1, 0]  (* zero noise power leaves the data unchanged *)
```

```mathematica
In[1]:= Round[WienerFilter[{1., 2., 9., 2., 1., 2., 1.}, 1, 100], 0.0001]  (* a noise power above every local variance gives the local mean *)
```

```mathematica
In[1]:= WienerFilter[{1, 1, 1, 1}, 1]  (* constant data has zero local variance and returns its mean; exact input is numericalised *)
```

```mathematica
In[1]:= Round[WienerFilter[{{1., 2., 3.}, {4., 50., 6.}, {7., 8., 9.}}, 1], 0.01]  (* a 3 x 3 window over a matrix, with the border replicated *)
```

```mathematica
In[1]:= Round[WienerFilter[{{1., 2., 3.}, {4., 50., 6.}, {7., 8., 9.}}, {0, 1}], 0.01]  (* one radius per level: here a window along the rows only *)
```

```mathematica
In[1]:= Round[WienerFilter[NDArray[{1., 2., 9., 2., 1.}], 1], 0.0001]  (* an NDArray in gives an NDArray out *)
```

```mathematica
In[1]:= cw = Compile[{{v, _Real, 1}}, WienerFilter[v, 1]]; Round[cw[{1., 2., 9., 2., 1.}], 0.0001]  (* the head lowers inside Compile *)
```

### Notes

- This is the adaptive Wiener filter of `scipy.signal.wiener` and MATLAB's `wiener2`. Over the
  window of radius `r` (`2r + 1` samples per level), `mu` is the local mean and `s2` the local
  variance. Each value becomes `mu + Max[s2 - nu, 0]/s2 (x - mu)`, which is `mu` where
  `s2 <= nu`. The noise power `nu` defaults to the mean of the local variances.
- The border is **replicated** (`"Fixed"` padding), whereas scipy zero-pads. With an explicit
  noise power the values agree with scipy's except within `r` of an edge. The default noise
  power, being a mean over every window, edge windows included, differs from scipy's, and so
  does every value that depends on it.
- The radius is a nonnegative integer or a list with one radius per level, and data of any
  rank is accepted. Real data only, machine precision. An `Image` argument is not handled by
  this head.
- Surfaces: plain, packed and `NDArray` input; `WienerFilter[v, r]` and `[v, r, nu]` compile.
- See also: `MeanFilter`, `MedianFilter`, `SavitzkyGolayFilter`.
