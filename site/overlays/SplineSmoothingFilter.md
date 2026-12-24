### Worked examples

```mathematica
In[1]:= m2 = Table[Sin[0.3 i] Cos[0.2 j] + 0.1 (-1)^(i + j), {i, 0, 39}, {j, 0, 39}];  (* a smooth surface plus a checkerboard of noise *)
```

```mathematica
In[1]:= Round[m2[[20, 18 ;; 21]], 0.0001]  (* four raw values along a row *)
```

```mathematica
In[1]:= Round[SplineSmoothingFilter[m2][[20, 18 ;; 21]], 0.0001]  (* the default regularisation lambda = 5 removes the checkerboard *)
```

```mathematica
In[1]:= Round[SplineSmoothingFilter[m2, 0.5][[20, 18 ;; 21]], 0.0001]  (* a smaller lambda smooths less *)
```

```mathematica
In[1]:= Max[Abs[SplineSmoothingFilter[m2, 0] - m2]] < 10^-6  (* with lambda = 0 the interpolating spline sampled at its knots gives the data back, up to the 1e-6 boundary sums at the edges *)
```

```mathematica
In[1]:= Dimensions[SplineSmoothingFilter[m2]]  (* the result has the shape of the input *)
```

```mathematica
In[1]:= Head[SplineSmoothingFilter[NDArray[m2]]]  (* an NDArray is filtered on its buffer and stays an NDArray *)
```

### Notes

- This is scipy's `spline_filter(m, lmbda)`: `SplineFilterCoefficients[m, {"Cubic", lambda}]` (scipy `cspline2d`), then the B-spline sampling kernel `{1, 4, 1}/6` along both levels with half-sample symmetric edges. scipy rounds that kernel to single precision, so results agree to about `1.4e-7`. Mathilda uses it exactly.
- `m` must be a real matrix. Its levels must be long enough for the mirror-boundary sums to converge at `1e-6` (a few dozen samples at `lambda = 5`). Otherwise `SplineFilterCoefficients::conv` is issued and the call stays unevaluated, where scipy raises "did not converge".
- Machine precision only. Packed and `NDArray` input run on the buffer, and the call compiles over a rank-2 real array, with or without `lambda`.
