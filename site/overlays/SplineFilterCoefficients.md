### Worked examples

```mathematica
In[1]:= d = {0., 1., 4., 9., 16., 25., 36., 49.};  (* samples of t^2 *)
```

```mathematica
In[1]:= c = SplineFilterCoefficients[d, "Cubic"];  (* cubic B-spline coefficients under mirror-symmetric boundaries *)
```

```mathematica
In[1]:= Round[c, 0.0001]  (* the coefficients differ from the samples: they are the weights of the B-spline basis *)
```

```mathematica
In[1]:= Round[SplineFilterEvaluate[c, Range[1, 7], "Cubic"], 10.^-10]  (* the spline interpolates the data at the knots *)
```

```mathematica
In[1]:= Round[SplineFilterCoefficients[d, "Quadratic"], 0.0001]  (* quadratic B-spline coefficients *)
```

```mathematica
In[1]:= Round[SplineFilterCoefficients[d, {"Cubic", 0.5}], 0.0001]  (* a regularisation lambda > 0 gives a smoothing, not interpolating, spline *)
```

```mathematica
In[1]:= m = Table[i + j + 0., {i, 0, 11}, {j, 0, 11}];  (* a 12 x 12 matrix *)
```

```mathematica
In[1]:= Round[SplineFilterCoefficients[m, "Cubic"][[1 ;; 2, 1 ;; 3]], 0.0001]  (* a matrix is filtered along its rows, then its columns *)
```

```mathematica
In[1]:= SplineFilterCoefficients[NDArray[d], "Cubic"]  (* an NDArray stays an NDArray *)
```

### Notes

- These are scipy's `cspline1d` and `qspline1d` for a vector, and `cspline2d` and `qspline2d` for a matrix, with mirror-symmetric boundary conditions. Evaluate the result with `SplineFilterEvaluate`, which uses the same kind.
- A vector is filtered by the causal/anticausal first-order recursion with pole `-2 + Sqrt[3]` (cubic, gain 6) or `-3 + 2 Sqrt[2]` (quadratic, gain 8). `{"Cubic", lambda}` with `lambda > 0` runs scipy's smoothing second-order recursion (cubic only).
- For a matrix the mirror-boundary sums are carried to scipy's `cspline2d`/`qspline2d` precision of `1e-6`. A level shorter than about 11 samples (longer for a smoothing `lambda`) cannot converge and gives `::conv`, where scipy raises "did not converge".
- Exactly as in scipy, the interpolating spline matches the data at the interior knots, but only to about `1e-4` at the first knot.
- Machine precision only. Packed and `NDArray` input run on the buffer, and the call compiles for a real vector (`Compile[{{v, _Real, 1}}, SplineFilterCoefficients[v, "Cubic"]]`). An unknown kind gives `::kind`.
