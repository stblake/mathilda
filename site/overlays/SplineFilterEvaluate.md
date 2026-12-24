### Worked examples

```mathematica
In[1]:= c = SplineFilterCoefficients[{0., 1., 4., 9., 16., 25., 36., 49.}, "Cubic"];  (* the cubic spline through samples of t^2 at t = 0, ..., 7 *)
```

```mathematica
In[1]:= SplineFilterEvaluate[c, {2.5, 3.5}, "Cubic"]  (* values between the knots, close to 6.25 and 12.25 *)
```

```mathematica
In[1]:= Round[SplineFilterEvaluate[c, Range[1, 7], "Cubic"], 10.^-10]  (* the data back at the knots *)
```

```mathematica
In[1]:= SplineFilterEvaluate[c, {-1., 8.}, "Cubic"]  (* outside the knots the spline is mirrored: the value at -1 is the value at 1, at 8 the value at 6 *)
```

```mathematica
In[1]:= SplineFilterEvaluate[c, {0.25, 0.75}, {"Cubic", 0.5, 0.}]  (* {kind, dx, x0} puts knot k at x0 + k dx: here a spacing of 1/2 *)
```

```mathematica
In[1]:= SplineFilterEvaluate[c, {10.5, 11.}, {"Cubic", 1., 10.}]  (* an offset origin x0 = 10 *)
```

```mathematica
In[1]:= q = SplineFilterCoefficients[{0., 1., 4., 9., 16., 25., 36., 49.}, "Quadratic"];  (* quadratic coefficients of the same data *)
```

```mathematica
In[1]:= SplineFilterEvaluate[q, {2.5, 3.5}, "Quadratic"]  (* the kind must match the one used for the coefficients *)
```

```mathematica
In[1]:= Round[SplineFilterEvaluate[SplineFilterCoefficients[Sin[Range[0, 20]/2.], "Cubic"], {1.25, 5.25}, {"Cubic", 1/2, 0}] - Sin[{1.25, 5.25}], 0.0001]  (* interpolating Sin sampled every 1/2: errors are below 0.003 *)
```

### Notes

- This is scipy's `cspline1d_eval(c, xs, dx, x0)` and `qspline1d_eval`. Knot `k` (0-based) sits at `x0 + k dx` (defaults `dx = 1`, `x0 = 0`), and each value is the sum of the 4 (cubic) or 3 (quadratic) B-splines that overlap the point.
- Points outside `[x0, x0 + (n - 1) dx]` are reflected about the end knots, matching the mirror-symmetric boundaries that `SplineFilterCoefficients` assumes.
- `c` is a real vector of coefficients and `xs` a real vector of points. The result has the length of `xs`, and is an `NDArray` when `xs` is one. The call compiles over real vectors. Machine precision only. An unknown kind gives `::kind`.
