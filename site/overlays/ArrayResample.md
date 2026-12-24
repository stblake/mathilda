### Worked examples

```mathematica
In[1]:= ArrayResample[{1., 2., 3., 4.}, 7]  (* linear interpolation on corner-aligned samples: the ends are kept *)
```

```mathematica
In[1]:= ArrayResample[{1., 2., 3., 4.}, 10, Resampling -> "Nearest"]  (* nearest-neighbour resampling *)
```

```mathematica
In[1]:= ArrayResample[{1, 2, 3, 4}, 7, Resampling -> "Nearest"]  (* an exact tie averages the two neighbours; exact data is numericalised *)
```

```mathematica
In[1]:= Round[ArrayResample[{1., 2., 3., 4.}, 7, Resampling -> "Cubic"], 0.00001]  (* an interpolating cubic B-spline of the signal extended by its edge values *)
```

```mathematica
In[1]:= Round[ArrayResample[{1., 2., 3., 4.}, 7, Resampling -> "Cubic", Padding -> 0], 0.00001]  (* the same spline with a zero extension *)
```

```mathematica
In[1]:= Round[ArrayResample[{1., 4., 9., 16.}, 7, Resampling -> "Quadratic"], 0.0001]  (* an interpolating quadratic B-spline *)
```

```mathematica
In[1]:= ArrayResample[{{1., 2.}, {3., 4.}}, {3, 3}]  (* one length per level: separable bilinear resampling *)
```

```mathematica
In[1]:= ArrayResample[Range[10.], Scaled[1/3]]  (* a scale factor s gives Round[(N - 1) s] + 1 samples *)
```

```mathematica
In[1]:= ArrayResample[NDArray[{0., 1. + I}], 3]  (* complex data is resampled part by part; an NDArray stays an NDArray *)
```

### Notes

- Sample positions are **corner-aligned**: output `k` of `n` (0-based) lies at input coordinate
  `k (N - 1)/(n - 1)`, so the first and last samples are reproduced exactly. Every input and
  output length must be at least 2 (`::dims`).
- `Resampling -> "Linear"` (default), `"Nearest"`, `"Quadratic"` or `"Cubic"`. The spline
  methods are *interpolating* B-splines (they pass through the data) of the signal extended
  without end by `Padding`: `"Fixed"` (default), a number, `"Reflected"`, `"Periodic"` or
  `"Reversed"`. This is the prefilter-then-evaluate scheme of `scipy.ndimage.zoom` with
  `grid_mode=False`, but with this head's own boundary extension.
- Only `Antialiasing -> False` and `DataRange -> Automatic` are supported; other values give
  a message.
- Machine precision: exact data is numericalised under every method, `"Linear"` included.
  Any rank is accepted, one level at a time.
- Surfaces: plain, packed and `NDArray` input; compiles as `ArrayResample[v, n]` with or
  without option rules.
