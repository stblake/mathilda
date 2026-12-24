### Worked examples

```mathematica
In[1]:= GaussianSpline[{-1., -0.5, 0., 0.5, 1.}, 3]  (* the Gaussian approximation to the cubic B-spline *)
```

```mathematica
In[1]:= GaussianSpline[0, 3]  (* an exact argument gives an exact closed form; the cubic B-spline itself is 2/3 here *)
```

```mathematica
In[1]:= GaussianSpline[1/2, 3]  (* exact at x = 1/2 *)
```

```mathematica
In[1]:= N[GaussianSpline[1/2, 3], 25]  (* numericalising the exact form reaches any precision *)
```

```mathematica
In[1]:= GaussianSpline[{0., 0.5, 1.}, {1, 3, 5}]  (* both arguments thread, the order as well as the point *)
```

```mathematica
In[1]:= NIntegrate[GaussianSpline[x, 3], {x, -Infinity, Infinity}]  (* a normalised Gaussian: unit area, like the B-spline *)
```

```mathematica
In[1]:= GaussianSpline[Range[-2., 2., 0.5], 3]  (* a packed list of points *)
```

```mathematica
In[1]:= GaussianSpline[NDArray[{0., 0.5}], 3.]  (* an NDArray stays an NDArray *)
```

```mathematica
In[1]:= CompileDiagnostics[{{x, _Real}, {n, _Real}}, GaussianSpline[x, n]]  (* the scalar form compiles *)
```

### Notes

- `GaussianSpline[x, n]` is `Sqrt[6/((n + 1) Pi)] Exp[-6 x^2/(n + 1)]`: the normal density with variance `(n + 1)/12`, which is the variance of the centred B-spline of degree `n`. By the central limit theorem it approaches that B-spline as `n` grows.
- This is `scipy.signal.gauss_spline(x, n)`. `n` may be any real `> -1`; otherwise the call stays unevaluated.
- Exact arguments give the exact closed form; machine arguments use one C helper shared by the packed and `NDArray` kernel and by `Compile[]` (scalar and array). `GaussianSpline` also lowers at `WorkingPrecision -> n`. Complex and symbolic arguments stay unevaluated.
- Attributes: `Listable`, `NumericFunction`, `Protected`.
