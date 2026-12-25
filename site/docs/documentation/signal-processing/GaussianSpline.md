# GaussianSpline

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`GaussianSpline[x, n]`**

gives the Gaussian approximation Sqrt\[6/((n + 1) Pi)\] Exp\[-6 x^2/(n + 1)\] to the B-spline of order n (gauss\_spline).

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

The Gaussian approximation to the cubic B-spline

```mathematica
In[1]:= GaussianSpline[{-1., -0.5, 0., 0.5, 1.}, 3]
Out[1]= {0.15418, 0.474909, 0.690988, 0.474909, 0.15418}
```

An exact argument gives an exact closed form; the cubic B-spline itself is 2/3 here

```mathematica
In[2]:= GaussianSpline[0, 3]
Out[2]= Sqrt[3/(2 Pi)]
```

Exact at x = 1/2

```mathematica
In[3]:= GaussianSpline[1/2, 3]
Out[3]= Sqrt[3/(2 Pi)]/E^(3/8)
```

Numericalising the exact form reaches any precision

```mathematica
In[4]:= N[GaussianSpline[1/2, 3], 25]
Out[4]= 0.4749088496333090204636819
```

Both arguments thread, the order as well as the point

```mathematica
In[5]:= GaussianSpline[{0., 0.5, 1.}, {1, 3, 5}]
Out[5]= {0.977205, 0.474909, 0.207554}
```

A normalised Gaussian: unit area, like the B-spline

```mathematica
In[6]:= NIntegrate[GaussianSpline[x, 3], {x, -Infinity, Infinity}]
Out[6]= 1.0
```

A packed list of points

```mathematica
In[7]:= GaussianSpline[Range[-2., 2., 0.5], 3]
Out[7]= {0.00171279, 0.0236443, 0.15418, 0.474909, 0.690988, 0.474909, 0.15418, 0.0236443, 0.00171279}
```

An NDArray stays an NDArray

```mathematica
In[8]:= GaussianSpline[NDArray[{0., 0.5}], 3.]
Out[8]= NDArray[{0.690988, 0.474909}]
```

The scalar form compiles

```mathematica
In[9]:= CompileDiagnostics[{{x, _Real}, {n, _Real}}, GaussianSpline[x, n]]
Out[9]= {"Compiled" -> True, "ResultType" -> "Real", "Instructions" -> 2, "CommonSubexpressions" -> 0, "InstructionsUnoptimized" -> 2}
```

## Implementation notes

**Algorithm.** `builtin_gaussian_spline` (`src/signal/spline.c`) evaluates the normal density whose variance `(n + 1)/12` equals that of the centred B-spline of degree `n`, scipy's `gauss_spline`. When either argument is a machine real, it reads both with `sig_scalar_real`, requires `n > -1`, and calls the helper `gauss_spline(x, n) = exp(-x^2/(2 s2))/sqrt(2 pi s2)`, `s2 = (n + 1)/12`. Otherwise both must be exact or arbitrary-precision reals with `n > -1`, and it evaluates the closed form `Sqrt[6/((n + 1) Pi)] Exp[-6 x^2/(n + 1)]`, so `GaussianSpline[0, 3]` is `Sqrt[3/(2 Pi)]`. Symbolic or complex arguments return `NULL` (unevaluated).

**Data structures.** The binary kernel `GS_KERNEL` (`gs_kernel`: declines a complex element or `n <= -1`, else calls `gauss_spline`; `real_closed`) is registered by `sig_spline_init` with `symtab_set_ndarray_binary_kernel`. The head is `Listable | NumericFunction` (set by `sig_setup` in `signal_init.c`), so a packed list or `NDArray` of points, or of orders, threads through the kernel on the raw buffer. Through the kernel registry the same helper is the `Compile[]` lowering at scalar and array shapes, so scalar, packed, `NDArray` and compiled values agree bit for bit. A real-only row in `compile_mgd_special.c` lowers it at `WorkingPrecision -> n`.

**Complexity / limits.** One `exp` and one `sqrt` per point, `O(len)` over a buffer. It is an approximation: the cubic B-spline is `2/3` at `0`, `GaussianSpline[0, 3]` is `0.691`; the error shrinks as `n` grows. For exact B-spline interpolation use the spline filters `SplineFilterCoefficients` and `SplineFilterEvaluate`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- M. Unser, A. Aldroubi and M. Eden, *On the asymptotic convergence of B-spline wavelets to Gabor functions*, IEEE Trans. Inform. Theory **38** (1992) 864-872.
- M. Unser, *Splines: a perfect fit for signal and image processing*, IEEE Signal Process. Mag. **16** (1999) 22-38.
- P. Virtanen et al., *SciPy 1.0: fundamental algorithms for scientific computing in Python*, Nature Methods **17** (2020) 261-272.
- Source: [`src/signal/spline.c`](https://github.com/stblake/mathilda/blob/main/src/signal/spline.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_spline.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_spline.c)

## Notes & additional examples

### Notes

- `GaussianSpline[x, n]` is `Sqrt[6/((n + 1) Pi)] Exp[-6 x^2/(n + 1)]`: the normal density with variance `(n + 1)/12`, which is the variance of the centred B-spline of degree `n`. By the central limit theorem it approaches that B-spline as `n` grows.
- This is `scipy.signal.gauss_spline(x, n)`. `n` may be any real `> -1`; otherwise the call stays unevaluated.
- Exact arguments give the exact closed form; machine arguments use one C helper shared by the packed and `NDArray` kernel and by `Compile[]` (scalar and array). `GaussianSpline` also lowers at `WorkingPrecision -> n`. Complex and symbolic arguments stay unevaluated.
- Attributes: `Listable`, `NumericFunction`, `Protected`.
