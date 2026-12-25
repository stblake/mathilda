# SplineFilterCoefficients

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SplineFilterCoefficients[data, "Cubic" | "Quadratic"]`**

gives the B-spline coefficients of a vector or matrix under mirror-symmetric boundary conditions (cspline1d, qspline1d, cspline2d, qspline2d); {"Cubic", lambda} smooths with the regularisation lambda.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

Samples of t^2

```mathematica
In[1]:= d = {0., 1., 4., 9., 16., 25., 36., 49.};
```

Cubic B-spline coefficients under mirror-symmetric boundaries

```mathematica
In[2]:= c = SplineFilterCoefficients[d, "Cubic"];
```

The coefficients differ from the samples: they are the weights of the B-spline basis

```mathematica
In[3]:= Round[c, 0.0001]
Out[3]= {-0.1217, 0.6111, 3.6775, 8.6789, 15.6068, 24.894, 34.8174, 51.8365}
```

The spline interpolates the data at the knots

```mathematica
In[4]:= Round[SplineFilterEvaluate[c, Range[1, 7], "Cubic"], 10.^-10]
Out[4]= {1.0, 4.0, 9.0, 16.0, 25.0, 36.0, 49.0}
```

Quadratic B-spline coefficients

```mathematica
In[5]:= Round[SplineFilterCoefficients[d, "Quadratic"], 0.0001]
Out[5]= {-0.1036, 0.7249, 3.754, 8.7512, 15.739, 24.8146, 35.3731, 50.9467}
```

A regularisation lambda > 0 gives a smoothing, not interpolating, spline

```mathematica
In[6]:= Round[SplineFilterCoefficients[d, {"Cubic", 0.5}], 0.0001]
Out[6]= {-0.5614, 0.551, 3.5752, 8.6713, 16.1586, 26.2165, 37.8506, 47.1077}
```

A 12 x 12 matrix

```mathematica
In[7]:= m = Table[i + j + 0., {i, 0, 11}, {j, 0, 11}];
```

A matrix is filtered along its rows, then its columns

```mathematica
In[8]:= Round[SplineFilterCoefficients[m, "Cubic"][[1 ;; 2, 1 ;; 3]], 0.0001]
Out[8]= {{-0.4227, 0.8453, 1.7735}, {0.8453, 2.1133, 3.0415}}
```

An NDArray stays an NDArray

```mathematica
In[9]:= SplineFilterCoefficients[NDArray[d], "Cubic"]
Out[9]= NDArray[{-0.121734, 0.611058, 3.6775, 8.67893, 15.6068, 24.894, 34.8174, 51.8365}]
```

## Implementation notes

**Algorithm.** `builtin_spline_filter_coefficients` parses the kind with `kind_of` (`"Cubic"`, `"Quadratic"`, or `{"Cubic", lambda}` with `lambda >= 0`) and reads a vector or matrix through `sig_buf_ingest(..., SIG_RANK1 | SIG_RANK2 | SIG_NONEMPTY)`. The direct B-spline transform is the recursive inverse filter of Unser, Aldroubi and Eden, ported from scipy. For a **vector**, `first_order_coeff` (scipy `_cubic_coeff`/`_quadratic_coeff`) runs a causal recursion with pole `z1 = -2 + Sqrt[3]` (cubic) or `-3 + 2 Sqrt[2]` (quadratic). Its initial state is the full mirror sum `Sum z1^k x[k]`. The anticausal pass starts from `z1/(z1 - 1) y[K-1]`, and the result is multiplied by the gain 6 or 8. A smoothing cubic (`lambda > 0`) uses `cubic_smooth` (scipy `_cubic_smooth_coeff`). `coeff_smooth` turns `lambda` into a complex-conjugate pole pair `rho Exp[+-I omega]`, the boundary values come from the closed-form causal and symmetric impulse responses `hc`/`hs`, and the second-order section runs forward and backward through `sig_sosfilt`. For a **matrix** (scipy `cspline2d`/`qspline2d`) every row and then every column is filtered in place at its stride: `symiir1_line` for the interpolating kinds, `symiir2_line` for a smoothing cubic with `lambda > 1/144`. Their mirror-symmetric initial sums are carried until the term's square drops below `1e-6` squared, the precision scipy's C layer uses there. The backward second-order sums compare with `1e-6` itself, reproducing scipy's asymmetry, so the sums stop where scipy's do.

**Data structures.** A `double` buffer of the input's shape, filtered in place for matrices with row stride 1 and column stride `C`. A vector uses two scratch vectors of length `K` for the forward and backward passes. `sig_emit(xb.like, ...)` returns a packed list, or an `NDArray` for an `NDArray` input. The head is `AWARE`, and `Compile[]` lowers the `vk` shape through `signal_compile_rows.h`.

**Complexity / limits.** `O(N)` for `N` elements: two recursive passes per line, plus mirror sums of `O(log(1e-6)/log|z1|)` terms (about 11 for the cubic pole). A matrix level too short for those sums to converge gives `::conv`, where scipy raises "did not converge". A vector never does. The boundary handling reproduces scipy's, including an interpolation error of about `1e-4` at the first knot. Real machine-precision data of rank 1 or 2 only, and an unknown kind gives `::kind`.

**Attributes:** `Protected`.

## References

- M. Unser, A. Aldroubi and M. Eden, *B-spline signal processing: Part I - Theory*, IEEE Trans. Signal Process. **41** (1993) 821-833.
- M. Unser, A. Aldroubi and M. Eden, *B-spline signal processing: Part II - Efficient design and applications*, IEEE Trans. Signal Process. **41** (1993) 834-848.
- Source: [`src/signal/spline.c`](https://github.com/stblake/mathilda/blob/main/src/signal/spline.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_spline.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_spline.c)

## Notes & additional examples

### Notes

- These are scipy's `cspline1d` and `qspline1d` for a vector, and `cspline2d` and `qspline2d` for a matrix, with mirror-symmetric boundary conditions. Evaluate the result with `SplineFilterEvaluate`, which uses the same kind.
- A vector is filtered by the causal/anticausal first-order recursion with pole `-2 + Sqrt[3]` (cubic, gain 6) or `-3 + 2 Sqrt[2]` (quadratic, gain 8). `{"Cubic", lambda}` with `lambda > 0` runs scipy's smoothing second-order recursion (cubic only).
- For a matrix the mirror-boundary sums are carried to scipy's `cspline2d`/`qspline2d` precision of `1e-6`. A level shorter than about 11 samples (longer for a smoothing `lambda`) cannot converge and gives `::conv`, where scipy raises "did not converge".
- Exactly as in scipy, the interpolating spline matches the data at the interior knots, but only to about `1e-4` at the first knot.
- Machine precision only. Packed and `NDArray` input run on the buffer, and the call compiles for a real vector (`Compile[{{v, _Real, 1}}, SplineFilterCoefficients[v, "Cubic"]]`). An unknown kind gives `::kind`.
