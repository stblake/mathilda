# SymmetricRecurrenceFilter

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SymmetricRecurrenceFilter[x, {"FirstOrder", c0, z1}]`**

filters x with the zero-phase cascade c0/((1 - z1 z^-1)(1 - z1 z)) and SymmetricRecurrenceFilter\[x, {"SecondOrder", r, w}\] with the second-order one of poles r E^(+-I w), under mirror-symmetric boundary conditions summed to Tolerance (symiirorder1, symiirorder2); a matrix is filtered along its rows.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

A unit impulse in the middle of 61 samples

```mathematica
In[1]:= imp = N[UnitVector[61, 31]];
```

The impulse response of c0/((1 - z1/z)(1 - z1 z)) is two-sided and symmetric

```mathematica
In[2]:= Round[SymmetricRecurrenceFilter[imp, {"FirstOrder", 0.25, 0.5}][[28 ;; 34]], 0.0001]
Out[2]= {0.0417, 0.0833, 0.1667, 0.3333, 0.1667, 0.0833, 0.0417}
```

The causal half alone, for comparison

```mathematica
In[3]:= Round[RecurrenceFilter[{{1, -0.5}, {1}}, imp][[30 ;; 34]], 0.0001]
Out[3]= {0.0, 1.0, 0.5, 0.25, 0.125}
```

Mirror-symmetric boundaries pass a constant with gain c0/(1 - z1)^2 = 1

```mathematica
In[4]:= MinMax[SymmetricRecurrenceFilter[ConstantArray[1., 60], {"FirstOrder", 0.25, 0.5}]]
Out[4]= {1.0, 1.0}
```

The cubic B-spline prefilter is this cascade

```mathematica
In[5]:= z1 = Sqrt[3.] - 2; Max[Abs[SymmetricRecurrenceFilter[N[Range[40]], {"FirstOrder", -6 z1, z1}] - SplineFilterCoefficients[N[Range[40]], "Cubic"]]] < 10^-9
Out[5]= True
```

A second-order cascade with poles 0.5 Exp[I Pi/4] and its conjugate

```mathematica
In[6]:= Round[SymmetricRecurrenceFilter[imp, {"SecondOrder", 0.5, Pi/4}][[28 ;; 34]], 0.0001]
Out[6]= {-0.0163, 0.0693, 0.2615, 0.4623, 0.2615, 0.0693, -0.0163}
```

A looser tolerance lets short data converge

```mathematica
In[7]:= Round[SymmetricRecurrenceFilter[{1., 2., 3., 4., 5., 4., 3., 2., 1., 0., 1., 2.}, {"FirstOrder", 0.25, 0.5}, Tolerance -> 10^-3], 0.0001]
Out[7]= {1.8778, 2.3172, 2.9152, 3.4708, 3.7617, 3.4335, 2.8221, 2.1218, 1.4823, 1.084, 1.2276, 1.4851}
```

A matrix is filtered along its rows

```mathematica
In[8]:= Dimensions[SymmetricRecurrenceFilter[ConstantArray[1., {3, 50}], {"FirstOrder", 0.25, 0.5}]]
Out[8]= {3, 50}
```

An NDArray in gives an NDArray out

```mathematica
In[9]:= Round[SymmetricRecurrenceFilter[NDArray[imp], {"FirstOrder", 0.25, 0.5}][[30 ;; 32]], 0.0001]
Out[9]= NDArray[{0.1667, 0.3333, 0.1667}]
```

## Implementation notes

**Algorithm.** `builtin_symmetric_recurrence_filter` reads `Tolerance` (default `1e-11`, scipy's C default for doubles, which must lie in `(0, 1)`) and the section spec, then checks stability (`::stab`). It filters a vector, or each **row** of a matrix (scipy filters the last axis), in place. Both kinds port scipy's `symiirorder1`/`symiirorder2` together with the initial conditions of its C layer.

- **First order** (`symiir1_line`) — `sym1_ic` forms the mirror-symmetric causal start `y0 = x0 + Σ z1^(k+1) x[k]`, adding terms until `(z1^k)^2 <= tol^2`. The causal pass `y1[n] = x[n] + z1 y1[n-1]` follows. The anticausal start is `-c0/(z1 - 1) y1[N-1]`, and the anticausal pass is `y[n] = c0 y1[n] + z1 y[n+1]`.
- **Second order** (`symiir2_line`, `N >= 3`) — `c_hc` and `c_hs` are scipy's closed forms for the causal impulse response and the symmetric two-sided response of the pole pair `r Exp[±I w]`, with the cases `w = 0` and `w = π` handled separately. They give two forward starting values (summed while the term squared exceeds `tol^2`) and two backward ones (summed while it exceeds `tol`). That asymmetry is reproduced deliberately, so the sums stop where scipy's do. The two passes run as one biquad `{cs, 0, 0, 1, -2 r cos w, r^2}` through `sig_sosfilt`, from those states, with `cs = 1 - 2 r cos w + r^2`.

A sum that has not converged within the data gives `::conv` (scipy raises an error). `SplineFilterCoefficients` uses the same line routines with `tol = 1e-6` for its 2-D forms.

**Data structures.** A copy of the ingested real buffer is filtered row by row in place. One temporary line holds the causal pass, plus a reversed copy for the second-order backward pass. The result is emitted by `sig_emit` in the input's presentation (`NDArray` in, `NDArray` out). `Compile[]` rows `vk` and `vkk` (with the `Tolerance` rule), real or integer data.

**Complexity / limits.** `O(N)` per row for the passes, plus about `log(tol)/log|z1|` (or `/log r`) terms for each starting sum. The data must be longer than that number of terms: about 37 samples for `z1 = 0.5` at the default tolerance. Real data only, machine precision. A matrix is filtered along rows only, not separably in both directions.

**Attributes:** `Protected`.

## References

- M. Unser, A. Aldroubi and M. Eden, *B-spline signal processing: Part II - Efficient design and applications*, IEEE Trans. Signal Processing **41** (1993) 834-848.
- M. Unser, *Splines: a perfect fit for signal and image processing*, IEEE Signal Processing Magazine **16**(6) (1999) 22-38.
- Source: [`src/signal/spline.c`](https://github.com/stblake/mathilda/blob/main/src/signal/spline.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_spline.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_spline.c)

## Notes & additional examples

### Notes

- `{"FirstOrder", c0, z1}` is `scipy.signal.symiirorder1(x, c0, z1)`: the zero-phase cascade
  `c0/((1 - z1 z^-1)(1 - z1 z))`, with `|z1| < 1`. `{"SecondOrder", r, w}` is
  `symiirorder2(x, r, w)`: the cascade of a causal and an anticausal section with poles
  `r Exp[±I w]`, `r < 1`. An unstable pole gives `::stab`. The values agree with scipy's.
- The boundaries are mirror-symmetric. The initial values are the boundary sums of scipy's C
  layer, carried until a term falls below `Tolerance` (default `10^-11`, scipy's C default for
  doubles). Data too short for a sum to converge gives `::conv` (scipy raises an error); a
  looser `Tolerance` admits shorter data.
- These are the recursive filters behind B-spline signal processing: `SplineFilterCoefficients`
  runs the same cascades. Unlike `RecurrenceFilter`, a matrix is filtered along its **rows**,
  as scipy filters the last axis.
- Real data, machine precision. Surfaces: plain, packed and `NDArray` input; both forms
  compile, with or without the `Tolerance` rule.
