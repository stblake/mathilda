### Worked examples

```mathematica
In[1]:= imp = N[UnitVector[61, 31]];  (* a unit impulse in the middle of 61 samples *)
```

```mathematica
In[1]:= Round[SymmetricRecurrenceFilter[imp, {"FirstOrder", 0.25, 0.5}][[28 ;; 34]], 0.0001]  (* the impulse response of c0/((1 - z1/z)(1 - z1 z)) is two-sided and symmetric *)
```

```mathematica
In[1]:= Round[RecurrenceFilter[{{1, -0.5}, {1}}, imp][[30 ;; 34]], 0.0001]  (* the causal half alone, for comparison *)
```

```mathematica
In[1]:= MinMax[SymmetricRecurrenceFilter[ConstantArray[1., 60], {"FirstOrder", 0.25, 0.5}]]  (* mirror-symmetric boundaries pass a constant with gain c0/(1 - z1)^2 = 1 *)
```

```mathematica
In[1]:= z1 = Sqrt[3.] - 2; Max[Abs[SymmetricRecurrenceFilter[N[Range[40]], {"FirstOrder", -6 z1, z1}] - SplineFilterCoefficients[N[Range[40]], "Cubic"]]] < 10^-9  (* the cubic B-spline prefilter is this cascade *)
```

```mathematica
In[1]:= Round[SymmetricRecurrenceFilter[imp, {"SecondOrder", 0.5, Pi/4}][[28 ;; 34]], 0.0001]  (* a second-order cascade with poles 0.5 Exp[I Pi/4] and its conjugate *)
```

```mathematica
In[1]:= Round[SymmetricRecurrenceFilter[{1., 2., 3., 4., 5., 4., 3., 2., 1., 0., 1., 2.}, {"FirstOrder", 0.25, 0.5}, Tolerance -> 10^-3], 0.0001]  (* a looser tolerance lets short data converge *)
```

```mathematica
In[1]:= Dimensions[SymmetricRecurrenceFilter[ConstantArray[1., {3, 50}], {"FirstOrder", 0.25, 0.5}]]  (* a matrix is filtered along its rows *)
```

```mathematica
In[1]:= Round[SymmetricRecurrenceFilter[NDArray[imp], {"FirstOrder", 0.25, 0.5}][[30 ;; 32]], 0.0001]  (* an NDArray in gives an NDArray out *)
```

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
