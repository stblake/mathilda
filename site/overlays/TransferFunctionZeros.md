### Worked examples

```mathematica
In[1]:= TransferFunctionZeros[TransferFunctionModel[(s^2 - 2)/(s^3 + 1), s]]  (* an exact model has exact zeros *)
```

```mathematica
In[1]:= TransferFunctionZeros[TransferFunctionModel[{{(s - 1)/(s + 1), s/(s^2 + 4)}}, s]]  (* one root list per entry of the transfer-function matrix *)
```

```mathematica
In[1]:= TransferFunctionZeros[ButterworthFilterModel[3, s]]  (* an all-pole design has no finite zeros *)
```

```mathematica
In[1]:= TransferFunctionZeros[Chebyshev2FilterModel[4, s]]  (* a Chebyshev II design puts its zeros on the imaginary axis, in the stopband *)
```

```mathematica
In[1]:= TransferFunctionZeros[ToDiscreteTimeModel[ButterworthFilterModel[8, s], 1., z]]  (* the 8-fold zero at z = -1 of a discretised design comes out exact, because the factored model is never expanded *)
```

```mathematica
In[1]:= Abs[TransferFunctionZeros[NotchFilterModel[{0.5, 5}, z]]]  (* a notch filter's zeros sit on the unit circle *)
```

### Notes

- The result is a matrix of root lists, `{{{z1, z2, ...}}}` for a SISO model,
  with multiplicity; zeros at infinity are not listed.
- Exact and symbolic models are solved by `Solve` on each entry's numerator in
  lowest terms. A SISO model with machine coefficients is rooted factor by
  factor in C (closed form for linear and quadratic factors), which is what
  keeps a repeated zero such as `(1 + z)^8` exact; expanding first and rooting
  the degree-8 polynomial would scatter it over a cluster about `10^-2` wide.
- scipy counterparts: `tf2zpk` / `lti(...).zeros`; MATLAB `tzero` / `zero`.
