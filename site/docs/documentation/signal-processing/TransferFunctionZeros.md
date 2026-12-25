# TransferFunctionZeros

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`TransferFunctionZeros[sys]`**

gives the zeros of each entry of the transfer-function matrix of sys.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

An exact model has exact zeros

```mathematica
In[1]:= TransferFunctionZeros[TransferFunctionModel[(s^2 - 2)/(s^3 + 1), s]]
Out[1]= {{{-Sqrt[2], Sqrt[2]}}}
```

One root list per entry of the transfer-function matrix

```mathematica
In[2]:= TransferFunctionZeros[TransferFunctionModel[{{(s - 1)/(s + 1), s/(s^2 + 4)}}, s]]
Out[2]= {{{1}, {0}}}
```

An all-pole design has no finite zeros

```mathematica
In[3]:= TransferFunctionZeros[ButterworthFilterModel[3, s]]
Out[3]= {{{}}}
```

A Chebyshev II design puts its zeros on the imaginary axis, in the stopband

```mathematica
In[4]:= TransferFunctionZeros[Chebyshev2FilterModel[4, s]]
Out[4]= {{{0.0 - 1.20048*I, 0.0 + 1.20048*I, 0.0 - 2.89823*I, 0.0 + 2.89823*I}}}
```

The 8-fold zero at z = -1 of a discretised design comes out exact, because the factored model is never expanded

```mathematica
In[5]:= TransferFunctionZeros[ToDiscreteTimeModel[ButterworthFilterModel[8, s], 1., z]]
Out[5]= {{{-1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0}}}
```

A notch filter's zeros sit on the unit circle

```mathematica
In[6]:= Abs[TransferFunctionZeros[NotchFilterModel[{0.5, 5}, z]]]
Out[6]= {{{1.0, 1.0}}}
```

## Implementation notes

**Algorithm.** `model_query` decides the path. If the model holds an inexact number (`has_real`) and `num_model` can read it (a SISO transfer function, factored or in `"ZeroPoleGain"` form, see `TransferFunctionModel`), `num_zpk` roots it factor by factor: `factor_roots` uses `-c0/c1` for a linear factor, a cancellation-free quadratic formula (`q = -(b + sgn(b) Sqrt[D])/2`, roots `q/a` and `c/q`) for a real quadratic, and `sig_poly_roots` for a higher-degree real factor, while a `"ZeroPoleGain"` model copies its own lists. Each factor's roots are repeated by its multiplicity. `sig_poly_roots` (`src/signal/sig_poly.c`) takes the eigenvalues of the balanced companion matrix with LAPACK `dgeev`, as `numpy.roots`, polishes them by Newton steps on the given coefficients (an Aberth-Ehrlich iteration replaces LAPACK when it is absent), and makes them exactly conjugate-closed. Every other model (exact, symbolic, MIMO, state space) goes to the package, where ``SignalLTI`Zeros`` maps `rootsOf` (`Solve[q == 0, v]` on `Expand`ed `Numerator[Together[entry]]`) over the transfer-function matrix of ``SignalLTI`RationalForm``. The answer is a matrix of root lists, `{{{z..}}}` for a SISO model; zeros at infinity are not listed.

**Data structures.** Roots are interleaved `(re, im)` `double` arrays in a `SigZPK`; `roots_list` boxes them with `sig_box` (a real when the imaginary part is exactly zero). The exact path returns `Expr` root lists (radicals or `Root` objects).

**Complexity / limits.** Machine path: `O(d)` for linear and quadratic factors and `O(d^3)` for the companion eigenproblem of a degree-`d` factor; because each factor is rooted on its own, a repeated factor such as `(1 + z)^8` gives its root exactly, where rooting the expanded polynomial would scatter it by about `eps^(1/8)`. A complex factor of degree above 2 falls back to the package. Exact path: the cost of `Solve`; degrees above 4 give `Root` objects.

**Attributes:** `Protected`.

## References

- A. Edelman and H. Murakami, *Polynomial roots from companion matrix eigenvalues*, Math. Comp. **64** (1995) 763-776.
- Source: [`src/signal/lti.c`](https://github.com/stblake/mathilda/blob/main/src/signal/lti.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_lti.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_lti.c)

## Notes & additional examples

### Notes

- The result is a matrix of root lists, `{{{z1, z2, ...}}}` for a SISO model,
  with multiplicity; zeros at infinity are not listed.
- Exact and symbolic models are solved by `Solve` on each entry's numerator in
  lowest terms. A SISO model with machine coefficients is rooted factor by
  factor in C (closed form for linear and quadratic factors), which is what
  keeps a repeated zero such as `(1 + z)^8` exact; expanding first and rooting
  the degree-8 polynomial would scatter it over a cluster about `10^-2` wide.
- scipy counterparts: `tf2zpk` / `lti(...).zeros`; MATLAB `tzero` / `zero`.
