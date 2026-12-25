# TransferFunctionPoles

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`TransferFunctionPoles[sys]`**

gives the poles of each entry of the transfer-function matrix of sys.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

An exact model has exact poles, from Solve

```mathematica
In[1]:= TransferFunctionPoles[TransferFunctionModel[(s + 2)/(s^2 + 3 s + 1), s]]
Out[1]= {{{1/2 (-3 - Sqrt[5]), 1/2 (-3 + Sqrt[5])}}}
```

The same model with machine coefficients is rooted numerically, in C

```mathematica
In[2]:= TransferFunctionPoles[TransferFunctionModel[(1. s + 2.)/(s^2 + 3. s + 1.), s]]
Out[2]= {{{-2.61803, -0.381966}}}
```

One root list per entry of the transfer-function matrix

```mathematica
In[3]:= TransferFunctionPoles[TransferFunctionModel[{{1/(s + 1), 1/(s^2 + 4)}}, s]]
Out[3]= {{{-1}, {-2*I, 2*I}}}
```

Symbolic coefficients give symbolic poles

```mathematica
In[4]:= TransferFunctionPoles[TransferFunctionModel[1/(s^2 + a s + 1), s]]
Out[4]= {{{1/2 (-a - Sqrt[-4 + a^2]), 1/2 (-a + Sqrt[-4 + a^2])}}}
```

A Butterworth design's poles lie on the circle of radius wc

```mathematica
In[5]:= TransferFunctionPoles[ButterworthFilterModel[{3, 2.}, s]]
Out[5]= {{{-2.0, -1.0 - 1.73205*I, -1.0 + 1.73205*I}}}
```

The bilinear transform maps the left half-plane inside the unit circle

```mathematica
In[6]:= Abs[TransferFunctionPoles[ToDiscreteTimeModel[ButterworthFilterModel[4, s], 0.5, z]]]
Out[6]= {{{0.833541, 0.833541, 0.627658, 0.627658}}}
```

A zero-pole-gain model

```mathematica
In[7]:= TransferFunctionPoles[TransferFunctionModel[{{{{-1}}}, {{{-2, -3}}}, {{4}}}, s, "ZeroPoleGain"]]
Out[7]= {{{-3, -2}}}
```

A state-space model's poles are the eigenvalues of its a matrix

```mathematica
In[8]:= TransferFunctionPoles[StateSpaceModel[{{{0, 1}, {-2, -3}}, {{0}, {1}}, {{1, 0}}}]]
Out[8]= {{{-2, -1}}}
```

## Implementation notes

**Algorithm.** `model_query` decides the path. If the model holds an inexact number (`has_real`) and `num_model` can read it (a SISO transfer function, factored or in `"ZeroPoleGain"` form, see `TransferFunctionModel`), `num_zpk` roots it factor by factor: `factor_roots` uses `-c0/c1` for a linear factor, a cancellation-free quadratic formula (`q = -(b + sgn(b) Sqrt[D])/2`, roots `q/a` and `c/q`) for a real quadratic, and `sig_poly_roots` for a higher-degree real factor, while a `"ZeroPoleGain"` model copies its own lists. Each factor's roots are repeated by its multiplicity. `sig_poly_roots` (`src/signal/sig_poly.c`) takes the eigenvalues of the balanced companion matrix with LAPACK `dgeev`, as `numpy.roots`, polishes them by Newton steps on the given coefficients (an Aberth-Ehrlich iteration replaces LAPACK when it is absent), and makes them exactly conjugate-closed. Every other model (exact, symbolic, MIMO, state space) goes to the package, where ``SignalLTI`Poles`` maps `rootsOf` (`Solve[q == 0, v]` on `Expand`ed `Denominator[Together[entry]]`) over the transfer-function matrix of ``SignalLTI`RationalForm``. The answer is a matrix of root lists, `{{{p..}}}` for a SISO model.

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

- The result is a matrix of root lists, `{{{p1, p2, ...}}}` for a SISO model,
  with multiplicity: a repeated pole appears once per order.
- Exact and symbolic models are solved by `Solve` on each entry's denominator
  (after `Together`), so answers are radicals or `Root` objects. A SISO
  transfer function with machine coefficients is rooted factor by factor in C:
  linear and quadratic factors in closed form, higher degrees by companion-matrix
  eigenvalues, so a repeated or clustered pole keeps its accuracy.
- scipy counterparts: `tf2zpk` / `lti(...).poles`; MATLAB `pole`.
