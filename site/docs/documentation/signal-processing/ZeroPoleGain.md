# ZeroPoleGain

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ZeroPoleGain[sys]`**

gives {zeros, poles, gain} of a single-input single-output system, the gain being the ratio of the leading coefficients.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

Zeros, poles and gain of an exact model

```mathematica
In[1]:= ZeroPoleGain[TransferFunctionModel[(s + 2)/(s^2 + 3 s + 1), s]]
Out[1]= {{-2}, {1/2 (-3 - Sqrt[5]), 1/2 (-3 + Sqrt[5])}, 1}
```

The gain is the ratio of the leading coefficients; an irreducible cubic gives Root objects

```mathematica
In[2]:= ZeroPoleGain[TransferFunctionModel[(3 s^2 - 3)/(2 s^3 + 4 s + 1), s]]
Out[2]= {{-1, 1}, {Root[1 + 4 #1 + 2 #1^3 &, 1], Root[1 + 4 #1 + 2 #1^3 &, 2], Root[1 + 4 #1 + 2 #1^3 &, 3]}, 3/2}
```

A discrete-time model

```mathematica
In[3]:= ZeroPoleGain[TransferFunctionModel[(z + 1)^2/(z^2 - z/2 + 1/4), z, SamplingPeriod -> 1]]
Out[3]= {{-1, -1}, {1/4 (1 - I Sqrt[3]), 1/4 (1 + I Sqrt[3])}, 1}
```

A machine design, read factor by factor

```mathematica
In[4]:= ZeroPoleGain[ButterworthFilterModel[{3, 2.}, s]]
Out[4]= {{}, {-2.0, -1.0 - 1.73205*I, -1.0 + 1.73205*I}, 8.0}
```

The discretised design keeps its 4-fold zero exactly at -1

```mathematica
In[5]:= ZeroPoleGain[ToDiscreteTimeModel[ButterworthFilterModel[4, s], 0.5, z]]
Out[5]= {{-1.0, -1.0, -1.0, -1.0}, {0.747702 - 0.36842*I, 0.747702 + 0.36842*I, 0.61498 - 0.125516*I, 0.61498 + 0.125516*I}, 0.00204365}
```

A zero-pole-gain model, sorted by the exact solver

```mathematica
In[6]:= ZeroPoleGain[TransferFunctionModel[{{{{-1}}}, {{{-2, -3}}}, {{4}}}, s, "ZeroPoleGain"]]
Out[6]= {{-1}, {-3, -2}, 4}
```

A state-space model, through its transfer function

```mathematica
In[7]:= ZeroPoleGain[StateSpaceModel[{{{0, 1}, {-2, -3}}, {{0}, {1}}, {{1, 0}}}]]
Out[7]= {{}, {-2, -1}, 1}
```

## Implementation notes

**Algorithm.** `model_query` decides the path. If the model holds an inexact number (`has_real`) and `num_model` can read it (a SISO transfer function, factored or in `"ZeroPoleGain"` form, see `TransferFunctionModel`), `num_zpk` roots it factor by factor: `factor_roots` uses `-c0/c1` for a linear factor, a cancellation-free quadratic formula (`q = -(b + sgn(b) Sqrt[D])/2`, roots `q/a` and `c/q`) for a real quadratic, and `sig_poly_roots` for a higher-degree real factor, while a `"ZeroPoleGain"` model copies its own lists. Each factor's roots are repeated by its multiplicity. `sig_poly_roots` (`src/signal/sig_poly.c`) takes the eigenvalues of the balanced companion matrix with LAPACK `dgeev`, as `numpy.roots`, polishes them by Newton steps on the given coefficients (an Aberth-Ehrlich iteration replaces LAPACK when it is absent), and makes them exactly conjugate-closed. Every other model (exact, symbolic, MIMO, state space) goes to the package, where ``SignalLTI`ZeroPoleGain`` maps `rootsOf` (`Solve[q == 0, v]` on `Expand`ed `Numerator` and `Denominator[Together[entry]]`) over the transfer-function matrix of ``SignalLTI`RationalForm``. On the machine path the gain is the product of the numerator factors' leading coefficients (and constant) divided by the denominator's, a complex quotient whose imaginary part is kept when nonzero; on the exact path it is `Coefficient[n, v, Exponent[n, v]]/Coefficient[d, v, Exponent[d, v]]`. The result is `{zeros, poles, gain}` (scipy `tf2zpk`).

**Data structures.** Roots are interleaved `(re, im)` `double` arrays in a `SigZPK`; `roots_list` boxes them with `sig_box` (a real when the imaginary part is exactly zero). The exact path returns `Expr` root lists (radicals or `Root` objects).

**Complexity / limits.** Machine path: `O(d)` for linear and quadratic factors and `O(d^3)` for the companion eigenproblem of a degree-`d` factor; because each factor is rooted on its own, a repeated factor such as `(1 + z)^8` gives its root exactly, where rooting the expanded polynomial would scatter it by about `eps^(1/8)`. A complex factor of degree above 2 falls back to the package. Exact path: the cost of `Solve`; degrees above 4 give `Root` objects. A MIMO model has no single gain and stays unevaluated.

**Attributes:** `Protected`.

## References

- A. Edelman and H. Murakami, *Polynomial roots from companion matrix eigenvalues*, Math. Comp. **64** (1995) 763-776.
- Source: [`src/signal/lti.c`](https://github.com/stblake/mathilda/blob/main/src/signal/lti.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_lti.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_lti.c)

## Notes & additional examples

### Notes

- `ZeroPoleGain[sys]` gives `{zeros, poles, k}` for a single-input
  single-output model, with `H(v) = k Product[v - z_i]/Product[v - p_j]`. A MIMO
  model stays unevaluated (use `TransferFunctionPoles` / `TransferFunctionZeros`).
- Exact and symbolic models: roots by `Solve`, `k` the exact ratio of leading
  coefficients. Machine models: roots factor by factor in C; a model already in
  `"ZeroPoleGain"` form returns its own lists unchanged.
- Corresponds to scipy `tf2zpk` (and `ss2zpk`), MATLAB `tf2zp` / `zpkdata`.
- `TransferFunctionModel[{{{z}}, {{p}}, {{k}}}, v, "ZeroPoleGain"]` builds a
  model from the result.
