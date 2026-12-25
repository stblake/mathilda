# ToDiscreteTimeModel

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ToDiscreteTimeModel[sys, tau, z]`**

gives a discrete-time model with sampling period tau that approximates the continuous-time model sys. Method -\> "BilinearTransform" (default; {"BilinearTransform", "CriticalFrequency" -\> w} prewarps), "ZeroOrderHold", "FirstOrderHold", "ImpulseInvariant", "ForwardRectangularRule", "BackwardRectangularRule" or "ZeroPoleMapping".

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

The default bilinear transform, s -> (2/tau) (z - 1)/(z + 1), exact for an exact model

```mathematica
In[1]:= ToDiscreteTimeModel[TransferFunctionModel[1/(s + 1), s], 1/10, z]
Out[1]= TransferFunctionModel[{{{1 + z}}, -19 + 21 z}, z, SamplingPeriod -> 1/10]
```

A symbolic sampling period

```mathematica
In[2]:= ToDiscreteTimeModel[TransferFunctionModel[1/(s + 1), s], tau, z]
Out[2]= TransferFunctionModel[{{{tau + tau z}}, -2 + tau + 2 z + tau z}, z, SamplingPeriod -> tau]
```

The zero-order hold: the pole maps to E^(-tau)

```mathematica
In[3]:= ToDiscreteTimeModel[TransferFunctionModel[1/(s + 1), s], 1/10, z, Method -> "ZeroOrderHold"]
Out[3]= TransferFunctionModel[{{{-1 + E^(1/10)}}, -1 + E^(1/10) z}, z, SamplingPeriod -> 1/10]
```

Impulse invariance, scaled by tau as scipy and MATLAB impinvar

```mathematica
In[4]:= ToDiscreteTimeModel[TransferFunctionModel[1/(s + 1), s], 0.1, z, Method -> "ImpulseInvariant"]
Out[4]= TransferFunctionModel[{{{0.1 z}}, -0.904837 + z}, z, SamplingPeriod -> 0.1]
```

The triangle (first-order) hold

```mathematica
In[5]:= ToDiscreteTimeModel[TransferFunctionModel[1/(s + 1), s], 0.1, z, Method -> "FirstOrderHold"]
Out[5]= TransferFunctionModel[{{{0.0467884 + 0.0483742 z}}, -0.904837 + z}, z, SamplingPeriod -> 0.1]
```

Euler's forward rule, s -> (z - 1)/tau

```mathematica
In[6]:= ToDiscreteTimeModel[TransferFunctionModel[1/(s + 1), s], 1/10, z, Method -> "ForwardRectangularRule"]
Out[6]= TransferFunctionModel[{{{1}}, -9 + 10 z}, z, SamplingPeriod -> 1/10]
```

Prewarping keeps the -3 dB point at 0.5 rad/sample; a machine model is answered in factored form

```mathematica
In[7]:= ToDiscreteTimeModel[ButterworthFilterModel[{2, 0.5}, s], 1, z, Method -> {"BilinearTransform", "CriticalFrequency" -> 0.5}]
Out[7]= TransferFunctionModel[{{{0.0457121 (1.0 + z)^2}}, 0.493646 - 1.3108 z + z^2}, z, SamplingPeriod -> 1]
```

The 8 zeros at infinity all land exactly on z = -1

```mathematica
In[8]:= TransferFunctionZeros[ToDiscreteTimeModel[ButterworthFilterModel[8, s], 1., z]]
Out[8]= {{{-1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0}}}
```

A state-space model under a hold method stays in state space

```mathematica
In[9]:= ToDiscreteTimeModel[StateSpaceModel[{{{0, 1}, {-2, -3}}, {{0}, {1}}, {{1, 0}}}], 0.1, Method -> "ZeroOrderHold"]
Out[9]= StateSpaceModel[{{{0.990944, 0.0861067}, {-0.172213, 0.732624}}, {{0.00452796}, {0.0861067}}, {{1, 0}}, {{0}}}, SamplingPeriod -> 0.1]
```

## Implementation notes

**Algorithm.** `builtin_to_discrete_time_model` extracts `Method` with `options_extract` (default `Automatic`) and the variable (default `\[FormalZ]`). It first tries `num_to_discrete`, the machine fast path: for `"BilinearTransform"` (or `{"BilinearTransform", "CriticalFrequency" -> w}`), a numeric `tau > 0` and a continuous-time machine SISO model readable by `num_model`, it roots the factors (`num_zpk`) and calls `sig_bilinear_zpk`, a port of scipy `bilinear_zpk`: each root maps to `(2 fs + r)/(2 fs - r)`, the zeros at infinity go to `z = -1`, and the gain is multiplied by `Product[2 fs - z]/Product[2 fs - p]`. Prewarping is the same map at `2 fs = w / tan(w tau/2)`. `zpk_model_expr` writes the answer back in factored form (`roots_product_expr`: real linear factors, conjugate pairs as real quadratics, equal factors as one `Power`), so an 8-fold zero is `(1.0 + z)^8` exactly. Everything else goes to ``SignalLTI`ToDiscrete``: the bilinear and rectangular rules substitute `s -> (2/tau)(z - 1)/(z + 1)`, `(z - 1)/tau` or `(z - 1)/(tau z)` and re-normalise with `Together`; the hold and impulse methods realise the model (`SSFromTF`), discretise the matrices by Van Loan's block matrix exponentials (`ToDiscreteSS`) and convert back; `"ZeroPoleMapping"` maps every pole and zero by `E^(r tau)`, sends `np - nz - 1` zeros at infinity to `-1` and matches the gain at `s = 0`. A `StateSpaceModel` stays in state space under the hold methods and is re-realised otherwise.

**Data structures.** The machine path uses a `SigZPK` (interleaved complex zero and pole arrays, real gain) transformed in place; the package path works on `Expr` rational functions and matrices.

**Complexity / limits.** Machine bilinear: `O(n)` after rooting the factors (closed form at degrees 1 and 2). Package: substitution plus `Together` is polynomial in the degree; the hold methods cost one `MatrixExp` of a `2n`/`3n` block. A model that is already discrete or an unknown method leaves the call unevaluated; a machine model with options other than `SamplingPeriod` takes the package path. Exact input gives exact output (`E^(1/10)` and the like); symbolic `tau` is accepted by the substitution rules.

**Attributes:** `Protected`.

## References

- A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010), ch. 7 (impulse invariance and the bilinear transformation).
- G. F. Franklin, J. D. Powell and M. L. Workman, *Digital Control of Dynamic Systems*, 3rd ed. (Addison-Wesley, 1998) (zero-order hold, triangle hold and pole-zero mapping equivalents).
- C. F. Van Loan, *Computing integrals involving the matrix exponential*, IEEE Trans. Automat. Control **23** (1978) 395-404.
- Source: [`src/signal/lti.c`](https://github.com/stblake/mathilda/blob/main/src/signal/lti.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_iirdesign.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_iirdesign.c)
- Tests: [`tests/test_signal_lti.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_lti.c)

## Notes & additional examples

### Notes

- `ToDiscreteTimeModel[sys, tau, z]` returns a model with `SamplingPeriod ->
  tau` in the variable `z` (default `\[FormalZ]`). Methods:
  `"BilinearTransform"` (default; `{"BilinearTransform", "CriticalFrequency" ->
  w}` prewarps so the responses agree exactly at `w`), `"ZeroOrderHold"`,
  `"FirstOrderHold"`, `"ImpulseInvariant"`, `"ForwardRectangularRule"`,
  `"BackwardRectangularRule"`, `"ZeroPoleMapping"` (`z = E^(s tau)` for every
  pole and zero, excess zeros at infinity to `z = -1`, gain matched at DC).
- Two paths. Exact and symbolic models (and every non-bilinear method) go
  through the package `SignalLTI.m`, by substitution or block matrix
  exponentials, with exact results. A SISO transfer function with machine
  coefficients under the bilinear rule is transformed in zero-pole-gain
  arithmetic in C, as scipy `bilinear_zpk`, and answered in factored form.
- scipy counterparts: `cont2discrete` (`'bilinear'`, `'zoh'`, `'foh'`,
  `'impulse'`, `'euler'`, `'backward_diff'`), `bilinear`, `bilinear_zpk`; MATLAB
  `c2d`.
- A model that is already discrete-time stays unevaluated.
