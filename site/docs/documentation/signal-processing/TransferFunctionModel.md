# TransferFunctionModel

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`TransferFunctionModel[expr, s]`**

represents the transfer function expr of the complex variable s (a rational expression or a matrix of them); TransferFunctionModel\[{num, den}, s\] the matrix num/den; TransferFunctionModel\[{z, p, k}, s, "ZeroPoleGain"\] zeros, poles and gains; TransferFunctionModel\[ssm\] the transfer function of a StateSpaceModel. SamplingPeriod -\> tau makes it a discrete-time model; tfm\[x\] evaluates it at x.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

A rational function is put in the normal form {{{num}}, den}

```mathematica
In[1]:= TransferFunctionModel[(s + 2)/(s^2 + 3 s + 1), s]
Out[1]= TransferFunctionModel[{{{2 + s}}, 1 + 3 s + s^2}, s]
```

A matrix of transfer functions shares one common denominator

```mathematica
In[2]:= TransferFunctionModel[{{1/(s + 1), 1/(s + 2)}}, s]
Out[2]= TransferFunctionModel[{{{2 + s, 1 + s}}, (1 + s) (2 + s)}, s]
```

Symbolic coefficients are allowed

```mathematica
In[3]:= TransferFunctionModel[a/(s + b), s]
Out[3]= TransferFunctionModel[{{{a}}, b + s}, s]
```

A model to reuse below

```mathematica
In[4]:= tf = TransferFunctionModel[(s + 2)/(s^2 + 3 s + 1), s];
```

Applying a model gives its transfer-function matrix at a point, exactly for exact input

```mathematica
In[5]:= {tf[0], tf[I]}
Out[5]= {{{2}}, {{1/3 - 2/3*I}}}
```

The zero-pole-gain form is kept as given; applied to s it is the rational function

```mathematica
In[6]:= TransferFunctionModel[{{{{-1}}}, {{{-2, -3}}}, {{4}}}, s, "ZeroPoleGain"][s]
Out[6]= {{(4 (1 + s))/((2 + s) (3 + s))}}
```

A sampling period makes the model discrete-time

```mathematica
In[7]:= TransferFunctionModel[1/(z - 1/2), z, SamplingPeriod -> 1]
Out[7]= TransferFunctionModel[{{{2}}, -1 + 2 z}, z, SamplingPeriod -> 1]
```

The transfer function c (s I - a)^-1 b + d of a state-space model, in the formal variable

```mathematica
In[8]:= TransferFunctionModel[StateSpaceModel[{{{0, 1}, {-1, -3}}, {{0}, {1}}, {{2, 1}}}]] /. \[FormalS] -> s
Out[8]= TransferFunctionModel[{{{2 + s}}, 1 + 3 s + s^2}, s]
```

A partial-fraction expansion back to a model, as scipy invres

```mathematica
In[9]:= TransferFunctionModel[{"Residues", {1, 2}, {-1, -2}, {}}, s]
Out[9]= TransferFunctionModel[{{{4 + 3 s}}, 2 + 3 s + s^2}, s]
```

A cascade of biquads multiplied out into one model; sections are machine numbers

```mathematica
In[10]:= TransferFunctionModel[SecondOrderSections[{{1, 2, 1, 1, -1/2, 1/4}}, SamplingPeriod -> 1]] /. \[FormalZ] -> z
Out[10]= TransferFunctionModel[{{{1.0 + 2.0 z + 1.0 z^2}}, 0.25 - 0.5 z + 1.0 z^2}, z, SamplingPeriod -> 1]
```

## Implementation notes

**Algorithm.** `builtin_transfer_function_model` is a normaliser, not an evaluator. A model already in normal form (`tf_is_normal`: `{num matrix, den}`, or any form tagged `"ZeroPoleGain"`) returns `NULL` and stays as an inert container. Otherwise it loads the package `SignalLTI.m` on first use (`lti_ensure` through the `MthLazyLoad` latch, with messages suppressed) and calls ``SignalLTI`TFNormal`` via `lti_call`, which maps a `$Failed` answer to "leave unevaluated". `TFNormal` runs `toPair`: `Together` on every entry, the common denominator (the shared one, else `PolynomialLCM` of all of them), and numerators `Expand[Cancel[entry den]]`. The `{"Residues", r, p, k}` form rebuilds the sum of partial fractions as scipy `invres` / `invresz` (consecutive poles within `10^-3` take increasing powers; a discrete model expands in `1/(1 - p z^-1)`), and a `StateSpaceModel` goes through ``SignalLTI`TFFromSS`` (`c . Inverse[v I - a] . b + d` in `\[FormalS]` or `\[FormalZ]`). `TransferFunctionModel[sos]` is handled in C by `sig_sos_to_tf`, the evaluated product of the sections' quadratics in `\[FormalZ]`. Application `tfm[x]` is a rule `TransferFunctionModel[a__][x_] := ...` installed by `sig_lti_init`; it calls ``SignalLTI`ApplyModel``, which substitutes into ``SignalLTI`RationalForm`` and applies `Together`. A SISO transfer function with machine coefficients is instead read in C by `num_model`: the numerator and the denominator are parsed by `factors_of` as products `c * Product[f_i^m_i]` of polynomial factors (`cpoly_from` accepts numbers, the variable, `Plus`, `Times` and nonnegative integer `Power`), so a design head's factored output is never expanded; a `"ZeroPoleGain"` model is read straight from its lists by `num_list`. That reader is what `FrequencyResponse`, `GroupDelay`, `OutputResponse`, `RecurrenceFilter`, `ZeroPoleGain`, the poles and zeros, the bilinear `ToDiscreteTimeModel` and `ToSecondOrderSections` consume first.

**Data structures.** The model is an ordinary `Expr` tree. The C reader holds each factor as a `CPoly` (ascending interleaved `(re, im)` doubles) in a `Factors` list with multiplicities and a complex constant, inside a `NumModel` that also carries the sampling period (`model_tau`) or the zero-pole-gain arrays.

**Complexity / limits.** Normalisation costs one `Together`/`PolynomialLCM`/`Cancel` pass per entry, symbolic and polynomial in the degrees; `TFFromSS` inverts an `n x n` symbolic matrix. The C reader is linear in the size of the expression plus the factor multiplications (degree at most 256 per power). Models are containers: no head evaluates them numerically unless asked, and symbolic coefficients are carried through every package operation.

**Attributes:** `Protected`.

## References

- A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010), ch. 3 (rational z-transforms, partial-fraction expansion) and ch. 6 (cascade structures).
- T. Kailath, *Linear Systems* (Prentice-Hall, 1980) (realisations of transfer functions; the controllable canonical form).
- Source: [`src/signal/lti.c`](https://github.com/stblake/mathilda/blob/main/src/signal/lti.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_iirdesign.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_iirdesign.c)
- Tests: [`tests/test_signal_lti.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_lti.c)
- Tests: [`tests/test_signal_sysid.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_sysid.c)

## Notes & additional examples

### Notes

- Normal form: `TransferFunctionModel[{num, den}, v, opts]` with `num` a matrix of
  polynomials in `v` and `den` their common denominator (the LCM of the entry
  denominators). Rational input, a matrix of rational functions, a state-space
  model, `{"Residues", r, p, k}` and `SecondOrderSections` are all brought to it;
  `TransferFunctionModel[{z, p, k}, v, "ZeroPoleGain"]` (each of `z`, `p`, `k` a
  matrix: `{{{zeros}}}`, `{{{poles}}}`, `{{gain}}` for SISO) is kept as given.
- `SamplingPeriod -> tau` marks a discrete-time model; absent or `None` is
  continuous time. Models converted from state space or sections use the formal
  variables `\[FormalS]` / `\[FormalZ]`.
- Coefficients may be exact, symbolic or machine numbers. Exact and symbolic
  models are handled by the package `SignalLTI.m` and give exact answers; a SISO
  model with machine coefficients is read in C factor by factor, so a design's
  factored form is never expanded.
- scipy counterparts: `lti`/`dlti` (and `TransferFunction`, `ZerosPolesGain`),
  `invres`/`invresz`; MATLAB `tf`, `zpk`.
- The model is a container: it never evaluates numerically on its own. The
  numeric heads (`FrequencyResponse`, `GroupDelay`, `OutputResponse`,
  `RecurrenceFilter`) need a SISO model with numeric coefficients.
