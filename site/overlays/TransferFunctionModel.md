### Worked examples

```mathematica
In[1]:= TransferFunctionModel[(s + 2)/(s^2 + 3 s + 1), s]  (* a rational function is put in the normal form {{{num}}, den} *)
```

```mathematica
In[1]:= TransferFunctionModel[{{1/(s + 1), 1/(s + 2)}}, s]  (* a matrix of transfer functions shares one common denominator *)
```

```mathematica
In[1]:= TransferFunctionModel[a/(s + b), s]  (* symbolic coefficients are allowed *)
```

```mathematica
In[1]:= tf = TransferFunctionModel[(s + 2)/(s^2 + 3 s + 1), s];  (* a model to reuse below *)
```

```mathematica
In[1]:= {tf[0], tf[I]}  (* applying a model gives its transfer-function matrix at a point, exactly for exact input *)
```

```mathematica
In[1]:= TransferFunctionModel[{{{{-1}}}, {{{-2, -3}}}, {{4}}}, s, "ZeroPoleGain"][s]  (* the zero-pole-gain form is kept as given; applied to s it is the rational function *)
```

```mathematica
In[1]:= TransferFunctionModel[1/(z - 1/2), z, SamplingPeriod -> 1]  (* a sampling period makes the model discrete-time *)
```

```mathematica
In[1]:= TransferFunctionModel[StateSpaceModel[{{{0, 1}, {-1, -3}}, {{0}, {1}}, {{2, 1}}}]] /. \[FormalS] -> s  (* the transfer function c (s I - a)^-1 b + d of a state-space model, in the formal variable *)
```

```mathematica
In[1]:= TransferFunctionModel[{"Residues", {1, 2}, {-1, -2}, {}}, s]  (* a partial-fraction expansion back to a model, as scipy invres *)
```

```mathematica
In[1]:= TransferFunctionModel[SecondOrderSections[{{1, 2, 1, 1, -1/2, 1/4}}, SamplingPeriod -> 1]] /. \[FormalZ] -> z  (* a cascade of biquads multiplied out into one model; sections are machine numbers *)
```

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
