# StateSpaceModel

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`StateSpaceModel[{a, b, c, d}]`**

represents the system x' = a.x + b.u, y = c.x + d.u (x\[k+1\] = a.x\[k\] + b.u\[k\] with SamplingPeriod -\> tau); StateSpaceModel\[tfm\] is the controllable realisation of a transfer function.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

The feedthrough matrix d defaults to zeros

```mathematica
In[1]:= StateSpaceModel[{{{0, 1}, {-2, -3}}, {{0}, {1}}, {{1, 0}}}]
Out[1]= StateSpaceModel[{{{0, 1}, {-2, -3}}, {{0}, {1}}, {{1, 0}}, {{0}}}]
```

The controllable canonical realisation of a transfer function

```mathematica
In[2]:= StateSpaceModel[TransferFunctionModel[(s + 2)/(s^2 + 3 s + 1), s]]
Out[2]= StateSpaceModel[{{{0, 1}, {-1, -3}}, {{0}, {1}}, {{2, 1}}, {{0}}}]
```

A proper but not strictly proper model gets a nonzero d

```mathematica
In[3]:= StateSpaceModel[TransferFunctionModel[(s^2 + 1)/(s^2 + 3 s + 1), s]]
Out[3]= StateSpaceModel[{{{0, 1}, {-1, -3}}, {{0}, {1}}, {{0, -3}}, {{1}}}]
```

A model to reuse below

```mathematica
In[4]:= ss = StateSpaceModel[{{{0, 1}, {-2, -3}}, {{0}, {1}}, {{1, 0}}}];
```

Applying the model gives c (s I - a)^-1 b + d

```mathematica
In[5]:= ss[s]
Out[5]= {{1/(2 + 3 s + s^2)}}
```

The poles are the eigenvalues of a

```mathematica
In[6]:= TransferFunctionPoles[ss]
Out[6]= {{{-2, -1}}}
```

Symbolic entries are allowed

```mathematica
In[7]:= StateSpaceModel[{{{-a}}, {{1}}, {{1}}}]
Out[7]= StateSpaceModel[{{{-a}}, {{1}}, {{1}}, {{0}}}]
```

A hold discretisation stays in state space

```mathematica
In[8]:= ToDiscreteTimeModel[ss, 0.1, Method -> "ZeroOrderHold"]
Out[8]= StateSpaceModel[{{{0.990944, 0.0861067}, {-0.172213, 0.732624}}, {{0.00452796}, {0.0861067}}, {{1, 0}}, {{0}}}, SamplingPeriod -> 0.1]
```

A discrete-time state-space model driven by a unit impulse

```mathematica
In[9]:= OutputResponse[StateSpaceModel[{{{1/2}}, {{1}}, {{1}}, {{0}}}, SamplingPeriod -> 1], {1, 0, 0, 0}]
Out[9]= {{0.0, 1.0, 0.5, 0.25}}
```

## Implementation notes

**Algorithm.** `builtin_state_space_model` leaves a four-matrix model `{a, b, c, d}` alone (normal form). A three-matrix model or a `TransferFunctionModel` goes to ``SignalLTI`SSNormal``: `{a, b, c}` gains a zero `d` of shape `Length[c] x Length[First[b]]`; a SISO transfer function is realised by `SSFromTF` in controllable canonical form. The denominator and numerator coefficient lists (`CoefficientList`, ascending) are divided by the leading denominator coefficient; the direct feedthrough is `d = nc[[k+1]]`, the strictly proper remainder `c = Take[nc - d dc, k]`; `a` is the companion matrix (shifted unit vectors with last row `-dc`) and `b = e_k`. The reverse direction, `TFFromSS`, forms `c . Inverse[v I - a] . b + d` with `Together` per entry, in `\[FormalS]` (continuous) or `\[FormalZ]` (with `SamplingPeriod`). Hold discretisations (`ToDiscreteSS`) work on the matrices: zero-order hold reads `ad`, `bd` from `MatrixExp` of the block matrix `{{a, b}, {0, 0}} tau`; first-order hold from a three-block exponential (`bd = g1 + ad.g2 - g2`, `dd = d + c.g2`); impulse invariance uses `ad = MatrixExp[a tau]`, `bd = ad.b tau`, `dd = c.b tau`, as scipy `cont2discrete`.

**Data structures.** Four `Expr` matrices plus the option rules; no C-side state.

**Complexity / limits.** Realisation is `O(k)` list work for degree `k`; `TFFromSS` is a symbolic `n x n` inverse; the hold methods cost one `MatrixExp` of a `2n`- or `3n`-sized block. An improper transfer function (numerator degree above the denominator's) has no state-space realisation and stays unevaluated; a MIMO transfer function is not realised.

**Attributes:** `Protected`.

## References

**See also:** [ZeroPoleGain](../../signal-processing/ZeroPoleGain/), [TransferFunctionPoles](../../signal-processing/TransferFunctionPoles/), [TransferFunctionZeros](../../signal-processing/TransferFunctionZeros/), [ToDiscreteTimeModel](../../signal-processing/ToDiscreteTimeModel/), [ToSecondOrderSections](../../signal-processing/ToSecondOrderSections/), [Solve](../../solutions-of-equations/Solve/)

- T. Kailath, *Linear Systems* (Prentice-Hall, 1980) (realisations of transfer functions; the controllable canonical form).
- C. F. Van Loan, *Computing integrals involving the matrix exponential*, IEEE Trans. Automat. Control **23** (1978) 395-404.
- Source: [`src/signal/lti.c`](https://github.com/stblake/mathilda/blob/main/src/signal/lti.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_lti.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_lti.c)

## Notes & additional examples

### Notes

- `StateSpaceModel[{a, b, c, d}]` is `x' = a.x + b.u`, `y = c.x + d.u`; with
  `SamplingPeriod -> tau` it is `x[k+1] = a.x[k] + b.u[k]`. Matrices are given
  as lists of rows, so a column `b` is `{{0}, {1}}`.
- `StateSpaceModel[tfm]` realises a SISO transfer function in controllable
  canonical (companion) form, normalised by the leading denominator
  coefficient; an improper model stays unevaluated.
- `TransferFunctionModel[ssm]`, `ssm[x]`, the poles and zeros, and the
  bilinear and rectangular discretisations go through the transfer function
  `c (v I - a)^-1 b + d`. `"ZeroOrderHold"`, `"FirstOrderHold"` and
  `"ImpulseInvariant"` act on the matrices directly and return a
  `StateSpaceModel`.
- scipy counterparts: `StateSpace`, `tf2ss`, `ss2tf`, `cont2discrete`; MATLAB
  `ss`.
