# ToContinuousTimeModel

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ToContinuousTimeModel[sys, s]`**

gives the continuous-time model a discrete-time model sys approximates, by inverting "BilinearTransform" (default), "ForwardRectangularRule" or "BackwardRectangularRule".

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

The inverse bilinear rule, z -> (1 + s tau/2)/(1 - s tau/2)

```mathematica
In[1]:= ToContinuousTimeModel[TransferFunctionModel[1/(z - 1/2), z, SamplingPeriod -> 1], s]
Out[1]= TransferFunctionModel[{{{4 - 2 s}}, 2 + 3 s}, s]
```

A bilinear round trip returns the starting model exactly

```mathematica
In[2]:= ToContinuousTimeModel[ToDiscreteTimeModel[TransferFunctionModel[1/(s + 1), s], 1/10, z], s]
Out[2]= TransferFunctionModel[{{{1}}, 1 + s}, s]
```

The inverse of the backward rule, z -> 1/(1 - s tau)

```mathematica
In[3]:= ToContinuousTimeModel[TransferFunctionModel[1/(z - 1/2), z, SamplingPeriod -> 1], s, Method -> "BackwardRectangularRule"]
Out[3]= TransferFunctionModel[{{{2 - 2 s}}, 1 + s}, s]
```

The forward rule round trip

```mathematica
In[4]:= ToContinuousTimeModel[ToDiscreteTimeModel[TransferFunctionModel[1/(s + 1), s], 1/10, z, Method -> "ForwardRectangularRule"], s, Method -> "ForwardRectangularRule"]
Out[4]= TransferFunctionModel[{{{1}}, 1 + s}, s]
```

A machine model with sampling period 0.1

```mathematica
In[5]:= ToContinuousTimeModel[TransferFunctionModel[1/(z - 0.5), z, SamplingPeriod -> 0.1], s]
Out[5]= TransferFunctionModel[{{{13.3333 - 0.666667 s}}, 6.66667 + s}, s]
```

A state-space model comes back realised in state space

```mathematica
In[6]:= ToContinuousTimeModel[StateSpaceModel[{{{1/2}}, {{1}}, {{1}}, {{0}}}, SamplingPeriod -> 1], s]
Out[6]= StateSpaceModel[{{{-2/3}}, {{1}}, {{16/9}}, {{-2/3}}}]
```

## Implementation notes

**Algorithm.** `builtin_to_continuous_time_model` extracts `Method` (default `Automatic`, meaning `"BilinearTransform"`) and the variable (default `\[FormalS]`) and calls ``SignalLTI`ToContinuous``. That reads the sampling period from the model's options (failing for a continuous model), substitutes `z -> (1 + s tau/2)/(1 - s tau/2)` (bilinear), `1 + s tau` (forward rectangular) or `1/(1 - s tau)` (backward rectangular) into ``SignalLTI`RationalForm``, applies `Together` to each entry and re-normalises with `toPair`, dropping `SamplingPeriod`. A `StateSpaceModel` is converted with `TFFromSS`, mapped, and realised again with `SSFromTF` (controllable canonical form).

**Data structures.** `Expr` rational functions and matrices only; there is no C-side numeric path.

**Complexity / limits.** Polynomial in the model degree (one substitution and `Together` per entry). Only the three rational rules are invertible; the hold and impulse-invariant discretisations, and an already continuous model, leave the call unevaluated. Exact and symbolic coefficients give exact results.

**Attributes:** `Protected`.

## References

- A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010), ch. 7 (the bilinear transformation).
- Source: [`src/signal/lti.c`](https://github.com/stblake/mathilda/blob/main/src/signal/lti.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_lti.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_lti.c)

## Notes & additional examples

### Notes

- `ToContinuousTimeModel[sys, s]` (variable default `\[FormalS]`) drops the
  `SamplingPeriod` and inverts one of three rules: `"BilinearTransform"`
  (default), `"ForwardRectangularRule"` or `"BackwardRectangularRule"`. The hold
  and impulse-invariant discretisations have no rational inverse and are not
  offered.
- The substitution runs in the package `SignalLTI.m` on the rational form, so
  exact models give exact answers; a state-space model goes through its
  transfer function and is realised again in controllable canonical form.
- MATLAB counterpart: `d2c` (`'tustin'`); scipy has no direct inverse.
- A model that is already continuous-time stays unevaluated.
