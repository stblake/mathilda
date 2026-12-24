### Worked examples

```mathematica
In[1]:= ToContinuousTimeModel[TransferFunctionModel[1/(z - 1/2), z, SamplingPeriod -> 1], s]  (* the inverse bilinear rule, z -> (1 + s tau/2)/(1 - s tau/2) *)
```

```mathematica
In[1]:= ToContinuousTimeModel[ToDiscreteTimeModel[TransferFunctionModel[1/(s + 1), s], 1/10, z], s]  (* a bilinear round trip returns the starting model exactly *)
```

```mathematica
In[1]:= ToContinuousTimeModel[TransferFunctionModel[1/(z - 1/2), z, SamplingPeriod -> 1], s, Method -> "BackwardRectangularRule"]  (* the inverse of the backward rule, z -> 1/(1 - s tau) *)
```

```mathematica
In[1]:= ToContinuousTimeModel[ToDiscreteTimeModel[TransferFunctionModel[1/(s + 1), s], 1/10, z, Method -> "ForwardRectangularRule"], s, Method -> "ForwardRectangularRule"]  (* the forward rule round trip *)
```

```mathematica
In[1]:= ToContinuousTimeModel[TransferFunctionModel[1/(z - 0.5), z, SamplingPeriod -> 0.1], s]  (* a machine model with sampling period 0.1 *)
```

```mathematica
In[1]:= ToContinuousTimeModel[StateSpaceModel[{{{1/2}}, {{1}}, {{1}}, {{0}}}, SamplingPeriod -> 1], s]  (* a state-space model comes back realised in state space *)
```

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
