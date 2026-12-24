### Worked examples

```mathematica
In[1]:= ToDiscreteTimeModel[TransferFunctionModel[1/(s + 1), s], 1/10, z]  (* the default bilinear transform, s -> (2/tau) (z - 1)/(z + 1), exact for an exact model *)
```

```mathematica
In[1]:= ToDiscreteTimeModel[TransferFunctionModel[1/(s + 1), s], tau, z]  (* a symbolic sampling period *)
```

```mathematica
In[1]:= ToDiscreteTimeModel[TransferFunctionModel[1/(s + 1), s], 1/10, z, Method -> "ZeroOrderHold"]  (* the zero-order hold: the pole maps to E^(-tau) *)
```

```mathematica
In[1]:= ToDiscreteTimeModel[TransferFunctionModel[1/(s + 1), s], 0.1, z, Method -> "ImpulseInvariant"]  (* impulse invariance, scaled by tau as scipy and MATLAB impinvar *)
```

```mathematica
In[1]:= ToDiscreteTimeModel[TransferFunctionModel[1/(s + 1), s], 0.1, z, Method -> "FirstOrderHold"]  (* the triangle (first-order) hold *)
```

```mathematica
In[1]:= ToDiscreteTimeModel[TransferFunctionModel[1/(s + 1), s], 1/10, z, Method -> "ForwardRectangularRule"]  (* Euler's forward rule, s -> (z - 1)/tau *)
```

```mathematica
In[1]:= ToDiscreteTimeModel[ButterworthFilterModel[{2, 0.5}, s], 1, z, Method -> {"BilinearTransform", "CriticalFrequency" -> 0.5}]  (* prewarping keeps the -3 dB point at 0.5 rad/sample; a machine model is answered in factored form *)
```

```mathematica
In[1]:= TransferFunctionZeros[ToDiscreteTimeModel[ButterworthFilterModel[8, s], 1., z]]  (* the 8 zeros at infinity all land exactly on z = -1 *)
```

```mathematica
In[1]:= ToDiscreteTimeModel[StateSpaceModel[{{{0, 1}, {-2, -3}}, {{0}, {1}}, {{1, 0}}}], 0.1, Method -> "ZeroOrderHold"]  (* a state-space model under a hold method stays in state space *)
```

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
