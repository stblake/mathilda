### Worked examples

```mathematica
In[1]:= OutputResponse[TransferFunctionModel[1/(z - 1/2), z, SamplingPeriod -> 1], {1, 0, 0, 0, 0}]  (* the impulse response of 1/(z - 1/2): one sample of delay, then halving *)
```

```mathematica
In[1]:= OutputResponse[TransferFunctionModel[z/(z - 1/2), z, SamplingPeriod -> 1], {1, 1, 1, 1, 1}]  (* a step response, rising towards the DC gain 2 *)
```

```mathematica
In[1]:= OutputResponse[StateSpaceModel[{{{1/2}}, {{1}}, {{1}}, {{0}}}, SamplingPeriod -> 1], {1, 0, 0, 0}]  (* a state-space model, started from rest *)
```

```mathematica
In[1]:= u = N[UnitStep[Range[0, 9] - 1]];  (* a packed delayed step *)
```

```mathematica
In[1]:= OutputResponse[TransferFunctionModel[0.5/(z - 0.5), z, SamplingPeriod -> 1], u]  (* a packed input is filtered on its buffer *)
```

```mathematica
In[1]:= OutputResponse[TransferFunctionModel[z/(z - 0.5), z, SamplingPeriod -> 1], {1, I, 0}]  (* a complex input sequence *)
```

```mathematica
In[1]:= m = NotchFilterModel[{0.5, 5}, z]; x = N[Table[Sin[0.5 k] + Sin[0.05 k], {k, 0, 9}]];  (* a notch design and a short signal *)
```

```mathematica
In[1]:= First[OutputResponse[m, x]] == RecurrenceFilter[m, x]  (* the same recursion RecurrenceFilter runs on a model *)
```

```mathematica
In[1]:= Compile[{{u, _Real, 1}}, OutputResponse[TransferFunctionModel[0.5/(z - 0.5), z, SamplingPeriod -> 1], u]][{1., 1., 1., 1.}]  (* with the model a literal, the call compiles *)
```

### Notes

- `OutputResponse[sys, u]` drives a single-input discrete-time model from zero
  initial state with the sequence `u` and returns `{{y1, y2, ...}}` (one row
  per output). The `k`-th output depends on inputs up to `k`, so a strictly
  proper model starts with a zero.
- The model's numerator and denominator (descending powers of `z`) are padded
  to one length and run through the direct-form-II-transposed recursion of
  `RecurrenceFilter` (scipy `lfilter`), in machine arithmetic.
- Continuous-time, symbolic and MIMO models leave the call unevaluated:
  discretise first with `ToDiscreteTimeModel`.
- scipy counterpart: `dlsim` (and `dlti.output`); MATLAB `lsim` on a
  discrete-time model.
