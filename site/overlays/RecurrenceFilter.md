### Worked examples

```mathematica
In[1]:= RecurrenceFilter[{{1, -1/2}, {1}}, {1, 0, 0, 0, 0, 0}]  (* the impulse response of y[n] - y[n-1]/2 == x[n]; exact input answers machine reals *)
```

```mathematica
In[1]:= RecurrenceFilter[{{1}, {1, 1, 1}/3}, {3., 6., 9., 12., 15.}]  (* a denominator of length 1 is a pure FIR filter: a causal 3-point moving average from zero history *)
```

```mathematica
In[1]:= RecurrenceFilter[{{1, -1/2, 1/4}, {1}}, {1, 0, 0}, {10, 20}]  (* a third argument gives the past outputs {y[-1], y[-2]} *)
```

```mathematica
In[1]:= RecurrenceFilter[{{1, -1/2}, {1, 1}}, {1, 2, 3}, Padding -> "Periodic"]  (* the input history x[-1] comes from the periodic extension, so x[-1] = 3 *)
```

```mathematica
In[1]:= RecurrenceFilter[{{1}, {1, 1}}, {1, 2, 3, 4}, Padding -> None]  (* with no invented history the first q outputs are dropped *)
```

```mathematica
In[1]:= RecurrenceFilter[{{1, -0.5}, {1}}, {{1., 0.}, {0., 0.}}]  (* a matrix is filtered along both levels: a separable 2-D recursion *)
```

```mathematica
In[1]:= RecurrenceFilter[TransferFunctionModel[z/(z - 1/2), z, SamplingPeriod -> 1], {1, 0, 0, 0}]  (* a discrete-time TransferFunctionModel supplies the coefficient pair *)
```

```mathematica
In[1]:= Round[RecurrenceFilter[ToSecondOrderSections[ToDiscreteTimeModel[ButterworthFilterModel[{2, 1.}], 1, z]], N[UnitVector[6, 1]]], 0.0001]  (* second-order sections run as a cascade of biquads, like scipy's sosfilt *)
```

```mathematica
In[1]:= cf = Compile[{{v, _Real, 1}}, RecurrenceFilter[{{1, -0.5}, {1}}, v]]; cf[{1., 0., 0., 0.}]  (* the head lowers inside Compile with the same answer *)
```

### Notes

- The **denominator comes first**: `RecurrenceFilter[{α, β}, x]` is `scipy.signal.lfilter(β, α, x)`
  and MATLAB's `filter(β, α, x)`; the third argument `{y[-1], y[-2], …}` corresponds to
  `zi = lfiltic(β, α, yinit)`. Values past the filter order are ignored.
- Coefficients are normalised by `α0` (which must be nonzero) and run in transposed direct
  form II in scipy's operation order, so real results agree with scipy bit for bit.
- An array of any rank is filtered along **every** level in turn (unlike scipy, which takes one
  axis); `Map` over rows to filter channels independently. Besides a coefficient pair, the
  first argument may be a discrete-time `TransferFunctionModel`/`StateSpaceModel` or
  `SecondOrderSections` (which takes no `Padding`).
- Machine precision only: exact input is numericalised, a symbolic coefficient or sample
  leaves the call unevaluated, and complex coefficients, data, initial values or a complex
  `Padding` constant give a complex result.
- Surfaces: plain, packed and `NDArray` input (an `NDArray` in gives an `NDArray` out);
  the pair, initial-value and `Padding` forms all compile for rank-1 and rank-2 data.
- See also: `ZeroPhaseFilter`, `SymmetricRecurrenceFilter`, `ListConvolve`, `OutputResponse`.
