### Worked examples

```mathematica
In[1]:= SecondOrderSections[{{1., 2., 1., 1., -0.5, 0.25}}, SamplingPeriod -> 1]  (* an inert container: one biquad (z^2 + 2 z + 1)/(z^2 - 0.5 z + 0.25) *)
```

```mathematica
In[1]:= RecurrenceFilter[SecondOrderSections[{{1., 0., 0., 1., -0.5, 0.}}, SamplingPeriod -> 1], {1, 0, 0, 0}]  (* filtering through the cascade, as scipy sosfilt *)
```

```mathematica
In[1]:= FrequencyResponse[SecondOrderSections[{{1., 2., 1., 1., 0., 0.}}, SamplingPeriod -> 1], {0., 1.}]  (* the response is the product of the sections' responses *)
```

```mathematica
In[1]:= sos = ToSecondOrderSections[ToDiscreteTimeModel[ButterworthFilterModel[{4, 0.6}, s], 1, z, Method -> {"BilinearTransform", "CriticalFrequency" -> 0.6}]]  (* a design converted to two sections *)
```

```mathematica
In[1]:= x = Table[Sin[0.2 k] + Sin[2.5 k], {k, 0, 63}];  (* a slow tone plus a fast one *)
```

```mathematica
In[1]:= Round[Take[ZeroPhaseFilter[sos, x], {30, 34}] - Take[Table[Sin[0.2 k], {k, 0, 63}], {30, 34}], 0.001]  (* zero-phase filtering through the sections, as scipy sosfiltfilt *)
```

```mathematica
In[1]:= Round[GroupDelay[sos, {0., 0.3, 0.6}], 0.0001]  (* the group delay, section by section *)
```

```mathematica
In[1]:= TransferFunctionModel[sos] /. \[FormalZ] -> z  (* the cascade as one transfer function, still factored *)
```

### Notes

- `SecondOrderSections[m, SamplingPeriod -> tau]` holds scipy's `sos` array:
  an `n x 6` matrix with rows `{b0, b1, b2, a0, a1, a2}`, the cascade
  `Product[(b0 z^2 + b1 z + b2)/(a0 z^2 + a1 z + a2)]`. A row with `a0 != 1` is
  normalised when read; a first-order section has `b2 = a2 = 0`.
- It has no evaluation rules of its own. `RecurrenceFilter` (`sosfilt`),
  `ZeroPhaseFilter` (`sosfiltfilt`, with `Padding` and `PaddingSize`),
  `FrequencyResponse` and `GroupDelay` (`sosfreqz`, section by section) and
  `TransferFunctionModel` accept it; `ToSecondOrderSections` produces it.
- Coefficients are machine reals, read from a packed buffer; complex data is
  filtered as its real and imaginary parts. A cascade of biquads keeps a
  high-order design well conditioned where the expanded polynomials lose digits.
- MATLAB counterpart: the `sos` matrix of `sosfilt`, `zp2sos`, `tf2sos`.
