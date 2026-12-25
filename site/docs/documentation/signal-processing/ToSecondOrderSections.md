# ToSecondOrderSections

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ToSecondOrderSections[sys]`**

gives a discrete-time single-input single-output model as SecondOrderSections, pairing poles and zeros as scipy's zpk2sos.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

A digital Butterworth design, in factored form

```mathematica
In[1]:= d = ToDiscreteTimeModel[ButterworthFilterModel[{4, 0.6}, s], 1, z, Method -> {"BilinearTransform", "CriticalFrequency" -> 0.6}];
```

Paired into two biquads; the gain goes to the first section

```mathematica
In[2]:= sos = ToSecondOrderSections[d]
Out[2]= SecondOrderSections[{{0.00412163, 0.00824325, 0.00412163, 1.0, -1.08478, 0.314353}, {1.0, 2.0, 1.0, 1.0, -1.35737, 0.64463}}, SamplingPeriod -> 1]
```

Every numerator of an order-8 design is exactly (1, 2, 1): the 8-fold zero at -1 is read from the factors, never re-rooted

```mathematica
In[3]:= ToSecondOrderSections[ToDiscreteTimeModel[ButterworthFilterModel[8, s], 1., z]][[1, All, 1 ;; 3]]
Out[3]= {{0.000322421, 0.000644841, 0.000322421}, {1.0, 2.0, 1.0}, {1.0, 2.0, 1.0}, {1.0, 2.0, 1.0}}
```

An exact model

```mathematica
In[4]:= ToSecondOrderSections[TransferFunctionModel[(z + 1)^2/(z^2 - z/2 + 1/4), z, SamplingPeriod -> 1]]
Out[4]= SecondOrderSections[{{1.0, 2.0, 1.0, 1.0, -0.5, 0.25}}, SamplingPeriod -> 1]
```

A first-order model is padded to one section

```mathematica
In[5]:= ToSecondOrderSections[TransferFunctionModel[1/(z - 1/2), z, SamplingPeriod -> 1]]
Out[5]= SecondOrderSections[{{1.0, 0.0, 0.0, 1.0, -0.5, 0.0}}, SamplingPeriod -> 1]
```

A short test signal

```mathematica
In[6]:= x = Table[Sin[0.2 k] + Sin[2.5 k], {k, 0, 31}];
```

The cascade filters as the model does

```mathematica
In[7]:= Max[Abs[RecurrenceFilter[sos, x] - RecurrenceFilter[d, x]]] < 10^-12
Out[7]= True
```

Unit DC gain, -3 dB at 0.6 rad/sample

```mathematica
In[8]:= Round[Abs[FrequencyResponse[sos, {0., 0.6, 2.5}]], 0.0001]
Out[8]= {1.0, 0.7071, 0.0001}
```

## Implementation notes

**Algorithm.** `builtin_to_second_order_sections` returns a `SecondOrderSections` argument unchanged. For a discrete-time machine SISO model readable by the C factor reader it calls `sig_lti_num_sos`: the zeros and poles come factor by factor from `num_zpk` (so a factored `(1 + z)^8` gives eight exact `-1` zeros) and go straight to `sig_zpk2sos`. Any other discrete model takes `sig_lti_coefficients` (the package's coefficients for exact models), strips leading zero numerator coefficients, roots both polynomials with `sig_poly_roots` (balanced companion-matrix eigenvalues, as scipy `tf2zpk`) and sets `k = b0/a0`. `sig_zpk2sos` is scipy `zpk2sos` with `pairing='nearest'`: both root sets are padded with zeros at the origin to an even count, split by `cplxreal` into conjugate pairs and reals (tolerance `100 eps`), and sections are filled from the last to the first: each takes the remaining pole closest to the unit circle (`idx_worst`), pairs it with its conjugate or the next real pole, and takes the nearest zero (pair) by scipy's rules for real and complex cases (`nearest`); `single_sos` multiplies out each biquad. The gain multiplies the first section's numerator.

**Data structures.** Interleaved complex root lists (`CxList`) consumed as sections are formed; the result is an `nsec x 6` `double` matrix, emitted packed by `sig_emit` with `SamplingPeriod -> tau`.

**Complexity / limits.** `O(n^2)` pairing for order `n` (each section scans the remaining roots), plus the root finding (`O(n)` closed form per factor on the factored path, `O(n^3)` companion eigenvalues otherwise). Continuous-time and symbolic models stay unevaluated; an unpairable complex root set or a complex gain declines.

**Attributes:** `Protected`.

## References

- A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010), ch. 6 (cascade structures and pole-zero pairing).
- A. Edelman and H. Murakami, *Polynomial roots from companion matrix eigenvalues*, Math. Comp. **64** (1995) 763-776.
- Source: [`src/signal/iirdesign.c`](https://github.com/stblake/mathilda/blob/main/src/signal/iirdesign.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_iirdesign.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_iirdesign.c)
- Tests: [`tests/test_signal_lti.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_lti.c)

## Notes & additional examples

### Notes

- `ToSecondOrderSections[sys]` converts a discrete-time single-input
  single-output model to `SecondOrderSections[m, SamplingPeriod -> tau]`,
  pairing poles and zeros as scipy `zpk2sos` with `pairing='nearest'`: poles
  nearest the unit circle are paired first with their nearest zeros, and
  sections are ordered with those poles last.
- A machine model is rooted factor by factor (as the design heads and the
  bilinear `ToDiscreteTimeModel` write it, or directly from a `"ZeroPoleGain"`
  model), so repeated zeros stay exact. Other models take the coefficients,
  root them by companion-matrix eigenvalues (scipy `tf2zpk`), then pair.
- Continuous-time and symbolic models stay unevaluated; a `SecondOrderSections`
  argument is returned unchanged.
- scipy counterparts: `zpk2sos`, `tf2sos`, and `output='sos'` of the design
  functions; MATLAB `zp2sos`, `tf2sos`.
