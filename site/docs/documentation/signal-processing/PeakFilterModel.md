# PeakFilterModel

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PeakFilterModel[{w0, Q}]`**

gives the second-order digital peak (resonator) filter at w0 radians per sample with quality factor Q, SamplingPeriod -\> 1 (iirpeak).

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

A second-order resonator at 0.5 rad/sample with quality factor 5

```mathematica
In[1]:= PeakFilterModel[{0.5, 5}, z]
Out[1]= TransferFunctionModel[{{{-0.0476569 + 0.0476569 z^2}}, {{0.904686 - 1.67152 z + 1.0 z^2}}}, z, SamplingPeriod -> 1]
```

Unit gain at w0, zero gain at DC and Nyquist

```mathematica
In[2]:= Round[Abs[FrequencyResponse[PeakFilterModel[{0.5, 5}, z], {0., 0.45, 0.5, 0.55, 3.}]], 0.0001]
Out[2]= {0.0, 0.6895, 1.0, 0.7221, 0.0038}
```

The peak and notch designs with the same w0 and Q are complementary: they sum to 1

```mathematica
In[3]:= Chop[FrequencyResponse[NotchFilterModel[{0.5, 5}, z], {0.3, 1.}] + FrequencyResponse[PeakFilterModel[{0.5, 5}, z], {0.3, 1.}]]
Out[3]= {1.0, 1.0}
```

Two tones

```mathematica
In[4]:= x = Table[Sin[0.1 k] + Sin[0.5 k], {k, 0, 399}];
```

A narrow peak keeps the tone at 0.5 and passes only about 3% of the other

```mathematica
In[5]:= Max[Abs[Take[RecurrenceFilter[PeakFilterModel[{0.5, 20}, z], x] - Table[Sin[0.5 k], {k, 0, 399}], -100]]]
Out[5]= 0.0305498
```

Zeros at z = 1 and z = -1

```mathematica
In[6]:= TransferFunctionZeros[PeakFilterModel[{0.5, 5}, z]]
Out[6]= {{{-1.0, 1.0}}}
```

## Implementation notes

**Algorithm.** `notch_peak` reads `{w0, Q}` with `w0q` (`0 < w0 < Pi`, `Q > 0`; otherwise `::spec`) and evaluates scipy's `iirpeak` formulas at `w0` radians per sample: `beta = tan(w0/(2Q))`, `g = 1/(1 + beta)`, denominator `{1, -2 g cos w0, 2g - 1}` and numerator `(1 - g) {1, 0, -1}`, zeros at `z = +-1`; the denominator is the notch's, so the two designs sum to 1. `zpoly_canon` builds each quadratic directly in the evaluator's canonical form (ascending powers, constant first, coefficient `1.0` kept) and stamps the `Plus`/`Times`/`Power` nodes as fixed points with `eval_mark_fixed_point` when the variable has no value, so neither this head nor the evaluator re-canonicalises them; `model_canon` wraps them as `TransferFunctionModel[{{`(1 - g) {1, 0, -1}`, zeros at `z = +-1`; the denominator is the notch's, so the two designs sum to 1}, {{den}}}, z, SamplingPeriod -> 1]` (variable default `\[FormalZ]`).

**Data structures.** Two three-term coefficient arrays and the resulting `Expr`; no buffers.

**Complexity / limits.** Constant time. Machine precision; an invalid `{w0, Q}` issues `PeakFilterModel::spec`.

**Attributes:** `Protected`.

## References

- S. J. Orfanidis, *Introduction to Signal Processing* (Prentice-Hall, 1996).
- Source: [`src/signal/iirdesign.c`](https://github.com/stblake/mathilda/blob/main/src/signal/iirdesign.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_iirdesign.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_iirdesign.c)

## Notes & additional examples

### Notes

- `PeakFilterModel[{w0, Q}]` is scipy `iirpeak(w0/Pi, Q)`: `w0` in radians per
  sample (`0 < w0 < Pi`), `-3 dB` bandwidth `w0/Q`.
- The design shares its denominator with `NotchFilterModel`:
  `H(z) = (1 - g) (z^2 - 1)/(z^2 - 2 g Cos[w0] z + (2 g - 1))`,
  `g = 1/(1 + Tan[w0/(2 Q)])`; the two are complementary.
- The result is a discrete-time `TransferFunctionModel` with `SamplingPeriod ->
  1`. MATLAB counterpart: `iirpeak`.
