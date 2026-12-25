# NotchFilterModel

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`NotchFilterModel[{w0, Q}]`**

gives the second-order digital notch filter at w0 radians per sample (0 \< w0 \< Pi) with quality factor Q (-3 dB bandwidth w0/Q), SamplingPeriod -\> 1 (iirnotch).

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

A second-order notch at 0.5 rad/sample with quality factor 5

```mathematica
In[1]:= NotchFilterModel[{0.5, 5}, z]
Out[1]= TransferFunctionModel[{{{0.952343 - 1.67152 z + 0.952343 z^2}}, {{0.904686 - 1.67152 z + 1.0 z^2}}}, z, SamplingPeriod -> 1]
```

Unit gain away from w0, zero at w0, -3 dB width w0/Q = 0.1

```mathematica
In[2]:= Round[Abs[FrequencyResponse[NotchFilterModel[{0.5, 5}, z], {0., 0.45, 0.5, 0.55, 3.}]], 0.0001]
Out[2]= {1.0, 0.7243, 0.0, 0.6918, 1.0}
```

The zero pair sits on the unit circle at angle w0

```mathematica
In[3]:= Abs[TransferFunctionZeros[NotchFilterModel[{0.5, 5}, z]]]
Out[3]= {{{1.0, 1.0}}}
```

A 60 Hz hum notch for data sampled at 1000 Hz: w0 = 2 Pi f0/fs

```mathematica
In[4]:= NotchFilterModel[{2 Pi 60/1000, 30}, z]
Out[4]= TransferFunctionModel[{{{0.993756 - 1.84794 z + 0.993756 z^2}}, {{0.987512 - 1.84794 z + 1.0 z^2}}}, z, SamplingPeriod -> 1]
```

A tone at w0 is removed once the transient has decayed

```mathematica
In[5]:= Max[Abs[Take[RecurrenceFilter[NotchFilterModel[{0.5, 5}, z], Table[Sin[0.5 k], {k, 0, 299}]], -50]]]
Out[5]= 3.4695*^-6
```

One biquad section

```mathematica
In[6]:= ToSecondOrderSections[NotchFilterModel[{0.5, 5}, z]]
Out[6]= SecondOrderSections[{{0.952343, -1.67152, 0.952343, 1.0, -1.67152, 0.904686}}, SamplingPeriod -> 1]
```

## Implementation notes

**Algorithm.** `notch_peak` reads `{w0, Q}` with `w0q` (`0 < w0 < Pi`, `Q > 0`; otherwise `::spec`) and evaluates scipy's `iirnotch` formulas at `w0` radians per sample: `beta = tan(w0/(2Q))`, `g = 1/(1 + beta)`, denominator `{1, -2 g cos w0, 2g - 1}` and numerator `g {1, -2 cos w0, 1}`, so the zeros are `E^(+-I w0)` on the unit circle. `zpoly_canon` builds each quadratic directly in the evaluator's canonical form (ascending powers, constant first, coefficient `1.0` kept) and stamps the `Plus`/`Times`/`Power` nodes as fixed points with `eval_mark_fixed_point` when the variable has no value, so neither this head nor the evaluator re-canonicalises them; `model_canon` wraps them as `TransferFunctionModel[{{`g {1, -2 cos w0, 1}`, so the zeros are `E^(+-I w0)` on the unit circle}, {{den}}}, z, SamplingPeriod -> 1]` (variable default `\[FormalZ]`).

**Data structures.** Two three-term coefficient arrays and the resulting `Expr`; no buffers.

**Complexity / limits.** Constant time, a few microseconds (the canonical construction avoids an evaluation pass that was most of the cost). Machine precision; `w0` outside `(0, Pi)` or `Q <= 0` issues `NotchFilterModel::spec` and stays unevaluated.

**Attributes:** `Protected`.

## References

- S. J. Orfanidis, *Introduction to Signal Processing* (Prentice-Hall, 1996).
- Source: [`src/signal/iirdesign.c`](https://github.com/stblake/mathilda/blob/main/src/signal/iirdesign.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_iirdesign.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_iirdesign.c)

## Notes & additional examples

### Notes

- `NotchFilterModel[{w0, Q}]` is scipy `iirnotch(w0/Pi, Q)`: `w0` in radians
  per sample (`0 < w0 < Pi`; scipy's normalised frequency times `Pi`), `Q > 0`,
  `-3 dB` bandwidth `w0/Q`. With a sample rate `fs`, a notch at `f0` Hz is
  `w0 = 2 Pi f0/fs`.
- The design: `beta = Tan[w0/(2 Q)]`, `g = 1/(1 + beta)`,
  `H(z) = g (z^2 - 2 Cos[w0] z + 1)/(z^2 - 2 g Cos[w0] z + (2 g - 1))`. The
  result is a `TransferFunctionModel` with `SamplingPeriod -> 1` in the variable
  given as second argument (default `\[FormalZ]`); its polynomials are built
  directly in canonical form, so construction costs microseconds.
- Use it with `RecurrenceFilter`, `ZeroPhaseFilter`, `FrequencyResponse`,
  `ToSecondOrderSections`. An invalid `{w0, Q}` issues
  `NotchFilterModel::spec`. MATLAB counterpart: `iirnotch`.
