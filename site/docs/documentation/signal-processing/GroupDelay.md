# GroupDelay

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`GroupDelay[sys, {w1, w2, ...}]`**

gives the group delay -d arg H/dw of a single-input single-output system at the angular frequencies wi (in units of the sampling period's time unit); GroupDelay\[sys, n\] samples n frequencies on \[0, Pi/tau).

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

A continuous-time first-order lag has delay 1/(1 + w^2)

```mathematica
In[1]:= GroupDelay[TransferFunctionModel[1/(s + 1), s], {0, 1, 10}]
Out[1]= {1.0, 0.5, 0.00990099}
```

A pure three-sample delay

```mathematica
In[2]:= GroupDelay[TransferFunctionModel[1/z^3, z, SamplingPeriod -> 1], {0, 1, 2}]
Out[2]= {3.0, 3.0, 3.0}
```

A symmetric FIR filter has constant delay, here one sample; n samples [0, Pi/tau)

```mathematica
In[3]:= GroupDelay[TransferFunctionModel[(z^2 + z + 1)/(3 z^2), z, SamplingPeriod -> 1], 4]
Out[3]= {1.0, 1.0, 1.0, 1.0}
```

Delays are in time units: two samples at tau = 0.1 is 0.2

```mathematica
In[4]:= GroupDelay[TransferFunctionModel[1/(z - 0.5), z, SamplingPeriod -> 0.1], {0, 10}]
Out[4]= {0.2, 0.102839}
```

The Bessel design keeps its delay flat up to the cutoff, the Butterworth one does not

```mathematica
In[5]:= {GroupDelay[BesselFilterModel[4, s], {0., 1.}], GroupDelay[ButterworthFilterModel[4, s], {0., 1.}]}
Out[5]= {{2.11392, 2.07569}, {2.61313, 3.69552}}
```

An allpass filter: unit magnitude, frequency-dependent delay

```mathematica
In[6]:= ap = TransferFunctionModel[(z^2 + 2 z + 3)/(3 z^2 + 2 z + 1), z, SamplingPeriod -> 1];
```

Magnitude 1 everywhere, delay varying

```mathematica
In[7]:= {Abs[FrequencyResponse[ap, {0., 1., 2.}]], GroupDelay[ap, {0., 1., 2.}]}
Out[7]= {{1.0, 1.0, 1.0}, {0.666667, 1.00866, 3.70515}}
```

A digital design as biquad sections

```mathematica
In[8]:= sos = ToSecondOrderSections[ToDiscreteTimeModel[ButterworthFilterModel[{4, 0.6}, s], 1, z, Method -> {"BilinearTransform", "CriticalFrequency" -> 0.6}]];
```

Sections contribute additively, without expanding

```mathematica
In[9]:= Round[GroupDelay[sos, {0., 0.3, 0.6}], 0.0001]
Out[9]= {4.2238, 4.8923, 6.5449}
```

## Implementation notes

**Algorithm.** `freq_head` takes the model's coefficients once per call. A `SecondOrderSections` cascade is parsed by `sig_sos_parse` (rows normalised to `a0 = 1`; a missing sampling period counts as 1) and evaluated section by section, as scipy `sosfreqz`, without expansion. A model goes through `lti_coef`: first `num_coeffs`, which multiplies out the C reader's factor lists (or a zero-pole-gain model's roots, by `sig_poly_from_roots`) into real descending coefficients without the package; otherwise ``SignalLTI`Coefficients`` (numerator and denominator from `CoefficientList` of the `Together`ed entry, numericalised with `N`) and ``SignalLTI`IsDiscrete``. The frequencies come from `lti_freqs`: an integer `n` gives the scipy `freqz(worN=n)` grid `Pi k/(n tau)` (discrete models only); a list is read with `sig_buf_ingest(..., SIG_RANK1)`, so a packed list or `NDArray` is used in place. `lti_point` maps `w` to `I w` or to `E^(I w tau)`. The delay is analytic, not a phase difference: with `H = B/A`, `d/dw log H = (B'/B - A'/A) dz/dw`, and `-d arg H/dw` is minus its imaginary part. `poly_deriv` forms each section's `B'` and `A'` once per call; `log_deriv` evaluates `P'/P` by two Horner passes; the sections' terms are summed; for a discrete model the sum is multiplied by `dz/dw / I = tau z`, so the answer is in the sampling period's time unit.

**Data structures.** Coefficient arrays are plain `double` vectors (or the `n x 6` section matrix); the result is a `double` buffer, interleaved `(re, im)` for `FrequencyResponse`, real for `GroupDelay`, emitted by `sig_emit_vec` in the frequency argument's presentation (a packed list, an `NDArray` for an `NDArray`, a packed vector for an integer `n`). The heads are on the `AWARE` list in `src/pack.c`, and `Compile[]` lowers them through rows in `src/signal/signal_compile_rows.h` (dtype class `'R'`, shapes `ka`, `ki`: a literal model and a real/integer vector or an integer) that call this builtin on the register's buffer.

**Complexity / limits.** `O(n (deg b + deg a))` for `n` frequencies. Undefined at a zero of `H` on the unit circle or the imaginary axis (the quotient divides by zero there). Machine precision only; symbolic and MIMO models leave the call unevaluated.

**Attributes:** `Protected`.

## References

- A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010), ch. 5 (phase, group delay and their computation for rational systems).
- Source: [`src/signal/lti.c`](https://github.com/stblake/mathilda/blob/main/src/signal/lti.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_lti.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_lti.c)

## Notes & additional examples

### Notes

- `GroupDelay[sys, w]` is `-d arg H/d w`, for continuous-time models as well as
  discrete-time ones, in the time unit of the sampling period (samples when
  `tau = 1`). `GroupDelay[sys, n]` uses the grid `Pi k/(n tau)` of a
  discrete-time model.
- Computed analytically, not by differencing the phase: `d/dw log H = (B'/B -
  A'/A) dz/dw` with `dz/dw = I` or `I tau z`, the derivative polynomials formed
  once per call. At a zero of `H` on the evaluation contour the delay is
  undefined.
- The model must be SISO with numeric coefficients (or a `SecondOrderSections`
  cascade); a symbolic model leaves the call unevaluated. Packed and `NDArray`
  inputs are read from their buffers, and the head compiles for a literal model.
- scipy counterpart: `group_delay`; MATLAB
  `grpdelay`.
