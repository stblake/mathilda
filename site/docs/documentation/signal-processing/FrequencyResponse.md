# FrequencyResponse

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FrequencyResponse[sys, {w1, w2, ...}]`**

gives the frequency response of a single-input single-output system at the angular frequencies wi: H(I w) for a continuous-time model, H(E^(I w tau)) for a discrete-time one; FrequencyResponse\[sys, n\] samples n frequencies on \[0, Pi/tau) (freqz).

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

A continuous-time model is evaluated at s = I w

```mathematica
In[1]:= FrequencyResponse[TransferFunctionModel[1/(s + 1), s], {0, 1, 10}]
Out[1]= {1.0, 0.5 - 0.5*I, 0.00990099 - 0.0990099*I}
```

The magnitude: 1/Sqrt[2] at the corner frequency

```mathematica
In[2]:= Abs[FrequencyResponse[TransferFunctionModel[1/(s + 1), s], {0, 1, 10}]]
Out[2]= {1.0, 0.707107, 0.0995037}
```

In decibels: -3 dB at the cutoff and -80 dB a decade above it for order 4

```mathematica
In[3]:= 20 Log10[Abs[FrequencyResponse[ButterworthFilterModel[{4, 2.}, s], {2., 20.}]]]
Out[3]= {-3.0103, -80.0}
```

An integer n samples n frequencies on [0, Pi/tau), as scipy freqz(worN=n)

```mathematica
In[4]:= FrequencyResponse[TransferFunctionModel[(z + 1)/(2 z), z, SamplingPeriod -> 1], 4]
Out[4]= {1.0 + 0.0*I, 0.853553 - 0.353553*I, 0.5 - 0.5*I, 0.146447 - 0.353553*I}
```

A discrete-time model is evaluated at z = E^(I w tau): a notch at 0.5 rad/sample

```mathematica
In[5]:= Round[Abs[FrequencyResponse[NotchFilterModel[{0.5, 5}, z], {0., 0.45, 0.5, 0.55, 3.}]], 0.0001]
Out[5]= {1.0, 0.7243, 0.0, 0.6918, 1.0}
```

A digital Butterworth design as biquad sections

```mathematica
In[6]:= sos = ToSecondOrderSections[ToDiscreteTimeModel[ButterworthFilterModel[{4, 0.6}, s], 1, z, Method -> {"BilinearTransform", "CriticalFrequency" -> 0.6}]];
```

Sections are evaluated one by one and multiplied, as scipy sosfreqz

```mathematica
In[7]:= Round[Abs[FrequencyResponse[sos, {0., 0.6, 2.5}]], 0.0001]
Out[7]= {1.0, 0.7071, 0.0001}
```

An NDArray of frequencies gives an NDArray back

```mathematica
In[8]:= FrequencyResponse[TransferFunctionModel[1/(s + 1), s], NDArray[{0., 1., 10.}]]
Out[8]= NDArray[{1.0 + 0.0*I, 0.5 - 0.5*I, 0.00990099 - 0.0990099*I}]
```

With the model a literal, the call compiles

```mathematica
In[9]:= Compile[{{w, _Real, 1}}, Abs[FrequencyResponse[TransferFunctionModel[1/(s + 1), s], w]]][{0., 1., 10.}]
Out[9]= {1.0, 0.707107, 0.0995037}
```

## Implementation notes

**Algorithm.** `freq_head` takes the model's coefficients once per call. A `SecondOrderSections` cascade is parsed by `sig_sos_parse` (rows normalised to `a0 = 1`; a missing sampling period counts as 1) and evaluated section by section, as scipy `sosfreqz`, without expansion. A model goes through `lti_coef`: first `num_coeffs`, which multiplies out the C reader's factor lists (or a zero-pole-gain model's roots, by `sig_poly_from_roots`) into real descending coefficients without the package; otherwise ``SignalLTI`Coefficients`` (numerator and denominator from `CoefficientList` of the `Together`ed entry, numericalised with `N`) and ``SignalLTI`IsDiscrete``. The frequencies come from `lti_freqs`: an integer `n` gives the scipy `freqz(worN=n)` grid `Pi k/(n tau)` (discrete models only); a list is read with `sig_buf_ingest(..., SIG_RANK1)`, so a packed list or `NDArray` is used in place. `lti_point` maps `w` to `I w` or to `E^(I w tau)`. At each point `sig_poly_eval` evaluates numerator and denominator by Horner's rule in complex `double` arithmetic, `cdiv` divides them, and the section quotients are multiplied.

**Data structures.** Coefficient arrays are plain `double` vectors (or the `n x 6` section matrix); the result is a `double` buffer, interleaved `(re, im)` for `FrequencyResponse`, real for `GroupDelay`, emitted by `sig_emit_vec` in the frequency argument's presentation (a packed list, an `NDArray` for an `NDArray`, a packed vector for an integer `n`). The heads are on the `AWARE` list in `src/pack.c`, and `Compile[]` lowers them through rows in `src/signal/signal_compile_rows.h` (dtype class `'C'`, shapes `ka`, `ki`: a literal model and a real/integer vector or an integer) that call this builtin on the register's buffer.

**Complexity / limits.** `O(n (deg b + deg a))` for `n` frequencies, after `O(d^2)` to multiply out the factors. Machine precision only: exact coefficients are numericalised, while a symbolic, MIMO or complex-coefficient model and an integer `n` with a continuous-time model leave the call unevaluated.

**Attributes:** `Protected`.

## References

- A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010), ch. 5 (frequency response of rational system functions).
- Source: [`src/signal/lti.c`](https://github.com/stblake/mathilda/blob/main/src/signal/lti.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_iirdesign.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_iirdesign.c)
- Tests: [`tests/test_signal_lti.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_lti.c)

## Notes & additional examples

### Notes

- `FrequencyResponse[sys, {w1, w2, ...}]` is `H(I w)` for a continuous-time
  model and `H(E^(I w tau))` for a discrete-time one, `w` in radians per unit
  time (radians per sample when `tau = 1`). Values are complex; in a plain
  list an entry with zero imaginary part prints as a real.
- `FrequencyResponse[sys, n]` (discrete-time models only) uses the grid
  `w_k = Pi k/(n tau)`, `k = 0, ..., n - 1`.
- The model must be single-input single-output with numeric coefficients:
  exact coefficients are converted to machine numbers, and a symbolic or MIMO
  model leaves the call unevaluated. A `SecondOrderSections` cascade is
  evaluated section by section without expanding.
- Horner evaluation of numerator and denominator in complex `double`
  arithmetic, `O(n (deg b + deg a))`. Packed and `NDArray` frequency lists are
  read from their buffers; the head compiles in `Compile[]` for a literal model
  and a real or integer frequency vector (or an integer `n`).
- scipy counterparts: `freqs`, `freqz`, `sosfreqz`, `freqs_zpk`; MATLAB
  `freqs`, `freqz`.
