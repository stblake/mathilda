# ZeroPhaseFilter

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ZeroPhaseFilter[{alpha, beta}, x]`**

filters x forward and then backward with the recurrence filter {alpha, beta}, giving zero phase and the squared magnitude response (scipy.signal.filtfilt, MATLAB filtfilt). Options: Padding -\> "Odd" (default), "Reflected", "Fixed" or None for the end extension; PaddingSize -\> n (default 3 Max\[Length\[alpha\], Length\[beta\]\]); Method -\> "Gustafsson" for Gustafsson's optimal initial conditions, with ImpulseResponseLength -\> n. A matrix is time x channels. Machine precision.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

A unit impulse at the centre of 21 samples

```mathematica
In[1]:= imp = N[UnitVector[21, 11]];
```

The forward-backward response is symmetric about the impulse: zero phase

```mathematica
In[2]:= Round[ZeroPhaseFilter[{{1, -0.5}, {0.5}}, imp][[8 ;; 14]], 0.0001]
Out[2]= {0.0417, 0.0833, 0.1667, 0.3333, 0.1667, 0.0833, 0.0417}
```

One causal pass of the same filter lags behind the impulse

```mathematica
In[3]:= Round[RecurrenceFilter[{{1, -0.5}, {0.5}}, imp][[8 ;; 14]], 0.0001]
Out[3]= {0.0, 0.0, 0.0, 0.5, 0.25, 0.125, 0.0625}
```

Steady-state initial conditions pass a constant unchanged, ends included

```mathematica
In[4]:= ZeroPhaseFilter[{{1, -0.5}, {0.5}}, {1., 1., 1., 1., 1., 1., 1., 1.}]
Out[4]= {1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0}
```

The default odd extension 2 x[0] - x[k] nearly preserves a ramp

```mathematica
In[5]:= ZeroPhaseFilter[{{1, -0.5}, {0.5}}, Range[8.]]
Out[5]= {1.01029, 2.00496, 3.00212, 4.00033, 4.9987, 5.99642, 6.99235, 7.98446}
```

A constant extension bends the ends towards the edge values

```mathematica
In[6]:= ZeroPhaseFilter[{{1, -0.5}, {0.5}}, Range[8.], Padding -> "Fixed"]
Out[6]= {1.66146, 2.32292, 3.14583, 4.04166, 4.95832, 5.85415, 6.67704, 7.33846}
```

The initial conditions of Gustafsson's method instead of padding

```mathematica
In[7]:= ZeroPhaseFilter[{{1, -0.5}, {0.5}}, Range[8.], Method -> "Gustafsson"]
Out[7]= {1.98833, 2.48249, 3.2179, 4.06226, 4.93774, 5.7821, 6.51751, 7.01167}
```

A sine with a Nyquist-rate disturbance, and a Butterworth design as sections

```mathematica
In[8]:= sig = N[Sin[2 Pi Range[0, 63]/32] + 0.3 (-1)^Range[0, 63]]; sos = ToSecondOrderSections[ToDiscreteTimeModel[ButterworthFilterModel[{4, 1.}], 1, z]];
```

Zero phase recovers the sine; one causal pass is off by its phase lag

```mathematica
In[9]:= {Max[Abs[ZeroPhaseFilter[sos, sig] - N[Sin[2 Pi Range[0, 63]/32]]][[10 ;; 54]]], Max[Abs[RecurrenceFilter[sos, sig] - N[Sin[2 Pi Range[0, 63]/32]]][[10 ;; 54]]]}
Out[9]= {0.00548258, 0.511469}
```

## Algorithm

zerophasefilter.c — ZeroPhaseFilter[filt, x]: forward-backward filtering (scipy.signal.filtfilt, MATLAB filtfilt).

The filter runs forward over the signal and then backward over the result, so the phase responses cancel (zero phase) and the magnitude response is squared. `filt` is RecurrenceFilter's coefficient pair {alpha, beta} (denominator first). Two ways of handling the ends, as scipy:

```text
  Method -> "Padding" (default): the signal is extended at both ends by
    PaddingSize samples (default 3 Max[Length[alpha], Length[beta]]) of
      Padding -> "Odd"       2 x[0] - x[k]     (scipy padtype="odd", default)
                 "Reflected" x[k]              ("even")
                 "Fixed"     x[0]              ("constant")
                 None        no extension
    and each pass starts from the filter's steady state (lfilter_zi) scaled
    by the first sample it sees.
  Method -> "Gustafsson": the initial conditions of both passes are chosen
    so that forward-backward and backward-forward filtering agree (F.
    Gustafsson, IEEE Trans. Signal Processing 44 (1996) 988-992), by least
    squares; "ImpulseResponseLength" -> n truncates the problem to the
    signal's ends. Real coefficients.
```

A rank-2 x is time x channels: each column is filtered. Machine precision.

## Implementation notes

**Algorithm.** `builtin_zero_phase_filter` reads `Padding`, `PaddingSize`, `Method` and `ImpulseResponseLength`. `SecondOrderSections` goes to `sig_sos_zero_phase` (`sos.c`, scipy `sosfiltfilt`, padding method only). Anything else is parsed by `sig_parse_filter`: a coefficient pair, or a discrete model through `sig_lti_filter_pair`. Two methods, both ports of scipy's `filtfilt`:

1. **Padding** (`zp_pad_line`) — builds the two end extensions of `PaddingSize` samples (default `3(m + 1)`): odd `2 x0 - x[k]`, even `x[k]`, or constant `x0`. The forward pass starts from the steady state `zi` scaled by the first extended sample (`scaled_state`); `zi` comes from `sig_lfilter_zi`, which solves `(I - C^T) zi = b[1:] - a[1:] b0` with `sig_solve_cplx`. The pass reads the pads and the data where they lie. The backward pass starts from `zi` times the last forward output and runs in place with a **negative stride** (`sig_lfilter_run2`). It writes the data part straight into the output and never computes the discarded left-pad outputs. The arithmetic is that of extend, filter, reverse, filter, reverse, so the values agree with scipy's.
2. **Gustafsson** (`zp_gust_line`, scipy `_filtfilt_gust`) — the observability matrix `O` comes from the zero-input response of the first unit state, and `S` is the filtered reversal of `O`. The method forms `M = [S^R - O, O^R - S]` (a block form when `ImpulseResponseLength` limits the problem to the two ends) and the difference between the naive backward-forward and forward-backward passes. It solves for both initial states by Householder least squares (`sig_lstsq`) and adds the correction to the forward-backward output. Real coefficients only.

A real filter applied to complex data filters the real and imaginary parts separately.

**Data structures.** The signal is ingested as a `SigBuf` (time x channels, complex interleaved). Each channel is filtered in place in the input's layout when the types allow it, and otherwise through `line`/`lout` copies. One `N + 2·edge` buffer holds the forward pass. The result is emitted with `sig_emit` in the input's presentation. `Compile[]` delegates through the `A_NDFNV` rows `Pv` … `Pvkkk` (up to three option rules) and `kv`.

**Complexity / limits.** The padding method costs `O((n + 2·edge) m)` per channel. Gustafsson adds two zero-state passes, `2·order` filter runs over `irlen` (or `n`) samples, and a least-squares solve of `O(rows · order^2)`. The signal must be longer than the padding (`::len`). A pole at `z = 1` leaves `lfilter_zi` singular (`::zi`). Machine precision only.

**Attributes:** `Protected`.

## References

**See also:** [None](../../expression-information/None/), [Automatic](../../expression-information/Automatic/), [Method](../../expression-information/Method/), [Protected](../../expression-information/Protected/)

- F. Gustafsson, *Determining the initial states in forward-backward filtering*, IEEE Trans. Signal Processing **44** (1996) 988-992.
- A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Prentice Hall, 2010).
- Source: [`src/signal/zerophasefilter.c`](https://github.com/stblake/mathilda/blob/main/src/signal/zerophasefilter.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_filter.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_filter.c)
- Tests: [`tests/test_signal_iirdesign.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_iirdesign.c)
- Tests: [`tests/test_signal_lti.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_lti.c)

## Notes & additional examples

### Notes

- This is `scipy.signal.filtfilt` and MATLAB's `filtfilt` (and `sosfiltfilt` when the first
  argument is `SecondOrderSections`); the coefficient pair is `RecurrenceFilter`'s
  `{α, β}`, **denominator first**. The magnitude response is squared and the phase is zero.
- `Padding -> "Odd"` (default), `"Reflected"` (scipy `padtype="even"`), `"Fixed"`
  (`"constant"`) or `None`; `PaddingSize` defaults to `3 Max[Length[α], Length[β]]`,
  scipy's `padlen`. Each pass starts from the steady state `lfilter_zi` scaled by the first
  sample it sees. The signal must be longer than the padding (`::len`).
- `Method -> "Gustafsson"` is scipy's `method="gust"` (real coefficients only);
  `ImpulseResponseLength -> n` solves only for the signal's ends (`irlen`). A filter with a
  pole at `z = 1` has no steady state (`::zi`) and needs the Gustafsson method.
- A matrix is time x channels: each column is filtered. Machine precision; complex
  coefficients or data give a complex result.
- Surfaces: plain, packed and `NDArray` input; `ZeroPhaseFilter[{a, b}, x]` compiles with up
  to three option rules.
