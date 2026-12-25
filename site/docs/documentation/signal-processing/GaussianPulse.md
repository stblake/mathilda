# GaussianPulse

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`GaussianPulse[t, fc, bw]`**

gives the Gaussian-modulated sinusoid Exp\[-a t^2\] Cos\[2 Pi fc t\] whose spectrum is ReferenceLevel dB (default -6) down at the fractional bandwidth bw around fc (scipy.signal.gausspulse, MATLAB gauspuls). GaussianPulse\[t, fc, bw, part\] with part "InPhase", "Quadrature" or "Envelope".

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

A 5 Hz carrier under a Gaussian envelope, 50% fractional bandwidth

```mathematica
In[1]:= GaussianPulse[{-0.2, -0.1, 0., 0.1, 0.2}, 5, 0.5]
Out[1]= {0.409433, -0.799918, 1.0, -0.799918, 0.409433}
```

The envelope alone

```mathematica
In[2]:= GaussianPulse[{-0.2, -0.1, 0., 0.1, 0.2}, 5, 0.5, "Envelope"]
Out[2]= {0.409433, 0.799918, 1.0, 0.799918, 0.409433}
```

The sine-modulated quadrature component

```mathematica
In[3]:= GaussianPulse[{-0.15, -0.05, 0.05, 0.15}, 5, 0.5, "Quadrature"]
Out[3]= {0.605136, -0.945717, 0.945717, -0.605136}
```

The bandwidth measured at -3 dB instead of -6 dB gives a shorter pulse

```mathematica
In[4]:= GaussianPulse[0.1, 5, 0.5, ReferenceLevel -> -3]
Out[4]= -0.639869
```

Exact input is numericalised

```mathematica
In[5]:= GaussianPulse[1/10, 5, 1/2]
Out[5]= -0.799918
```

128 samples at 64 samples per second, carrier 8 Hz

```mathematica
In[6]:= p = GaussianPulse[Range[-1, 1 - 1/64, 1/64], 8, 0.5];
```

The spectrum peaks at bin 16, which is 8 Hz at 0.5 Hz per bin

```mathematica
In[7]:= Ordering[Abs[Fourier[p]][[;; 64]], -1] - 1
Out[7]= {16}
```

An NDArray of times stays an NDArray

```mathematica
In[8]:= GaussianPulse[NDArray[{0., 0.1}], 5, 0.5]
Out[8]= NDArray[{1.0, -0.799918}]
```

A time vector compiles

```mathematica
In[9]:= Compile[{{v, _Real, 1}}, GaussianPulse[v, 5., 0.5]][{0., 0.1}]
Out[9]= {1.0, -0.799918}
```

## Implementation notes

**Algorithm.** `builtin_gaussian_pulse` (`src/signal/waveforms.c`) ports `scipy.signal.gausspulse`. It reads `fc` and the fractional bandwidth `bw` with `sig_scalar_real` and the option `ReferenceLevel` (`bwr`, dB, default `-6`), requiring `fc >= 0`, `bw > 0`, `bwr < 0` (else `GaussianPulse::args`). It then sets `ref = 10^(bwr/20)` and `a = -(pi fc bw)^2/(4 log ref)`, so the Gaussian spectrum centred on `fc` is `bwr` dB down at `fc (1 +- bw/2)`. The optional fourth argument selects the output: `"InPhase"` `exp(-a t^2) cos(2 pi fc t)` (default), `"Quadrature"` `exp(-a t^2) sin(2 pi fc t)` or `"Envelope"` `exp(-a t^2)` (`GaussianPulse::part` for anything else). These replace scipy's `retquad`/`retenv` flags. A scalar `t` returns a machine real; a list, packed list or `NDArray` of times (any rank) is read by `sig_buf_ingest`, evaluated in one pass and emitted by `sig_emit` in the operand's form.

**Data structures.** One ingested time buffer and one output buffer of the same shape; `a` and `fc` are computed once per call. The head is on `AWARE` in `src/pack.c`. Two rows of `src/signal/signal_compile_rows.h` (`"vrr"`, `"vrrk"`: a time vector, `fc` and `bw` as real scalars that may be registers, and an optional literal part) make `builtin_gaussian_pulse` its own `Compile[]` delegate for a rank-1 real result. A scalar `t` lowers to `OP_KERNN` over the run `(part, ref, fc, bw, t)`, with `fc` and `bw` literal or run-time; `sig_gausspulse_kernn` recomputes the width from them with the builtin's own `gp_width` and `gp_value`, and answers NaN (the compiled domain convention, after which the interpreter re-evaluates) where the builtin would decline.

**Complexity / limits.** One `exp` and at most one `cos` or `sin` per sample, `O(n)`. Machine precision only; exact input is numericalised. scipy's `tpr`/`'cutoff'` mode, which returns the time at which the envelope falls below a level, is not provided. `Compile[]` lowers the time-vector form only, not a scalar `t`. The head is not `Listable`.

**Attributes:** `Protected`.

## References

**See also:** [ChirpSignal](../../signal-processing/ChirpSignal/)

- P. Virtanen et al., *SciPy 1.0: fundamental algorithms for scientific computing in Python*, Nature Methods **17** (2020) 261-272.
- Source: [`src/signal/waveforms.c`](https://github.com/stblake/mathilda/blob/main/src/signal/waveforms.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_windows.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_windows.c)

## Notes & additional examples

### Notes

- `GaussianPulse[t, fc, bw]` is `Exp[-a t^2] Cos[2 Pi fc t]`, with `a = -(Pi fc bw)^2/(4 Log[10^(ref/20)])` chosen so the spectrum is `ref` dB down (`ReferenceLevel`, default `-6`) at `fc (1 ± bw/2)`. `bw` is the fractional bandwidth.
- The fourth argument picks `"InPhase"` (default, the cosine part), `"Quadrature"` (`Exp[-a t^2] Sin[2 Pi fc t]`) or `"Envelope"` (`Exp[-a t^2]`).
- This is `scipy.signal.gausspulse(t, fc, bw, bwr)` with `retquad`/`retenv` replaced by the part argument, and MATLAB `gauspuls`. scipy's `tpr` cutoff-time mode is not provided.
- Requires `fc >= 0`, `bw > 0`, `ReferenceLevel < 0` (else `GaussianPulse::args`). Machine precision. A packed list or `NDArray` of times is one pass; `Compile[]` lowers a time-vector argument and a scalar `t` (`fc` and `bw` may be run-time scalars), with the same values bit for bit.
