# PhaseUnwrap

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PhaseUnwrap[p]`**

corrects the phases p by multiples of 2 Pi wherever consecutive values jump by more than Pi (numpy.unwrap, MATLAB unwrap). PhaseUnwrap\[p, tol\] uses the jump tolerance tol (at least half the period). Option Period (default 2 Pi). A matrix is time x channels.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

A linear phase wrapped into [-Pi, Pi)

```mathematica
In[1]:= w = Mod[N[Range[0, 7]], 2 Pi, -Pi]; Round[w, 0.0001]
Out[1]= {0.0, 1.0, 2.0, 3.0, -2.2832, -1.2832, -0.2832, 0.7168}
```

Unwrapping restores the straight line

```mathematica
In[2]:= Round[PhaseUnwrap[w], 0.0001]
Out[2]= {0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0}
```

Steps smaller than Pi are left alone

```mathematica
In[3]:= PhaseUnwrap[{0., 3., 6., 9.}]
Out[3]= {0.0, 3.0, 6.0, 9.0}
```

A step of 4 exceeds Pi, so it is corrected by -2 Pi

```mathematica
In[4]:= Round[PhaseUnwrap[{0., 4., 8.}], 0.0001]
Out[4]= {0.0, -2.2832, -4.5664}
```

A jump tolerance of 5 accepts the same steps

```mathematica
In[5]:= PhaseUnwrap[{0., 4., 8.}, 5]
Out[5]= {0.0, 4.0, 8.0}
```

Phases in degrees

```mathematica
In[6]:= PhaseUnwrap[{0., 170., 340., 150.}, Period -> 360]
Out[6]= {0.0, 170.0, 340.0, 510.0}
```

A matrix is time x channels: each column is unwrapped

```mathematica
In[7]:= Round[PhaseUnwrap[Transpose[{{0., 3., -0.28}, {0., -3., 0.28}}]], 0.0001]
Out[7]= {{0.0, 0.0}, {3.0, -3.0}, {6.0032, -6.0032}}
```

The instantaneous phase of an analytic signal

```mathematica
In[8]:= Round[Take[PhaseUnwrap[Arg[AnalyticSignal[N[Cos[2 Pi 2 Range[0, 15]/16]]]]], 6], 0.0001]
Out[8]= {0.0, 0.7854, 1.5708, 2.3562, 3.1416, 3.927}
```

The head lowers inside Compile

```mathematica
In[9]:= cpu = Compile[{{v, _Real, 1}}, PhaseUnwrap[v]]; Round[cpu[w], 0.0001]
Out[9]= {0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0}
```

## Algorithm

spectral_util.c — transforms built on the FFT service.

```text
  AnalyticSignal[x(, n)]        x + i Hilbert[x], by the one-sided spectrum
                                (scipy.signal.hilbert, MATLAB hilbert);
                                n is the transform length (pad/truncate)
  PhaseUnwrap[p(, tol)]         remove 2 Pi jumps larger than tol (default
                                Pi) between consecutive phases
                                (numpy.unwrap, MATLAB unwrap)
  ChirpZTransform[x(, m, w, a)] X[k] = Sum[x[n] a^-n w^(n k)], k = 0..m-1,
                                by Bluestein's algorithm (scipy.signal.czt,
                                MATLAB czt); defaults m = Length[x],
                                w = Exp[-2 Pi I/m], a = 1 (the DFT)
```

A matrix is time x channels. Machine precision; the results are complex (AnalyticSignal, ChirpZTransform) or real (PhaseUnwrap of real phases).

## Implementation notes

**Algorithm.** `builtin_phase_unwrap` reads `Period` (default `2π`) and the optional jump tolerance, which is raised to half the period if smaller (numpy's rule). It ingests a real rank-1 or rank-2 signal, time x channels. For each channel it keeps the first sample and walks the differences `dd = p[i] - p[i-1]`. It reduces each one into `[-period/2, period/2)` with `pymod`, Python's floor-mod (the result takes the divisor's sign): `ddmod = pymod(dd + period/2, period) - period/2`. A reduced value of exactly `-period/2` with `dd > 0` is moved to `+period/2`, as numpy does. The correction `ddmod - dd` is applied only where `|dd| >=` the tolerance. Corrections accumulate along the channel and are added to each later sample. This is `numpy.unwrap` operation for operation, the classical one-dimensional unwrapping that Itoh analyses.

**Data structures.** One output buffer the size of the input, written channel by channel at stride `nch`, and a running correction per channel. The result is emitted by `sig_emit` in the input's presentation. `Compile[]` rows `v`, `vr` (real or integer data).

**Complexity / limits.** `O(n)` per channel, one `fmod` per sample. Real data only. A non-positive `Period` gives `::per`, a negative tolerance `::tol`. As with any one-dimensional unwrapper, a true step larger than half a period between two samples cannot be told apart from a wrap.

**Attributes:** `Protected`.

## References

**See also:** [Pi](../../mathematical-constants/Pi/)

- K. Itoh, *Analysis of the phase unwrapping algorithm*, Applied Optics **21** (1982) 2470.
- Source: [`src/signal/spectral_util.c`](https://github.com/stblake/mathilda/blob/main/src/signal/spectral_util.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_spectral.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_spectral.c)

## Notes & additional examples

### Notes

- This is `numpy.unwrap` and MATLAB's `unwrap`. Wherever consecutive values differ by more
  than the tolerance (default half the period), a multiple of the period is added so that the
  step falls in `[-period/2, period/2)`. The correction uses numpy's floor-mod, so a jump of
  exactly half a period resolves as numpy's does.
- `PhaseUnwrap[p, tol]` sets the jump tolerance. A value below half the period is raised to
  it, which is numpy's rule. `Period` defaults to `2 Pi`.
- The first sample is kept; corrections accumulate along the time level. Real data, machine
  precision; exact input is numericalised.
- Surfaces: plain, packed and `NDArray` input; `PhaseUnwrap[v]` and `[v, tol]` compile.
