# ChirpSignal

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ChirpSignal[t, {f0, t1, f1}]`**

gives Cos\[phase\[t\]\] of a linear frequency sweep from f0 at t = 0 to f1 at t = t1 (scipy.signal.chirp, MATLAB chirp). ChirpSignal\[t, {f0, t1, f1}, method\] with method "Linear", "Quadratic", "Logarithmic" or "Hyperbolic". Options Phase -\> phi (radians) and VertexZero -\> True (the quadratic's vertex at t = 0).

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

A linear sweep from 1 Hz at t = 0 to 3 Hz at t = 1

```mathematica
In[1]:= ChirpSignal[{0., 0.1, 0.2, 0.3, 0.4}, {1, 1, 3}]
Out[1]= {1.0, 0.770513, 0.0627905, -0.770513, -0.929776}
```

A quadratic sweep with its vertex at t = 0

```mathematica
In[2]:= ChirpSignal[{0., 0.1, 0.2, 0.3, 0.4}, {1, 1, 3}, "Quadratic"]
Out[2]= {1.0, 0.806548, 0.276979, -0.414376, -0.935814}
```

The vertex moved to t = t1

```mathematica
In[3]:= ChirpSignal[{0., 0.1, 0.2, 0.3, 0.4}, {1, 1, 3}, "Quadratic", VertexZero -> False]
Out[3]= {1.0, 0.73183, -0.154366, -0.971632, -0.440879}
```

An exponential (geometric) frequency sweep

```mathematica
In[4]:= ChirpSignal[{0., 0.1, 0.2, 0.3, 0.4}, {1, 1, 3}, "Logarithmic"]
Out[4]= {1.0, 0.787452, 0.164658, -0.614631, -0.999895}
```

A hyperbolic sweep: the period changes linearly

```mathematica
In[5]:= ChirpSignal[{0., 0.1, 0.2, 0.3, 0.4}, {1, 1, 3}, "Hyperbolic"]
Out[5]= {1.0, 0.795937, 0.220281, -0.507501, -0.976234}
```

The phase option is in radians: -Pi/2 turns the cosine into a sine

```mathematica
In[6]:= ChirpSignal[0.1, {1, 1, 3}, Phase -> -Pi/2]
Out[6]= 0.637424
```

One second sampled at 1 kHz

```mathematica
In[7]:= t = Range[0., 1., 1/1000];
```

A 10 to 100 Hz linear sweep averages 55 Hz, so about 110 zero crossings

```mathematica
In[8]:= Count[Differences[Sign[ChirpSignal[t, {10, 1, 100}]]], Except[0]]
Out[8]= 110
```

An NDArray of times stays an NDArray

```mathematica
In[9]:= ChirpSignal[NDArray[{0., 0.2, 0.4}], {2, 1, 4}]
Out[9]= NDArray[{1.0, -0.929776, 0.968583}]
```

A time vector compiles with the sweep as a literal

```mathematica
In[10]:= Compile[{{v, _Real, 1}}, ChirpSignal[v, {1, 1, 3}]][{0., 0.1}]
Out[10]= {1.0, 0.770513}
```

## Implementation notes

**Algorithm.** `builtin_chirp_signal` (`src/signal/waveforms.c`) extracts the options `Phase` (radians, default 0) and `VertexZero` (default `True`) with `options_extract`. It reads the sweep `{f0, t1, f1}` with `sig_vector_real`, requiring three elements and `t1 > 0` (else `ChirpSignal::spec`), and the optional method (`ChirpSignal::meth` for an unknown one). It returns `cos(chirp_phase(k, t, f0, t1, f1, vz) + phi)`, where `chirp_phase` is scipy's `_chirp_phase`:

- **Linear:** `2 pi (f0 t + beta t^2/2)`, `beta = (f1 - f0)/t1`.
- **Quadratic:** `2 pi (f0 t + beta t^3/3)` with the vertex at 0, or `2 pi (f1 t + beta ((t1 - t)^3 - t1^3)/3)` with `VertexZero -> False`, `beta = (f1 - f0)/t1^2`.
- **Logarithmic:** `2 pi beta f0 ((f1/f0)^(t/t1) - 1)`, `beta = t1/log(f1/f0)` (plain linear phase if `f0 == f1`); needs `f0 f1 > 0`.
- **Hyperbolic:** `-2 pi f0 s log|1 - t/s|` with the singular time `s = -f1 t1/(f0 - f1)`; needs `f0`, `f1` nonzero (else `ChirpSignal::freq`).

A scalar time (any real, exact input numericalised) returns a machine real. Otherwise the time argument is read once by `sig_buf_ingest` (list, packed list or `NDArray`, any rank), evaluated element-wise, and emitted by `sig_emit` in the operand's form.

**Data structures.** One input buffer from `sig_buf_ingest` and one `malloc`'d output buffer of the same shape; the sweep is three doubles. The head is on `AWARE` in `src/pack.c`, so a packed time vector is read in place. Three rows of `src/signal/signal_compile_rows.h` (`"vk"`, `"vkk"`, `"vkkk"`: a time vector, then the sweep, method and option rule as compile-time literals) make `builtin_chirp_signal` its own `Compile[]` delegate for a rank-1 real result. A scalar `t` lowers to `OP_KERNN`: `sig_chirp_run` plans the operand run `(kind, f0, t1, f1, phi, vertex-zero, t)` once at compile time, and `sig_chirp_kernn` evaluates through `chirp_value`, the function the builtin's scalar and buffer paths call.

**Complexity / limits.** One `cos` per sample plus, for the logarithmic sweep, one `pow` and, for the hyperbolic sweep, one `log`: `O(n)`. Machine precision only. `Phase` is in radians where scipy's and MATLAB's `phi` is in degrees. `Compile[]` lowers only the time-vector form; a scalar `t` inside a compiled body is not lowered and sends the body to the interpreter. The head is not `Listable`.

**Attributes:** `Protected`.

## References

**See also:** [GaussianPulse](../../signal-processing/GaussianPulse/)

- P. Virtanen et al., *SciPy 1.0: fundamental algorithms for scientific computing in Python*, Nature Methods **17** (2020) 261-272.
- A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Prentice Hall, 2010).
- Source: [`src/signal/waveforms.c`](https://github.com/stblake/mathilda/blob/main/src/signal/waveforms.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_windows.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_windows.c)

## Notes & additional examples

### Notes

- `ChirpSignal[t, {f0, t1, f1}]` is `Cos[phase[t]]` for a sweep whose instantaneous frequency is `f0` at `t = 0` and `f1` at `t = t1` (frequencies in cycles per unit time). The sweeps are `"Linear"` (default), `"Quadratic"`, `"Logarithmic"` and `"Hyperbolic"`, with scipy's phase formulas.
- This is `scipy.signal.chirp(t, f0, t1, f1, method)` and MATLAB `chirp`. `Phase -> phi` is in **radians**; scipy's and MATLAB's `phi` is in degrees. `VertexZero -> True` (the default) puts the quadratic's vertex at `t = 0`, as scipy's `vertex_zero`.
- `t1` must be positive; the logarithmic sweep needs `f0` and `f1` nonzero and of one sign, the hyperbolic one both nonzero (messages `ChirpSignal::spec`, `ChirpSignal::freq`).
- Machine precision; exact input is numericalised. A packed list or `NDArray` of times is processed in one pass and keeps its form. `Compile[]` lowers a time-vector argument (the sweep, method and options as literals) and a scalar `t`, with the same values bit for bit.
