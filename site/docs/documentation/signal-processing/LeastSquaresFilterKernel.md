# LeastSquaresFilterKernel

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`LeastSquaresFilterKernel[{"Lowpass" | "Highpass", wc}, n]`**

and LeastSquaresFilterKernel\[{"Bandpass" | "Bandstop", {w1, w2}}, n\] give the length-n FIR kernel closest in least squares to the ideal response (the truncated ideal impulse response); LeastSquaresFilterKernel\[{{{a1, b1}, ...}, {g1, ...}, {wt1, ...}}, n\] the weighted least-squares multiband design (firls; n odd, a gain may be {start, end}). Frequencies in radians per sample.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

The truncated ideal half-band response: Sin[wc t]/(Pi t) at t = -3, ..., 3

```mathematica
In[1]:= Chop[LeastSquaresFilterKernel[{"Lowpass", Pi/2}, 7]]
Out[1]= {-0.106103, 0, 0.31831, 0.5, 0.31831, 0, -0.106103}
```

The complementary highpass: an impulse minus the lowpass for odd n

```mathematica
In[2]:= Chop[LeastSquaresFilterKernel[{"Highpass", Pi/2}, 7]]
Out[2]= {0.106103, 0, -0.31831, 0.5, -0.31831, 0, 0.106103}
```

Band types take a pair of edges

```mathematica
In[3]:= {LeastSquaresFilterKernel[{"Bandpass", {1.0, 2.0}}, 5], LeastSquaresFilterKernel[{"Bandstop", {1.0, 2.0}}, 5]}
Out[3]= {{-0.265168, 0.0215898, 0.31831, 0.0215898, -0.265168}, {0.265168, -0.0215898, 0.68169, -0.0215898, 0.265168}}
```

A multiband design: passband to 1.0, stopband from 1.5, the gap a free transition

```mathematica
In[4]:= h = LeastSquaresFilterKernel[{{{0, 1.0}, {1.5, Pi}}, {1, 0}}, 11];
```

The symmetric (linear-phase) 11-tap kernel

```mathematica
In[5]:= Round[h, 0.0001]
Out[5]= {-0.0042, -0.0574, -0.0488, 0.0915, 0.2957, 0.3943, 0.2957, 0.0915, -0.0488, -0.0574, -0.0042}
```

Its magnitude response in the passband and in the stopband

```mathematica
In[6]:= Round[Abs[Total[h Exp[-I # Range[0, 10]]]] & /@ {0.5, 2.5}, 0.001]
Out[6]= {1.06, 0.027}
```

A third list weights the bands; here stopband error costs ten times more

```mathematica
In[7]:= Round[LeastSquaresFilterKernel[{{{0, 1.0}, {1.5, Pi}}, {1, 0}, {1, 10}}, 11], 0.0001]
Out[7]= {-0.029, -0.0634, -0.0304, 0.1094, 0.2885, 0.3716, 0.2885, 0.1094, -0.0304, -0.0634, -0.029}
```

A gain pair {start, end} asks for a linear ramp across the band

```mathematica
In[8]:= Round[LeastSquaresFilterKernel[{{{0, Pi}}, {{0, 1}}}, 9], 0.0001]
Out[8]= {0.0, -0.0225, 0.0, -0.2026, 0.5, -0.2026, 0.0, -0.0225, 0.0}
```

The single-band forms accept an even length

```mathematica
In[9]:= LeastSquaresFilterKernel[{"Lowpass", 0.5}, 4]
Out[9]= {0.144648, 0.157502, 0.157502, 0.144648}
```

## Implementation notes

**Algorithm.** `builtin_least_squares_filter_kernel` tries the two specification parsers in turn. `type_spec` accepts `{"Lowpass" | "Highpass", wc}` or `{"Bandpass" | "Bandstop", {w1, w2}}` with `0 < w < Pi`, and tap `k` is then `ideal(b, w1, w2, k - (n-1)/2)`: the truncated ideal impulse response, which is the least-squares optimum over the full band `[0, Pi]` when no transition band is specified. Any length is accepted, with no window and no rescaling. Otherwise `multiband` parses `{{{a1, b1}, ...}, {g1, ...}(, {wt1, ...})}`: ascending edges in `[0, Pi]` (clamped to `Pi` within `1e-12`), a constant gain or a `{start, end}` linear segment per band, and positive weights. `firls` is a port of scipy's `firls` on edges normalised to Nyquist. For `M = (n-1)/2` it builds `q[k] = Sum_i wt_i (f1 sinc(f1 k) - f0 sinc(f0 k))`. It then forms the `(M+1) x (M+1)` Toeplitz-plus-Hankel matrix `Q[i,j] = q[|i-j|] + q[i+j]`, and the right side `b[k]` from the closed-form integrals of the linear gain segment against `cos(Pi k f)`. `Q` is solved by an in-place Cholesky factorisation. If a pivot falls below `1e-14 Q[j,j]` (a semidefinite system), it falls back to the Householder-QR least squares `sig_lstsq`. The half-kernel `x` is unfolded symmetrically, `h[M] = 2 x[0]` and `h[M +- k] = x[k]`.

**Data structures.** The parsed bands live in an `MBand` (`edge`, `g` as start/end pairs, `wt`). `q` has length `n`, `Q` and its Cholesky factor `L` are dense row-major `(M+1)^2` doubles, and `bb` and `x` are `M+1` vectors. The result is built by `sig_emit_vec(NULL, n, h, false)` as a packed machine-real list.

**Complexity / limits.** `O(n * bands)` to build `q`, `O(M^2)` to fill `Q`, and `O(M^3)` for the Cholesky solve. The multiband form needs an odd `n` (`::odd`), since the design is a type I linear-phase kernel. A malformed specification gives `::spec` (only when it is concrete), and a symbolic edge or gain leaves the call unevaluated. The kernel is not an array operation on data, so it has no packed or `Compile[]` surface. Machine precision only.

**Attributes:** `Protected`.

## References

- T. W. Parks and C. S. Burrus, *Digital Filter Design* (Wiley, 1987).
- A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010), §7.5.
- Source: [`src/signal/firdesign.c`](https://github.com/stblake/mathilda/blob/main/src/signal/firdesign.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_firdesign.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_firdesign.c)

## Notes & additional examples

### Notes

- Frequencies are in radians per sample, with Nyquist at `Pi`; band edges must be ascending within `[0, Pi]`.
- The single-band forms `{"Lowpass" | "Highpass", wc}` and `{"Bandpass" | "Bandstop", {w1, w2}}` give the truncated ideal impulse response, which is the least-squares optimum over the whole band with no transition region. The result is not windowed (see `WindowedFilterKernel`) and not rescaled.
- The multiband form `{{{a1, b1}, ...}, {g1, ...}(, {wt1, ...})}` is scipy's `firls` (MATLAB `firls`) with bands divided by `Pi`: it minimises the weighted integral squared error over the listed bands only. It needs an odd `n` (else `::odd`); a gain may be a number or a `{start, end}` pair for a linear segment; weights must be positive.
- The result is a plain machine-real list of length `n`, symmetric about its centre. Apply it with `ListConvolve`. A malformed specification gives `::spec` and stays unevaluated.
