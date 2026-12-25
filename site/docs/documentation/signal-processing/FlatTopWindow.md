# FlatTopWindow

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FlatTopWindow[x]`**

gives the FlatTopWindow window function of x: (215578947 + 416631580 Cos\[2 Pi x\] + 277263158 Cos\[4 Pi x\] + 83578947 Cos\[6 Pi x\] + 6947368 Cos\[8 Pi x\])/1000000000 for |x| \<= 1/2, 0 outside.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

The window goes negative away from the centre, which is what flattens its main lobe

```mathematica
In[1]:= FlatTopWindow[{-0.5, -0.25, 0., 0.25, 0.5}]
Out[1]= {-0.000421054, -0.0547368, 1.0, -0.0547368, -0.000421054}
```

The exact rational at the quarter point

```mathematica
In[2]:= FlatTopWindow[1/4]
Out[2]= -54736843/1000000000
```

The exact end value is slightly negative

```mathematica
In[3]:= FlatTopWindow[1/2]
Out[3]= -210527/500000000
```

A 25-digit argument

```mathematica
In[4]:= FlatTopWindow[N[1/4, 25]]
Out[4]= -0.05473684300000000000000000
```

Seven samples

```mathematica
In[5]:= WindowSequence[FlatTopWindow, 7]
Out[5]= {-0.000421054, -0.0512632, 0.198211, 1.0, 0.198211, -0.0512632, -0.000421054}
```

The scipy flattop writes the constant term as 0.21557895, a 3e-9 difference

```mathematica
In[6]:= Max[Abs[WindowSequence[FlatTopWindow, 9] - WindowSequence["FlatTop", 9]]]
Out[6]= 3.0*^-9
```

A wide main lobe: about 3.8 bins of noise bandwidth and a coherent gain near 0.215

```mathematica
In[7]:= With[{w = WindowSequence[FlatTopWindow, 256]}, {256 Total[w^2]/Total[w]^2, Total[w]/256}]
Out[7]= {3.78509, 0.214735}
```

A tone halfway between two DFT bins

```mathematica
In[8]:= x = Sin[2 Pi 10.5 Range[0, 255]/256];
```

The flat top recovers the tone's amplitude to within a fraction of a percent

```mathematica
In[9]:= Max[Abs[Fourier[x WindowSequence[FlatTopWindow, 256, "Periodic"], FourierParameters -> {1, -1}]]]/(128 0.2155789)
Out[9]= 0.998896
```

## Implementation notes

**Algorithm.** `FlatTopWindow` is row 7 of the `WINDOWS` table in `src/signal/windows.c`, one of 23 window heads served by the single builtin `builtin_window`. `w_flattop` returns `cos_sum(C_FLATTOP, 5, x)` with `C_FLATTOP = {0.215578947, 0.41663158, 0.277263158, 0.083578947, 0.006947368}`, the five-term flat-top window of D'Antona and Ferrero (MATLAB `flattopwin`, scipy `flattop`) with the constant term carried as `0.215578947` where those write `0.21557895`; the closed form is the same sum over `10^9`. It is the only five-term sum in the table. `builtin_window` dispatches on the argument types. A machine-real `x` calls the helper directly and returns its double. An exact or arbitrary-precision real (an Integer, a Rational, an MPFR number, or a closed-form real constant such as `Pi/8`, recognised by `sig_scalar_real` plus `expr_is_numeric_quantity`) goes to `closed_form`. That parses `Function[{x, a}, If[Abs[x] > 1/2, 0, body]]` from the row's exact body and evaluates it. An MPFR argument is first lifted with `SetPrecision[x, Infinity]`, evaluated exactly, and rounded once by `N` at the argument's precision. A complex or symbolic argument returns `NULL`, so the call stays unevaluated.

**Data structures.** The support test `IN_SUPPORT(x)` (`fabs(x) <= 0.5`, ends included) guards every helper. Trigonometric terms use `win_cospi`/`win_sinpi`, which reduce `t` modulo 2 before multiplying by `pi` and return exact `0, +-1` at the half-integers. The `WIN_KERNELS` macro generates the static unary kernel `WKU_flattop`: its real arm calls the helper at the default parameter, and its complex arm declines any element with a nonzero imaginary part. `sig_windows_init` registers the kernel with `symtab_set_ndarray_unary_kernel` and marks it `ndk_declare_zero_is_value`, so the `0.` outside the support is a value, not an underflow that would decline the buffer. The head is `Listable | NumericFunction | Protected`, so a packed machine-real list or a real `NDArray` runs the kernel over the raw buffer in one pass and comes back packed or as an `NDArray`. The same kernel is the `Compile[]` lowering: `compile_infer.c` types the call from the symbol's registered kernel, and `compile_emit_mathfn.c` emits it at scalar and rank-1 shapes. Scalar, list, packed, `NDArray` and compiled results therefore agree bit for bit. A real-only row in `src/compile/compile_mgd_special.c` lowers `FlatTopWindow` at `WorkingPrecision -> n`. `sig_window_eval` exposes the helper to `WindowSequence` and to the heads that take a window function by name: `window_weights` in `spectrum.c` (`PeriodogramArray`, `SpectrogramArray`) and `window_values` in `firdesign.c` (the band-filter designs, whose default is `HammingWindow`).

**Complexity / limits.** Four reduced cosines per point, O(n) for n points with no intermediate allocation. The window is negative near its ends (`-210527/500000000` at `x = +-1/2`). `WindowSequence["FlatTop", n]` uses scipy's `a0 = 0.21557895`, so the two differ by about `3*^-9`. Machine results are double precision. Exact results are only as simple as the evaluator makes the closed form.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- G. D'Antona and A. Ferrero, *Digital Signal Processing for Measurement Systems* (Springer, 2006), pp. 70-72.
- G. Heinzel, A. Rüdiger and R. Schilling, *Spectrum and spectral density estimation by the discrete Fourier transform (DFT), including a comprehensive list of window functions and some new flat-top windows*, Max-Planck-Institut für Gravitationsphysik report (2002).
- Source: [`src/signal/windows.c`](https://github.com/stblake/mathilda/blob/main/src/signal/windows.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)

## Notes & additional examples

### Notes

- `FlatTopWindow[x]` is the five-term cosine sum `(215578947 + 416631580 Cos[2 Pi x] + 277263158 Cos[4 Pi x] + 83578947 Cos[6 Pi x] + 6947368 Cos[8 Pi x])/10^9` on `|x| <= 1/2`, `0` outside.
- A flat-top window trades frequency resolution for amplitude accuracy: a tone between bins loses almost none of its peak height (scalloping loss near zero). Use it to read amplitudes off a spectrum.
- MATLAB `flattopwin` and `scipy.signal.windows.flattop` (and `WindowSequence["FlatTop", n]`) use the same coefficients except the first, which they give as 0.21557895; the head's 0.215578947 makes the two differ by about `3*^-9`.
- Machine scalar, packed, `NDArray` and `Compile[]` share one helper; exact arguments give exact rationals.
