# KaiserWindow

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`KaiserWindow[x]`**

gives the KaiserWindow window function of x, BesselI\[0, a Sqrt\[1 - 4 x^2\]\]/BesselI\[0, a\] for |x| \<= 1/2 and 0 outside, with a = 3; KaiserWindow\[x, a\] uses the parameter a.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

With the default a = 3 the ends sit at 1/BesselI[0, 3]

```mathematica
In[1]:= KaiserWindow[{-0.5, -0.25, 0., 0.25, 0.5}]
Out[1]= {0.204885, 0.726926, 1.0, 0.726926, 0.204885}
```

Exact input keeps the Bessel functions

```mathematica
In[2]:= KaiserWindow[1/4]
Out[2]= BesselI[0, 3/2 Sqrt[3]]/BesselI[0, 3]
```

Numericalising reaches any precision

```mathematica
In[3]:= N[KaiserWindow[1/4, 8], 20]
Out[3]= 0.36897272261583331803
```

A larger a narrows the window and lowers the sidelobes

```mathematica
In[4]:= KaiserWindow[{-0.5, -0.25, 0., 0.25, 0.5}, 8.6]
Out[4]= {0.00133251, 0.340394, 1.0, 0.340394, 0.00133251}
```

The parameter 0 gives the rectangular window

```mathematica
In[5]:= KaiserWindow[Range[-0.5, 0.5, 0.125], 0]
Out[5]= {1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0}
```

The taps and shape for 60 dB of attenuation

```mathematica
In[6]:= {n, b} = KaiserWindowParameters[60, 0.1]
Out[6]= {74, 5.65326}
```

The head sampled with that shape matches scipy's kaiser(n, beta)

```mathematica
In[7]:= Take[WindowSequence[{KaiserWindow, b}, n], 3]
Out[7]= {0.020388, 0.0301888, 0.0418162}
```

An NDArray of points with a machine parameter

```mathematica
In[8]:= KaiserWindow[NDArray[{-0.5, 0., 0.25}], 5.]
Out[8]= NDArray[{0.0367109, 1.0, 0.552852}]
```

The two-argument array form compiles

```mathematica
In[9]:= CompileDiagnostics[{{v, _Real, 1}, {a, _Real}}, KaiserWindow[v, a]]
Out[9]= {"Compiled" -> True, "ResultType" -> "Array", "Instructions" -> 13, "CommonSubexpressions" -> 0, "InstructionsUnoptimized" -> 13}
```

## Implementation notes

**Algorithm.** `KaiserWindow` is row 21 of the `WINDOWS` table in `src/signal/windows.c`, one of 23 window heads served by the single builtin `builtin_window`. `w_kaiser(x, a)` returns `sig_i0(a sqrt(max(1 - 4 x^2, 0)))/sig_i0(a)`. `sig_i0` (`src/signal/sig_design.c`) calls the shared machine modified-Bessel kernel `sf_bessel_i_r(0, |x|)` and falls back to the power series `sum ((x/2)^2)^k/(k!)^2` only if that declines. The `max(., 0)` guard keeps roundoff at `x = +-1/2` out of `sqrt`. Default `3` (exact source `"3"`), validity `p_nonneg` (`a >= 0`). The parameter is scipy's and MATLAB's `beta`; `sig_kaiser`, the sampler behind `WindowSequence[{"Kaiser", beta}, n]` and the FIR designs, uses the same `sig_i0`. `builtin_window` dispatches on the argument types. A machine-real `x` (with a machine or integer parameter) calls the helper directly and returns its double. An exact or arbitrary-precision real (an Integer, a Rational, an MPFR number, or a closed-form real constant such as `Pi/8`, recognised by `sig_scalar_real` plus `expr_is_numeric_quantity`) goes to `closed_form`. That parses `Function[{x, a}, If[Abs[x] > 1/2, 0, body]]` from the row's exact body and evaluates it. An MPFR argument is first lifted with `SetPrecision[x, Infinity]`, evaluated exactly, and rounded once by `N` at the argument's precision. A complex or symbolic argument returns `NULL`, so the call stays unevaluated.

**Data structures.** The support test `IN_SUPPORT(x)` (`fabs(x) <= 0.5`, ends included) guards every helper. Trigonometric terms use `win_cospi`/`win_sinpi`, which reduce `t` modulo 2 before multiplying by `pi` and return exact `0, +-1` at the half-integers. The `WIN_KERNELS` macro generates the static unary kernel `WKU_kaiser`: its real arm calls the helper at the default parameter, and its complex arm declines any element with a nonzero imaginary part. It also generates the binary kernel `WKB_kaiser`, which checks the parameter's validity per element. `sig_windows_init` registers both kernels with `symtab_set_ndarray_unary_kernel`/`symtab_set_ndarray_binary_kernel` and marks them `ndk_declare_zero_is_value`, so the `0.` outside the support is a value, not an underflow that would decline the buffer. The head is `Listable | NumericFunction | Protected`, so a packed machine-real list or a real `NDArray` runs the kernel over the raw buffer in one pass and comes back packed or as an `NDArray`. The same kernel is the `Compile[]` lowering: `compile_infer.c` types the call from the symbol's registered kernel, and `compile_emit_mathfn.c` emits it at scalar and rank-1 shapes. Scalar, list, packed, `NDArray` and compiled results therefore agree bit for bit. A real-only row in `src/compile/compile_mgd_special.c` lowers `KaiserWindow` at `WorkingPrecision -> n`. `sig_window_eval` exposes the helper to `WindowSequence` and to the heads that take a window function by name: `window_weights` in `spectrum.c` (`PeriodogramArray`, `SpectrogramArray`) and `window_values` in `firdesign.c` (the band-filter designs, whose default is `HammingWindow`).

**Complexity / limits.** Two `I0` evaluations per point (the denominator `sig_i0(a)` is recomputed each call), O(n) for n points. An exact argument keeps the closed form `BesselI[0, a Sqrt[1 - 4 x^2]]/BesselI[0, a]`, which `N` evaluates at any precision. Machine results are double precision. Exact results are only as simple as the evaluator makes the closed form.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- J. F. Kaiser, *Nonrecursive digital filter design using the I0-sinh window function*, Proc. 1974 IEEE Int. Symp. Circuits and Systems, 20-23.
- J. F. Kaiser and R. W. Schafer, *On the use of the I0-sinh window for spectrum analysis*, IEEE Trans. Acoust. Speech Signal Process. **28** (1980) 105-107.
- A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Prentice Hall, 2010), sec. 7.5-7.6.
- Source: [`src/signal/windows.c`](https://github.com/stblake/mathilda/blob/main/src/signal/windows.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_windows.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_windows.c)

## Notes & additional examples

### Notes

- `KaiserWindow[x, a]` is `BesselI[0, a Sqrt[1 - 4 x^2]]/BesselI[0, a]` on `|x| <= 1/2`, `0` outside, with default `a = 3`. `a` is scipy's and MATLAB's `beta`; `a >= 0` is required, otherwise the call stays unevaluated.
- `WindowSequence[{KaiserWindow, b}, n]` equals `scipy.signal.windows.kaiser(n, b)`, MATLAB `kaiser(n, b)` and `WindowSequence[{"Kaiser", b}, n]`. `KaiserWindowParameters` gives `b` and `n` for a target attenuation.
- Machine evaluation uses the shared machine `I0` kernel; exact arguments keep the closed form in `BesselI`, and `N` evaluates it at any precision.
- Scalar, packed, `NDArray` and `Compile[]` share one helper. `KaiserBesselWindow` is a cosine-sum approximation, not this window.
