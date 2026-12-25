# PoissonWindow

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PoissonWindow[x]`**

gives the PoissonWindow window function of x, Exp\[-2 a Abs\[x\]\] for |x| \<= 1/2 and 0 outside, with a = 3; PoissonWindow\[x, a\] uses the parameter a.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

A two-sided exponential; with the default a = 3 the ends are E^-3

```mathematica
In[1]:= PoissonWindow[{-0.5, -0.25, 0., 0.25, 0.5}]
Out[1]= {0.0497871, 0.22313, 1.0, 0.22313, 0.0497871}
```

Exact: E^(-3/2)

```mathematica
In[2]:= PoissonWindow[1/4]
Out[2]= 1/E^(3/2)
```

A smaller a decays more slowly

```mathematica
In[3]:= PoissonWindow[{-0.5, -0.25, 0., 0.25, 0.5}, 1]
Out[3]= {0.367879, 0.606531, 1.0, 0.606531, 0.367879}
```

Exact parameter, exact answer

```mathematica
In[4]:= PoissonWindow[1/2, 2]
Out[4]= 1/E^2
```

The parameter 0 gives the rectangular window

```mathematica
In[5]:= PoissonWindow[Range[-0.5, 0.5, 0.125], 0]
Out[5]= {1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0}
```

The scipy exponential window with tau = (n - 1)/(2 a) samples is the same window

```mathematica
In[6]:= Max[Abs[WindowSequence[{PoissonWindow, 2}, 9] - WindowSequence[{"Exponential", 2}, 9]]]
Out[6]= 0.0
```

About 1.66 bins of noise bandwidth

```mathematica
In[7]:= With[{w = WindowSequence[PoissonWindow, 256]}, 256 Total[w^2]/Total[w]^2]
Out[7]= 1.66167
```

An NDArray with a machine parameter

```mathematica
In[8]:= PoissonWindow[NDArray[{0.1, 0.4}], 3.]
Out[8]= NDArray[{0.548812, 0.090718}]
```

## Implementation notes

**Algorithm.** `PoissonWindow` is row 18 of the `WINDOWS` table in `src/signal/windows.c`, one of 23 window heads served by the single builtin `builtin_window`. `w_poisson(x, a)` returns `exp(-2 a |x|)`, a two-sided exponential whose end value is `exp(-a)`. Default `3` (exact source `"3"`), validity `p_any`: any real `a` is accepted, including `a = 0` (rectangular) and negative values (a growing exponential). `builtin_window` dispatches on the argument types. A machine-real `x` (with a machine or integer parameter) calls the helper directly and returns its double. An exact or arbitrary-precision real (an Integer, a Rational, an MPFR number, or a closed-form real constant such as `Pi/8`, recognised by `sig_scalar_real` plus `expr_is_numeric_quantity`) goes to `closed_form`. That parses `Function[{x, a}, If[Abs[x] > 1/2, 0, body]]` from the row's exact body and evaluates it. An MPFR argument is first lifted with `SetPrecision[x, Infinity]`, evaluated exactly, and rounded once by `N` at the argument's precision. A complex or symbolic argument returns `NULL`, so the call stays unevaluated.

**Data structures.** The support test `IN_SUPPORT(x)` (`fabs(x) <= 0.5`, ends included) guards every helper. Trigonometric terms use `win_cospi`/`win_sinpi`, which reduce `t` modulo 2 before multiplying by `pi` and return exact `0, +-1` at the half-integers. The `WIN_KERNELS` macro generates the static unary kernel `WKU_poisson`: its real arm calls the helper at the default parameter, and its complex arm declines any element with a nonzero imaginary part. It also generates the binary kernel `WKB_poisson`, which checks the parameter's validity per element. `sig_windows_init` registers both kernels with `symtab_set_ndarray_unary_kernel`/`symtab_set_ndarray_binary_kernel` and marks them `ndk_declare_zero_is_value`, so the `0.` outside the support is a value, not an underflow that would decline the buffer. The head is `Listable | NumericFunction | Protected`, so a packed machine-real list or a real `NDArray` runs the kernel over the raw buffer in one pass and comes back packed or as an `NDArray`. The same kernel is the `Compile[]` lowering: `compile_infer.c` types the call from the symbol's registered kernel, and `compile_emit_mathfn.c` emits it at scalar and rank-1 shapes. Scalar, list, packed, `NDArray` and compiled results therefore agree bit for bit. A real-only row in `src/compile/compile_mgd_special.c` lowers `PoissonWindow` at `WorkingPrecision -> n`. `sig_window_eval` exposes the helper to `WindowSequence` and to the heads that take a window function by name: `window_weights` in `spectrum.c` (`PeriodogramArray`, `SpectrogramArray`) and `window_values` in `firdesign.c` (the band-filter designs, whose default is `HammingWindow`).

**Complexity / limits.** O(1) per point (a few reduced trigonometric or exponential calls), O(n) for n points with no intermediate allocation. Sampled, it is scipy's `exponential` with `tau = (n - 1)/(2 a)` samples. Machine results are double precision. Exact results are only as simple as the evaluator makes the closed form.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- F. J. Harris, *On the use of windows for harmonic analysis with the discrete Fourier transform*, Proc. IEEE **66** (1978) 51-83.
- Source: [`src/signal/windows.c`](https://github.com/stblake/mathilda/blob/main/src/signal/windows.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_windows.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_windows.c)

## Notes & additional examples

### Notes

- `PoissonWindow[x, a]` is `Exp[-2 a Abs[x]]` on `|x| <= 1/2`, `0` outside, with default `a = 3`; any real `a` is accepted. The end value is `Exp[-a]`.
- `scipy.signal.windows.exponential(n, tau=t)` measures the decay in samples. `WindowSequence[{PoissonWindow, a}, n]` equals `exponential(n, tau=(n - 1)/(2 a))`, or `WindowSequence[{"Exponential", (n - 1)/(2 a)}, n]`.
- The jump from `Exp[-a]` to `0` at the ends makes the sidelobes fall only at 6 dB per octave; `HannPoissonWindow` multiplies by a Hann window to remove it.
- Machine scalar, packed, `NDArray` and `Compile[]` share one helper; exact arguments give exact exponentials.
