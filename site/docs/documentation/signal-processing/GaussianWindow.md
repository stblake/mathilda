# GaussianWindow

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`GaussianWindow[x]`**

gives the GaussianWindow window function of x, Exp\[-x^2/(2 a^2)\] for |x| \<= 1/2 and 0 outside, with a = 3/10; GaussianWindow\[x, a\] uses the parameter a.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

The default width s = 3/10 leaves the ends near 0.25

```mathematica
In[1]:= GaussianWindow[{-0.5, -0.25, 0., 0.25, 0.5}]
Out[1]= {0.249352, 0.706648, 1.0, 0.706648, 0.249352}
```

An exact argument gives an exact exponential

```mathematica
In[2]:= GaussianWindow[1/4]
Out[2]= 1/E^(25/72)
```

A narrower Gaussian, nearly zero at the ends

```mathematica
In[3]:= GaussianWindow[{-0.5, -0.25, 0., 0.25, 0.5}, 0.15]
Out[3]= {0.00386592, 0.249352, 1.0, 0.249352, 0.00386592}
```

Exact argument and exact width

```mathematica
In[4]:= GaussianWindow[1/4, 1/5]
Out[4]= 1/E^(25/32)
```

An arbitrary-precision argument

```mathematica
In[5]:= GaussianWindow[N[1/4, 20], 1/5]
Out[5]= 0.45783336177161426090
```

The width is in window lengths: s (n - 1) samples is the std of scipy's gaussian

```mathematica
In[6]:= Max[Abs[WindowSequence[{GaussianWindow, 0.25}, 9] - WindowSequence[{"Gaussian", 2}, 9]]]
Out[6]= 0.0
```

About 1.13 bins of noise bandwidth at the default width

```mathematica
In[7]:= With[{w = WindowSequence[GaussianWindow, 256]}, 256 Total[w^2]/Total[w]^2]
Out[7]= 1.1301
```

A packed list with a machine width

```mathematica
In[8]:= GaussianWindow[Range[-0.5, 0.5, 0.125], 0.15]
Out[8]= {0.00386592, 0.0439369, 0.249352, 0.706648, 1.0, 0.706648, 0.249352, 0.0439369, 0.00386592}
```

## Implementation notes

**Algorithm.** `GaussianWindow` is row 22 of the `WINDOWS` table in `src/signal/windows.c`, one of 23 window heads served by the single builtin `builtin_window`. `w_gaussian(x, s)` returns `exp(-x^2/(2 s^2))`, truncated at `|x| = 1/2`. Default `0.3` (exact source `"3/10"`), validity `p_pos` (`s > 0`; `s = 0` would divide by zero and stays unevaluated). The width is in window lengths, so scipy's `gaussian(n, std)` corresponds to `s = std/(n - 1)`. `builtin_window` dispatches on the argument types. A machine-real `x` (with a machine or integer parameter) calls the helper directly and returns its double. An exact or arbitrary-precision real (an Integer, a Rational, an MPFR number, or a closed-form real constant such as `Pi/8`, recognised by `sig_scalar_real` plus `expr_is_numeric_quantity`) goes to `closed_form`. That parses `Function[{x, a}, If[Abs[x] > 1/2, 0, body]]` from the row's exact body and evaluates it. An MPFR argument is first lifted with `SetPrecision[x, Infinity]`, evaluated exactly, and rounded once by `N` at the argument's precision. A complex or symbolic argument returns `NULL`, so the call stays unevaluated.

**Data structures.** The support test `IN_SUPPORT(x)` (`fabs(x) <= 0.5`, ends included) guards every helper. Trigonometric terms use `win_cospi`/`win_sinpi`, which reduce `t` modulo 2 before multiplying by `pi` and return exact `0, +-1` at the half-integers. The `WIN_KERNELS` macro generates the static unary kernel `WKU_gaussian`: its real arm calls the helper at the default parameter, and its complex arm declines any element with a nonzero imaginary part. It also generates the binary kernel `WKB_gaussian`, which checks the parameter's validity per element. `sig_windows_init` registers both kernels with `symtab_set_ndarray_unary_kernel`/`symtab_set_ndarray_binary_kernel` and marks them `ndk_declare_zero_is_value`, so the `0.` outside the support is a value, not an underflow that would decline the buffer. The head is `Listable | NumericFunction | Protected`, so a packed machine-real list or a real `NDArray` runs the kernel over the raw buffer in one pass and comes back packed or as an `NDArray`. The same kernel is the `Compile[]` lowering: `compile_infer.c` types the call from the symbol's registered kernel, and `compile_emit_mathfn.c` emits it at scalar and rank-1 shapes. Scalar, list, packed, `NDArray` and compiled results therefore agree bit for bit. A real-only row in `src/compile/compile_mgd_special.c` lowers `GaussianWindow` at `WorkingPrecision -> n`. `sig_window_eval` exposes the helper to `WindowSequence` and to the heads that take a window function by name: `window_weights` in `spectrum.c` (`PeriodogramArray`, `SpectrogramArray`) and `window_values` in `firdesign.c` (the band-filter designs, whose default is `HammingWindow`).

**Complexity / limits.** O(1) per point (a few reduced trigonometric or exponential calls), O(n) for n points with no intermediate allocation. The truncation means the ends are `exp(-1/(8 s^2))`, not zero (`0.249` at the default width). Machine results are double precision. Exact results are only as simple as the evaluator makes the closed form.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- F. J. Harris, *On the use of windows for harmonic analysis with the discrete Fourier transform*, Proc. IEEE **66** (1978) 51-83.
- Source: [`src/signal/windows.c`](https://github.com/stblake/mathilda/blob/main/src/signal/windows.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_windows.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_windows.c)

## Notes & additional examples

### Notes

- `GaussianWindow[x, s]` is `Exp[-x^2/(2 s^2)]` on `|x| <= 1/2`, `0` outside, with default `s = 3/10`. `s` must be positive; otherwise the call stays unevaluated.
- `s` is measured in window lengths. `scipy.signal.windows.gaussian(n, std)` measures `std` in samples, so `WindowSequence[{GaussianWindow, s}, n]` equals `gaussian(n, s (n - 1))`, or `WindowSequence[{"Gaussian", s (n - 1)}, n]`.
- The window is truncated at `|x| = 1/2`, so it is not exactly zero at the ends.
- Machine scalar, packed, `NDArray` and `Compile[]` share one helper; exact arguments give exact exponentials.
