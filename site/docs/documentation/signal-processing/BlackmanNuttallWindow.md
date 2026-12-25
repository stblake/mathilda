# BlackmanNuttallWindow

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BlackmanNuttallWindow[x]`**

gives the BlackmanNuttallWindow window function of x: (3635819 + 4891775 Cos\[2 Pi x\] + 1365995 Cos\[4 Pi x\] + 106411 Cos\[6 Pi x\])/10000000 for |x| \<= 1/2, 0 outside.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

The end value 0.0003628 is the pedestal of Nuttall's minimum four-term window

```mathematica
In[1]:= BlackmanNuttallWindow[{-0.5, -0.25, 0., 0.25, 0.5}]
Out[1]= {0.0003628, 0.226982, 1.0, 0.226982, 0.0003628}
```

Exact at the quarter point

```mathematica
In[2]:= BlackmanNuttallWindow[1/4]
Out[2]= 17733/78125
```

Exact radicals

```mathematica
In[3]:= BlackmanNuttallWindow[1/8]
Out[3]= 1/10000000 (3635819 + 2392682 Sqrt[2])
```

The scipy nuttall window has these coefficients, so the string "Nuttall" matches this head and not NuttallWindow

```mathematica
In[4]:= Max[Abs[WindowSequence[BlackmanNuttallWindow, 9] - WindowSequence["Nuttall", 9]]]
Out[4]= 5.55112*^-17
```

A packed list

```mathematica
In[5]:= BlackmanNuttallWindow[Range[-0.5, 0.5, 0.25]]
Out[5]= {0.0003628, 0.226982, 1.0, 0.226982, 0.0003628}
```

About 1.98 bins of noise bandwidth

```mathematica
In[6]:= With[{w = WindowSequence[BlackmanNuttallWindow, 256]}, 256 Total[w^2]/Total[w]^2]
Out[6]= 1.98384
```

The area is the constant term 0.3635819

```mathematica
In[7]:= NIntegrate[BlackmanNuttallWindow[x], {x, -1/2, 1/2}]
Out[7]= 0.363582
```

## Implementation notes

**Algorithm.** `BlackmanNuttallWindow` is row 5 of the `WINDOWS` table in `src/signal/windows.c`, one of 23 window heads served by the single builtin `builtin_window`. `w_bnuttall` returns `cos_sum(C_BNUTTALL, 4, x)` with `C_BNUTTALL = {0.3635819, 0.4891775, 0.1365995, 0.0106411}`, Nuttall's minimum-sidelobe four-term window; the closed form is the same sum over `10^7`. `builtin_window` dispatches on the argument types. A machine-real `x` calls the helper directly and returns its double. An exact or arbitrary-precision real (an Integer, a Rational, an MPFR number, or a closed-form real constant such as `Pi/8`, recognised by `sig_scalar_real` plus `expr_is_numeric_quantity`) goes to `closed_form`. That parses `Function[{x, a}, If[Abs[x] > 1/2, 0, body]]` from the row's exact body and evaluates it. An MPFR argument is first lifted with `SetPrecision[x, Infinity]`, evaluated exactly, and rounded once by `N` at the argument's precision. A complex or symbolic argument returns `NULL`, so the call stays unevaluated.

**Data structures.** The support test `IN_SUPPORT(x)` (`fabs(x) <= 0.5`, ends included) guards every helper. Trigonometric terms use `win_cospi`/`win_sinpi`, which reduce `t` modulo 2 before multiplying by `pi` and return exact `0, +-1` at the half-integers. The `WIN_KERNELS` macro generates the static unary kernel `WKU_bnuttall`: its real arm calls the helper at the default parameter, and its complex arm declines any element with a nonzero imaginary part. `sig_windows_init` registers the kernel with `symtab_set_ndarray_unary_kernel` and marks it `ndk_declare_zero_is_value`, so the `0.` outside the support is a value, not an underflow that would decline the buffer. The head is `Listable | NumericFunction | Protected`, so a packed machine-real list or a real `NDArray` runs the kernel over the raw buffer in one pass and comes back packed or as an `NDArray`. The same kernel is the `Compile[]` lowering: `compile_infer.c` types the call from the symbol's registered kernel, and `compile_emit_mathfn.c` emits it at scalar and rank-1 shapes. Scalar, list, packed, `NDArray` and compiled results therefore agree bit for bit. A real-only row in `src/compile/compile_mgd_special.c` lowers `BlackmanNuttallWindow` at `WorkingPrecision -> n`. `sig_window_eval` exposes the helper to `WindowSequence` and to the heads that take a window function by name: `window_weights` in `spectrum.c` (`PeriodogramArray`, `SpectrogramArray`) and `window_values` in `firdesign.c` (the band-filter designs, whose default is `HammingWindow`).

**Complexity / limits.** Three reduced cosines per point, O(n) for n points with no intermediate allocation. `WindowSequence["Nuttall", n]` uses these coefficients (scipy's `nuttall`), so it samples this head and not `NuttallWindow`. Machine results are double precision. Exact results are only as simple as the evaluator makes the closed form.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- A. H. Nuttall, *Some windows with very good sidelobe behavior*, IEEE Trans. Acoust. Speech Signal Process. **29** (1981) 84-91.
- F. J. Harris, *On the use of windows for harmonic analysis with the discrete Fourier transform*, Proc. IEEE **66** (1978) 51-83.
- Source: [`src/signal/windows.c`](https://github.com/stblake/mathilda/blob/main/src/signal/windows.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)

## Notes & additional examples

### Notes

- `BlackmanNuttallWindow[x]` is `(3635819 + 4891775 Cos[2 Pi x] + 1365995 Cos[4 Pi x] + 106411 Cos[6 Pi x])/10^7` on `|x| <= 1/2`, `0` outside. It is the minimum-sidelobe four-term window of Nuttall (1981), about -98 dB.
- `scipy.signal.windows.nuttall` and MATLAB `nuttallwin` use these coefficients, so `WindowSequence["Nuttall", n]` samples this head. `NuttallWindow` is Nuttall's other four-term window, the one with a continuous first derivative.
- Machine scalar, packed, `NDArray` and `Compile[]` share one helper; exact arguments give exact results.
