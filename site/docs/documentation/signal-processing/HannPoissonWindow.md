# HannPoissonWindow

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`HannPoissonWindow[x]`**

gives the HannPoissonWindow window function of x, (1 + Cos\[2 Pi x\])/2 Exp\[-2 a Abs\[x\]\] for |x| \<= 1/2 and 0 outside, with a = 1; HannPoissonWindow\[x, a\] uses the parameter a.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

The Hann factor forces the ends to 0

```mathematica
In[1]:= HannPoissonWindow[{-0.5, -0.25, 0., 0.25, 0.5}]
Out[1]= {0.0, 0.303265, 1.0, 0.303265, 0.0}
```

Exact: 1/(2 Sqrt[E]) with the default a = 1

```mathematica
In[2]:= HannPoissonWindow[1/4]
Out[2]= 1/(2 Sqrt[E])
```

The parameter 2 sharpens the peak

```mathematica
In[3]:= HannPoissonWindow[{-0.5, -0.25, 0., 0.25, 0.5}, 2]
Out[3]= {0.0, 0.18394, 1.0, 0.18394, 0.0}
```

An exact parameter

```mathematica
In[4]:= HannPoissonWindow[1/4, 2]
Out[4]= 1/(2 E)
```

The parameter 0 leaves the plain Hann window

```mathematica
In[5]:= HannPoissonWindow[Range[-0.5, 0.5, 0.125], 0] == HannWindow[Range[-0.5, 0.5, 0.125]]
Out[5]= True
```

The product of HannWindow and PoissonWindow with the same a

```mathematica
In[6]:= HannPoissonWindow[Range[-0.5, 0.5, 0.25], 1] == HannWindow[Range[-0.5, 0.5, 0.25]] PoissonWindow[Range[-0.5, 0.5, 0.25], 1]
Out[6]= True
```

The parameter form inside WindowSequence

```mathematica
In[7]:= WindowSequence[{HannPoissonWindow, 2}, 7]
Out[7]= {0.0, 0.0658993, 0.385063, 1.0, 0.385063, 0.0658993, 0.0}
```

About 1.74 bins of noise bandwidth

```mathematica
In[8]:= With[{w = WindowSequence[HannPoissonWindow, 256]}, 256 Total[w^2]/Total[w]^2]
Out[8]= 1.74011
```

## Implementation notes

**Algorithm.** `HannPoissonWindow` is row 19 of the `WINDOWS` table in `src/signal/windows.c`, one of 23 window heads served by the single builtin `builtin_window`. `w_hpoisson(x, a)` returns `0.5 (1 + win_cospi(2 x)) exp(-2 a |x|)`, the product of the Hann and Poisson helpers' formulas, evaluated in one expression. Default `1` (exact source `"1"`), validity `p_any`. `builtin_window` dispatches on the argument types. A machine-real `x` (with a machine or integer parameter) calls the helper directly and returns its double. An exact or arbitrary-precision real (an Integer, a Rational, an MPFR number, or a closed-form real constant such as `Pi/8`, recognised by `sig_scalar_real` plus `expr_is_numeric_quantity`) goes to `closed_form`. That parses `Function[{x, a}, If[Abs[x] > 1/2, 0, body]]` from the row's exact body and evaluates it. An MPFR argument is first lifted with `SetPrecision[x, Infinity]`, evaluated exactly, and rounded once by `N` at the argument's precision. A complex or symbolic argument returns `NULL`, so the call stays unevaluated.

**Data structures.** The support test `IN_SUPPORT(x)` (`fabs(x) <= 0.5`, ends included) guards every helper. Trigonometric terms use `win_cospi`/`win_sinpi`, which reduce `t` modulo 2 before multiplying by `pi` and return exact `0, +-1` at the half-integers. The `WIN_KERNELS` macro generates the static unary kernel `WKU_hpoisson`: its real arm calls the helper at the default parameter, and its complex arm declines any element with a nonzero imaginary part. It also generates the binary kernel `WKB_hpoisson`, which checks the parameter's validity per element. `sig_windows_init` registers both kernels with `symtab_set_ndarray_unary_kernel`/`symtab_set_ndarray_binary_kernel` and marks them `ndk_declare_zero_is_value`, so the `0.` outside the support is a value, not an underflow that would decline the buffer. The head is `Listable | NumericFunction | Protected`, so a packed machine-real list or a real `NDArray` runs the kernel over the raw buffer in one pass and comes back packed or as an `NDArray`. The same kernel is the `Compile[]` lowering: `compile_infer.c` types the call from the symbol's registered kernel, and `compile_emit_mathfn.c` emits it at scalar and rank-1 shapes. Scalar, list, packed, `NDArray` and compiled results therefore agree bit for bit. A real-only row in `src/compile/compile_mgd_special.c` lowers `HannPoissonWindow` at `WorkingPrecision -> n`. `sig_window_eval` exposes the helper to `WindowSequence` and to the heads that take a window function by name: `window_weights` in `spectrum.c` (`PeriodogramArray`, `SpectrogramArray`) and `window_values` in `firdesign.c` (the band-filter designs, whose default is `HammingWindow`).

**Complexity / limits.** O(1) per point (a few reduced trigonometric or exponential calls), O(n) for n points with no intermediate allocation. The Hann factor makes the ends exactly `0.` for every `a`. Machine results are double precision. Exact results are only as simple as the evaluator makes the closed form.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- F. J. Harris, *On the use of windows for harmonic analysis with the discrete Fourier transform*, Proc. IEEE **66** (1978) 51-83.
- Source: [`src/signal/windows.c`](https://github.com/stblake/mathilda/blob/main/src/signal/windows.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_windows.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_windows.c)

## Notes & additional examples

### Notes

- `HannPoissonWindow[x, a]` is `(1 + Cos[2 Pi x])/2 Exp[-2 a Abs[x]]` on `|x| <= 1/2`, `0` outside, with default `a = 1`: the product of `HannWindow[x]` and `PoissonWindow[x, a]`. Any real `a` is accepted.
- For large enough `a` (about 2 and above) the transform has no sidelobes at all, only a monotone decay (Harris 1978), at the price of a wide main lobe.
- There is no scipy or MATLAB function for it; sample it with `WindowSequence[{HannPoissonWindow, a}, n]`.
- Machine scalar, packed, `NDArray` and `Compile[]` share one helper; exact arguments give exact results.
