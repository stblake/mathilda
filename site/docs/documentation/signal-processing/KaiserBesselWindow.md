# KaiserBesselWindow

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`KaiserBesselWindow[x]`**

gives the KaiserBesselWindow window function of x: (402 + 498 Cos\[2 Pi x\] + 99 Cos\[4 Pi x\] + Cos\[6 Pi x\])/1000 for |x| \<= 1/2, 0 outside.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

The end value is 2/1000

```mathematica
In[1]:= KaiserBesselWindow[{-0.5, -0.25, 0., 0.25, 0.5}]
Out[1]= {0.002, 0.303, 1.0, 0.303, 0.002}
```

Exactly 303/1000

```mathematica
In[2]:= KaiserBesselWindow[1/4]
Out[2]= 303/1000
```

Radicals at the eighth points

```mathematica
In[3]:= KaiserBesselWindow[1/8]
Out[3]= 1/1000 (402 - 1/Sqrt[2] + 249 Sqrt[2])
```

It approximates the Bessel-function Kaiser window with a = 3 Pi to a few parts in a thousand

```mathematica
In[4]:= Round[KaiserBesselWindow[Range[-0.5, 0.5, 0.125]] - KaiserWindow[Range[-0.5, 0.5, 0.125], 3 Pi], 0.0001]
Out[4]= {0.0014, -0.0004, -0.0017, -0.0004, 0.0, -0.0004, -0.0017, -0.0004, 0.0014}
```

As a general cosine window

```mathematica
In[5]:= Max[Abs[WindowSequence[KaiserBesselWindow, 9] - WindowSequence[{"GeneralCosine", {0.402, 0.498, 0.099, 0.001}}, 9]]]
Out[5]= 2.08167*^-17
```

About 1.8 bins of noise bandwidth

```mathematica
In[6]:= With[{w = WindowSequence[KaiserBesselWindow, 256]}, 256 Total[w^2]/Total[w]^2]
Out[6]= 1.80463
```

A visible NDArray stays an NDArray

```mathematica
In[7]:= KaiserBesselWindow[NDArray[{-0.1, 0.2}]]
Out[7]= NDArray[{0.835174, 0.474989}]
```

## Implementation notes

**Algorithm.** `KaiserBesselWindow` is row 8 of the `WINDOWS` table in `src/signal/windows.c`, one of 23 window heads served by the single builtin `builtin_window`. `w_kbessel` returns `cos_sum(C_KBESSEL, 4, x)` with `C_KBESSEL = {0.402, 0.498, 0.099, 0.001}`, Harris's four-term cosine-sum approximation to the Kaiser-Bessel window, rounded to three digits. No Bessel function is evaluated. `builtin_window` dispatches on the argument types. A machine-real `x` calls the helper directly and returns its double. An exact or arbitrary-precision real (an Integer, a Rational, an MPFR number, or a closed-form real constant such as `Pi/8`, recognised by `sig_scalar_real` plus `expr_is_numeric_quantity`) goes to `closed_form`. That parses `Function[{x, a}, If[Abs[x] > 1/2, 0, body]]` from the row's exact body and evaluates it. An MPFR argument is first lifted with `SetPrecision[x, Infinity]`, evaluated exactly, and rounded once by `N` at the argument's precision. A complex or symbolic argument returns `NULL`, so the call stays unevaluated.

**Data structures.** The support test `IN_SUPPORT(x)` (`fabs(x) <= 0.5`, ends included) guards every helper. Trigonometric terms use `win_cospi`/`win_sinpi`, which reduce `t` modulo 2 before multiplying by `pi` and return exact `0, +-1` at the half-integers. The `WIN_KERNELS` macro generates the static unary kernel `WKU_kbessel`: its real arm calls the helper at the default parameter, and its complex arm declines any element with a nonzero imaginary part. `sig_windows_init` registers the kernel with `symtab_set_ndarray_unary_kernel` and marks it `ndk_declare_zero_is_value`, so the `0.` outside the support is a value, not an underflow that would decline the buffer. The head is `Listable | NumericFunction | Protected`, so a packed machine-real list or a real `NDArray` runs the kernel over the raw buffer in one pass and comes back packed or as an `NDArray`. The same kernel is the `Compile[]` lowering: `compile_infer.c` types the call from the symbol's registered kernel, and `compile_emit_mathfn.c` emits it at scalar and rank-1 shapes. Scalar, list, packed, `NDArray` and compiled results therefore agree bit for bit. A real-only row in `src/compile/compile_mgd_special.c` lowers `KaiserBesselWindow` at `WorkingPrecision -> n`. `sig_window_eval` exposes the helper to `WindowSequence` and to the heads that take a window function by name: `window_weights` in `spectrum.c` (`PeriodogramArray`, `SpectrogramArray`) and `window_values` in `firdesign.c` (the band-filter designs, whose default is `HammingWindow`).

**Complexity / limits.** Three reduced cosines per point, O(n) for n points with no intermediate allocation. For the Bessel-function window itself use `KaiserWindow`, whose helper calls `sig_i0`. Machine results are double precision. Exact results are only as simple as the evaluator makes the closed form.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- F. J. Harris, *On the use of windows for harmonic analysis with the discrete Fourier transform*, Proc. IEEE **66** (1978) 51-83.
- Source: [`src/signal/windows.c`](https://github.com/stblake/mathilda/blob/main/src/signal/windows.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)

## Notes & additional examples

### Notes

- `KaiserBesselWindow[x]` is `(402 + 498 Cos[2 Pi x] + 99 Cos[4 Pi x] + Cos[6 Pi x])/1000` on `|x| <= 1/2`, `0` outside. This is Harris's (1978) four-term cosine-sum approximation to the Kaiser–Bessel window, rounded to three digits.
- It is a cosine sum, not a Bessel function: for the true `I0` window use `KaiserWindow[x, a]`. It is close to `KaiserWindow[x, 3 Pi]`.
- No scipy name exists; `scipy.signal.windows.general_cosine(n, [0.402, 0.498, 0.099, 0.001])` gives the same samples.
- Machine scalar, packed, `NDArray` and `Compile[]` share one helper; exact arguments give exact results.
