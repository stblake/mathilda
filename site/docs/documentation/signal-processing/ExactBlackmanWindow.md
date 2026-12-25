# ExactBlackmanWindow

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ExactBlackmanWindow[x]`**

gives the ExactBlackmanWindow window function of x: (3969 + 4620 Cos\[2 Pi x\] + 715 Cos\[4 Pi x\])/9304 for |x| \<= 1/2, 0 outside.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

Unlike BlackmanWindow, the ends do not reach zero: they stay at 8/1163

```mathematica
In[1]:= ExactBlackmanWindow[{-0.5, -0.25, 0., 0.25, 0.5}]
Out[1]= {0.00687876, 0.349742, 1.0, 0.349742, 0.00687876}
```

An exact argument gives the exact rational 1627/4652

```mathematica
In[2]:= ExactBlackmanWindow[1/4]
Out[2]= 1627/4652
```

Radicals at the eighth points

```mathematica
In[3]:= ExactBlackmanWindow[1/8]
Out[3]= 1/9304 (3969 + 2310 Sqrt[2])
```

An arbitrary-precision argument is evaluated exactly and rounded once

```mathematica
In[4]:= ExactBlackmanWindow[N[1/2, 25]]
Out[4]= 0.006878761822871883061049011
```

Seven symmetric samples

```mathematica
In[5]:= WindowSequence[ExactBlackmanWindow, 7]
Out[5]= {0.00687876, 0.139886, 0.636447, 1.0, 0.636447, 0.139886, 0.00687876}
```

The exact difference from the rounded Blackman coefficients at the quarter point and the end

```mathematica
In[6]:= ExactBlackmanWindow[{1/4, 1/2}] - BlackmanWindow[{1/4, 1/2}]
Out[6]= {1133/116300, 8/1163}
```

Noise bandwidth about 1.70 bins, slightly narrower than the rounded Blackman

```mathematica
In[7]:= With[{w = WindowSequence[ExactBlackmanWindow, 256]}, 256 Total[w^2]/Total[w]^2]
Out[7]= 1.70013
```

The array form compiles

```mathematica
In[8]:= CompileDiagnostics[{{v, _Real, 1}}, ExactBlackmanWindow[v]]
Out[8]= {"Compiled" -> True, "ResultType" -> "Array", "Instructions" -> 12, "CommonSubexpressions" -> 0, "InstructionsUnoptimized" -> 12}
```

## Implementation notes

**Algorithm.** `ExactBlackmanWindow` is row 3 of the `WINDOWS` table in `src/signal/windows.c`, one of 23 window heads served by the single builtin `builtin_window`. `w_xblack` returns `cos_sum(C_XBLACK, 3, x)` with `C_XBLACK = {3969, 4620, 715}/9304`, Blackman's unrounded coefficients (7938, 9240, 1430)/18608 in lowest terms. `builtin_window` dispatches on the argument types. A machine-real `x` calls the helper directly and returns its double. An exact or arbitrary-precision real (an Integer, a Rational, an MPFR number, or a closed-form real constant such as `Pi/8`, recognised by `sig_scalar_real` plus `expr_is_numeric_quantity`) goes to `closed_form`. That parses `Function[{x, a}, If[Abs[x] > 1/2, 0, body]]` from the row's exact body and evaluates it. An MPFR argument is first lifted with `SetPrecision[x, Infinity]`, evaluated exactly, and rounded once by `N` at the argument's precision. A complex or symbolic argument returns `NULL`, so the call stays unevaluated.

**Data structures.** The support test `IN_SUPPORT(x)` (`fabs(x) <= 0.5`, ends included) guards every helper. Trigonometric terms use `win_cospi`/`win_sinpi`, which reduce `t` modulo 2 before multiplying by `pi` and return exact `0, +-1` at the half-integers. The `WIN_KERNELS` macro generates the static unary kernel `WKU_xblack`: its real arm calls the helper at the default parameter, and its complex arm declines any element with a nonzero imaginary part. `sig_windows_init` registers the kernel with `symtab_set_ndarray_unary_kernel` and marks it `ndk_declare_zero_is_value`, so the `0.` outside the support is a value, not an underflow that would decline the buffer. The head is `Listable | NumericFunction | Protected`, so a packed machine-real list or a real `NDArray` runs the kernel over the raw buffer in one pass and comes back packed or as an `NDArray`. The same kernel is the `Compile[]` lowering: `compile_infer.c` types the call from the symbol's registered kernel, and `compile_emit_mathfn.c` emits it at scalar and rank-1 shapes. Scalar, list, packed, `NDArray` and compiled results therefore agree bit for bit. A real-only row in `src/compile/compile_mgd_special.c` lowers `ExactBlackmanWindow` at `WorkingPrecision -> n`. `sig_window_eval` exposes the helper to `WindowSequence` and to the heads that take a window function by name: `window_weights` in `spectrum.c` (`PeriodogramArray`, `SpectrogramArray`) and `window_values` in `firdesign.c` (the band-filter designs, whose default is `HammingWindow`).

**Complexity / limits.** Two reduced cosines per point, O(n) for n points with no intermediate allocation. The coefficients do not sum to zero at `x = +-1/2`, so the window keeps a pedestal of `8/1163` there in both the machine and the exact paths. Machine results are double precision. Exact results are only as simple as the evaluator makes the closed form.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- F. J. Harris, *On the use of windows for harmonic analysis with the discrete Fourier transform*, Proc. IEEE **66** (1978) 51-83.
- Source: [`src/signal/windows.c`](https://github.com/stblake/mathilda/blob/main/src/signal/windows.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)

## Notes & additional examples

### Notes

- `ExactBlackmanWindow[x]` is `(3969 + 4620 Cos[2 Pi x] + 715 Cos[4 Pi x])/9304` on `|x| <= 1/2`, `0` outside: Blackman's coefficients 7938/18608, 9240/18608, 1430/18608 before rounding to 0.42/0.5/0.08.
- The exact coefficients place zeros on the third and fourth sidelobes (Harris 1978). The window does not vanish at its ends, unlike `BlackmanWindow`.
- No scipy shortcut exists; `scipy.signal.windows.general_cosine(n, [7938, 9240, 1430]/18608)` gives the same samples, and so does `WindowSequence[{"GeneralCosine", {3969, 4620, 715}/9304}, n]`.
- Machine scalar, packed list, `NDArray` and `Compile[]` share one helper; exact arguments give exact rationals and radicals.
