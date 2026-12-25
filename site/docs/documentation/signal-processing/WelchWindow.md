# WelchWindow

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`WelchWindow[x]`**

gives the WelchWindow window function of x: 1 - 4 x^2 for |x| \<= 1/2, 0 outside.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

A parabola, 3/4 at the quarter points

```mathematica
In[1]:= WelchWindow[{-0.5, -0.25, 0., 0.25, 0.5}]
Out[1]= {0.0, 0.75, 1.0, 0.75, 0.0}
```

Exact rationals

```mathematica
In[2]:= WelchWindow[1/8]
Out[2]= 15/16
```

0 outside

```mathematica
In[3]:= WelchWindow[0.6]
Out[3]= 0.0
```

A packed list of nine points

```mathematica
In[4]:= WelchWindow[Range[-0.5, 0.5, 0.125]]
Out[4]= {0.0, 0.4375, 0.75, 0.9375, 1.0, 0.9375, 0.75, 0.4375, 0.0}
```

Seven symmetric samples

```mathematica
In[5]:= WindowSequence[WelchWindow, 7]
Out[5]= {0.0, 0.555556, 0.888889, 1.0, 0.888889, 0.555556, 0.0}
```

About 1.2 bins of noise bandwidth

```mathematica
In[6]:= With[{w = WindowSequence[WelchWindow, 256]}, 256 Total[w^2]/Total[w]^2]
Out[6]= 1.20474
```

The area is 2/3

```mathematica
In[7]:= NIntegrate[WelchWindow[x], {x, -1/2, 1/2}]
Out[7]= 0.666667
```

Compiled over an array

```mathematica
In[8]:= Compile[{{v, _Real, 1}}, WelchWindow[v]][{-0.25, 0.1}]
Out[8]= {0.75, 0.96}
```

## Implementation notes

**Algorithm.** `WelchWindow` is row 16 of the `WINDOWS` table in `src/signal/windows.c`, one of 23 window heads served by the single builtin `builtin_window`. `w_welch` returns the parabola `1 - 4 x^2`, with polynomial arithmetic only. `builtin_window` dispatches on the argument types. A machine-real `x` calls the helper directly and returns its double. An exact or arbitrary-precision real (an Integer, a Rational, an MPFR number, or a closed-form real constant such as `Pi/8`, recognised by `sig_scalar_real` plus `expr_is_numeric_quantity`) goes to `closed_form`. That parses `Function[{x, a}, If[Abs[x] > 1/2, 0, body]]` from the row's exact body and evaluates it. An MPFR argument is first lifted with `SetPrecision[x, Infinity]`, evaluated exactly, and rounded once by `N` at the argument's precision. A complex or symbolic argument returns `NULL`, so the call stays unevaluated.

**Data structures.** The support test `IN_SUPPORT(x)` (`fabs(x) <= 0.5`, ends included) guards every helper. Trigonometric terms use `win_cospi`/`win_sinpi`, which reduce `t` modulo 2 before multiplying by `pi` and return exact `0, +-1` at the half-integers. The `WIN_KERNELS` macro generates the static unary kernel `WKU_welch`: its real arm calls the helper at the default parameter, and its complex arm declines any element with a nonzero imaginary part. `sig_windows_init` registers the kernel with `symtab_set_ndarray_unary_kernel` and marks it `ndk_declare_zero_is_value`, so the `0.` outside the support is a value, not an underflow that would decline the buffer. The head is `Listable | NumericFunction | Protected`, so a packed machine-real list or a real `NDArray` runs the kernel over the raw buffer in one pass and comes back packed or as an `NDArray`. The same kernel is the `Compile[]` lowering: `compile_infer.c` types the call from the symbol's registered kernel, and `compile_emit_mathfn.c` emits it at scalar and rank-1 shapes. Scalar, list, packed, `NDArray` and compiled results therefore agree bit for bit. A real-only row in `src/compile/compile_mgd_special.c` lowers `WelchWindow` at `WorkingPrecision -> n`. `sig_window_eval` exposes the helper to `WindowSequence` and to the heads that take a window function by name: `window_weights` in `spectrum.c` (`PeriodogramArray`, `SpectrogramArray`) and `window_values` in `firdesign.c` (the band-filter designs, whose default is `HammingWindow`).

**Complexity / limits.** O(1) per point with only multiplications and additions, O(n) for n points with no intermediate allocation. `ConnesWindow` is the same expression squared. Machine results are double precision. Exact results are only as simple as the evaluator makes the closed form.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- P. D. Welch, *The use of fast Fourier transform for the estimation of power spectra: a method based on time averaging over short, modified periodograms*, IEEE Trans. Audio Electroacoust. **15** (1967) 70-73.
- Source: [`src/signal/windows.c`](https://github.com/stblake/mathilda/blob/main/src/signal/windows.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)

## Notes & additional examples

### Notes

- `WelchWindow[x]` is the parabola `1 - 4 x^2` on `|x| <= 1/2`, `0` outside: the window Welch (1967) proposed for averaged periodograms (also called the Riesz window).
- Neither scipy nor MATLAB has a named function for it; sample it with `WindowSequence[WelchWindow, n]`. Note that `scipy.signal.welch` is the averaged-periodogram *method*, which uses a Hann window by default.
- `ConnesWindow` is its square.
- Machine scalar, packed, `NDArray` and `Compile[]` share one helper; exact arguments give exact rationals.
