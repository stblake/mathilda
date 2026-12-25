# ConnesWindow

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ConnesWindow[x]`**

gives the ConnesWindow window function of x: (1 - 4 x^2)^2 for |x| \<= 1/2, 0 outside.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

The squared parabola: 9/16 at the quarter points

```mathematica
In[1]:= ConnesWindow[{-0.5, -0.25, 0., 0.25, 0.5}]
Out[1]= {0.0, 0.5625, 1.0, 0.5625, 0.0}
```

Exact rationals

```mathematica
In[2]:= ConnesWindow[1/8]
Out[2]= 225/256
```

An arbitrary-precision argument

```mathematica
In[3]:= ConnesWindow[N[1/3, 20]]
Out[3]= 0.30864197530864197531
```

A packed list

```mathematica
In[4]:= ConnesWindow[Range[-0.5, 0.5, 0.125]]
Out[4]= {0.0, 0.191406, 0.5625, 0.878906, 1.0, 0.878906, 0.5625, 0.191406, 0.0}
```

The square of the Welch window, sample for sample

```mathematica
In[5]:= Max[Abs[WindowSequence[ConnesWindow, 33] - WindowSequence[WelchWindow, 33]^2]]
Out[5]= 0.0
```

About 1.43 bins of noise bandwidth

```mathematica
In[6]:= With[{w = WindowSequence[ConnesWindow, 256]}, 256 Total[w^2]/Total[w]^2]
Out[6]= 1.43417
```

The area is 8/15

```mathematica
In[7]:= NIntegrate[ConnesWindow[x], {x, -1/2, 1/2}]
Out[7]= 0.533333
```

An NDArray stays an NDArray

```mathematica
In[8]:= ConnesWindow[NDArray[{0.1, 0.4}]]
Out[8]= NDArray[{0.9216, 0.1296}]
```

## Implementation notes

**Algorithm.** `ConnesWindow` is row 15 of the `WINDOWS` table in `src/signal/windows.c`, one of 23 window heads served by the single builtin `builtin_window`. `w_connes` forms `u = 1 - 4 x^2` and returns `u*u`, the square of the Welch parabola. It uses polynomial arithmetic only. `builtin_window` dispatches on the argument types. A machine-real `x` calls the helper directly and returns its double. An exact or arbitrary-precision real (an Integer, a Rational, an MPFR number, or a closed-form real constant such as `Pi/8`, recognised by `sig_scalar_real` plus `expr_is_numeric_quantity`) goes to `closed_form`. That parses `Function[{x, a}, If[Abs[x] > 1/2, 0, body]]` from the row's exact body and evaluates it. An MPFR argument is first lifted with `SetPrecision[x, Infinity]`, evaluated exactly, and rounded once by `N` at the argument's precision. A complex or symbolic argument returns `NULL`, so the call stays unevaluated.

**Data structures.** The support test `IN_SUPPORT(x)` (`fabs(x) <= 0.5`, ends included) guards every helper. Trigonometric terms use `win_cospi`/`win_sinpi`, which reduce `t` modulo 2 before multiplying by `pi` and return exact `0, +-1` at the half-integers. The `WIN_KERNELS` macro generates the static unary kernel `WKU_connes`: its real arm calls the helper at the default parameter, and its complex arm declines any element with a nonzero imaginary part. `sig_windows_init` registers the kernel with `symtab_set_ndarray_unary_kernel` and marks it `ndk_declare_zero_is_value`, so the `0.` outside the support is a value, not an underflow that would decline the buffer. The head is `Listable | NumericFunction | Protected`, so a packed machine-real list or a real `NDArray` runs the kernel over the raw buffer in one pass and comes back packed or as an `NDArray`. The same kernel is the `Compile[]` lowering: `compile_infer.c` types the call from the symbol's registered kernel, and `compile_emit_mathfn.c` emits it at scalar and rank-1 shapes. Scalar, list, packed, `NDArray` and compiled results therefore agree bit for bit. A real-only row in `src/compile/compile_mgd_special.c` lowers `ConnesWindow` at `WorkingPrecision -> n`. `sig_window_eval` exposes the helper to `WindowSequence` and to the heads that take a window function by name: `window_weights` in `spectrum.c` (`PeriodogramArray`, `SpectrogramArray`) and `window_values` in `firdesign.c` (the band-filter designs, whose default is `HammingWindow`).

**Complexity / limits.** O(1) per point with only multiplications and additions, O(n) for n points with no intermediate allocation. Value and first derivative vanish at `x = +-1/2`; no scipy or MATLAB name corresponds. Machine results are double precision. Exact results are only as simple as the evaluator makes the closed form.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- R. H. Norton and R. Beer, *New apodizing functions for Fourier spectrometry*, J. Opt. Soc. Am. **66** (1976) 259-264.
- Source: [`src/signal/windows.c`](https://github.com/stblake/mathilda/blob/main/src/signal/windows.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)

## Notes & additional examples

### Notes

- `ConnesWindow[x]` is `(1 - 4 x^2)^2` on `|x| <= 1/2`, `0` outside: the square of `WelchWindow`, the apodization function of Connes used in Fourier-transform spectroscopy. Value and first derivative vanish at the ends.
- No scipy or MATLAB function exists for it; sample it with `WindowSequence[ConnesWindow, n]`.
- Machine scalar, packed, `NDArray` and `Compile[]` share one helper; exact arguments give exact rationals.
