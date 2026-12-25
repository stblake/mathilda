# ParzenWindow

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ParzenWindow[x]`**

gives the ParzenWindow window function of x: If\[Abs\[x\] \<= 1/4, 1 - 24 x^2 + 48 Abs\[x\]^3, 2 (1 - 2 Abs\[x\])^3\] for |x| \<= 1/2, 0 outside.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

The two cubic pieces meet at |x| = 1/4 with value 1/4

```mathematica
In[1]:= ParzenWindow[{-0.5, -0.25, 0., 0.25, 0.5}]
Out[1]= {0.0, 0.25, 1.0, 0.25, 0.0}
```

The inner cubic piece: 1 - 24 x^2 + 48 |x|^3

```mathematica
In[2]:= ParzenWindow[1/8]
Out[2]= 23/32
```

The outer piece: 2 (1 - 2 |x|)^3

```mathematica
In[3]:= ParzenWindow[3/8]
Out[3]= 1/32
```

A packed list of nine points

```mathematica
In[4]:= ParzenWindow[Range[-0.5, 0.5, 0.125]]
Out[4]= {0.0, 0.03125, 0.25, 0.71875, 1.0, 0.71875, 0.25, 0.03125, 0.0}
```

The head is sampled with zero ends; scipy's parzen uses half-width n/2, so its ends are nonzero

```mathematica
In[5]:= {WindowSequence[ParzenWindow, 5], WindowSequence["Parzen", 5]}
Out[5]= {{0.0, 0.25, 1.0, 0.25, 0.0}, {0.016, 0.424, 1.0, 0.424, 0.016}}
```

About 1.92 bins of noise bandwidth

```mathematica
In[6]:= With[{w = WindowSequence[ParzenWindow, 256]}, 256 Total[w^2]/Total[w]^2]
Out[6]= 1.92498
```

The area is 3/8

```mathematica
In[7]:= NIntegrate[ParzenWindow[x], {x, -1/2, 1/2}]
Out[7]= 0.375
```

An NDArray stays an NDArray

```mathematica
In[8]:= ParzenWindow[NDArray[{0.2, 0.3}]]
Out[8]= NDArray[{0.424, 0.128}]
```

## Implementation notes

**Algorithm.** `ParzenWindow` is row 12 of the `WINDOWS` table in `src/signal/windows.c`, one of 23 window heads served by the single builtin `builtin_window`. `w_parzen` is piecewise in `t = |x|`: `1 - 24 t^2 + 48 t^3` for `t <= 1/4` and `2 (1 - 2 t)^3` beyond, evaluated with plain multiplications (no `pow`). The closed form is the same pair as an `If` on `Abs[x] <= 1/4`. `builtin_window` dispatches on the argument types. A machine-real `x` calls the helper directly and returns its double. An exact or arbitrary-precision real (an Integer, a Rational, an MPFR number, or a closed-form real constant such as `Pi/8`, recognised by `sig_scalar_real` plus `expr_is_numeric_quantity`) goes to `closed_form`. That parses `Function[{x, a}, If[Abs[x] > 1/2, 0, body]]` from the row's exact body and evaluates it. An MPFR argument is first lifted with `SetPrecision[x, Infinity]`, evaluated exactly, and rounded once by `N` at the argument's precision. A complex or symbolic argument returns `NULL`, so the call stays unevaluated.

**Data structures.** The support test `IN_SUPPORT(x)` (`fabs(x) <= 0.5`, ends included) guards every helper. Trigonometric terms use `win_cospi`/`win_sinpi`, which reduce `t` modulo 2 before multiplying by `pi` and return exact `0, +-1` at the half-integers. The `WIN_KERNELS` macro generates the static unary kernel `WKU_parzen`: its real arm calls the helper at the default parameter, and its complex arm declines any element with a nonzero imaginary part. `sig_windows_init` registers the kernel with `symtab_set_ndarray_unary_kernel` and marks it `ndk_declare_zero_is_value`, so the `0.` outside the support is a value, not an underflow that would decline the buffer. The head is `Listable | NumericFunction | Protected`, so a packed machine-real list or a real `NDArray` runs the kernel over the raw buffer in one pass and comes back packed or as an `NDArray`. The same kernel is the `Compile[]` lowering: `compile_infer.c` types the call from the symbol's registered kernel, and `compile_emit_mathfn.c` emits it at scalar and rank-1 shapes. Scalar, list, packed, `NDArray` and compiled results therefore agree bit for bit. A real-only row in `src/compile/compile_mgd_special.c` lowers `ParzenWindow` at `WorkingPrecision -> n`. `sig_window_eval` exposes the helper to `WindowSequence` and to the heads that take a window function by name: `window_weights` in `spectrum.c` (`PeriodogramArray`, `SpectrogramArray`) and `window_values` in `firdesign.c` (the band-filter designs, whose default is `HammingWindow`).

**Complexity / limits.** O(1) per point with only multiplications and additions, O(n) for n points with no intermediate allocation. The named `"Parzen"` sequence of `WindowSequence` follows scipy's grid (half-width `n/2`, nonzero ends), so it differs from `WindowSequence[ParzenWindow, n]`. Machine results are double precision. Exact results are only as simple as the evaluator makes the closed form.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- E. Parzen, *Mathematical considerations in the estimation of spectra*, Technometrics **3** (1961) 167-190.
- F. J. Harris, *On the use of windows for harmonic analysis with the discrete Fourier transform*, Proc. IEEE **66** (1978) 51-83.
- Source: [`src/signal/windows.c`](https://github.com/stblake/mathilda/blob/main/src/signal/windows.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)

## Notes & additional examples

### Notes

- `ParzenWindow[x]` is the piecewise cubic `1 - 24 x^2 + 48 Abs[x]^3` for `|x| <= 1/4` and `2 (1 - 2 Abs[x])^3` for `1/4 < |x| <= 1/2`, `0` outside: a cubic B-spline scaled to unit width (Parzen 1961), four boxes convolved together.
- `scipy.signal.windows.parzen(n)` (and `WindowSequence["Parzen", n]`) places the window's half-width at `n/2` samples, so its end samples are nonzero; `WindowSequence[ParzenWindow, n]` puts the zeros on the first and last samples.
- Machine scalar, packed, `NDArray` and `Compile[]` share one helper; exact arguments give exact rationals.
