# BartlettHannWindow

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BartlettHannWindow[x]`**

gives the BartlettHannWindow window function of x: 31/50 - 12/25 Abs\[x\] + 19/50 Cos\[2 Pi x\] for |x| \<= 1/2, 0 outside.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

The same five values as the Hann window, though the shapes differ between them

```mathematica
In[1]:= BartlettHannWindow[{-0.5, -0.25, 0., 0.25, 0.5}]
Out[1]= {0.0, 0.5, 1.0, 0.5, 0.0}
```

Exact at an eighth point, where it differs from Hann

```mathematica
In[2]:= BartlettHannWindow[1/8]
Out[2]= 14/25 + 19/(50 Sqrt[2])
```

The triangular term lifts the shoulders slightly

```mathematica
In[3]:= BartlettHannWindow[1/8] - HannWindow[1/8] // N
Out[3]= -0.0248528
```

An arbitrary-precision argument is evaluated exactly and rounded once at its precision

```mathematica
In[4]:= BartlettHannWindow[N[1/3, 20]]
Out[4]= 0.27000000000000000000
```

A packed list

```mathematica
In[5]:= BartlettHannWindow[Range[-0.5, 0.5, 0.125]]
Out[5]= {0.0, 0.171299, 0.5, 0.828701, 1.0, 0.828701, 0.5, 0.171299, 0.0}
```

Identical to scipy's barthann samples

```mathematica
In[6]:= Max[Abs[WindowSequence[BartlettHannWindow, 33] - WindowSequence["BartlettHann", 33]]]
Out[6]= 0.0
```

About 1.46 bins of noise bandwidth

```mathematica
In[7]:= With[{w = WindowSequence[BartlettHannWindow, 256]}, 256 Total[w^2]/Total[w]^2]
Out[7]= 1.46156
```

## Implementation notes

**Algorithm.** `BartlettHannWindow` is row 10 of the `WINDOWS` table in `src/signal/windows.c`, one of 23 window heads served by the single builtin `builtin_window`. `w_bhann` returns `0.62 - 0.48 |x| + 0.38 win_cospi(2 x)`. The closed form is written with exact rationals, `31/50 - 12/25 Abs[x] + 19/50 Cos[2 Pi x]`, so exact input gives exact output. `builtin_window` dispatches on the argument types. A machine-real `x` calls the helper directly and returns its double. An exact or arbitrary-precision real (an Integer, a Rational, an MPFR number, or a closed-form real constant such as `Pi/8`, recognised by `sig_scalar_real` plus `expr_is_numeric_quantity`) goes to `closed_form`. That parses `Function[{x, a}, If[Abs[x] > 1/2, 0, body]]` from the row's exact body and evaluates it. An MPFR argument is first lifted with `SetPrecision[x, Infinity]`, evaluated exactly, and rounded once by `N` at the argument's precision. A complex or symbolic argument returns `NULL`, so the call stays unevaluated.

**Data structures.** The support test `IN_SUPPORT(x)` (`fabs(x) <= 0.5`, ends included) guards every helper. Trigonometric terms use `win_cospi`/`win_sinpi`, which reduce `t` modulo 2 before multiplying by `pi` and return exact `0, +-1` at the half-integers. The `WIN_KERNELS` macro generates the static unary kernel `WKU_bhann`: its real arm calls the helper at the default parameter, and its complex arm declines any element with a nonzero imaginary part. `sig_windows_init` registers the kernel with `symtab_set_ndarray_unary_kernel` and marks it `ndk_declare_zero_is_value`, so the `0.` outside the support is a value, not an underflow that would decline the buffer. The head is `Listable | NumericFunction | Protected`, so a packed machine-real list or a real `NDArray` runs the kernel over the raw buffer in one pass and comes back packed or as an `NDArray`. The same kernel is the `Compile[]` lowering: `compile_infer.c` types the call from the symbol's registered kernel, and `compile_emit_mathfn.c` emits it at scalar and rank-1 shapes. Scalar, list, packed, `NDArray` and compiled results therefore agree bit for bit. A real-only row in `src/compile/compile_mgd_special.c` lowers `BartlettHannWindow` at `WorkingPrecision -> n`. `sig_window_eval` exposes the helper to `WindowSequence` and to the heads that take a window function by name: `window_weights` in `spectrum.c` (`PeriodogramArray`, `SpectrogramArray`) and `window_values` in `firdesign.c` (the band-filter designs, whose default is `HammingWindow`).

**Complexity / limits.** O(1) per point (a few reduced trigonometric or exponential calls), O(n) for n points with no intermediate allocation. This window is the reason `closed_form` evaluates an arbitrary-precision argument exactly. At `x = 1/2`, evaluating `0.62 - 0.24 - 0.38` in MPFR left a residue of `-1.6*^-55`. Instead the argument is lifted with `SetPrecision[x, Infinity]`, the form is evaluated exactly, and `N` rounds once at the argument's precision. Machine results are double precision. Exact results are only as simple as the evaluator makes the closed form.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- Y. H. Ha and J. A. Pearce, *A new window and comparison to standard windows*, IEEE Trans. Acoust. Speech Signal Process. **37** (1989) 298-301.
- Source: [`src/signal/windows.c`](https://github.com/stblake/mathilda/blob/main/src/signal/windows.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)

## Notes & additional examples

### Notes

- `BartlettHannWindow[x]` is `0.62 - 0.48 Abs[x] + 0.38 Cos[2 Pi x]` on `|x| <= 1/2`, `0` outside (exactly `31/50 - 12/25 Abs[x] + 19/50 Cos[2 Pi x]` for exact input): the Bartlett–Hann window of Ha and Pearce (1989).
- `WindowSequence[BartlettHannWindow, n]` equals `scipy.signal.windows.barthann(n)`, MATLAB `barthannwin(n)` and `WindowSequence["BartlettHann", n]`.
- Machine scalar, packed, `NDArray` and `Compile[]` share one helper. An arbitrary-precision argument is taken at its exact dyadic value, evaluated exactly and rounded once. That avoids a cancellation residue at the end, where `0.62 - 0.24 - 0.38` would otherwise leave about `1e-55`.
