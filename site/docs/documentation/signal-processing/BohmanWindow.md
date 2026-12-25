# BohmanWindow

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BohmanWindow[x]`**

gives the BohmanWindow window function of x: (1 - 2 Abs\[x\]) Cos\[2 Pi Abs\[x\]\] + Sin\[2 Pi Abs\[x\]\]/Pi for |x| \<= 1/2, 0 outside.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

The quarter points are 1/Pi, and the ends are exactly 0

```mathematica
In[1]:= BohmanWindow[{-0.5, -0.25, 0., 0.25, 0.5}]
Out[1]= {0.0, 0.31831, 1.0, 0.31831, 0.0}
```

Exact: 1/Pi

```mathematica
In[2]:= BohmanWindow[1/4]
Out[2]= 1/Pi
```

A mix of radicals and 1/Pi

```mathematica
In[3]:= BohmanWindow[1/8]
Out[3]= 3/(4 Sqrt[2]) + 1/(Sqrt[2] Pi)
```

The sine term at the end reduces its argument exactly, so the machine result is a clean 0

```mathematica
In[4]:= BohmanWindow[0.5]
Out[4]= 0.0
```

A packed list of nine points

```mathematica
In[5]:= BohmanWindow[Range[-0.5, 0.5, 0.125]]
Out[5]= {0.0, 0.0483024, 0.31831, 0.755409, 1.0, 0.755409, 0.31831, 0.0483024, 0.0}
```

The same samples as scipy's bohman

```mathematica
In[6]:= Max[Abs[WindowSequence[BohmanWindow, 9] - WindowSequence["Bohman", 9]]]
Out[6]= 5.55112*^-17
```

About 1.79 bins of noise bandwidth

```mathematica
In[7]:= With[{w = WindowSequence[BohmanWindow, 256]}, 256 Total[w^2]/Total[w]^2]
Out[7]= 1.79274
```

An NDArray stays an NDArray

```mathematica
In[8]:= BohmanWindow[NDArray[{0.1, 0.2, 0.3}]]
Out[8]= NDArray[{0.834311, 0.488141, 0.179124}]
```

## Implementation notes

**Algorithm.** `BohmanWindow` is row 11 of the `WINDOWS` table in `src/signal/windows.c`, one of 23 window heads served by the single builtin `builtin_window`. `w_bohman` sets `t = |x|` and returns `(1 - 2 t) win_cospi(2 t) + win_sinpi(2 t)/pi`. Both trigonometric factors go through the exact-reduction helpers, so `win_sinpi(1)` is exactly `0` and the value at `x = +-1/2` is `0.`, not the `3.9*^-17` that `sin(M_PI)` would leave. `builtin_window` dispatches on the argument types. A machine-real `x` calls the helper directly and returns its double. An exact or arbitrary-precision real (an Integer, a Rational, an MPFR number, or a closed-form real constant such as `Pi/8`, recognised by `sig_scalar_real` plus `expr_is_numeric_quantity`) goes to `closed_form`. That parses `Function[{x, a}, If[Abs[x] > 1/2, 0, body]]` from the row's exact body and evaluates it. An MPFR argument is first lifted with `SetPrecision[x, Infinity]`, evaluated exactly, and rounded once by `N` at the argument's precision. A complex or symbolic argument returns `NULL`, so the call stays unevaluated.

**Data structures.** The support test `IN_SUPPORT(x)` (`fabs(x) <= 0.5`, ends included) guards every helper. Trigonometric terms use `win_cospi`/`win_sinpi`, which reduce `t` modulo 2 before multiplying by `pi` and return exact `0, +-1` at the half-integers. The `WIN_KERNELS` macro generates the static unary kernel `WKU_bohman`: its real arm calls the helper at the default parameter, and its complex arm declines any element with a nonzero imaginary part. `sig_windows_init` registers the kernel with `symtab_set_ndarray_unary_kernel` and marks it `ndk_declare_zero_is_value`, so the `0.` outside the support is a value, not an underflow that would decline the buffer. The head is `Listable | NumericFunction | Protected`, so a packed machine-real list or a real `NDArray` runs the kernel over the raw buffer in one pass and comes back packed or as an `NDArray`. The same kernel is the `Compile[]` lowering: `compile_infer.c` types the call from the symbol's registered kernel, and `compile_emit_mathfn.c` emits it at scalar and rank-1 shapes. Scalar, list, packed, `NDArray` and compiled results therefore agree bit for bit. A real-only row in `src/compile/compile_mgd_special.c` lowers `BohmanWindow` at `WorkingPrecision -> n`. `sig_window_eval` exposes the helper to `WindowSequence` and to the heads that take a window function by name: `window_weights` in `spectrum.c` (`PeriodogramArray`, `SpectrogramArray`) and `window_values` in `firdesign.c` (the band-filter designs, whose default is `HammingWindow`).

**Complexity / limits.** O(1) per point (a few reduced trigonometric or exponential calls), O(n) for n points with no intermediate allocation. Exact input keeps `Pi` in the result (`BohmanWindow[1/4]` is `1/Pi`). Machine results are double precision. Exact results are only as simple as the evaluator makes the closed form.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- H. Bohman, *Approximate Fourier analysis of distribution functions*, Ark. Mat. **4** (1960) 99-157.
- F. J. Harris, *On the use of windows for harmonic analysis with the discrete Fourier transform*, Proc. IEEE **66** (1978) 51-83.
- Source: [`src/signal/windows.c`](https://github.com/stblake/mathilda/blob/main/src/signal/windows.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)

## Notes & additional examples

### Notes

- `BohmanWindow[x]` is `(1 - 2 Abs[x]) Cos[2 Pi Abs[x]] + Sin[2 Pi Abs[x]]/Pi` on `|x| <= 1/2`, `0` outside: the autoconvolution of a half-cosine lobe (Bohman 1960), so it is smooth with a continuous first derivative at the ends.
- Sampled, it is `scipy.signal.windows.bohman` and `WindowSequence["Bohman", n]`.
- Cosines and sines of multiples of `Pi` reduce their argument exactly, so the machine value at `x = ±1/2` is `0.` rather than `3.9*^-17`.
- Machine scalar, packed, `NDArray` and `Compile[]` share one helper; exact arguments give exact results in `Pi` and radicals.
