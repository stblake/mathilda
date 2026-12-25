# BlackmanWindow

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BlackmanWindow[x]`**

gives the BlackmanWindow window function of x: 21/50 + Cos\[2 Pi x\]/2 + 2/25 Cos\[4 Pi x\] for |x| \<= 1/2, 0 outside.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

The inner half of the window, from 0.34 at the quarter points up to 1

```mathematica
In[1]:= BlackmanWindow[{-0.25, -0.125, 0., 0.125, 0.25}]
Out[1]= {0.34, 0.773553, 1.0, 0.773553, 0.34}
```

An exact argument gives 17/50

```mathematica
In[2]:= BlackmanWindow[1/4]
Out[2]= 17/50
```

Exact arithmetic puts the end exactly at 0, since 21/50 - 1/2 + 2/25 = 0

```mathematica
In[3]:= BlackmanWindow[1/2]
Out[3]= 0
```

In machine arithmetic the end is a roundoff residue of the three coefficients, as in scipy's blackman

```mathematica
In[4]:= BlackmanWindow[0.5]
Out[4]= -1.38778*^-17
```

A visible NDArray stays an NDArray

```mathematica
In[5]:= BlackmanWindow[NDArray[{0., 0.1, 0.2, 0.3}]]
Out[5]= NDArray[{1.0, 0.84923, 0.509787, 0.20077}]
```

The head and the scipy name use the same coefficients

```mathematica
In[6]:= Max[Abs[WindowSequence[BlackmanWindow, 64] - WindowSequence["Blackman", 64]]]
Out[6]= 5.55112*^-16
```

About 1.73 bins of noise bandwidth

```mathematica
In[7]:= With[{w = WindowSequence[BlackmanWindow, 256]}, 256 Total[w^2]/Total[w]^2]
Out[7]= 1.73353
```

The area of a cosine-sum window is its constant term, 21/50

```mathematica
In[8]:= NIntegrate[BlackmanWindow[x], {x, -1/2, 1/2}]
Out[8]= 0.42
```

## Implementation notes

**Algorithm.** `BlackmanWindow` is row 2 of the `WINDOWS` table in `src/signal/windows.c`, one of 23 window heads served by the single builtin `builtin_window`. `w_blackman` returns `cos_sum(C_BLACKMAN, 3, x)` with `C_BLACKMAN = {21/50, 1/2, 2/25}`: `0.42 + 0.5 cos 2 pi x + 0.08 cos 4 pi x`. `builtin_window` dispatches on the argument types. A machine-real `x` calls the helper directly and returns its double. An exact or arbitrary-precision real (an Integer, a Rational, an MPFR number, or a closed-form real constant such as `Pi/8`, recognised by `sig_scalar_real` plus `expr_is_numeric_quantity`) goes to `closed_form`. That parses `Function[{x, a}, If[Abs[x] > 1/2, 0, body]]` from the row's exact body and evaluates it. An MPFR argument is first lifted with `SetPrecision[x, Infinity]`, evaluated exactly, and rounded once by `N` at the argument's precision. A complex or symbolic argument returns `NULL`, so the call stays unevaluated.

**Data structures.** The support test `IN_SUPPORT(x)` (`fabs(x) <= 0.5`, ends included) guards every helper. Trigonometric terms use `win_cospi`/`win_sinpi`, which reduce `t` modulo 2 before multiplying by `pi` and return exact `0, +-1` at the half-integers. The `WIN_KERNELS` macro generates the static unary kernel `WKU_blackman`: its real arm calls the helper at the default parameter, and its complex arm declines any element with a nonzero imaginary part. `sig_windows_init` registers the kernel with `symtab_set_ndarray_unary_kernel` and marks it `ndk_declare_zero_is_value`, so the `0.` outside the support is a value, not an underflow that would decline the buffer. The head is `Listable | NumericFunction | Protected`, so a packed machine-real list or a real `NDArray` runs the kernel over the raw buffer in one pass and comes back packed or as an `NDArray`. The same kernel is the `Compile[]` lowering: `compile_infer.c` types the call from the symbol's registered kernel, and `compile_emit_mathfn.c` emits it at scalar and rank-1 shapes. Scalar, list, packed, `NDArray` and compiled results therefore agree bit for bit. A real-only row in `src/compile/compile_mgd_special.c` lowers `BlackmanWindow` at `WorkingPrecision -> n`. `sig_window_eval` exposes the helper to `WindowSequence` and to the heads that take a window function by name: `window_weights` in `spectrum.c` (`PeriodogramArray`, `SpectrogramArray`) and `window_values` in `firdesign.c` (the band-filter designs, whose default is `HammingWindow`).

**Complexity / limits.** Two reduced cosines per point, O(n) for n points with no intermediate allocation. At `x = +-1/2` the cosines are exactly `-1` and `+1`, but `0.42 - 0.5 + 0.08` is not exactly `0` in binary floating point, so the machine value there is `-1.39*^-17` (the same residue scipy's `blackman` returns); the exact closed form gives `0`. Machine results are double precision. Exact results are only as simple as the evaluator makes the closed form.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- R. B. Blackman and J. W. Tukey, *The Measurement of Power Spectra* (Dover, 1958).
- F. J. Harris, *On the use of windows for harmonic analysis with the discrete Fourier transform*, Proc. IEEE **66** (1978) 51-83.
- Source: [`src/signal/windows.c`](https://github.com/stblake/mathilda/blob/main/src/signal/windows.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)

## Notes & additional examples

### Notes

- `BlackmanWindow[x]` is `21/50 + 1/2 Cos[2 Pi x] + 2/25 Cos[4 Pi x]` (0.42, 0.5, 0.08) on `|x| <= 1/2`, `0` outside.
- These are the conventional Blackman coefficients of `scipy.signal.windows.blackman` and MATLAB `blackman`; `WindowSequence[BlackmanWindow, n]` and `WindowSequence["Blackman", n]` agree to roundoff. `ExactBlackmanWindow` uses the unrounded coefficients that null the third and fourth sidelobes.
- At `x = ±1/2` the three coefficients cancel. Exact arguments give exactly `0`; a machine argument leaves about `-1.4*^-17`, the same value scipy returns.
- One C helper serves machine scalars, packed lists, `NDArray` and `Compile[]`. Exact and arbitrary-precision arguments give the closed form; complex and symbolic arguments stay unevaluated.
