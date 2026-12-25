# BlackmanHarrisWindow

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BlackmanHarrisWindow[x]`**

gives the BlackmanHarrisWindow window function of x: (35875 + 48829 Cos\[2 Pi x\] + 14128 Cos\[4 Pi x\] + 1168 Cos\[6 Pi x\])/100000 for |x| \<= 1/2, 0 outside.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

The ends are 6/100000, a tiny pedestal

```mathematica
In[1]:= BlackmanHarrisWindow[{-0.5, -0.25, 0., 0.25, 0.5}]
Out[1]= {0.00006, 0.21747, 1.0, 0.21747, 0.00006}
```

An exact rational at the quarter point

```mathematica
In[2]:= BlackmanHarrisWindow[1/4]
Out[2]= 21747/100000
```

The end value is exactly 3/50000

```mathematica
In[3]:= BlackmanHarrisWindow[1/2]
Out[3]= 3/50000
```

A packed list of nine points

```mathematica
In[4]:= BlackmanHarrisWindow[Range[-0.5, 0.5, 0.125]]
Out[4]= {0.00006, 0.0217358, 0.21747, 0.695764, 1.0, 0.695764, 0.21747, 0.0217358, 0.00006}
```

The head and scipy's blackmanharris agree to roundoff

```mathematica
In[5]:= Max[Abs[WindowSequence[BlackmanHarrisWindow, 128] - WindowSequence["BlackmanHarris", 128]]]
Out[5]= 4.996*^-16
```

About 2 bins of noise bandwidth and a coherent gain near 0.359

```mathematica
In[6]:= With[{w = WindowSequence[BlackmanHarrisWindow, 256]}, {256 Total[w^2]/Total[w]^2, Total[w]/256}]
Out[6]= {2.01221, 0.357349}
```

A visible NDArray stays an NDArray

```mathematica
In[7]:= BlackmanHarrisWindow[NDArray[{-0.4, 0.}]]
Out[7]= NDArray[{0.0109823, 1.0}]
```

A 20-digit argument gives a 20-digit answer

```mathematica
In[8]:= BlackmanHarrisWindow[N[1/3, 20]]
Out[8]= 0.055645000000000000000
```

## Implementation notes

**Algorithm.** `BlackmanHarrisWindow` is row 4 of the `WINDOWS` table in `src/signal/windows.c`, one of 23 window heads served by the single builtin `builtin_window`. `w_bharris` returns `cos_sum(C_BHARRIS, 4, x)`, a four-term cosine sum with `C_BHARRIS = {0.35875, 0.48829, 0.14128, 0.01168}` (Harris's minimum four-term, -92 dB window). The closed form uses the same numbers as integers over `100000`. `builtin_window` dispatches on the argument types. A machine-real `x` calls the helper directly and returns its double. An exact or arbitrary-precision real (an Integer, a Rational, an MPFR number, or a closed-form real constant such as `Pi/8`, recognised by `sig_scalar_real` plus `expr_is_numeric_quantity`) goes to `closed_form`. That parses `Function[{x, a}, If[Abs[x] > 1/2, 0, body]]` from the row's exact body and evaluates it. An MPFR argument is first lifted with `SetPrecision[x, Infinity]`, evaluated exactly, and rounded once by `N` at the argument's precision. A complex or symbolic argument returns `NULL`, so the call stays unevaluated.

**Data structures.** The support test `IN_SUPPORT(x)` (`fabs(x) <= 0.5`, ends included) guards every helper. Trigonometric terms use `win_cospi`/`win_sinpi`, which reduce `t` modulo 2 before multiplying by `pi` and return exact `0, +-1` at the half-integers. The `WIN_KERNELS` macro generates the static unary kernel `WKU_bharris`: its real arm calls the helper at the default parameter, and its complex arm declines any element with a nonzero imaginary part. `sig_windows_init` registers the kernel with `symtab_set_ndarray_unary_kernel` and marks it `ndk_declare_zero_is_value`, so the `0.` outside the support is a value, not an underflow that would decline the buffer. The head is `Listable | NumericFunction | Protected`, so a packed machine-real list or a real `NDArray` runs the kernel over the raw buffer in one pass and comes back packed or as an `NDArray`. The same kernel is the `Compile[]` lowering: `compile_infer.c` types the call from the symbol's registered kernel, and `compile_emit_mathfn.c` emits it at scalar and rank-1 shapes. Scalar, list, packed, `NDArray` and compiled results therefore agree bit for bit. A real-only row in `src/compile/compile_mgd_special.c` lowers `BlackmanHarrisWindow` at `WorkingPrecision -> n`. `sig_window_eval` exposes the helper to `WindowSequence` and to the heads that take a window function by name: `window_weights` in `spectrum.c` (`PeriodogramArray`, `SpectrogramArray`) and `window_values` in `firdesign.c` (the band-filter designs, whose default is `HammingWindow`).

**Complexity / limits.** Three reduced cosines per point, O(n) for n points with no intermediate allocation. The end value is `3/50000`, not zero. The named `"BlackmanHarris"` sequence in `WindowSequence` uses the identical coefficients through `gen_cosine`. Machine results are double precision. Exact results are only as simple as the evaluator makes the closed form.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- F. J. Harris, *On the use of windows for harmonic analysis with the discrete Fourier transform*, Proc. IEEE **66** (1978) 51-83.
- Source: [`src/signal/windows.c`](https://github.com/stblake/mathilda/blob/main/src/signal/windows.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)

## Notes & additional examples

### Notes

- `BlackmanHarrisWindow[x]` is the four-term cosine sum `(35875 + 48829 Cos[2 Pi x] + 14128 Cos[4 Pi x] + 1168 Cos[6 Pi x])/100000` on `|x| <= 1/2`, `0` outside: Harris's minimum four-term window, with sidelobes near -92 dB.
- Sampled, it is `scipy.signal.windows.blackmanharris` and MATLAB `blackmanharris`, equal to `WindowSequence["BlackmanHarris", n]`.
- Scalar machine, packed, `NDArray` and `Compile[]` evaluation share one helper. Exact arguments give exact results.
