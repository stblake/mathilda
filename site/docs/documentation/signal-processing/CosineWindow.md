# CosineWindow

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`CosineWindow[x]`**

gives the CosineWindow window function of x, Cos\[Pi x\]^a for |x| \<= 1/2 and 0 outside, with a = 1; CosineWindow\[x, a\] uses the parameter a.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

The default a = 1 is a half-period of cosine, the sine window

```mathematica
In[1]:= CosineWindow[{-0.5, -0.25, 0., 0.25, 0.5}]
Out[1]= {0.0, 0.707107, 1.0, 0.707107, 0.0}
```

Exact arguments give exact values

```mathematica
In[2]:= CosineWindow[1/6]
Out[2]= 1/2 Sqrt[3]
```

The power 2 squares the cosine, which is the Hann window

```mathematica
In[3]:= CosineWindow[{-0.5, -0.25, 0., 0.25, 0.5}, 2]
Out[3]= {0.0, 0.5, 1.0, 0.5, 0.0}
```

An exact power

```mathematica
In[4]:= CosineWindow[1/4, 3]
Out[4]= 1/(2 Sqrt[2])
```

Fractional powers are allowed

```mathematica
In[5]:= CosineWindow[0.25, 0.5]
Out[5]= 0.840896
```

The a = 2 samples agree with Hann to roundoff

```mathematica
In[6]:= Max[Abs[WindowSequence[{CosineWindow, 2}, 33] - WindowSequence["Hann", 33]]]
Out[6]= 2.22045*^-16
```

The head puts zeros on the end samples; scipy's cosine samples at offset points and does not

```mathematica
In[7]:= {WindowSequence[CosineWindow, 5], WindowSequence["Cosine", 5]}
Out[7]= {{0.0, 0.707107, 1.0, 0.707107, 0.0}, {0.309017, 0.809017, 1.0, 0.809017, 0.309017}}
```

About 1.24 bins of noise bandwidth

```mathematica
In[8]:= With[{w = WindowSequence[CosineWindow, 256]}, 256 Total[w^2]/Total[w]^2]
Out[8]= 1.23857
```

## Implementation notes

**Algorithm.** `CosineWindow` is row 13 of the `WINDOWS` table in `src/signal/windows.c`, one of 23 window heads served by the single builtin `builtin_window`. `w_cosine(x, a)` returns `pow(win_cospi(x), a)`, the cosine-power family `cos(pi x)^a`. The default `a = 1` is the sine window and `a = 2` reproduces Hann. Default `1` (exact source `"1"`), validity `p_any`. Since the helper is `pow`, `a = 0` at `x = +-1/2` evaluates `0^0` as `1`. `builtin_window` dispatches on the argument types. A machine-real `x` (with a machine or integer parameter) calls the helper directly and returns its double. An exact or arbitrary-precision real (an Integer, a Rational, an MPFR number, or a closed-form real constant such as `Pi/8`, recognised by `sig_scalar_real` plus `expr_is_numeric_quantity`) goes to `closed_form`. That parses `Function[{x, a}, If[Abs[x] > 1/2, 0, body]]` from the row's exact body and evaluates it. An MPFR argument is first lifted with `SetPrecision[x, Infinity]`, evaluated exactly, and rounded once by `N` at the argument's precision. A complex or symbolic argument returns `NULL`, so the call stays unevaluated.

**Data structures.** The support test `IN_SUPPORT(x)` (`fabs(x) <= 0.5`, ends included) guards every helper. Trigonometric terms use `win_cospi`/`win_sinpi`, which reduce `t` modulo 2 before multiplying by `pi` and return exact `0, +-1` at the half-integers. The `WIN_KERNELS` macro generates the static unary kernel `WKU_cosine`: its real arm calls the helper at the default parameter, and its complex arm declines any element with a nonzero imaginary part. It also generates the binary kernel `WKB_cosine`, which checks the parameter's validity per element. `sig_windows_init` registers both kernels with `symtab_set_ndarray_unary_kernel`/`symtab_set_ndarray_binary_kernel` and marks them `ndk_declare_zero_is_value`, so the `0.` outside the support is a value, not an underflow that would decline the buffer. The head is `Listable | NumericFunction | Protected`, so a packed machine-real list or a real `NDArray` runs the kernel over the raw buffer in one pass and comes back packed or as an `NDArray`. The same kernel is the `Compile[]` lowering: `compile_infer.c` types the call from the symbol's registered kernel, and `compile_emit_mathfn.c` emits it at scalar and rank-1 shapes. Scalar, list, packed, `NDArray` and compiled results therefore agree bit for bit. A real-only row in `src/compile/compile_mgd_special.c` lowers `CosineWindow` at `WorkingPrecision -> n`. `sig_window_eval` exposes the helper to `WindowSequence` and to the heads that take a window function by name: `window_weights` in `spectrum.c` (`PeriodogramArray`, `SpectrogramArray`) and `window_values` in `firdesign.c` (the band-filter designs, whose default is `HammingWindow`).

**Complexity / limits.** O(1) per point (a few reduced trigonometric or exponential calls), O(n) for n points with no intermediate allocation. scipy's `cosine` (the `"Cosine"` name in `WindowSequence`) is sampled at half-step offsets and is not this head sampled. Machine results are double precision. Exact results are only as simple as the evaluator makes the closed form.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- F. J. Harris, *On the use of windows for harmonic analysis with the discrete Fourier transform*, Proc. IEEE **66** (1978) 51-83.
- Source: [`src/signal/windows.c`](https://github.com/stblake/mathilda/blob/main/src/signal/windows.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_windows.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_windows.c)

## Notes & additional examples

### Notes

- `CosineWindow[x, a]` is `Cos[Pi x]^a` on `|x| <= 1/2`, `0` outside, with default `a = 1` (the sine window). `a = 2` is the Hann window; any real `a` is accepted.
- `scipy.signal.windows.cosine(n)` (and `WindowSequence["Cosine", n]`) is `Sin[Pi (k + 1/2)/n]`, sampled half a step in from the ends, so its first and last samples are not zero. `WindowSequence[CosineWindow, n]` puts the zeros on them.
- At `x = ±1/2` with `a = 0` the machine helper evaluates `0^0` as `1`.
- Machine scalar, packed, `NDArray` and `Compile[]` share one helper; exact arguments give exact results.
