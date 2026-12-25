# TukeyWindow

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`TukeyWindow[x]`**

gives the TukeyWindow window function of x, If\[a == 0 || Abs\[x\] \<= (1 - a)/2, 1, (1 + Cos\[2 Pi (Abs\[x\] - (1 - a)/2)/a\])/2\] for |x| \<= 1/2 and 0 outside, with a = 2/3; TukeyWindow\[x, a\] uses the parameter a.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

The default a = 2/3 is flat for |x| <= 1/6 and tapers with a cosine beyond

```mathematica
In[1]:= TukeyWindow[{-0.5, -0.4, -0.25, 0., 0.25, 0.5}]
Out[1]= {0.0, 0.206107, 0.853553, 1.0, 0.853553, 0.0}
```

An exact point on the taper

```mathematica
In[2]:= TukeyWindow[1/4]
Out[2]= 1/2 (1 + 1/Sqrt[2])
```

The parameter 1/2 tapers only the outer quarter on each side

```mathematica
In[3]:= TukeyWindow[{-0.5, -0.4, -0.25, 0., 0.25, 0.5}, 0.5]
Out[3]= {0.0, 0.345492, 1.0, 1.0, 1.0, 0.0}
```

The parameter runs from the rectangular window at 0 to the Hann window at 1

```mathematica
In[4]:= Table[TukeyWindow[0.375, a], {a, {0, 0.25, 0.5, 0.75, 1}}]
Out[4]= {1.0, 1.0, 0.5, 0.25, 0.146447}
```

The a = 1 limit is exactly Hann

```mathematica
In[5]:= TukeyWindow[Range[-0.5, 0.5, 0.125], 1] == HannWindow[Range[-0.5, 0.5, 0.125]]
Out[5]= True
```

The parameter form inside WindowSequence

```mathematica
In[6]:= WindowSequence[{TukeyWindow, 0.5}, 9]
Out[6]= {0.0, 0.5, 1.0, 1.0, 1.0, 1.0, 1.0, 0.5, 0.0}
```

The head agrees with scipy's tukey to roundoff

```mathematica
In[7]:= Max[Abs[WindowSequence[{TukeyWindow, 0.3}, 64] - WindowSequence[{"Tukey", 0.3}, 64]]]
Out[7]= 7.77156*^-16
```

An NDArray of points with a machine parameter

```mathematica
In[8]:= TukeyWindow[NDArray[{0.1, 0.3, 0.45}], 0.5]
Out[8]= NDArray[{1.0, 0.904508, 0.0954915}]
```

Compiled, with the parameter as an argument

```mathematica
In[9]:= Compile[{{v, _Real, 1}, {a, _Real}}, TukeyWindow[v, a]][{0.1, 0.3, 0.45}, 0.5]
Out[9]= {1.0, 0.904508, 0.0954915}
```

## Implementation notes

**Algorithm.** `TukeyWindow` is row 20 of the `WINDOWS` table in `src/signal/windows.c`, one of 23 window heads served by the single builtin `builtin_window`. `w_tukey(x, a)` sets `t = |x|`, `e = (1 - a)/2` and returns `1` for `t <= e` (or `a == 0`, which short-circuits the division), otherwise the cosine taper `(1 + win_cospi(2 (t - e)/a))/2`. Default `2/3` (exact source `"2/3"`), validity `p_unit`: `a` must lie in `[0, 1]`, and a parameter outside makes both the builtin and the binary kernel `WKB_tukey` decline, so the call stays unevaluated. `builtin_window` dispatches on the argument types. A machine-real `x` (with a machine or integer parameter) calls the helper directly and returns its double. An exact or arbitrary-precision real (an Integer, a Rational, an MPFR number, or a closed-form real constant such as `Pi/8`, recognised by `sig_scalar_real` plus `expr_is_numeric_quantity`) goes to `closed_form`. That parses `Function[{x, a}, If[Abs[x] > 1/2, 0, body]]` from the row's exact body and evaluates it. An MPFR argument is first lifted with `SetPrecision[x, Infinity]`, evaluated exactly, and rounded once by `N` at the argument's precision. A complex or symbolic argument returns `NULL`, so the call stays unevaluated.

**Data structures.** The support test `IN_SUPPORT(x)` (`fabs(x) <= 0.5`, ends included) guards every helper. Trigonometric terms use `win_cospi`/`win_sinpi`, which reduce `t` modulo 2 before multiplying by `pi` and return exact `0, +-1` at the half-integers. The `WIN_KERNELS` macro generates the static unary kernel `WKU_tukey`: its real arm calls the helper at the default parameter, and its complex arm declines any element with a nonzero imaginary part. It also generates the binary kernel `WKB_tukey`, which checks the parameter's validity per element. `sig_windows_init` registers both kernels with `symtab_set_ndarray_unary_kernel`/`symtab_set_ndarray_binary_kernel` and marks them `ndk_declare_zero_is_value`, so the `0.` outside the support is a value, not an underflow that would decline the buffer. The head is `Listable | NumericFunction | Protected`, so a packed machine-real list or a real `NDArray` runs the kernel over the raw buffer in one pass and comes back packed or as an `NDArray`. The same kernel is the `Compile[]` lowering: `compile_infer.c` types the call from the symbol's registered kernel, and `compile_emit_mathfn.c` emits it at scalar and rank-1 shapes. Scalar, list, packed, `NDArray` and compiled results therefore agree bit for bit. A real-only row in `src/compile/compile_mgd_special.c` lowers `TukeyWindow` at `WorkingPrecision -> n`. `sig_window_eval` exposes the helper to `WindowSequence` and to the heads that take a window function by name: `window_weights` in `spectrum.c` (`PeriodogramArray`, `SpectrogramArray`) and `window_values` in `firdesign.c` (the band-filter designs, whose default is `HammingWindow`).

**Complexity / limits.** O(1) per point (a few reduced trigonometric or exponential calls), O(n) for n points with no intermediate allocation. The closed form is an `If` with the same `a == 0 || Abs[x] <= (1 - a)/2` test. The named `{"Tukey", alpha}` sequence ports scipy's three-region index formula and agrees to roundoff. Machine results are double precision. Exact results are only as simple as the evaluator makes the closed form.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- F. J. Harris, *On the use of windows for harmonic analysis with the discrete Fourier transform*, Proc. IEEE **66** (1978) 51-83.
- Source: [`src/signal/windows.c`](https://github.com/stblake/mathilda/blob/main/src/signal/windows.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_windows.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_windows.c)

## Notes & additional examples

### Notes

- `TukeyWindow[x, a]` is `1` for `|x| <= (1 - a)/2` and `(1 + Cos[2 Pi (|x| - (1 - a)/2)/a])/2` on the taper out to `|x| = 1/2`, `0` outside: a cosine-tapered (split cosine bell) window. The default is `a = 2/3`.
- `a` must lie in `[0, 1]`; `a = 0` gives the rectangular window, `a = 1` the Hann window. Any other parameter leaves the call unevaluated.
- `WindowSequence[{TukeyWindow, a}, n]` matches `scipy.signal.windows.tukey(n, a)` and MATLAB `tukeywin(n, a)`, also spelled `WindowSequence[{"Tukey", a}, n]`. scipy's default `alpha` is 0.5, not 2/3.
- Machine scalar, packed, `NDArray` and `Compile[]` share one helper (the parameter rides the binary kernel); exact arguments give exact results.
