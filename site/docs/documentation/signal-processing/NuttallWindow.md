# NuttallWindow

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`NuttallWindow[x]`**

gives the NuttallWindow window function of x: (88942 + 121849 Cos\[2 Pi x\] + 36058 Cos\[4 Pi x\] + 3151 Cos\[6 Pi x\])/250000 for |x| \<= 1/2, 0 outside.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

The central half of the window

```mathematica
In[1]:= NuttallWindow[{-0.25, -0.125, 0., 0.125, 0.25}]
Out[1]= {0.211536, 0.691497, 1.0, 0.691497, 0.211536}
```

Exactly 0 at the end: the coefficients sum to zero there, so the window and its first derivative are continuous

```mathematica
In[2]:= NuttallWindow[1/2]
Out[2]= 0
```

A machine argument leaves a roundoff residue at the end

```mathematica
In[3]:= NuttallWindow[0.5]
Out[3]= -2.42861*^-17
```

Exact rational at the quarter point

```mathematica
In[4]:= NuttallWindow[1/4]
Out[4]= 13221/62500
```

Nine symmetric samples

```mathematica
In[5]:= WindowSequence[NuttallWindow, 9]
Out[5]= {-2.42861*^-17, 0.0200394, 0.211536, 0.691497, 1.0, 0.691497, 0.211536, 0.0200394, -2.42861*^-17}
```

The same samples as a general cosine window with Nuttall's coefficients

```mathematica
In[6]:= Max[Abs[WindowSequence[NuttallWindow, 9] - WindowSequence[{"GeneralCosine", {0.355768, 0.487396, 0.144232, 0.012604}}, 9]]]
Out[6]= 5.55112*^-17
```

About 2.03 bins of noise bandwidth

```mathematica
In[7]:= With[{w = WindowSequence[NuttallWindow, 256]}, 256 Total[w^2]/Total[w]^2]
Out[7]= 2.02916
```

A visible NDArray stays an NDArray

```mathematica
In[8]:= NuttallWindow[NDArray[{0., 0.25}]]
Out[8]= NDArray[{1.0, 0.211536}]
```

## Implementation notes

**Algorithm.** `NuttallWindow` is row 6 of the `WINDOWS` table in `src/signal/windows.c`, one of 23 window heads served by the single builtin `builtin_window`. `w_nuttall` returns `cos_sum(C_NUTTALL, 4, x)` with `C_NUTTALL = {0.355768, 0.487396, 0.144232, 0.012604}`, Nuttall's four-term window with a continuous first derivative (the alternating coefficients sum to zero). The closed form is the same sum over `250000`. `builtin_window` dispatches on the argument types. A machine-real `x` calls the helper directly and returns its double. An exact or arbitrary-precision real (an Integer, a Rational, an MPFR number, or a closed-form real constant such as `Pi/8`, recognised by `sig_scalar_real` plus `expr_is_numeric_quantity`) goes to `closed_form`. That parses `Function[{x, a}, If[Abs[x] > 1/2, 0, body]]` from the row's exact body and evaluates it. An MPFR argument is first lifted with `SetPrecision[x, Infinity]`, evaluated exactly, and rounded once by `N` at the argument's precision. A complex or symbolic argument returns `NULL`, so the call stays unevaluated.

**Data structures.** The support test `IN_SUPPORT(x)` (`fabs(x) <= 0.5`, ends included) guards every helper. Trigonometric terms use `win_cospi`/`win_sinpi`, which reduce `t` modulo 2 before multiplying by `pi` and return exact `0, +-1` at the half-integers. The `WIN_KERNELS` macro generates the static unary kernel `WKU_nuttall`: its real arm calls the helper at the default parameter, and its complex arm declines any element with a nonzero imaginary part. `sig_windows_init` registers the kernel with `symtab_set_ndarray_unary_kernel` and marks it `ndk_declare_zero_is_value`, so the `0.` outside the support is a value, not an underflow that would decline the buffer. The head is `Listable | NumericFunction | Protected`, so a packed machine-real list or a real `NDArray` runs the kernel over the raw buffer in one pass and comes back packed or as an `NDArray`. The same kernel is the `Compile[]` lowering: `compile_infer.c` types the call from the symbol's registered kernel, and `compile_emit_mathfn.c` emits it at scalar and rank-1 shapes. Scalar, list, packed, `NDArray` and compiled results therefore agree bit for bit. A real-only row in `src/compile/compile_mgd_special.c` lowers `NuttallWindow` at `WorkingPrecision -> n`. `sig_window_eval` exposes the helper to `WindowSequence` and to the heads that take a window function by name: `window_weights` in `spectrum.c` (`PeriodogramArray`, `SpectrogramArray`) and `window_values` in `firdesign.c` (the band-filter designs, whose default is `HammingWindow`).

**Complexity / limits.** Three reduced cosines per point, O(n) for n points with no intermediate allocation. The coefficients cancel at `x = +-1/2`, so the exact form gives `0` there. The machine helper leaves a residue of about `-2.4*^-17`. Machine results are double precision. Exact results are only as simple as the evaluator makes the closed form.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- A. H. Nuttall, *Some windows with very good sidelobe behavior*, IEEE Trans. Acoust. Speech Signal Process. **29** (1981) 84-91.
- Source: [`src/signal/windows.c`](https://github.com/stblake/mathilda/blob/main/src/signal/windows.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)

## Notes & additional examples

### Notes

- `NuttallWindow[x]` is `(88942 + 121849 Cos[2 Pi x] + 36058 Cos[4 Pi x] + 3151 Cos[6 Pi x])/250000` on `|x| <= 1/2`, `0` outside. It is the four-term window of Nuttall (1981) whose value and first derivative vanish at the ends, so its sidelobes fall at 18 dB per octave.
- `scipy.signal.windows.nuttall` (and `WindowSequence["Nuttall", n]`) is the *other* Nuttall window, `BlackmanNuttallWindow`. Use `WindowSequence[NuttallWindow, n]` for this one.
- Machine evaluation leaves about `-2.4*^-17` at `x = ±1/2`; exact arguments give exactly `0`.
- Scalar, packed, `NDArray` and `Compile[]` share one helper.
