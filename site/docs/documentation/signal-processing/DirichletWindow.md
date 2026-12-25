# DirichletWindow

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`DirichletWindow[x]`**

gives the DirichletWindow window function of x: 1 for |x| \<= 1/2, 0 outside.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

1 throughout the support, ends included

```mathematica
In[1]:= DirichletWindow[{-0.5, -0.25, 0., 0.25, 0.5}]
Out[1]= {1.0, 1.0, 1.0, 1.0, 1.0}
```

0 outside

```mathematica
In[2]:= DirichletWindow[0.7]
Out[2]= 0.0
```

The closed support includes both ends exactly

```mathematica
In[3]:= DirichletWindow[-1/2]
Out[3]= 1
```

A packed list straddling the support

```mathematica
In[4]:= DirichletWindow[Range[-1., 1., 0.25]]
Out[4]= {0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0}
```

Sampled, it is the boxcar

```mathematica
In[5]:= Max[Abs[WindowSequence[DirichletWindow, 16] - WindowSequence["Boxcar", 16]]]
Out[5]= 0.0
```

A tone between bins leaks into its neighbours: the rectangular window's -13 dB sidelobes

```mathematica
In[6]:= Round[Abs[Fourier[WindowSequence[DirichletWindow, 64, "Periodic"] Sin[2 Pi 5.5 Range[0, 63]/64]]][[4 ;; 9]], 0.01]
Out[6]= {0.65, 0.97, 2.66, 2.45, 0.76, 0.43}
```

The narrowest possible noise bandwidth, 1 bin

```mathematica
In[7]:= With[{w = WindowSequence[DirichletWindow, 256]}, 256 Total[w^2]/Total[w]^2]
Out[7]= 1.0
```

An NDArray stays an NDArray

```mathematica
In[8]:= DirichletWindow[NDArray[{0.2, 0.6}]]
Out[8]= NDArray[{1.0, 0.0}]
```

## Implementation notes

**Algorithm.** `DirichletWindow` is row 14 of the `WINDOWS` table in `src/signal/windows.c`, one of 23 window heads served by the single builtin `builtin_window`. `w_dirichlet` returns `1.` inside the closed support and `0.` outside: the rectangular window. The closed form is the constant `1`. `builtin_window` dispatches on the argument types. A machine-real `x` calls the helper directly and returns its double. An exact or arbitrary-precision real (an Integer, a Rational, an MPFR number, or a closed-form real constant such as `Pi/8`, recognised by `sig_scalar_real` plus `expr_is_numeric_quantity`) goes to `closed_form`. That parses `Function[{x, a}, If[Abs[x] > 1/2, 0, body]]` from the row's exact body and evaluates it. An MPFR argument is first lifted with `SetPrecision[x, Infinity]`, evaluated exactly, and rounded once by `N` at the argument's precision. A complex or symbolic argument returns `NULL`, so the call stays unevaluated.

**Data structures.** The support test `IN_SUPPORT(x)` (`fabs(x) <= 0.5`, ends included) guards every helper. Trigonometric terms use `win_cospi`/`win_sinpi`, which reduce `t` modulo 2 before multiplying by `pi` and return exact `0, +-1` at the half-integers. The `WIN_KERNELS` macro generates the static unary kernel `WKU_dirichlet`: its real arm calls the helper at the default parameter, and its complex arm declines any element with a nonzero imaginary part. `sig_windows_init` registers the kernel with `symtab_set_ndarray_unary_kernel` and marks it `ndk_declare_zero_is_value`, so the `0.` outside the support is a value, not an underflow that would decline the buffer. The head is `Listable | NumericFunction | Protected`, so a packed machine-real list or a real `NDArray` runs the kernel over the raw buffer in one pass and comes back packed or as an `NDArray`. The same kernel is the `Compile[]` lowering: `compile_infer.c` types the call from the symbol's registered kernel, and `compile_emit_mathfn.c` emits it at scalar and rank-1 shapes. Scalar, list, packed, `NDArray` and compiled results therefore agree bit for bit. A real-only row in `src/compile/compile_mgd_special.c` lowers `DirichletWindow` at `WorkingPrecision -> n`. `sig_window_eval` exposes the helper to `WindowSequence` and to the heads that take a window function by name: `window_weights` in `spectrum.c` (`PeriodogramArray`, `SpectrogramArray`) and `window_values` in `firdesign.c` (the band-filter designs, whose default is `HammingWindow`).

**Complexity / limits.** O(1) per point with only multiplications and additions, O(n) for n points with no intermediate allocation. Nothing but the support test is computed, so this is the cheapest window. Sampled, it is `"Boxcar"`. Machine results are double precision. Exact results are only as simple as the evaluator makes the closed form.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- F. J. Harris, *On the use of windows for harmonic analysis with the discrete Fourier transform*, Proc. IEEE **66** (1978) 51-83.
- Source: [`src/signal/windows.c`](https://github.com/stblake/mathilda/blob/main/src/signal/windows.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)

## Notes & additional examples

### Notes

- `DirichletWindow[x]` is `1` on `|x| <= 1/2` and `0` outside: the rectangular (boxcar, uniform) window. Its transform is the Dirichlet kernel, which gives the name.
- `WindowSequence[DirichletWindow, n]` equals `scipy.signal.windows.boxcar(n)`, MATLAB `rectwin(n)` and `WindowSequence["Boxcar", n]`. Multiplying by it does nothing: it is the window every unwindowed DFT already uses.
- Highest sidelobe -13 dB, falling at 6 dB per octave; noise bandwidth exactly 1 bin.
- Machine scalar, packed, `NDArray` and `Compile[]` share one helper; exact arguments give exact `0` or `1`.
