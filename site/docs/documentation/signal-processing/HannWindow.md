# HannWindow

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`HannWindow[x]`**

gives the HannWindow window function of x, a + (1 - a) Cos\[2 Pi x\] for |x| \<= 1/2 and 0 outside, with a = 1/2; HannWindow\[x, a\] uses the parameter a.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

The default a = 1/2 reaches exactly 0 at both ends and 1/2 at the quarter points

```mathematica
In[1]:= HannWindow[{-0.5, -0.25, 0., 0.25, 0.5}]
Out[1]= {0.0, 0.5, 1.0, 0.5, 0.0}
```

An exact argument gives an exact radical

```mathematica
In[2]:= HannWindow[1/8]
Out[2]= 1/2 + 1/(2 Sqrt[2])
```

The parameter 0.54 gives the classic 0.54/0.46 Hamming window

```mathematica
In[3]:= HannWindow[{-0.5, -0.25, 0., 0.25, 0.5}, 0.54]
Out[3]= {0.08, 0.54, 1.0, 0.54, 0.08}
```

An exact parameter keeps the answer exact

```mathematica
In[4]:= HannWindow[1/4, 27/50]
Out[4]= 27/50
```

A packed list of nine points

```mathematica
In[5]:= HannWindow[Range[-0.5, 0.5, 0.125]]
Out[5]= {0.0, 0.146447, 0.5, 0.853553, 1.0, 0.853553, 0.5, 0.146447, 0.0}
```

The periodic samples for an 8-point DFT segment, identical to the scipy name "Hann"

```mathematica
In[6]:= WindowSequence[HannWindow, 8, "Periodic"]
Out[6]= {0.0, 0.146447, 0.5, 0.853553, 1.0, 0.853553, 0.5, 0.146447}
```

A periodic Hann window has only three nonzero DFT coefficients

```mathematica
In[7]:= Chop[Fourier[WindowSequence[HannWindow, 8, "Periodic"]]]
Out[7]= {1.41421, -0.707107, 0, 0, 0, 0, 0, -0.707107}
```

Equivalent noise bandwidth 1.5 bins and coherent gain 1/2

```mathematica
In[8]:= With[{w = WindowSequence[HannWindow, 256]}, {256 Total[w^2]/Total[w]^2, Total[w]/256}]
Out[8]= {1.50588, 0.498047}
```

The parameterised form compiles too

```mathematica
In[9]:= Compile[{{x, _Real}, {a, _Real}}, HannWindow[x, a]][0.25, 0.54]
Out[9]= 0.54
```

## Implementation notes

**Algorithm.** `HannWindow` is row 1 of the `WINDOWS` table in `src/signal/windows.c`, one of 23 window heads served by the single builtin `builtin_window`. `w_hann(x, a)` returns `a + (1 - a) win_cospi(2 x)`. The default `a = 1/2` is the Hann window, `(1 + cos 2 pi x)/2`; any other `a` gives the generalised Hamming family (`a = 0.54` the classic Hamming). The row carries `has_param = true`, default `0.5` (exact source `"1/2"`) and validity test `p_any`, so every real `a` is accepted. An exact `x` with a machine `a` also takes the helper, so `HannWindow[1/4, 0.54]` is a machine real. `builtin_window` dispatches on the argument types. A machine-real `x` (with a machine or integer parameter) calls the helper directly and returns its double. An exact or arbitrary-precision real (an Integer, a Rational, an MPFR number, or a closed-form real constant such as `Pi/8`, recognised by `sig_scalar_real` plus `expr_is_numeric_quantity`) goes to `closed_form`. That parses `Function[{x, a}, If[Abs[x] > 1/2, 0, body]]` from the row's exact body and evaluates it. An MPFR argument is first lifted with `SetPrecision[x, Infinity]`, evaluated exactly, and rounded once by `N` at the argument's precision. A complex or symbolic argument returns `NULL`, so the call stays unevaluated.

**Data structures.** The support test `IN_SUPPORT(x)` (`fabs(x) <= 0.5`, ends included) guards every helper. Trigonometric terms use `win_cospi`/`win_sinpi`, which reduce `t` modulo 2 before multiplying by `pi` and return exact `0, +-1` at the half-integers. The `WIN_KERNELS` macro generates the static unary kernel `WKU_hann`: its real arm calls the helper at the default parameter, and its complex arm declines any element with a nonzero imaginary part. It also generates the binary kernel `WKB_hann`, which checks the parameter's validity per element. `sig_windows_init` registers both kernels with `symtab_set_ndarray_unary_kernel`/`symtab_set_ndarray_binary_kernel` and marks them `ndk_declare_zero_is_value`, so the `0.` outside the support is a value, not an underflow that would decline the buffer. The head is `Listable | NumericFunction | Protected`, so a packed machine-real list or a real `NDArray` runs the kernel over the raw buffer in one pass and comes back packed or as an `NDArray`. The same kernel is the `Compile[]` lowering: `compile_infer.c` types the call from the symbol's registered kernel, and `compile_emit_mathfn.c` emits it at scalar and rank-1 shapes. Scalar, list, packed, `NDArray` and compiled results therefore agree bit for bit. A real-only row in `src/compile/compile_mgd_special.c` lowers `HannWindow` at `WorkingPrecision -> n`. `sig_window_eval` exposes the helper to `WindowSequence` and to the heads that take a window function by name: `window_weights` in `spectrum.c` (`PeriodogramArray`, `SpectrogramArray`) and `window_values` in `firdesign.c` (the band-filter designs, whose default is `HammingWindow`).

**Complexity / limits.** One reduced cosine per point, O(n) for n points with no intermediate allocation. Because `win_cospi` maps a reduced argument of exactly `1` to `-1.`, the machine value at `x = +-1/2` is exactly `0.` for the default `a`. Machine results are double precision. Exact results are only as simple as the evaluator makes the closed form.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- F. J. Harris, *On the use of windows for harmonic analysis with the discrete Fourier transform*, Proc. IEEE **66** (1978) 51-83.
- R. B. Blackman and J. W. Tukey, *The Measurement of Power Spectra* (Dover, 1958).
- Source: [`src/signal/windows.c`](https://github.com/stblake/mathilda/blob/main/src/signal/windows.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_windows.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_windows.c)

## Notes & additional examples

### Notes

- `HannWindow[x]` is `(1 + Cos[2 Pi x])/2` on `|x| <= 1/2`, `0` outside. `HannWindow[x, a]` is the generalised Hamming family `a + (1 - a) Cos[2 Pi x]`; any real `a` is accepted.
- `WindowSequence[HannWindow, n]` equals `scipy.signal.windows.hann(n)` (MATLAB `hann`), and with `"Periodic"` equals `hann(n, sym=False)` (MATLAB `hann(n, 'periodic')`). `HannWindow[x, a]` sampled is scipy's `general_hamming(n, a)`.
- The cosine reduces its argument exactly, so `HannWindow[0.5]` is exactly `0.`, with no `1e-17` residue.
- Machine arguments (scalar, packed list, `NDArray`, `Compile[]`) share one helper. Exact and arbitrary-precision arguments give the closed form. A symbolic parameter, a symbolic or complex `x` stay unevaluated.
