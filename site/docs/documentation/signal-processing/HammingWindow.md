# HammingWindow

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`HammingWindow[x]`**

gives the HammingWindow window function of x: 25/46 + 21/46 Cos\[2 Pi x\] for |x| \<= 1/2, 0 outside.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

The ends sit at 2/23 rather than at zero, the pedestal that defines the Hamming family

```mathematica
In[1]:= HammingWindow[{-0.5, -0.25, 0., 0.25, 0.5}]
Out[1]= {0.0869565, 0.543478, 1.0, 0.543478, 0.0869565}
```

An exact argument gives the exact value 25/46

```mathematica
In[2]:= HammingWindow[1/4]
Out[2]= 25/46
```

Exact points away from the quarter-period give radicals

```mathematica
In[3]:= HammingWindow[1/8]
Out[3]= 25/46 + 21/(46 Sqrt[2])
```

Outside [-1/2, 1/2] the window is 0

```mathematica
In[4]:= HammingWindow[0.6]
Out[4]= 0.0
```

A packed list of points runs through the machine kernel in one pass

```mathematica
In[5]:= HammingWindow[Range[-0.5, 0.5, 0.125]]
Out[5]= {0.0869565, 0.220669, 0.543478, 0.866288, 1.0, 0.866288, 0.543478, 0.220669, 0.0869565}
```

A visible NDArray comes back an NDArray

```mathematica
In[6]:= HammingWindow[NDArray[{-0.5, 0., 0.25}]]
Out[6]= NDArray[{0.0869565, 1.0, 0.543478}]
```

The head uses 25/46 and 21/46; the scipy name uses 0.54 and 0.46

```mathematica
In[7]:= {WindowSequence[HammingWindow, 5], WindowSequence["Hamming", 5]}
Out[7]= {{0.0869565, 0.543478, 1.0, 0.543478, 0.0869565}, {0.08, 0.54, 1.0, 0.54, 0.08}}
```

The equivalent noise bandwidth is about 1.36 bins

```mathematica
In[8]:= With[{w = WindowSequence[HammingWindow, 256]}, 256 Total[w^2]/Total[w]^2]
Out[8]= 1.3565
```

The same kernel lowers inside Compile

```mathematica
In[9]:= Compile[{{v, _Real, 1}}, HammingWindow[v]][{-0.25, 0., 0.25}]
Out[9]= {0.543478, 1.0, 0.543478}
```

## Implementation notes

**Algorithm.** `HammingWindow` is row 0 of the `WINDOWS` table in `src/signal/windows.c`, one of 23 window heads served by the single builtin `builtin_window`. `w_hamming` returns `cos_sum(C_HAMMING, 2, x)` with `C_HAMMING = {25/46, 21/46}` (as doubles), i.e. `25/46 + 21/46 cos(2 pi x)`. The table's closed-form body is `25/46 + 21/46 Cos[2 Pi x]`, so `HammingWindow[1/4]` is the rational `25/46`. `builtin_window` dispatches on the argument types. A machine-real `x` calls the helper directly and returns its double. An exact or arbitrary-precision real (an Integer, a Rational, an MPFR number, or a closed-form real constant such as `Pi/8`, recognised by `sig_scalar_real` plus `expr_is_numeric_quantity`) goes to `closed_form`. That parses `Function[{x, a}, If[Abs[x] > 1/2, 0, body]]` from the row's exact body and evaluates it. An MPFR argument is first lifted with `SetPrecision[x, Infinity]`, evaluated exactly, and rounded once by `N` at the argument's precision. A complex or symbolic argument returns `NULL`, so the call stays unevaluated.

**Data structures.** The support test `IN_SUPPORT(x)` (`fabs(x) <= 0.5`, ends included) guards every helper. Trigonometric terms use `win_cospi`/`win_sinpi`, which reduce `t` modulo 2 before multiplying by `pi` and return exact `0, +-1` at the half-integers. The `WIN_KERNELS` macro generates the static unary kernel `WKU_hamming`: its real arm calls the helper at the default parameter, and its complex arm declines any element with a nonzero imaginary part. `sig_windows_init` registers the kernel with `symtab_set_ndarray_unary_kernel` and marks it `ndk_declare_zero_is_value`, so the `0.` outside the support is a value, not an underflow that would decline the buffer. The head is `Listable | NumericFunction | Protected`, so a packed machine-real list or a real `NDArray` runs the kernel over the raw buffer in one pass and comes back packed or as an `NDArray`. The same kernel is the `Compile[]` lowering: `compile_infer.c` types the call from the symbol's registered kernel, and `compile_emit_mathfn.c` emits it at scalar and rank-1 shapes. Scalar, list, packed, `NDArray` and compiled results therefore agree bit for bit. A real-only row in `src/compile/compile_mgd_special.c` lowers `HammingWindow` at `WorkingPrecision -> n`. `sig_window_eval` exposes the helper to `WindowSequence` and to the heads that take a window function by name: `window_weights` in `spectrum.c` (`PeriodogramArray`, `SpectrogramArray`) and `window_values` in `firdesign.c` (the band-filter designs, whose default is `HammingWindow`).

**Complexity / limits.** One reduced cosine per point, O(n) for n points with no intermediate allocation. The "exact" coefficients 25/46 and 21/46 are kept on purpose: the scipy/MATLAB 0.54/0.46 window is `HannWindow[x, 0.54]` or the `"Hamming"` name in `WindowSequence` (`gen_cosine` in `windowsequence.c`). Machine results are double precision. Exact results are only as simple as the evaluator makes the closed form.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- F. J. Harris, *On the use of windows for harmonic analysis with the discrete Fourier transform*, Proc. IEEE **66** (1978) 51-83.
- R. W. Hamming, *Digital Filters* (Prentice Hall, 1977).
- R. B. Blackman and J. W. Tukey, *The Measurement of Power Spectra* (Dover, 1958).
- Source: [`src/signal/windows.c`](https://github.com/stblake/mathilda/blob/main/src/signal/windows.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_windows.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_windows.c)

## Notes & additional examples

### Notes

- `HammingWindow[x]` is `25/46 + 21/46 Cos[2 Pi x]` on `-1/2 <= x <= 1/2` and `0` outside: the continuous window centred on `0` with unit width. Sample it with `WindowSequence[HammingWindow, n]`.
- The coefficients are the "exact" Hamming values 25/46 and 21/46, which put a zero on the first sidelobe. `scipy.signal.windows.hamming` and MATLAB `hamming` round them to 0.54/0.46: that is `WindowSequence["Hamming", n]`, or `HannWindow[x, 0.54]`. `WindowSequence[{"GeneralHamming", 25/46}, n]` reproduces the head's samples.
- Machine arguments, packed lists, `NDArray` and `Compile[]` share one C helper and agree bit for bit. Exact and arbitrary-precision arguments give the closed form; symbolic and complex arguments stay unevaluated.
- Attributes: `Listable`, `NumericFunction`, `Protected`. See also `HannWindow`, `BlackmanWindow`, `WindowSequence`.
