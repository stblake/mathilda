# BartlettWindow

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BartlettWindow[x]`**

gives the BartlettWindow window function of x: 1 - 2 Abs\[x\] for |x| \<= 1/2, 0 outside.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

A triangle from 0 at the ends to 1 at the centre

```mathematica
In[1]:= BartlettWindow[{-0.5, -0.25, 0., 0.25, 0.5}]
Out[1]= {0.0, 0.5, 1.0, 0.5, 0.0}
```

Exact arguments give exact rationals

```mathematica
In[2]:= BartlettWindow[1/8]
Out[2]= 3/4
```

0 outside the support

```mathematica
In[3]:= BartlettWindow[0.7]
Out[3]= 0.0
```

A packed list of nine points

```mathematica
In[4]:= BartlettWindow[Range[-0.5, 0.5, 0.125]]
Out[4]= {0.0, 0.25, 0.5, 0.75, 1.0, 0.75, 0.5, 0.25, 0.0}
```

The head samples to zero ends (scipy bartlett); scipy's triang keeps them nonzero

```mathematica
In[5]:= {WindowSequence[BartlettWindow, 6], WindowSequence["Triangular", 6]}
Out[5]= {{0.0, 0.4, 0.8, 0.8, 0.4, 0.0}, {0.166667, 0.5, 0.833333, 0.833333, 0.5, 0.166667}}
```

A box convolved with itself gives the interior samples of WindowSequence[BartlettWindow, 7]

```mathematica
In[6]:= ListConvolve[{1, 1, 1}, {1, 1, 1}, {1, -1}, 0]/3
Out[6]= {1/3, 2/3, 1, 2/3, 1/3}
```

Noise bandwidth about 4/3 bins

```mathematica
In[7]:= With[{w = WindowSequence[BartlettWindow, 256]}, 256 Total[w^2]/Total[w]^2]
Out[7]= 1.33858
```

An NDArray stays an NDArray

```mathematica
In[8]:= BartlettWindow[NDArray[{-0.4, 0., 0.4}]]
Out[8]= NDArray[{0.2, 1.0, 0.2}]
```

## Implementation notes

**Algorithm.** `BartlettWindow` is row 9 of the `WINDOWS` table in `src/signal/windows.c`, one of 23 window heads served by the single builtin `builtin_window`. `w_bartlett` returns `1 - 2 |x|` inside the support: no transcendental function at all, so machine, packed and compiled values are exact wherever `2 |x|` is. `builtin_window` dispatches on the argument types. A machine-real `x` calls the helper directly and returns its double. An exact or arbitrary-precision real (an Integer, a Rational, an MPFR number, or a closed-form real constant such as `Pi/8`, recognised by `sig_scalar_real` plus `expr_is_numeric_quantity`) goes to `closed_form`. That parses `Function[{x, a}, If[Abs[x] > 1/2, 0, body]]` from the row's exact body and evaluates it. An MPFR argument is first lifted with `SetPrecision[x, Infinity]`, evaluated exactly, and rounded once by `N` at the argument's precision. A complex or symbolic argument returns `NULL`, so the call stays unevaluated.

**Data structures.** The support test `IN_SUPPORT(x)` (`fabs(x) <= 0.5`, ends included) guards every helper. Trigonometric terms use `win_cospi`/`win_sinpi`, which reduce `t` modulo 2 before multiplying by `pi` and return exact `0, +-1` at the half-integers. The `WIN_KERNELS` macro generates the static unary kernel `WKU_bartlett`: its real arm calls the helper at the default parameter, and its complex arm declines any element with a nonzero imaginary part. `sig_windows_init` registers the kernel with `symtab_set_ndarray_unary_kernel` and marks it `ndk_declare_zero_is_value`, so the `0.` outside the support is a value, not an underflow that would decline the buffer. The head is `Listable | NumericFunction | Protected`, so a packed machine-real list or a real `NDArray` runs the kernel over the raw buffer in one pass and comes back packed or as an `NDArray`. The same kernel is the `Compile[]` lowering: `compile_infer.c` types the call from the symbol's registered kernel, and `compile_emit_mathfn.c` emits it at scalar and rank-1 shapes. Scalar, list, packed, `NDArray` and compiled results therefore agree bit for bit. A real-only row in `src/compile/compile_mgd_special.c` lowers `BartlettWindow` at `WorkingPrecision -> n`. `sig_window_eval` exposes the helper to `WindowSequence` and to the heads that take a window function by name: `window_weights` in `spectrum.c` (`PeriodogramArray`, `SpectrogramArray`) and `window_values` in `firdesign.c` (the band-filter designs, whose default is `HammingWindow`).

**Complexity / limits.** O(1) per point with only multiplications and additions, O(n) for n points with no intermediate allocation. `WindowSequence[BartlettWindow, n]` coincides with the `"Bartlett"` name (scipy `bartlett`); `"Triangular"` is scipy's `triang`, a different grid with nonzero ends. Machine results are double precision. Exact results are only as simple as the evaluator makes the closed form.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- M. S. Bartlett, *Periodogram analysis and continuous spectra*, Biometrika **37** (1950) 1-16.
- F. J. Harris, *On the use of windows for harmonic analysis with the discrete Fourier transform*, Proc. IEEE **66** (1978) 51-83.
- Source: [`src/signal/windows.c`](https://github.com/stblake/mathilda/blob/main/src/signal/windows.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)

## Notes & additional examples

### Notes

- `BartlettWindow[x]` is the triangle `1 - 2 Abs[x]` on `|x| <= 1/2`, `0` outside.
- `WindowSequence[BartlettWindow, n]` equals `scipy.signal.windows.bartlett(n)` and MATLAB `bartlett(n)` (zero end samples), and `WindowSequence["Bartlett", n]`. `WindowSequence["Triangular", n]` is scipy `triang` / MATLAB `triang`, whose end samples are nonzero.
- Its highest sidelobe is about -26.5 dB, falling at 12 dB per octave: the square of the rectangular window's transform.
- Machine scalar, packed, `NDArray` and `Compile[]` share one helper; exact arguments give exact rationals.
