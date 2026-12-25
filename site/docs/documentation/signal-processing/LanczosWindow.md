# LanczosWindow

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`LanczosWindow[x]`**

gives the LanczosWindow window function of x: If\[x == 0, 1, Sin\[2 Pi x\]/(2 Pi x)\] for |x| \<= 1/2, 0 outside.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

The main lobe of a sinc, 2/Pi at the quarter points

```mathematica
In[1]:= LanczosWindow[{-0.5, -0.25, 0., 0.25, 0.5}]
Out[1]= {0.0, 0.63662, 1.0, 0.63662, 0.0}
```

Exact: 2/Pi

```mathematica
In[2]:= LanczosWindow[1/4]
Out[2]= 2/Pi
```

Exact radicals over Pi

```mathematica
In[3]:= LanczosWindow[1/6]
Out[3]= (3 Sqrt[3])/(2 Pi)
```

The removable singularity at the centre is handled: exactly 1

```mathematica
In[4]:= LanczosWindow[0.]
Out[4]= 1.0
```

A packed list

```mathematica
In[5]:= LanczosWindow[Range[-0.5, 0.5, 0.125]]
Out[5]= {0.0, 0.300105, 0.63662, 0.900316, 1.0, 0.900316, 0.63662, 0.300105, 0.0}
```

The same samples as scipy's lanczos, to roundoff

```mathematica
In[6]:= Max[Abs[WindowSequence[LanczosWindow, 9] - WindowSequence["Lanczos", 9]]]
Out[6]= 2.22045*^-16
```

About 1.30 bins of noise bandwidth

```mathematica
In[7]:= With[{w = WindowSequence[LanczosWindow, 256]}, 256 Total[w^2]/Total[w]^2]
Out[7]= 1.30415
```

An NDArray stays an NDArray

```mathematica
In[8]:= LanczosWindow[NDArray[{0., 0.3}]]
Out[8]= NDArray[{1.0, 0.504551}]
```

## Implementation notes

**Algorithm.** `LanczosWindow` is row 17 of the `WINDOWS` table in `src/signal/windows.c`, one of 23 window heads served by the single builtin `builtin_window`. `w_lanczos` returns `1` at `x == 0` and otherwise `win_sinpi(2 x)/(2 pi x)`, the central lobe of the normalised sinc. The closed form is `If[x == 0, 1, Sin[2 Pi x]/(2 Pi x)]`, which removes the singularity exactly. `builtin_window` dispatches on the argument types. A machine-real `x` calls the helper directly and returns its double. An exact or arbitrary-precision real (an Integer, a Rational, an MPFR number, or a closed-form real constant such as `Pi/8`, recognised by `sig_scalar_real` plus `expr_is_numeric_quantity`) goes to `closed_form`. That parses `Function[{x, a}, If[Abs[x] > 1/2, 0, body]]` from the row's exact body and evaluates it. An MPFR argument is first lifted with `SetPrecision[x, Infinity]`, evaluated exactly, and rounded once by `N` at the argument's precision. A complex or symbolic argument returns `NULL`, so the call stays unevaluated.

**Data structures.** The support test `IN_SUPPORT(x)` (`fabs(x) <= 0.5`, ends included) guards every helper. Trigonometric terms use `win_cospi`/`win_sinpi`, which reduce `t` modulo 2 before multiplying by `pi` and return exact `0, +-1` at the half-integers. The `WIN_KERNELS` macro generates the static unary kernel `WKU_lanczos`: its real arm calls the helper at the default parameter, and its complex arm declines any element with a nonzero imaginary part. `sig_windows_init` registers the kernel with `symtab_set_ndarray_unary_kernel` and marks it `ndk_declare_zero_is_value`, so the `0.` outside the support is a value, not an underflow that would decline the buffer. The head is `Listable | NumericFunction | Protected`, so a packed machine-real list or a real `NDArray` runs the kernel over the raw buffer in one pass and comes back packed or as an `NDArray`. The same kernel is the `Compile[]` lowering: `compile_infer.c` types the call from the symbol's registered kernel, and `compile_emit_mathfn.c` emits it at scalar and rank-1 shapes. Scalar, list, packed, `NDArray` and compiled results therefore agree bit for bit. A real-only row in `src/compile/compile_mgd_special.c` lowers `LanczosWindow` at `WorkingPrecision -> n`. `sig_window_eval` exposes the helper to `WindowSequence` and to the heads that take a window function by name: `window_weights` in `spectrum.c` (`PeriodogramArray`, `SpectrogramArray`) and `window_values` in `firdesign.c` (the band-filter designs, whose default is `HammingWindow`).

**Complexity / limits.** O(1) per point (a few reduced trigonometric or exponential calls), O(n) for n points with no intermediate allocation. Because `win_sinpi(+-1)` is exactly `0`, the machine ends are `0.`; scipy's `lanczos` (the `"Lanczos"` name) leaves about `4*^-17` there. Machine results are double precision. Exact results are only as simple as the evaluator makes the closed form.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- C. Lanczos, *Applied Analysis* (Prentice Hall, 1956).
- F. J. Harris, *On the use of windows for harmonic analysis with the discrete Fourier transform*, Proc. IEEE **66** (1978) 51-83.
- Source: [`src/signal/windows.c`](https://github.com/stblake/mathilda/blob/main/src/signal/windows.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)

## Notes & additional examples

### Notes

- `LanczosWindow[x]` is `Sin[2 Pi x]/(2 Pi x)` (and `1` at `x = 0`) on `|x| <= 1/2`, `0` outside: the central lobe of `Sinc`, Lanczos's sigma factor, also called the Riemann window.
- `WindowSequence[LanczosWindow, n]` equals `scipy.signal.windows.lanczos(n)` and `WindowSequence["Lanczos", n]`. The head's ends are exactly `0.`; scipy's carry a `4*^-17` residue from `sinc(±1)`.
- Machine scalar, packed, `NDArray` and `Compile[]` share one helper; exact arguments give exact results in `Pi`.
