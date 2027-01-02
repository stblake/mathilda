# SawtoothWave

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SawtoothWave[x]`**

gives a sawtooth wave rising from 0 to 1 over each unit period (x - Floor\[x\]). SawtoothWave\[{min, max}, x\] rises from min to max.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

It rises from 0 toward 1 and resets at every integer

```mathematica
In[1]:= SawtoothWave[{0., 0.25, 0.5, 0.75, 1.}]
Out[1]= {0.0, 0.25, 0.5, 0.75, 0.0}
```

An exact argument gives an exact fractional part

```mathematica
In[2]:= SawtoothWave[7/4]
Out[2]= 3/4
```

Negative arguments wrap: x - Floor[x]

```mathematica
In[3]:= SawtoothWave[-0.25]
Out[3]= 0.75
```

Rescaled to rise from -1 to 1

```mathematica
In[4]:= SawtoothWave[{-1, 1}, {0., 0.25, 0.5, 0.75}]
Out[4]= {-1.0, -0.5, 0.0, 0.5}
```

Exact levels and an exact argument give an exact value

```mathematica
In[5]:= SawtoothWave[{-1, 1}, 1/4]
Out[5]= -1/2
```

A 30-digit argument keeps its precision

```mathematica
In[6]:= SawtoothWave[N[7/10, 30]]
Out[6]= 0.700000000000000000000000000000
```

An NDArray stays an NDArray

```mathematica
In[7]:= SawtoothWave[NDArray[{0.1, 1.6, -0.3}]]
Out[7]= NDArray[{0.1, 0.6, 0.7}]
```

Three periods over the unit interval

```mathematica
In[8]:= SawtoothWave[3 Range[0., 1., 0.125]]
Out[8]= {0.0, 0.375, 0.75, 0.125, 0.5, 0.875, 0.25, 0.625, 0.0}
```

The scalar form compiles

```mathematica
In[9]:= CompileDiagnostics[{{x, _Real}}, SawtoothWave[x]]
Out[9]= {"Compiled" -> True, "ResultType" -> "Real", "Instructions" -> 2, "CommonSubexpressions" -> 0, "InstructionsUnoptimized" -> 2}
```

## Implementation notes

**Algorithm.** `builtin_sawtooth_wave` calls `wave_builtin(res, WV_SAW)` in `src/signal/waveforms.c`. The machine helper `saw_r(x)` is `frac1(x) = x - floor(x)`: `0` at every integer, rising toward `1`, and wrapping for negative `x`. One argument: a machine real runs the helper. An exact Integer or Rational runs `wave_exact` on `x - Floor[x]`, so `SawtoothWave[7/4]` is `3/4`. An MPFR argument is lifted with `SetPrecision[x, Infinity]`, the exact wave is taken, and `N` rounds at the argument's precision (`SawtoothWave[N[7/10, 30]]` keeps 30 digits). A List maps; a packed list or `NDArray` is read once by `sig_buf_ingest` and the result is built by `sig_emit` in the operand's form. Two arguments `{min, max}`: the buffer form computes `min + (max - min) saw_r(t)` in one pass, and a scalar goes through `rescale` (`Function[{l, h, w}, l + (h - l) w]`), exact when everything is.

**Data structures.** The unary kernel `WK_SAW` (real arm `k_saw_r`, complex arm declining a nonzero imaginary part, `real_closed`) is registered with `symtab_set_ndarray_unary_kernel` and marked `ndk_declare_zero_is_value`, so the `0.` at the integers does not decline the buffer. Through the registry it is the `Compile[]` lowering of `SawtoothWave[x]` at scalar and rank-1 shapes. The level form compiles through the `"kv"` row of `src/signal/signal_compile_rows.h`, and a real-only row in `compile_mgd_special.c` covers `WorkingPrecision -> n`. The head is not `Listable` and is on `AWARE` in `src/pack.c`.

**Complexity / limits.** One `floor` and one subtraction per sample, `O(n)`. Symbolic and complex arguments stay unevaluated. For scipy's `signal.sawtooth(t)` (period `2 pi`, range `-1` to `1`), use `SawtoothWave[{-1, 1}, t/(2 Pi)]`.

**Attributes:** `Protected`.

## References

**See also:** [SquareWave](../../signal-processing/SquareWave/), [TriangleWave](../../signal-processing/TriangleWave/), [Listable](../../expression-information/Listable/)

- A. V. Oppenheim, A. S. Willsky and S. H. Nawab, *Signals and Systems*, 2nd ed. (Prentice Hall, 1997), ch. 3.
- P. Virtanen et al., *SciPy 1.0: fundamental algorithms for scientific computing in Python*, Nature Methods **17** (2020) 261-272.
- Source: [`src/signal/waveforms.c`](https://github.com/stblake/mathilda/blob/main/src/signal/waveforms.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)
- Tests: [`tests/test_plot_range.c`](https://github.com/stblake/mathilda/blob/main/tests/test_plot_range.c)
- Tests: [`tests/test_signal_windows.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_windows.c)

## Notes & additional examples

### Notes

- `SawtoothWave[x]` is `x - Floor[x]`: period 1, rising from `0` (included) toward `1` (excluded). `SawtoothWave[{min, max}, x]` is `min + (max - min) SawtoothWave[x]`.
- scipy's `signal.sawtooth(2 Pi x)` and MATLAB `sawtooth` rise from `-1` to `1` over a period of `2 Pi`; that is `SawtoothWave[{-1, 1}, t/(2 Pi)]`.
- Exact arguments give exact answers; an arbitrary-precision argument keeps its precision; machine arguments, packed lists and `NDArray` buffers use one C helper, which the scalar and array `Compile[]` forms share. Symbolic and complex arguments stay unevaluated.
- Not `Listable`: a list of points maps explicitly.
