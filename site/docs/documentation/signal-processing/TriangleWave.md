# TriangleWave

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`TriangleWave[x]`**

gives a triangle wave of period 1 taking 0, 1, 0, -1 at x = 0, 1/4, 1/2, 3/4. TriangleWave\[{min, max}, x\] ranges from min to max.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

0, 1, 0, -1 at the quarter periods, linear in between

```mathematica
In[1]:= TriangleWave[{0., 0.125, 0.25, 0.5, 0.75, 1.}]
Out[1]= {0.0, 0.5, 1.0, 0.0, -1.0, 0.0}
```

An exact argument

```mathematica
In[2]:= TriangleWave[1/8]
Out[2]= 1/2
```

The wave is odd about 0

```mathematica
In[3]:= TriangleWave[-0.125]
Out[3]= -0.5
```

Rescaled to range from 0 to 10, centred on 5

```mathematica
In[4]:= TriangleWave[{0, 10}, {0., 0.25, 0.5, 0.75}]
Out[4]= {5.0, 10.0, 5.0, 0.0}
```

Exact levels and argument

```mathematica
In[5]:= TriangleWave[{0, 10}, 1/8]
Out[5]= 15/2
```

Two periods of sample times

```mathematica
In[6]:= t = Range[0., 2., 1/64];
```

The triangle is a folded sawtooth shifted by a quarter period

```mathematica
In[7]:= Max[Abs[TriangleWave[t] - (1 - 4 Abs[SawtoothWave[t + 0.25] - 0.5])]]
Out[7]= 0.0
```

The mean square over a period is close to 1/3

```mathematica
In[8]:= Mean[TriangleWave[Range[0., 0.99, 0.01]]^2]
Out[8]= 0.3336
```

An NDArray stays an NDArray

```mathematica
In[9]:= TriangleWave[NDArray[{0.1, 0.6}]]
Out[9]= NDArray[{0.4, -0.4}]
```

## Implementation notes

**Algorithm.** `builtin_triangle_wave` calls `wave_builtin(res, WV_TRI)` in `src/signal/waveforms.c`. The machine helper `tri_r(x)` takes `t = x - floor(x)` and returns `4 t` for `t <= 1/4`, `2 - 4 t` for `t <= 3/4` and `4 t - 4` beyond: the sine-phased triangle through `0, 1, 0, -1` at the quarter periods. Exact input runs `wave_exact` on the same three-piece `If` (with `t = x - Floor[x]`), so `TriangleWave[1/8]` is `1/2`. An MPFR argument is lifted with `SetPrecision[x, Infinity]` and rounded back with `N` at its precision. A List maps; a packed list or `NDArray` takes one pass through `sig_buf_ingest`/`sig_emit`. With levels `{min, max}` the value is `(min + max)/2 + (max - min)/2 tri_r(t)`, per buffer element or through `rescale` for a scalar.

**Data structures.** The unary kernel `WK_TRI` (real arm `k_tri_r`, complex arm declining non-real elements, `real_closed`, `ndk_declare_zero_is_value`) is the packed/`NDArray` kernel and, through the kernel registry, the scalar and rank-1 `Compile[]` lowering. The level form compiles through the `"kv"` row of `src/signal/signal_compile_rows.h`, and `compile_mgd_special.c` has a real-only row for `WorkingPrecision -> n`. The head is not `Listable` and is on `AWARE`.

**Complexity / limits.** One `floor` and at most two comparisons per sample, `O(n)`. Symbolic and complex arguments stay unevaluated. scipy's `signal.sawtooth(t, width=0.5)` is a triangle starting at `-1` with period `2 pi`; `TriangleWave` starts at `0` with period 1.

**Attributes:** `Protected`.

## References

**See also:** [SquareWave](../../signal-processing/SquareWave/), [SawtoothWave](../../signal-processing/SawtoothWave/), [Listable](../../expression-information/Listable/)

- A. V. Oppenheim, A. S. Willsky and S. H. Nawab, *Signals and Systems*, 2nd ed. (Prentice Hall, 1997), ch. 3.
- P. Virtanen et al., *SciPy 1.0: fundamental algorithms for scientific computing in Python*, Nature Methods **17** (2020) 261-272.
- Source: [`src/signal/waveforms.c`](https://github.com/stblake/mathilda/blob/main/src/signal/waveforms.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)
- Tests: [`tests/test_signal_windows.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_windows.c)

## Notes & additional examples

### Notes

- `TriangleWave[x]` has period 1 and passes through `0, 1, 0, -1` at `x = 0, 1/4, 1/2, 3/4`, linear between them. `TriangleWave[{min, max}, x]` is `(min + max)/2 + (max - min)/2 TriangleWave[x]`.
- The phase is that of a sine: it starts at `0` and rises. scipy's `signal.sawtooth(2 Pi x, width=0.5)` is a triangle with a different phase (it starts at `-1`).
- Exact arguments give exact answers; machine arguments, packed lists and `NDArray` use one C helper shared by the scalar and array `Compile[]` forms. Symbolic and complex arguments stay unevaluated. Not `Listable`.
