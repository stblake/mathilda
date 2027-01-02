# SquareWave

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SquareWave[x]`**

gives a square wave of period 1: 1 for 0 \<= FractionalPart\[x\] \< 1/2, -1 otherwise (an exact Integer). SquareWave\[{y1, y2}, x\] takes the values y2 and y1.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

+1 on the first half period, -1 on the second, as exact integers even for machine input

```mathematica
In[1]:= SquareWave[{0., 0.25, 0.5, 0.75, 1.}]
Out[1]= {1, 1, -1, -1, 1}
```

An exact argument

```mathematica
In[2]:= SquareWave[7/4]
Out[2]= -1
```

Negative arguments wrap with period 1

```mathematica
In[3]:= SquareWave[-0.25]
Out[3]= -1
```

Two levels: the second on the first half period, the first on the second half

```mathematica
In[4]:= SquareWave[{2, 5}, {0.1, 0.6}]
Out[4]= {5, 2}
```

A 0/1 pulse train with 50% duty cycle

```mathematica
In[5]:= SquareWave[{0, 1}, Range[0., 0.875, 0.125]]
Out[5]= {1, 1, 1, 1, 0, 0, 0, 0}
```

An NDArray answers an int64 NDArray

```mathematica
In[6]:= SquareWave[NDArray[{0.1, 0.6, 1.2}]]
Out[6]= NDArray[{1, -1, 1}]
```

One period of samples sums to 0

```mathematica
In[7]:= Total[SquareWave[Range[0, 0.99, 0.01]]]
Out[7]= 0
```

Compiled over an array

```mathematica
In[8]:= Compile[{{v, _Real, 1}}, SquareWave[v]][{0.1, 0.6}]
Out[8]= {1, -1}
```

## Implementation notes

**Algorithm.** `builtin_square_wave` calls `wave_builtin(res, WV_SQ)` in `src/signal/waveforms.c`. The machine helper is `sq_r(x)`: `frac1(x) = x - floor(x)`, then `1` if that is below `1/2` and `-1` otherwise, so the value at a jump is the right-hand limit and negative `x` wraps with period 1. One argument: a machine real runs `sq_r` and returns an exact Integer. An exact Integer or Rational runs `wave_exact`, which evaluates `If[x - Floor[x] < 1/2, 1, -1]`. An MPFR argument is lifted with `SetPrecision[x, Infinity]` and answers the exact level too. A List maps element by element. A packed list or `NDArray` is read once with `sig_buf_ingest` and written to an `int64` buffer. Two arguments `{y1, y2}`: with exact levels over a list or buffer of times, the level is *picked*, not computed (`y2` where `sq_r > 0`, `y1` otherwise), so exact levels stay exact. With machine levels the buffer form returns `(y1 + y2)/2 + (y2 - y1)/2 sq_r(t)` as reals. A scalar time goes through `rescale`, exact when everything is.

**Data structures.** The unary kernel `WK_SQ` narrows to integers (`to_int_r = k_sq_toint`, `to_int_i` for an int64 input whose fractional part is 0, so every element is `1`), like `Sign` and `UnitStep`. It is registered with `symtab_set_ndarray_unary_kernel` even though the head is not `Listable` (a two-element list first argument would be ambiguous with the level form), and it is the `Compile[]` lowering of `SquareWave[x]` at scalar and rank-1 shapes, typed `Integer`. The level form `SquareWave[{y1, y2}, v]` compiles through the `"kv"` row of `src/signal/signal_compile_rows.h` with `builtin_square_wave` as delegate. A real-only row in `compile_mgd_special.c` covers `WorkingPrecision -> n`. The head is on `AWARE` in `src/pack.c`.

**Complexity / limits.** One `floor` and one comparison per sample, `O(n)` for a buffer, with no Expr per element on the packed and `NDArray` paths. Symbolic and complex arguments, and symbolic levels, stay unevaluated. scipy's `signal.square(t, duty)` has a `2 pi` period, real values and a duty cycle; `SquareWave` has period 1, a fixed 50% duty cycle, and integer values.

**Attributes:** `Protected`.

## References

**See also:** [SawtoothWave](../../signal-processing/SawtoothWave/), [TriangleWave](../../signal-processing/TriangleWave/), [Listable](../../expression-information/Listable/)

- A. V. Oppenheim, A. S. Willsky and S. H. Nawab, *Signals and Systems*, 2nd ed. (Prentice Hall, 1997), ch. 3.
- P. Virtanen et al., *SciPy 1.0: fundamental algorithms for scientific computing in Python*, Nature Methods **17** (2020) 261-272.
- Source: [`src/signal/waveforms.c`](https://github.com/stblake/mathilda/blob/main/src/signal/waveforms.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)
- Tests: [`tests/test_signal_windows.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_windows.c)

## Notes & additional examples

### Notes

- `SquareWave[x]` is `1` for `0 <= FractionalPart[x] < 1/2` and `-1` for `1/2 <= FractionalPart[x] < 1` (with `x - Floor[x]` as the fractional part, so negative `x` wraps): period 1, value `1` at `x = 0`.
- `SquareWave[{y1, y2}, x]` gives `y2` on the first half period and `y1` on the second. The level is picked, not computed, so exact levels stay exact over a machine time vector.
- The result is an exact Integer even for a machine `x`; over a packed list or `NDArray` it is an int64 array. scipy's `signal.square(2 Pi x)` and MATLAB `square` are the same wave with period `2 Pi` and machine-real values.
- Not `Listable` (a two-element list as the first argument would be ambiguous); a list of points maps, and a packed or `NDArray` buffer runs the machine helper in one pass. The scalar and array forms compile. Symbolic and complex arguments stay unevaluated.
