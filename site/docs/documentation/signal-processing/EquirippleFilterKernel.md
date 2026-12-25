# EquirippleFilterKernel

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`EquirippleFilterKernel[{{{a1, b1}, ...}, {g1, ...}}, n]`**

gives the length-n linear-phase FIR kernel minimising the maximum weighted error over the bands {ai, bi} (radians per sample) with gains gi (Parks-McClellan, remez); a third element {wt1, ...} weights the bands.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

A 15-tap lowpass: passband [0, 1], stopband [1.5, Pi]

```mathematica
In[1]:= h = EquirippleFilterKernel[{{{0, 1.0}, {1.5, Pi}}, {1, 0}}, 15];
```

The symmetric, linear-phase kernel

```mathematica
In[2]:= Round[h, 0.0001]
Out[2]= {0.0125, 0.0496, -0.0061, -0.0635, -0.0552, 0.0917, 0.2988, 0.3975, 0.2988, 0.0917, -0.0552, -0.0635, -0.0061, 0.0496, 0.0125}
```

The magnitude response on a 65-point grid

```mathematica
In[3]:= resp = Abs[Table[Total[h Exp[-I w Range[0, 14]]], {w, 0., Pi, Pi/64}]];
```

The peak passband and stopband errors are equal: the error is equiripple

```mathematica
In[4]:= Round[{Max[Abs[Take[resp, 21] - 1]], Max[Take[resp, -33]]}, 0.0001]
Out[4]= {0.053, 0.0531}
```

A weight of 10 on the stopband trades a larger passband ripple for a ten times smaller stopband one

```mathematica
In[5]:= Round[EquirippleFilterKernel[{{{0, 1.0}, {1.5, Pi}}, {1, 0}, {1, 10}}, 15], 0.0001]
Out[5]= {0.0177, 0.0043, -0.0433, -0.0888, -0.052, 0.1009, 0.2911, 0.378, 0.2911, 0.1009, -0.052, -0.0888, -0.0433, 0.0043, 0.0177}
```

A bandpass from three bands

```mathematica
In[6]:= Round[EquirippleFilterKernel[{{{0, 0.8}, {1.2, 2.0}, {2.4, Pi}}, {0, 1, 0}}, 21], 0.0001]
Out[6]= {0.004, 0.0062, -0.057, -0.0152, 0.0374, -0.005, 0.0993, 0.0147, -0.286, -0.0127, 0.3832, -0.0127, -0.286, 0.0147, 0.0993, -0.005, 0.0374, -0.0152, -0.057, 0.0062, 0.004}
```

An even length gives a type II kernel (zero response at Pi)

```mathematica
In[7]:= Round[EquirippleFilterKernel[{{{0, 1.0}, {1.5, Pi}}, {1, 0}}, 14], 0.0001]
Out[7]= {0.0368, 0.0321, -0.0418, -0.0706, -0.0011, 0.1998, 0.3707, 0.3707, 0.1998, -0.0011, -0.0706, -0.0418, 0.0321, 0.0368}
```

Applied with ListConvolve it removes the fast tone; residuals are the passband ripple

```mathematica
In[8]:= Round[ListConvolve[h, N[Table[Sin[0.3 k] + Sin[2.5 k], {k, 0, 29}]]] - Table[Sin[0.3 k], {k, 7, 22}], 0.01]
Out[8]= {0.02, -0.06, 0.01, 0.0, -0.03, 0.06, -0.02, 0.05, 0.04, 0.0, 0.07, -0.01, 0.03, 0.02, -0.03, 0.03}
```

## Implementation notes

**Algorithm.** `builtin_equiripple_filter_kernel` parses the multiband specification with `multiband`, rejects the single-band `type_spec` forms and sloped gains (`::spec`), and converts edges to cycles per sample (`/ 2 Pi`). `remez` is a port of the Janovetz C implementation that scipy's `remez` wraps, with the same grid density of 16 and at most 25 iterations. `create_dense_grid` lays a uniform grid of spacing `0.5/(16 r)` over the bands (`r = Ceiling[n/2]` approximation functions), carrying the desired value `D` and weight `W` at each point. For an even length, `D` and `W` are divided and multiplied by `cos(Pi f)` (the type II factor). Each exchange step runs `calc_parms`, which finds the barycentric weights `ad` on the `r + 1` extremal frequencies (products taken in strides of 15 for conditioning, as in the Janovetz code) and the levelled error `delta`. `compute_a` evaluates the barycentric Lagrange interpolant on the whole grid to form the weighted error `E`, and `search` picks the new alternating extrema, dropping the smallest surplus ones while keeping alternation. Iteration stops when the extremal errors agree to a relative `1e-4`. The response is then sampled at `k/n` and turned into taps by the cosine-sum inverse in `freq_sample`.

**Data structures.** Dense `double` grids `Grid`, `D`, `W`, `E` of `gridsize ~ 2 r 16 Sum(band widths)` points, the `int` extremal index set `Ext` (`r + 1` entries), and `r + 1`-vectors `x`, `y`, `ad`, `taps`. The `n` taps are emitted by `sig_emit_vec` as a packed machine-real list.

**Complexity / limits.** Each iteration costs `O(r * gridsize)`, so `O(n^2)` with the fixed density, times at most 25 iterations. Lengths are limited to `3 <= n <= 100000`. `::conv` is issued when the exchange fails: too few extrema, too many, or no convergence within 25 iterations. There is no transition-band weighting and no sloped gain (`EquirippleFilterKernel` takes constant gains only), and machine precision only. It has no data surface, so no packed or `Compile[]` path.

**Attributes:** `Protected`.

## References

- T. W. Parks and J. H. McClellan, *Chebyshev approximation for nonrecursive digital filters with linear phase*, IEEE Trans. Circuit Theory **19** (1972) 189-194.
- J. H. McClellan, T. W. Parks and L. R. Rabiner, *A computer program for designing optimum FIR linear phase digital filters*, IEEE Trans. Audio Electroacoust. **21** (1973) 506-526.
- Source: [`src/signal/firdesign.c`](https://github.com/stblake/mathilda/blob/main/src/signal/firdesign.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_firdesign.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_firdesign.c)

## Notes & additional examples

### Notes

- Bands are `{{a1, b1}, ...}` in radians per sample, ascending within `[0, Pi]`, with one constant gain per band and optional positive weights `{wt1, ...}`; the gaps between bands are unconstrained transitions.
- The algorithm is the Parks–McClellan Remez exchange, a port of the Janovetz C code behind scipy's `remez` (grid density 16, at most 25 iterations). It agrees with `scipy.signal.remez(n, bands/(2 Pi), gains)` to rounding; MATLAB's equivalent is `firpm`.
- Lengths from 3 to 100000. An odd length gives a type I kernel and an even length a type II kernel, which forces zero response at `Pi`, so do not ask for a highpass with an even length.
- A non-converging exchange gives `::conv`. A single-band spec such as `{"Lowpass", wc}` or a sloped gain gives `::spec`. Either way the call stays unevaluated.
- The result is a machine-real list of length `n`. Pair it with `MinimumPhaseKernel` to get a shorter minimum-phase kernel with the square-root magnitude.
