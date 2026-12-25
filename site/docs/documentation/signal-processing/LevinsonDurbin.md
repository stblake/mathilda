# LevinsonDurbin

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`LevinsonDurbin[r, p]`**

solves the order-p Yule-Walker equations of the autocorrelation r by the Levinson-Durbin recursion, giving {a, e, k}: the predictor {1, a1, ..., ap}, the prediction error and the reflection coefficients (levinson).

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

The autocorrelation of an AR(1) process with pole 0.5: one nonzero coefficient

```mathematica
In[1]:= LevinsonDurbin[{1, 0.5, 0.25}, 2]
Out[1]= {{1.0, -0.5, 0.0}, 0.75, {-0.5, 0.0}}
```

The order-3 predictor {1, a1, a2, a3}, the prediction error and the reflection coefficients

```mathematica
In[2]:= LevinsonDurbin[{2., 1.2, 0.5, 0.1}, 3]
Out[2]= {{1.0, -0.696855, 0.146226, 0.036478}, 1.24053, {-0.6, 0.171875, 0.036478}}
```

Higher orders than the process needs give zero coefficients

```mathematica
In[3]:= Chop[LevinsonDurbin[0.9^Range[0, 4], 4]]
Out[3]= {{1.0, -0.9, 0, 0, 0}, 0.19, {-0.9, 0, 0, 0}}
```

Destructure the three parts

```mathematica
In[4]:= {a, err, refl} = LevinsonDurbin[{4., 2., 0.5}, 2];
```

The predictor solves the Yule-Walker equations R a = -r

```mathematica
In[5]:= Chop[ToeplitzMatrix[{4., 2.}] . Rest[a] + {2., 0.5}]
Out[5]= {0, 0}
```

The prediction error is r . a

```mathematica
In[6]:= Chop[err - {4., 2., 0.5} . a]
Out[6]= 0
```

Exact input is numericalised: the result is always machine precision

```mathematica
In[7]:= LevinsonDurbin[{1, 1/2, 1/4}, 2]
Out[7]= {{1.0, -0.5, 0.0}, 0.75, {-0.5, 0.0}}
```

A damped cosine

```mathematica
In[8]:= x = Table[0.9^t Cos[0.5 t], {t, 0, 63}];
```

With the biased autocorrelation it is the default method of LinearPredictionCoefficients

```mathematica
In[9]:= First[LevinsonDurbin[Table[x[[1 ;; 64 - l]] . x[[1 + l ;; 64]], {l, 0, 2}]/64, 2]] == First[LinearPredictionCoefficients[x, 2]]
Out[9]= True
```

## Implementation notes

**Algorithm.** `builtin_levinson_durbin` reads the autocorrelation through `sig_buf_ingest(..., SIG_RANK1 | SIG_NONEMPTY)` and the order `p` with `sig_scalar_int`. It needs `p + 1` values (`::len`). The static `levinson` follows MATLAB's `levinson` on a real sequence. Starting from `a = {1, 0, ...}` and `err = r[0]`, each order `m` forms `acc = r[m] + Sum_{j<m} a[j] r[m-j]` and the reflection coefficient `km = -acc/err`. It updates `a[j] += km a[m-j]` through a temporary (so the old values are read), sets `a[m] = km`, and shrinks the error by `(1 - km^2)`. The reflection coefficients are recorded as they are produced. `r[0] = 0` declines.

**Data structures.** The ingested `SigBuf` (a float64 `NDArray` or packed list is borrowed), the `p + 1` predictor `a`, `p` reflection coefficients `k` and a `p + 1` scratch vector. `triple` emits `{a, e, k}` as two packed vectors and a machine real.

**Complexity / limits.** `O(p^2)` time and `O(p)` memory, which is the point of the recursion against the `O(p^3)` general solve of the Toeplitz system. No pivoting: a non-positive-definite `r` gives `|km| >= 1` and a negative or zero error rather than a message, as MATLAB's `levinson` does. Machine precision only. Exact input is numericalised, and a symbolic entry leaves the call unevaluated. The result is a mixed triple, recorded as not compilable in `tools/compile_coverage.py`.

**Attributes:** `Protected`.

## References

- N. Levinson, *The Wiener RMS (root mean square) error criterion in filter design and prediction*, J. Math. Phys. **25** (1947) 261-278.
- J. Durbin, *The fitting of time-series models*, Rev. Inst. Int. Stat. **28** (1960) 233-244.
- J. Makhoul, *Linear prediction: A tutorial review*, Proc. IEEE **63** (1975) 561-580.
- Source: [`src/signal/sysid.c`](https://github.com/stblake/mathilda/blob/main/src/signal/sysid.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_sysid.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_sysid.c)

## Notes & additional examples

### Notes

- `r` is a real autocorrelation sequence `{r0, r1, ...}` with at least `p + 1` values (else `::len`) and `r0 != 0`. The result is `{a, e, k}`: `a = {1, a1, ..., ap}` with the prediction-error filter `x[t] + a1 x[t-1] + ... + ap x[t-p]`, `e` the final prediction-error power, and `k` the `p` reflection (PARCOR) coefficients, `k[[m]]` being the value of `am` at step `m`.
- The recursion is the classic `O(p^2)` Levinson–Durbin solution of the Toeplitz Yule–Walker system, using MATLAB's `levinson` conventions; scipy's `solve_toeplitz` solves the same system. `|k| < 1` at every step exactly when `r` is positive definite.
- Packed and `NDArray` input are read from the buffer; exact numbers are numericalised. Symbolic entries leave the call unevaluated. The result is a mixed triple, so `LevinsonDurbin` is not lowered in `Compile[]`.
