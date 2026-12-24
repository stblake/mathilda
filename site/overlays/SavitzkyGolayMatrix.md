### Worked examples

```mathematica
In[1]:= SavitzkyGolayMatrix[{2}, 2]  (* the 5 weights of the quadratic smoother *)
```

```mathematica
In[1]:= SavitzkyGolayMatrix[{2}, 2, 1]  (* first-derivative weights; the zero centre weight is exactly 0. *)
```

```mathematica
In[1]:= Round[SavitzkyGolayMatrix[{3}, 3, 2], 0.0001]  (* second-derivative weights of a cubic fit over 7 points *)
```

```mathematica
In[1]:= ListCorrelate[SavitzkyGolayMatrix[{2}, 2], N[Range[8]^2]]  (* applied with ListCorrelate, the weights reproduce a quadratic exactly *)
```

```mathematica
In[1]:= ListCorrelate[SavitzkyGolayMatrix[{2}, 2, 1], N[Range[8]^2]]  (* and the derivative weights give its slope 2 t *)
```

```mathematica
In[1]:= Total[SavitzkyGolayMatrix[{4}, 3]]  (* smoothing weights sum to 1 *)
```

```mathematica
In[1]:= Dimensions[SavitzkyGolayMatrix[{1, 2}, 1]]  (* one radius per level gives the separable multidimensional kernel *)
```

```mathematica
In[1]:= SavitzkyGolayMatrix[2, 2][[3, 3]]  (* a single radius means {r, r}; the centre of this matrix is (17/35)^2 *)
```

### Notes

- `SavitzkyGolayMatrix[{r}, n, d]` gives the `2r + 1` weights `c` such that `c . window` is the
  `d`-th derivative at the window centre of the least-squares polynomial of degree `n`. The
  weights are in **correlation order**, as scipy's `savgol_coeffs(2r+1, n, d, use='dot')`, so
  use them with `ListCorrelate`; `ListConvolve` needs `Reverse`.
- The derivative is per sample: divide by `h^d` for a sample spacing `h` (as
  `SavitzkyGolayFilter`'s `SamplingPeriod` does).
- `{r1, r2, …}` gives the outer product of the 1-D kernels, and `d` may be a list with one
  order per level. A bare integer radius means a matrix.
- Requirements: `n + 1 <= 2r + 1` and `d <= n` (`::deg`). The weights come from one
  Householder QR of the Vandermonde matrix and are made exactly symmetric (even `d`) or
  antisymmetric (odd `d`). Machine reals.
- Not compiled: the rank of the answer is fixed by a literal argument. Filtering a signal is
  `SavitzkyGolayFilter`, which also handles the ends.
