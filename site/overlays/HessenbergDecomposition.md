### Worked examples

```mathematica
In[1]:= m = N[{{1, 2, 3, 4}, {2, 1, 0, 1}, {3, 0, 2, 5}, {4, 1, 5, 3}}]; {p, h} = HessenbergDecomposition[m]; Norm[p . h . ConjugateTranspose[p] - m] < 10^-12  (* the defining identity *)
```

```mathematica
In[1]:= Norm[p . ConjugateTranspose[p] - IdentityMatrix[4]] < 10^-12  (* the first factor is unitary *)
```

```mathematica
In[1]:= Chop[LowerTriangularize[h, -2]]  (* the second factor is zero below the first subdiagonal *)
```

```mathematica
In[1]:= {pp, hh, dd} = HessenbergDecomposition[m, Pivoting -> True]; Norm[m . dd - dd . pp . hh . ConjugateTranspose[pp]] < 10^-12  (* with balancing, a third factor d *)
```

```mathematica
In[1]:= {p2, h2} = HessenbergDecomposition[N[{{1, 2, 3}, {4, 5, 6}, {7, 8, 10}}, 30]]; Precision[h2]  (* arbitrary precision keeps the input precision *)
```

```mathematica
In[1]:= HessenbergDecomposition[{{1, 2}, {3, 4}}]  (* numerical only: an exact matrix stays unevaluated *)
```

### Notes

- The result is `{p, h}` with `p` unitary, `h` upper Hessenberg and `m == p . h . ConjugateTranspose[p]`.
- `Pivoting -> True` also returns the balancing matrix `d`, with `m . d == d . p . h . ConjugateTranspose[p]`.
- The decomposition is numerical only. An exact matrix stays unevaluated (`::schurf`), and so does a symbolic one (`::schurn`). Arbitrary-precision input keeps its precision.
- Machine input uses LAPACK `gehrd`/`orghr` and compiles in `Compile[]`. Attributes: `Protected`.
