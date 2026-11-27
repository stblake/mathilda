### Worked examples

```mathematica
In[1]:= a = {{4, 2, 2}, {2, 5, 3}, {2, 3, 6}}; c = CholeskyDecomposition[a]  (* the upper-triangular factor of a positive-definite matrix *)
```

```mathematica
In[1]:= ConjugateTranspose[c] . c == a  (* the factorization identity *)
```

```mathematica
In[1]:= CholeskyDecomposition[{{2, I}, {-I, 3}}]  (* a Hermitian matrix: exact radicals with complex entries *)
```

```mathematica
In[1]:= cn = CholeskyDecomposition[N[a]]; Norm[ConjugateTranspose[cn] . cn - a] < 10^-12  (* machine input runs LAPACK dpotrf *)
```

```mathematica
In[1]:= UpperTriangularMatrixQ[cn]  (* entries below the diagonal are exact zeros *)
```

```mathematica
In[1]:= CholeskyDecomposition[N[a, 30]][[1, 1]]  (* arbitrary precision keeps the input precision *)
```

```mathematica
In[1]:= CholeskyDecomposition[{{1, 2}, {2, 1}}]  (* an indefinite matrix stays unevaluated *)
```

### Notes

- The result is the upper-triangular `c` with `ConjugateTranspose[c] . c == m`. The input must be Hermitian (or real symmetric) and positive definite.
- An indefinite or non-Hermitian matrix stays unevaluated (with `::npdef`, `::posdef` or `::herm`). A non-square one gives `::matsq`.
- Machine input uses LAPACK `potrf`, and entries below the diagonal are exact zeros. MPFR input keeps its precision, and exact input gives radicals.
- The machine path is shared by List, packed, `NDArray` and `Compile[]`. Attributes: `Protected`. See also: `LUDecomposition`, `PositiveDefiniteMatrixQ`.
