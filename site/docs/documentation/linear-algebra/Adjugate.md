# Adjugate

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Adjugate[m]`**

gives the adjugate (classical adjoint) of the square matrix m, the transposed cofactor matrix, with Adjugate\[m\] . m == Det\[m\] I.

**`Det[m]`**

Inverse\[m\] from one LU factorisation; a near-singular one

<details>
<summary>Notes</summary>

Defined for a singular m.  A well-conditioned machine matrix uses the SVD form det(U) det(V^H) V adj(S) U^H (stable through singularity); a nonsingular exact rational m of order \>= 4 uses Det\[m\] Inverse\[m\] (FLINT); otherwise cofactors through Det, at the input precision. A non-square argument gives Adjugate::matsq.

</details>

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= Adjugate[{{a, b}, {c, d}}]
Out[1]= {{d, -b}, {-c, a}}

In[2]:= Adjugate[{{1, 2, 3}, {4, 5, 6}, {7, 8, 9}}]
Out[2]= {{-3, 6, -3}, {6, -12, 6}, {-3, 6, -3}}
```

### Applications (6)

An exact integer matrix gives an exact cofactor matrix

```mathematica
In[3]:= m = {{1, 2, 0}, {3, 1, 4}, {0, 5, 2}}; Adjugate[m]
Out[3]= {{-18, -4, 8}, {-6, 2, -4}, {15, -5, -5}}
```

The defining identity

```mathematica
In[4]:= Adjugate[m] . m == Det[m] IdentityMatrix[3]
Out[4]= True
```

The symbolic 2×2 case: swap the diagonal, negate the off-diagonal

```mathematica
In[5]:= Adjugate[{{a, b}, {c, d}}]
Out[5]= {{d, -b}, {-c, a}}
```

Defined for a singular matrix, where Det[m] Inverse[m] is not

```mathematica
In[6]:= Adjugate[{{1, 2}, {2, 4}}]
Out[6]= {{4, -2}, {-2, 1}}
```

Machine singular input goes through the SVD form, so it stays exact

```mathematica
In[7]:= Adjugate[N[{{1, 2}, {2, 4}}]]
Out[7]= {{4.0, -2.0}, {-2.0, 1.0}}
```

The machine LU path agrees with the exact answer

```mathematica
In[8]:= Chop[Adjugate[N[m]] - Adjugate[m]]
Out[8]= {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}}
```

## Algorithm

src/linalg/minors.c -- Minors and Adjugate.

```text
  Minors[m]          the (n-1) x (n-1) minors, n = min(rows, cols)
  Minors[m, k]       the k x k minors: a C(rows, k) x C(cols, k) matrix whose
                     (r, c) entry is Det of the rows in the r-th and the
                     columns in the c-th k-subset, subsets in LEXICOGRAPHIC
                     order -- the reference's convention (probed:
                     Minors[{{a,b,c},{d,e,f},{g,h,i}}][[1]] is
                     {a e - b d, a f - c d, b f - c e}).  k = 0 gives {{1}},
                     k < 0 or k > n gives {}.
  Minors[m, k, f]    f applied to each k x k submatrix instead of Det.
  Adjugate[m]        the classical adjoint: Adjugate[m] . m == Det[m] I,
                     defined for a singular m too.
```

Dispatch:

```text
  machine (List, packed, NDArray)  -> raw-double kernels (minors_machine:
      one partial-pivot LU determinant per submatrix; adjugate_machine: the
      SVD form adj(U S V^H) = det(U) det(V^H) V adj(S) U^H, stable for a
      singular matrix where Det[m] Inverse[m] is not).  These are the ONLY
      machine helpers, shared by List / packed / NDArray / Compile[].
  exact rational, nonsingular, n >= 4  -> Det[m] Inverse[m] (FLINT fmpq).
  everything else (exact, symbolic, MPFR) -> cofactors through Det, at the
      input precision.
```

## Implementation notes

**Algorithm.** `builtin_adjugate` calls `adjugate_run`, which checks for a non-empty square matrix (otherwise `::matsq`) and routes by precision. Machine input (boxed List, packed List or `NDArray`) goes to `adjugate_machine`. Its fast path `adjugate_lu` forms `adj(A) = det(A) A^-1` from one LAPACK `getrf`/`getri` factorisation. The determinant is the product of the diagonal of `U` with the sign of the row swaps. That path declines when the 1-norm reciprocal condition estimate (`nd_lu_rcond`) is below `sqrt(u)`, or when a product is not finite. The fallback is the SVD identity `adj(U S V^H) = det(U) det(V^H) V adj(S) U^H` through `gesdd`, where `adj(S)_k` is the product of the other singular values. That identity stays exact for a singular matrix. Exact input goes to `adjugate_generic`. A rational nonsingular matrix of order `n >= 4` uses `Det[m] Inverse[m]` (FLINT `fmpq`). Every other exact, symbolic or MPFR matrix uses cofactors: `adj[i][j] = (-1)^(i+j) Det[minor(j, i)]`, through the evaluator.

**Data structures.** The machine kernels read a row-major `double` buffer (interleaved re/im for complex) from `mn_load`, copy it column-major for LAPACK, and return a packed result. The generic path builds an `Expr**` cell array and wraps it with `la_matrix_from`. `la_adjugate_machine` is the shared entry used by the packed/`NDArray` surface and by `Compile[]`.

**Complexity / limits.** The machine path costs `O(n^3)`: one LU plus inversion, or one SVD with an `n^3` reconstruction near singularity. The cofactor path evaluates `n^2` determinants of order `n - 1`, so for symbolic matrices it is practical only for small `n`. A 1×1 matrix gives `{{1}}`.

- `Protected` (the reference also sets `ReadProtected`; Mathilda never does).
- Machine matrices, well conditioned (LU `rcond >= sqrt(u)`): `det(m) m^-1`
  from one LU factorisation (`getrf` + `getri`), 0.0017 s at 200 x 200 (was
  0.0185 s through the SVD; numpy `det * inv` 0.0026 s).
- Machine matrices, near singular: the SVD form
  `adj(U S V^H) = det(U) det(V^H) V adj(S) U^H` with `adj(S)_k = Prod_{j≠k} s_j`
  (LAPACK `gesdd`), which stays accurate for a singular matrix where
  `Det[m] Inverse[m]` cannot be formed. One kernel for List, packed, `NDArray`
  and `Compile[]`.
- Exact rational, nonsingular, order ≥ 4: `Det[m] Inverse[m]` (FLINT).
  Otherwise (exact, symbolic, MPFR): cofactors through `Det`, at the input
  precision. `Adjugate[{{5}}]` is `{{1}}`.
- `::matsq` for a non-square argument; a second argument gives `::intnm`, as
  in the reference.
- **Compile**: lowers for `_Real` / `_Complex` rank-2 operands.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [ReadProtected](../../expression-information/ReadProtected/), [NDArray](../../linear-algebra/NDArray/), [Det](../../linear-algebra/Det/)

- G. H. Golub and C. F. Van Loan, *Matrix Computations*, 4th ed. (Johns Hopkins, 2013), ch. 2.4 (SVD) and ch. 3 (LU).
- Source: [`src/linalg/minors.c`](https://github.com/stblake/mathilda/blob/main/src/linalg/minors.c)
- Specification: [`docs/spec/builtins/linear-algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/linear-algebra.md)
- Tests: [`tests/test_minors_adjugate.c`](https://github.com/stblake/mathilda/blob/main/tests/test_minors_adjugate.c)

## Notes & additional examples

### Notes

- `Adjugate[m]` is the transpose of the cofactor matrix, so `Adjugate[m] . m == Det[m] IdentityMatrix[n]`. It is defined for singular matrices too.
- Machine matrices use one LU factorization (`det(A) A^-1`) when well conditioned, and an SVD form near singularity. A singular machine matrix therefore still gives an accurate adjugate.
- Exact rational matrices of order 4 or more use `Det[m] Inverse[m]`. Smaller and symbolic matrices use cofactor determinants.
- A non-square argument stays unevaluated with `Adjugate::matsq`. Attributes: `Protected`.
- Packed, `NDArray` and `Compile[]` arguments share the machine kernel. See also: `Minors`, `Det`, `Inverse`.
