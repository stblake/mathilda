# Inverse

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Inverse[m]`**

gives the inverse of a square matrix m.

**`Inverse[m, Method -> "<name>"]`**

runs a specific inversion algorithm.

<details>
<summary>Notes</summary>

Inverse works on both symbolic and numerical matrices. For matrices with approximate real or complex numbers, the inverse is generated to the maximum possible precision given the input.  Inverse::sing is issued for singular matrices and Inverse::matsq for non-square / empty input; in either case the call is returned unevaluated. Accepted method names:

```text
"Automatic"                 — alias for "DivisionFreeRowReduction" (default)
```

"DivisionFreeRowReduction"  — Bareiss-like fraction-free Gauss-Jordan on \[m | I\]

```text
"OneStepRowReduction"       — classical Gauss-Jordan with division per pivot
"CofactorExpansion"         — adjugate / determinant formula via Laplace expansion
```

An unknown method name emits Inverse::method and leaves the call unevaluated.  Method -\> Automatic (the symbol) is also accepted.

</details>

## Examples (17)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (8)

```mathematica
In[1]:= Inverse[{{1.4,2},{3,-6.7}}]
Out[1]= {{0.435631, 0.130039}, {0.195059, -0.0910273}}

In[2]:= Inverse[{{1,2,3},{4,2,2},{5,1,7}}]
Out[2]= {{-2/7, 11/42, 1/21}, {3/7, 4/21, -5/21}, {1/7, -3/14, 1/7}}

In[3]:= Inverse[{{u,v},{v,u}}]
Out[3]= {{u/(u^2 - v^2), -v/(u^2 - v^2)}, {-v/(u^2 - v^2), u/(u^2 - v^2)}}

In[4]:= Inverse[{{1.2,2.5,-3.2},{0.7,-9.4,5.8},{-0.2,0.3,6.4}}]
Out[4]= {{0.74546, 0.204249, 0.187629}, {0.0679223, -0.0847825, 0.110795}, {0.0201118, 0.010357, 0.15692}}

In[5]:= Inverse[{{2,3,2},{4,9,2},{7,2,4}}]
Out[5]= {{-8/13, 2/13, 3/13}, {1/26, 3/26, -1/13}, {55/52, -17/52, -3/26}}

In[6]:= Inverse[{{a,b},{c,d}}]
Out[6]= {{d/(-b c + a d), -b/(-b c + a d)}, {-c/(-b c + a d), a/(-b c + a d)}}

In[7]:= a = {{1,2},{3,4}}; a . Inverse[a] == IdentityMatrix[2]
Out[7]= True

In[8]:= a = {{1,1,1},{6,9,7},{8,1,9}}; b = {{0,3,9},{7,9,7},{4,4,1}}; Inverse[a . b] == Inverse[b] . Inverse[a]
Out[8]= True
```

### Options (2)

```mathematica
In[9]:= Inverse[{{1, 2}, {3, 4}}, Method -> "CofactorExpansion"]
Out[9]= {{-2, 1}, {3/2, -1/2}}

In[10]:= Inverse[{{a, b}, {c, d}}, Method -> "OneStepRowReduction"] // Together
Out[10]= Inverse[{{{{1, 1, 1}, {6, 9, 7}, {8, 1, 9}}, {{0, 3, 9}, {7, 9, 7}, {4, 4, 1}}}, {c, d}}, Method -> "OneStepRowReduction"]
```

### Applications (7)

```mathematica
In[11]:= Inverse[{{2, 0}, {0, 4}}]
Out[11]= {{1/2, 0}, {0, 1/4}}

In[12]:= Inverse[{{1, 2}, {3, 4}}]
Out[12]= {{-2, 1}, {3/2, -1/2}}

In[13]:= Inverse[{{1, 1, 1}, {0, 1, 1}, {0, 0, 1}}]
Out[13]= {{1, -1, 0}, {0, 1, -1}, {0, 0, 1}}

In[14]:= Inverse[{{a, b}, {c, d}}]
Out[14]= {{d/(-b c + a d), -b/(-b c + a d)}, {-c/(-b c + a d), a/(-b c + a d)}}

In[15]:= Inverse[{{1, x}, {x, 1}}]
Out[15]= {{-1/(-1 + x^2), x/(-1 + x^2)}, {x/(-1 + x^2), -1/(-1 + x^2)}}

In[16]:= Inverse[{{2.0, 1.0}, {1.0, 3.0}}]
Out[16]= {{0.6, -0.2}, {-0.2, 0.4}}

In[17]:= Inverse[{{1, 2}, {2, 4}}]
Out[17]= Inverse[{{1, 2}, {2, 4}}]
```

## Options & behaviour

> Implementation lives in `src/linalg/inv.c` (registered by
> `matinv_init`).  The algorithm — fraction-free Gauss-Jordan
> elimination on the augmented matrix `[A | I]` — is unchanged.

### Inverse: entries that are rational functions (v0.6950)

Exact division is shared by the cofactor, elimination and RowReduce paths
(`exact_div_wrapper`, `src/linalg/util.c`). It is attempted only when neither
side holds a symbolic quantity to a negative power. A rational function is not a
polynomial in its variables. `exact_poly_div` treated `-2/b`, that is `-2 b^-1`,
as one, and its leading-term reduction never terminated. So
`Inverse[{{-1/b, 1/b}, {1, 1}}]` hung, and so did the eigenvector matrix of
`{{0, a}, {b, 0}}`, which DSolve's linear-system solver inverts. Such entries now
take the plain division, and `Together` then canonicalises it:
`Inverse[{{-1/b, 1/b}, {1, 1}}]` is `{{-b/2, 1/2}, {b/2, 1/2}}` in 0.0 s.

### Inverse: conditioning and arbitrary precision
- A machine matrix whose LAPACK 1-norm rcond is below `10^6 eps` (probed:
  `2.215*^-10` warns, `2.23*^-10` does not) gives `Inverse::luc` and the
  inverse; an exactly singular one `Inverse::sing`. Every call warns.
- An MPFR (real or complex) matrix is inverted by Gauss-Jordan at the input
  precision (`src/linalg/rref_numeric.c`); it used to drop to MachinePrecision
  because the augmented identity was written as machine `1.`/`0.`. Entries the
  elimination never touched stay exact `0`, as in the reference.
- One machine number makes the whole matrix machine (contagion), so a mixed
  exact/machine matrix takes the LAPACK path.

- `Inverse[m, ZeroTest -> f]`: Gauss-Jordan on `(m | I)` consulting `f` for every zero decision; `Inverse::sing` when `f` finds `m` singular.

## Algorithm

matinv.c

Inverse and PseudoInverse.

```text
  Inverse[m]           -- exact / fraction-free Gauss-Jordan inversion
                          of a non-empty square matrix.  Lifted verbatim
                          from the previous src/linalg.c implementation.

  PseudoInverse[m]
  PseudoInverse[m,
      Tolerance -> t]  -- Moore-Penrose pseudoinverse of a rectangular
                          (or rank-deficient square) matrix.
```

Algorithm (PseudoInverse):

```text
  For an m x n matrix A with rank r > 0, compute the reduced row-echelon
  form R of A.  The first r non-zero rows of R, taken together as a
  r x n matrix C, span the row space of A; the columns of A at the pivot
  positions, taken together as a m x r matrix B, span the column space.
  This gives a full-rank decomposition A = B . C with rank(B) = rank(C) = r.
  The Moore-Penrose pseudoinverse is then

      A^+ = C^H . (C . C^H)^-1 . (B^H . B)^-1 . B^H

  where ^H is the conjugate transpose.  When A is invertible (m == n, r == n)
  the formula collapses to the standard inverse.  For the zero matrix
  (r == 0) the pseudoinverse is the n x m zero matrix.

  For inexact (Real / MPFR) matrices we rationalise the input at the
  minimum precision present (the common_rationalize_input pipeline used
  throughout the system), do every step in exact rational arithmetic so
  the rank is well-defined, then numericalise the final result back to
  that precision.  Tolerance -> Automatic uses the input precision.
```

Memory ownership follows the standard builtin contract: this file owns the `res` argument on success and frees it; on failure (returning NULL)

```text
the caller (evaluator) retains ownership.  Every intermediate matrix
```

allocated by Dot/Inverse/Transpose/Conjugate via eval_and_free is explicitly released.

## Implementation notes

**Algorithm.** `builtin_inverse` validates that the argument is a non-empty square matrix, parses an optional `Method`, and dispatches (`MatsolMethod`) to one of three exact workers:

- `inverse_divfree` (default, `Method -> Automatic` / `"DivisionFreeRowReduction"`): Bareiss-like **fraction-free Gauss-Jordan** elimination on the augmented matrix `[A | I]`. A running pivot product `P` divides each updated entry so the elimination stays division-free (exact, no rational/GCD blow-up); the right half becomes `A^{-1}` once the left half is reduced to (a scalar multiple of) the identity. Singular matrices emit `Inverse::sing` and return `NULL`.
- `inverse_onestep` (`"OneStepRowReduction"`): classical Gauss-Jordan with one division per pivot, each entry canonicalised via `Together` so symbolic cancellations are still detected.
- `inverse_cofactor` (`"CofactorExpansion"`): the adjugate/determinant formula `A^{-1}[i,j] = (-1)^{i+j} det(M_{j,i})/det(A)`, with each minor computed by the same Laplace expansion used by `Det` — `O(n!·n^2)`, for tiny `n` only.

Inexact (`Real`/MPFR) matrices are routed through the standard `common_scan_inexact` → `common_rationalize_input` pipeline: the matrix is rationalised at the minimum precision present, inverted exactly, then numericalised back to that precision, so the rank/pivot decisions are exact.

**Data structures.** Dense flat `Expr**` augmented matrix of `n × 2n` element pointers, row-major; the pivot product is a single shared `Expr*`. The same `inv.c` module also implements `PseudoInverse` via a full-rank `B·C` decomposition from `RowReduce`.

**Complexity / limits.** Fraction-free Gauss-Jordan is `O(n^3)` arithmetic ops with controlled intermediate growth; cofactor expansion is `O(n!)`. There is no machine-precision LU `dgetrf`-style kernel — machine matrices are handled by exact rationalisation rather than floating-point LU.

- `Protected`.
- **Symbolic matrices** (v0.6125). An exact matrix of order 6 or less that is not all-rational uses the adjugate over `Det`'s memoised cofactor expansion by default; an inexact matrix keeps `DivisionFreeRowReduction`. Each entry stays a quotient `num/den`, as in the reference, so `Inverse[{{a + b, c}, {c, d + e}}][[1, 1]]` is `(d + e)/(-c^2 + a d + b d + a e + b e)` instead of a sum of two fractions. A 3×3 with linear entries went from 0.13 s and LeafCount 33,264 to 8 ms and 3,753 (the reference gives 1,433).
- Works on both symbolic and numerical matrices.
- For matrices with approximate real or complex numbers, the inverse is generated to the maximum possible precision given the input.
- Issues `Inverse::sing` warning and returns unevaluated if the matrix is singular.
- Issues `Inverse::matsq` warning and returns unevaluated if the argument is not a non-empty square matrix.
- **FLINT acceleration** (when built with FLINT): an all-integer/rational matrix is inverted exactly via `fmpq_mat_inv` in polynomial time (default/division-free method); the inverse is unique so the result matches the classical path. Singular or symbolic matrices fall through unchanged. Exposed directly as `` FLINT`Inverse `` (see the FLINT` context section in *Structural Manipulation*).
- Satisfies the relation `a . Inverse[a] == Inverse[a] . a == IdentityMatrix[n]`.
- Satisfies the relation `Inverse[a . b] == Inverse[b] . Inverse[a]`.
- Accepts an optional `Method -> "<name>"` argument that selects the inversion algorithm. Shares the same method-name grammar as `RowReduce` and `LinearSolve`.
  - `Method -> Automatic` or `Method -> "Automatic"` (default) — alias for `"DivisionFreeRowReduction"`.
  - `Method -> "DivisionFreeRowReduction"` — Bareiss-like fraction-free Gauss-Jordan elimination on the augmented matrix `[A | I]`. Best choice for exact integer / rational / symbolic input — never produces a denominator larger than necessary.
  - `Method -> "OneStepRowReduction"` — classical Gauss-Jordan on `[A | I]` with one division per pivot per row entry. Each entry is canonicalised via `Together` so symbolic cancellations are still detected. Fast on numeric matrices.
  - `Method -> "CofactorExpansion"` — adjugate / determinant formula `A^-1[i,j] = (-1)^(i+j) Det[M[j,i]] / Det[A]`, with `Det` computed via Laplace cofactor expansion. Time complexity is `O(n! n^2)`; intended for small `n` or closed-form symbolic inverses of small matrices. Emits `Inverse::sing` if `Det[A]` is structurally zero.
- Unknown method names emit `Inverse::method` and the call remains unevaluated.
- A singular or non-square machine-real matrix emits `Inverse::sing` /
  `Inverse::matsq` once and stays unevaluated; it no longer recurses to
  `$RecursionLimit` (see `Det`).

**Attributes:** `Protected`.

## References

**See also:** [PseudoInverse](../../linear-algebra/PseudoInverse/), [RowReduce](../../linear-algebra/RowReduce/), [NullSpace](../../linear-algebra/NullSpace/), [LinearSolve](../../linear-algebra/LinearSolve/), [MatrixRank](../../linear-algebra/MatrixRank/), [Det](../../linear-algebra/Det/), [Together](../../algebra/Together/), [$RecursionLimit](../../control-flow/$RecursionLimit/)

- G. H. Golub and C. F. Van Loan, *Matrix Computations*, 4th ed., Johns Hopkins University Press, 2013 — Gauss-Jordan elimination and matrix inversion.
- Erwin H. Bareiss, "Sylvester's Identity and Multistep Integer-Preserving Gaussian Elimination", Mathematics of Computation 22 (1968).
- Source: [`src/linalg/inv.c`](https://github.com/stblake/mathilda/blob/main/src/linalg/inv.c)
- Specification: [`docs/spec/builtins/linear-algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/linear-algebra.md)
- Tests: [`tests/test_audit_linear_algebra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_linear_algebra.c)
- Tests: [`tests/test_compile_linalg.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_linalg.c)
- Tests: [`tests/test_diagonal_matrix_q.c`](https://github.com/stblake/mathilda/blob/main/tests/test_diagonal_matrix_q.c)
- Tests: [`tests/test_eigensystem.c`](https://github.com/stblake/mathilda/blob/main/tests/test_eigensystem.c)

## Notes & additional examples

### Notes

Exact integer inputs yield exact rational inverses via fraction-free Gauss-Jordan elimination on the augmented matrix `[m | I]`. A singular matrix (last example) emits the `Inverse::sing` diagnostic on stderr and returns the call unevaluated; a non-square or empty argument emits `Inverse::matsq`. The `Method` option selects among `"DivisionFreeRowReduction"` (the default), `"OneStepRowReduction"`, and `"CofactorExpansion"`; an unrecognised method emits `Inverse::method`.
