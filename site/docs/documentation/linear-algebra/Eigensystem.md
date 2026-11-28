# Eigensystem

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Eigensystem[m]`**

gives {Eigenvalues\[m\], Eigenvectors\[m\]}: the eigenvalues and the matching eigenvectors, sorted by decreasing absolute value.

**`Eigensystem[m, k]`**

the first k (k \< 0: the last |k|); also UpTo\[k\].

**`Eigensystem[{m, a}]`**

the generalized eigensystem of m with respect to a.

<details>
<summary>Notes</summary>

Same options as Eigenvalues (Method, Cubics, Quartics).  Both parts come from ONE decomposition (numerical kernels run once with values and vectors; the symbolic path returns the eigenvalues it found the eigenvectors for), paired and ordered exactly as Eigenvalues and Eigenvectors.  Messages: ::matsq, ::seqs, ::take.

</details>

## Examples (13)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= Eigensystem[{{2, 1}, {1, 2}}]
Out[1]= {{3, 1}, {{1, 1}, {-1, 1}}}

In[2]:= Eigensystem[{{1., 2., 3.}, {4., 5., 6.}, {7., 8., 10.}}, -1]
Out[2]= {{0.198247}, {{0.278296, -0.831847, 0.48019}}}
```

### Scope (2)

```mathematica
In[3]:= L = KroneckerProduct[#, IdentityMatrix[300, SparseArray]] + KroneckerProduct[IdentityMatrix[300, SparseArray], #] &[ SparseArray[{Band[{1, 1}] -> 2., Band[{1, 2}] -> -1., Band[{2, 1}] -> -1.}, {300, 300}]];

In[4]:= Eigenvalues[L, -3]
Out[4]= {0.000544657, 0.000544657, 0.000217868}
```

### Options (1)

```mathematica
In[5]:= Eigenvalues[SparseArray[{Band[{1, 1}] -> 2., Band[{1, 2}] -> -1., Band[{2, 1}] -> -1.}, {60, 60}], 3, Method -> {"Arnoldi", "Shift" -> 1.05}]
Out[5]= {1.15217, 1.06005, 0.970414}
```

### Applications (8)

Eigenvalues and eigenvectors from one computation, in matching order

```mathematica
In[6]:= Eigensystem[{{2, 1}, {1, 2}}]
Out[6]= {{3, 1}, {{1, 1}, {-1, 1}}}
```

Symbolic entries

```mathematica
In[7]:= Eigensystem[{{p, q}, {q, p}}]
Out[7]= {{p - q, p + q}, {{-1, 1}, {1, 1}}}
```

Values sorted by decreasing magnitude

```mathematica
In[8]:= Eigensystem[{{2, 0, 0}, {0, 3, 4}, {0, 4, 9}}]
Out[8]= {{11, 2, 1}, {{0, 1/2, 1}, {1, 0, 0}, {0, -2, 1}}}
```

A defective matrix: the missing eigenvector is a zero vector

```mathematica
In[9]:= Eigensystem[{{1, 1}, {0, 1}}]
Out[9]= {{1, 1}, {{1, 0}, {0, 0}}}
```

A real matrix with complex eigenvalues

```mathematica
In[10]:= Eigensystem[{{0, 1}, {-1, 0}}]
Out[10]= {{I, -I}, {{-I, 1}, {I, 1}}}
```

A count spec: -1 keeps the smallest pair

```mathematica
In[11]:= Eigensystem[{{2, 0, 0}, {0, 3, 4}, {0, 4, 9}}, -1]
Out[11]= {{1}, {{0, -2, 1}}}
```

Machine input goes to LAPACK

```mathematica
In[12]:= mn = N[{{2, 0, 0}, {0, 3, 4}, {0, 4, 9}}]; {vals, vecs} = Eigensystem[mn]; Chop[vals]
Out[12]= {11.0, 2.0, 1.0}
```

Each pair satisfies m v = λ v

```mathematica
In[13]:= Table[Norm[mn . vecs[[k]] - vals[[k]] vecs[[k]]] < 10^-12, {k, 3}]
Out[13]= {True, True, True}
```

## Options & behaviour

### Eigenvalues / Eigenvectors / Eigensystem / SingularValueList / SingularValueDecomposition: SparseArray and Method -> "Arnoldi"

A few eigenpairs or singular values of a machine `SparseArray` (real or complex
entries, zero background) come from a restarted Krylov method, without
densifying (`src/sparse/sparse_la_eigen.c`, `src/linalg/krylov_schur.c`):

- **Forms**: `Eigenvalues[s, k]`, `[s, -k]`, `[s, UpTo[k]]`, the same for
  `Eigenvectors` and `Eigensystem`, the pencil `{a, b}` (either may be sparse),
  `SingularValueList[s, k]` / `[s, -k]`, `SingularValueDecomposition[s, k]` /
  `[s, -k]`. Sizes far above the densify cap work: the 6 smallest eigenvalues
  of the 90000 x 90000 2-D Laplacian take ~2 s.
- **When the reference densifies instead** (and so does Mathilda, with the same
  answer as the dense matrix): `n <= 14`; more than a fifth of the matrix
  stored (`5 nnz > n^2`); a count over a fifth of the dimension (`5 |k| > n`
  `min(m, n)` for the singular-value heads); the whole spectrum; the pencil
  under the densify cap unless `Method -> "Arnoldi"`. For a densified request
  on a large, genuinely sparse matrix (`max(m, n) > 100`, `5 nnz <= m n`) the
  reference says `::arh` ("Because finding k out of the n eigenvalues and/or
  eigenvectors is likely to be faster with dense matrix methods ...") for
  machine input and `::arhm` for exact input; so does Mathilda. `|k|` beyond
  the dimension is `::take`, unevaluated.
- **Algorithms**: `k > 0` takes the `k` largest in magnitude of `A` (of
  `b^-1 a` for a pencil); `-k` the smallest, by shift-and-invert about 0
  through a sparse factor (CHOLMOD for a Hermitian matrix with a positive
  diagonal, UMFPACK, or a dense LAPACK LU up to order 128). An exactly
  singular matrix at the implicit shift 0 is shifted by `1e-7 phi ||A||`
  instead -- the eigenvalues are still `sigma + 1/theta` exactly, and the
  reference answers there too. The Krylov layer is ARPACK (`dsaupd` /
  `dnaupd` / `znaupd`, mode 1 on a callback) when linked, else -- and when
  `MATHILDA_NO_ARPACK=1` is set, or a run of ARPACK does not converge -- a
  native Krylov-Schur: full re-orthogonalisation (CGS2), Ritz pairs of the
  projected matrix by LAPACK (`dsyev`/`zheev` for a Hermitian operator,
  `dgeev`/`zgeev` otherwise), thick restart onto the wanted invariant subspace
  (thick-restart Lanczos for a Hermitian operator), real arithmetic for a real
  operator, and every pair confirmed by its explicit residual before the run
  stops. Singular values use the Hermitian eigenproblem of `A^H A` (or `A A^H`,
  the smaller), `(A^H A)^-1` through a factor of `A` for `-k` on a square
  matrix (the normal matrix itself, factored, for a rectangular one); each
  `sigma` is refined as `||A v||`.
- **`Method -> {"Arnoldi", opts}`** (the reference's sub-options):
  `"Shift" -> s` (the eigenvalues nearest `s`, for `k` and `-k` alike
  `::ssing`, unevaluated, when `a - s b` is exactly singular), `"Criteria" ->
  "Magnitude" | "RealPart" | "ImaginaryPart" | "BothEnds"` (applied to
  `1/(lambda - s)` when a shift or `-k` is in force -- so `-k` with
  `"RealPart"` gives the eigenvalues just above 0; `"BothEnds"` is `k - k/2`
  from the top and `k/2` from the bottom, for a real symmetric matrix only,
  else `::arbsym`; `::eslct` for another name), `"BasisSize"` (an integer
  over 3 and at most `n`, else `::arbss`), `"MaxIterations"` (restarts; when
  reached, `::maxit2` and the current values are returned), `"Tolerance"`,
  `"StartingVector"` (`::svecnm` for a wrong length); `::moptx` for another
  name and `::wrgopt` for a value of the wrong kind. Explicit `"Arnoldi"` always
  takes the Krylov path.
- **Ordering and normalisation**, as the dense answer: decreasing `|lambda|`
  (ties: the more negative real part, then `+imag`, first), a conjugate pair
  split by `k` exactly as the dense answer splits it (the solver computes one
  extra value to see the pair); eigenvalues of a Hermitian matrix (and of a
  real definite pencil) are `Real`. Eigenvectors have unit 2-norm and their
  largest component real and positive -- the Krylov sign / phase is otherwise
  arbitrary (the reference's own sparse and dense signs differ). Singular
  values decrease; a value under the tolerance (`Tolerance`, default
  `max(m, n) eps sigma_max`) is reported as `0.`.
- **Result heads** (the reference's): Lists; `SingularValueDecomposition` of a
  machine SparseArray, with or without `k`, is `{List, SparseArray, List}` -- the
  singular-value matrix a SparseArray with background `0.`.
- **Accuracy**: every returned pair has `||A v - lambda v|| <= ~1e-12 ||A||`.
  Where the reference's own Arnoldi stops short (`::maxit2` on the
  1000 x 1000 Laplacian with `k = 6`, `SingularValueList[s, -3]` ~1e-3 off)
  Mathilda converges.
- **Dense `Method -> "Arnoldi"`** (machine) runs the same driver on the CSR form
  of the matrix, with all the sub-options above, `-k`, and the pencil. It
  replaced a single, un-restarted Arnoldi pass (eigenvector residuals up to
  `3e-2`). Without a count, or for `k >= n - 1`, Direct answers. A dense
  matrix with `Method -> Automatic` and a count is Direct (LAPACK) trimmed --
  `Eigenvalues[m, k] === Take[Eigenvalues[m], k]`, as in the reference (the
  former automatic switch to the single-pass Arnoldi for small `k` was ~1e-3
  off on medium matrices). MPFR input keeps its own Arnoldi.
- A complex general machine matrix (dense, or a SparseArray densified) is now
  solved by LAPACK `zgeev`; the real `2n x 2n` embedding it replaces could pick
  `conj(lambda)` for one member of a clustered pair (`1162.53 + 0.089 I` for
  `1162.53 - 0.089 I`, vector residuals `5e-2`). It remains the fallback
  without LAPACK.

## Performance

Against other systems, from the benchmark suite (same input, results cross-checked for agreement):

| case | Mathilda | Wolfram | Python |
|---|---:|---:|---:|
| Eigenvalues 600x600 (general) | 270 s | 163 s | 79.2 s |
| SingularValueDecomposition 400x400 | 23.6 s | 45.7 s | 8.93 s |
| QRDecomposition 400x400 | 7.98 s | 18.6 s | 2.46 s |
| Inverse 600x600 | 2.38 s | 5.72 s | 2.85 s |
| LinearSolve 600x600 | 1.27 s | 2.66 s | 1.22 s |
| Det 600x600 | 1.12 s | 2.84 s | 1.17 s |

## Implementation notes

**Algorithm.** `builtin_eigensystem` validates the call with `eigensystem_check`: square matrix or a `{m, a}` pencil (`::matsq`), a count spec `k`, `-k` or `UpTo[k]` (`::seqs`), and `|k| <= n` (`::take`). A call holding an `NDArray` goes to `ndla_eigensystem`. Otherwise `eigen_parse_args` and `eigen_extract_matrix_pair` read the matrix (and the optional `a` of the generalised problem). For inexact input, `eigen_numeric_dispatch` tries, in order, `banded_dispatch`, `arnoldi_dispatch` and `feast_dispatch`, each when the `Method` asks for it or `Automatic` prefers it for the shape. It falls back to `direct_dispatch`, which uses LAPACK `dsyev*` for real symmetric, `zheevd` for Hermitian, `dgeev`/`zgeev` for general and `dggev` for pencils, or an MPFR kernel above 53 bits. All of these run with `MATEIGEN_WANT_BOTH`, so values and vectors come from one decomposition and are sorted and k-selected with one permutation. Exact and symbolic input takes `eigen_vectors_symbolic`. It finds the roots of the characteristic polynomial, sorts them by descending `|λ|` and runs one null-space computation of `m - λ a` per distinct value. That path returns the eigenvalue list in the same order, and a defective eigenvalue gets zero vectors.

**Data structures.** The numerical kernels work on column-major `double` buffers and return packed lists. The symbolic path keeps `Expr**` arrays of values and vectors, trimmed by `eigen_apply_k_spec`. An inexact matrix that reaches the symbolic path is rationalised first and numericalised back with `common_numericalize_result`.

**Complexity / limits.** Dense direct methods cost `O(n^3)`. Arnoldi and FEAST target a few eigenpairs of large matrices. The symbolic path depends on solving the characteristic polynomial, so a degree above 4 gives `Root` objects, and radical eigenvalues can make the vectors bulky. Eigensystem is not lowered by `Compile[]`.

- `Protected`. Every argument form and option of `Eigenvalues` /
  `Eigenvectors`: `k`, `-k`, `UpTo[k]`, `{m, a}`, `Method -> Automatic |
  "Direct" | "Arnoldi" | "Banded" | "FEAST"` (with sub-options), `Cubics`,
  `Quartics`.
- **One decomposition.** The numerical kernels (Direct, Arnoldi, Banded, FEAST;
  machine and MPFR, real, complex, symmetric/Hermitian, generalized) run ONCE
  with `MATEIGEN_WANT_BOTH`: they sort the values, apply the one permutation to
  the vectors, and k-select both parts together (`direct_finish` in
  `eigen_direct.c`). A visible `NDArray` / packed matrix takes one LAPACK call
  (`dsyev` / `zheevd` / `dgeev` / `zgeev` with vectors) in `ndla_eigensystem`.
  A complex Hermitian matrix (relative tolerance `1e-12`) takes `zheevd`, on the
  packed path and the boxed path alike, and its eigenvalues are Reals, as in the
  reference (general `zgeev` left roundoff imaginary parts). Every `zheevd`
  answer is checked in `O(n^2)` (`A (V x)` against `V (diag(w) x)`), as the
  `zgees` / `zgeev` answers are. The symbolic
  path (exact or symbolic input, or an inexact matrix no numerical kernel
  accepts) computes the eigenvalues from the characteristic polynomial once and
  returns them together with the eigenvectors it found for them. So the result
  equals `{Eigenvalues[...], Eigenvectors[...]}` in order and pairing — up to the
  last bits of a machine eigenvalue, since a values-only LAPACK call
  (`Eigenvalues`) and a values-and-vectors call (`Eigensystem`) may round
  differently.
- **Exact algebraic eigenpairs are normalised.** An eigenvalue from the
  quadratic formula has its content cancelled (`Eigenvalues[{{2, 1}, {1, 4}}]` is
  `{3 + Sqrt[2], 3 - Sqrt[2]}`, it was `(6 + 2 Sqrt[2])/2`; this is `Solve`'s
  quadratic formula, which now cancels it for every exact quadratic). Each
  component of the eigenvector of an irrational eigenvalue `r` is put in the
  normal form of the number field `Q(r)`: for a `Root` eigenvalue the component
  is reduced to a polynomial in `r` of degree below that of its minimal
  polynomial `q` (numerator times the inverse of the denominator mod `q`) and
  then written as its own `Root` (its minimal polynomial and root index) --
  not left in the power basis, which is ill-conditioned in a large root (the
  exact SVD of `{{1,2,3},{4,5,6},{7,8,10}}` squares such a component into a
  degree-4 polynomial in `r = 303.2` and its `N` lost ten digits); a `Root`
  numericalises to full precision. For a radical eigenvalue, the canonical radical
  form (`RootReduce`; `{{1, 2}, {3, 4}}` gives `{(-3 + Sqrt[33])/6, 1}`, it was
  `-2/(-3/2 - Sqrt[33]/2)`). The free component stays `1`.
- A defective matrix pads with zero vectors in place, as `Eigenvectors` does:
  `Eigensystem[{{1, 1}, {0, 1}}]` is `{{1, 1}, {{1, 0}, {0, 0}}}`.
- Messages (reference text): `::matsq`, `::seqs` (a bad sequence
  specification), `::take` (`|k|` larger than the order — `Eigenvalues` itself
  clips silently).
- `SparseArray` input with a count: the Krylov path below; the whole spectrum
  is densified by the transparency gate.
- **Compile**: not lowered — the result is the ragged pair `{values, vectors}`
  (a vector and a matrix, real or complex by data), which is no single machine
  array (`EXEMPT` in `tools/compile_coverage.py`). The head is on `pack.c`'s
  AWARE list, so a packed argument reaches `ndla_eigensystem` without being
  unpacked.

**Attributes:** `Protected`.

## References

**See also:** [Eigenvalues](../../linear-algebra/Eigenvalues/), [Eigenvectors](../../linear-algebra/Eigenvectors/), [Cubics](../../solutions-of-equations/Cubics/), [Quartics](../../solutions-of-equations/Quartics/), [NDArray](../../linear-algebra/NDArray/), [Solve](../../solutions-of-equations/Solve/), [Root](../../solutions-of-equations/Root/), [N](../../arithmetic/N/)

- Source: [`src/linalg/eigen.c`](https://github.com/stblake/mathilda/blob/main/src/linalg/eigen.c)
- Specification: [`docs/spec/builtins/linear-algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/linear-algebra.md)
- Tests: [`tests/test_audit_linear_algebra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_linear_algebra.c)
- Tests: [`tests/test_eigensystem.c`](https://github.com/stblake/mathilda/blob/main/tests/test_eigensystem.c)
- Tests: [`tests/test_linalg_conformance.c`](https://github.com/stblake/mathilda/blob/main/tests/test_linalg_conformance.c)
- Tests: [`tests/test_mateigen_direct.c`](https://github.com/stblake/mathilda/blob/main/tests/test_mateigen_direct.c)

## Notes & additional examples

### Notes

- `Eigensystem[m]` is `{Eigenvalues[m], Eigenvectors[m]}`, computed from one decomposition, so the pairs always correspond.
- Exact eigenvalues are sorted by decreasing absolute value. A defective eigenvalue gets zero vectors to keep the lists the same length.
- A second argument `k`, `-k` or `UpTo[k]` keeps the first or last pairs. `Eigensystem[{m, a}]` solves the generalized problem `m v = λ a v`.
- Machine eigenvector signs and phases come from LAPACK, so compare residuals rather than printed vectors. `Eigensystem` is not lowered by `Compile[]`. Attributes: `Protected`.
