# LinearSolve

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`LinearSolve[m, b]`**

finds an x that solves the matrix equation m . x == b.

**`LinearSolve[m]`**

gives a LinearSolveFunction that solves m . x == b for any b, reusing one factorisation of m.

**`LinearSolve[m, b, Method -> "<name>"]`**

runs a specific elimination algorithm, or one of the machine methods "Multifrontal" (sparse LU), "Cholesky" or "Krylov" ({"Krylov", Method -\> "ConjugateGradient" | "BiCGSTAB" | "GMRES", "Preconditioner" -\> "ILU0" | "ILUT" | "ILUTP" | None | f, "MaxIterations" -\> k, Tolerance -\> t}).

<details>
<summary>Notes</summary>

m may be a SparseArray: a machine one is solved by a sparse direct factorisation (UMFPACK / CHOLMOD when linked) without being densified; a singular one gives LinearSolve::sing and a rectangular one LinearSolve::sqmat, as in the reference. LinearSolve works on both numerical and symbolic matrices. The matrix m may be square or rectangular. The argument b may be a vector or a matrix; when b is a matrix (one column per RHS) LinearSolve returns a matrix of solutions. Higher-rank tensor inputs are also supported: when m has dimensions {d1, ..., d(N-1), n}, b may have dimensions {d1, ..., d(N-1), e1, ..., ep} and the result has dimensions {n, e1, ..., ep}. For under-determined systems LinearSolve returns a particular solution in which the free (non-pivot) variables are taken to be 0; Solve returns the general solution.  When the equation has no solution LinearSolve emits LinearSolve::nosol and returns unevaluated. Accepted method names:

```text
"Automatic"                 — alias for "DivisionFreeRowReduction" (default)
```

"DivisionFreeRowReduction"  — Bareiss-like fraction-free Gauss-Jordan on \[m | b\]

```text
"OneStepRowReduction"       — classical Gauss-Jordan with division per pivot
"CofactorExpansion"         — Cramer's rule via Laplace cofactor expansion
                             (square non-singular m only; LinearSolve::cofnsq
                             / ::cofsng on shape / singularity errors)
```

Default implementation: fraction-free Gauss-Jordan elimination on the augmented matrix \[m | b\] (the Bareiss-like algorithm shared with RowReduce and Inverse), so exact integer / rational / symbolic inputs flow through without any spurious denominator blow-up.

</details>

## Examples (19)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (5)

```mathematica
In[1]:= LinearSolve[{{r, s}, {t, u}}, {y, z}]
Out[1]= {(u y)/(-s t + r u) - (s z)/(-s t + r u), -(t y)/(-s t + r u) + (r z)/(-s t + r u)}

In[2]:= LinearSolve[{{1, 2}, {3, 4}}, {{5, 6}, {7, 8}}]
Out[2]= {{-3, -4}, {4, 5}}

In[3]:= LinearSolve[{{1, 5}, {2, 6}, {3, 7}, {4, 8}}, {9, 10, 11, 12}]
Out[3]= {-1, 2}

In[4]:= LinearSolve[{{1, 2, 3}, {4, 5, 6}}, {6, 15}]
Out[4]= {0, 3, 0}

In[5]:= a = RandomInteger[{-3, 3}, {2, 3, 6}]; b = RandomInteger[{-3, 3}, {2, 3, 4, 5}]; Dimensions[LinearSolve[a, b]]
Out[5]= {6, 4, 5}
```

### Options (1)

```mathematica
In[6]:= LinearSolve[{{1, 2}, {3, 4}}, {5, 6}, Method -> "CofactorExpansion"]
Out[6]= {-4, 9/2}
```

### Applications (13)

```mathematica
In[7]:= LinearSolve[{{1, 2}, {3, 4}}, {5, 6}]
Out[7]= {-4, 9/2}

In[8]:= LinearSolve[{{2, 0}, {0, 4}}, {6, 8}]
Out[8]= {3, 2}

In[9]:= LinearSolve[{{1, 1, 1}, {1, 2, 4}, {1, 3, 9}}, {a, b, c}]
Out[9]= {3 a - 3 b + c, -5/2 a + 4 b - 3/2 c, 1/2 a - b + 1/2 c}

In[10]:= LinearSolve[{{1, c}, {c, 1}}, {1, 0}]
Out[10]= {-1/(-1 + c^2), c/(-1 + c^2)}

In[11]:= LinearSolve[{{1, 2}, {3, 4}}, {{1, 0}, {0, 1}}]
Out[11]= {{-2, 1}, {3/2, -1/2}}
```

Inconsistent: the message LinearSolve::nosol is given and the call stays unevaluated

```mathematica
In[12]:= LinearSolve[{{1, 2}, {2, 4}}, {1, 3}]
Out[12]= LinearSolve[{{1, 2}, {2, 4}}, {1, 3}]
```

An underdetermined system: one solution, with the free unknowns 0

```mathematica
In[13]:= LinearSolve[{{1, 2, 3}}, {6}]
Out[13]= {6, 0, 0}
```

With the matrix alone, a reusable solver for several right-hand sides

```mathematica
In[14]:= f = LinearSolve[{{1, 2}, {3, 4}}]; {f[{5, 6}], f[{1, 0}]}
Out[14]= {{-4, 9/2}, {-2, 3/2}}
```

The solution over the integers modulo 7

```mathematica
In[15]:= LinearSolve[{{2, 1}, {1, 3}}, {1, 0}, Modulus -> 7]
Out[15]= {2, 4}
```

Check

```mathematica
In[16]:= Mod[{{2, 1}, {1, 3}} . {2, 4}, 7]
Out[16]= {1, 0}
```

A symmetric positive definite machine matrix

```mathematica
In[17]:= LinearSolve[{{2., 1}, {1, 3}}, {1, 0}, Method -> "Cholesky"]
Out[17]= {0.6, -0.2}
```

Cramer's rule on a small symbolic system

```mathematica
In[18]:= LinearSolve[{{a, b}, {b, a}}, {1, 0}, Method -> "CofactorExpansion"]
Out[18]= {a/(a^2 - b^2), -b/(a^2 - b^2)}
```

Automatic is the only accepted zero test

```mathematica
In[19]:= LinearSolve[{{1, 2}, {3, 4}}, {1, 2}, ZeroTest -> Automatic]
Out[19]= {0, 1/2}
```

## Options & behaviour

### LinearSolve: sparse matrices, machine methods, LinearSolveFunction (v0.6180)

- **`LinearSolve[m]`** and `LinearSolve[m, opts]` give a
  `LinearSolveFunction[{rows, cols}, {key, m, {opts}}]` (Length 2, as the
  reference's). `f[b]`, `f[B]` (several right-hand sides),
  `f[b, "T"]` (transpose), `f[b, "C"]` (conjugate transpose), `f[b, "J"]`
  (conjugate), `f[b, "N"]`; `f["Properties"]`, `f["MatrixDimensions"]`,
  `f["ConditionNumber"]` (1-norm estimate for a machine factor; for an exact
  numeric matrix the exact 1-norm condition number `Norm[m, 1] Norm[Inverse[m], 1]`
  as a machine number, for an arbitrary-precision one the same at the matrix's
  precision, `Infinity` when singular; `Missing["NotAvailable"]` only for a
  symbolic matrix). A machine matrix, dense or
  SparseArray, is factored once (UMFPACK / CHOLMOD / LAPACK, see below) and the
  factor kept in a small LRU cache keyed by `key`; because the object carries
  `m`, an evicted factor is recomputed transparently. An **arbitrary-precision**
  square matrix (MPFR entries, no machine number) is likewise factored once,
  by an MPFR LU at its own precision, and each application is two triangular
  solves at that precision (`O(n^2)`; a right-hand side carrying a machine
  number or fewer digits solves afresh). Its singularity test is a pivot at
  or below `64 n 2^(1 - bits) max|m_ij|`, relative to the working precision:
  `LinearSolve[N[HilbertMatrix[256], 500]]` (condition number `1.8*10^389`) is
  regular. (Through v0.6225 an MPFR matrix went through a machine-precision
  `MatrixRank`, was reported `LinearSolve::sing1`, and every application
  re-eliminated.) A square arbitrary-precision `LinearSolve[m, b]` takes the
  same LU and two triangular solves (`n^3/3` fused multiply-adds instead of
  Gauss-Jordan's `n^3`); a matrix singular to working precision falls back to
  the tolerance-aware elimination. A **singular symbolic** matrix (an entry
  that is not a number) is factored as the reference does, by
  `LUDecomposition[m]` (`LUDecomposition::sing`, not `LinearSolve::sing1`),
  and each application substitutes through the factor, dividing by the zero
  pivot: `LinearSolve[SparseArray[{{2,2} -> 3, {3,2} -> x, {3,3} -> 8}, {3,3}]][b]`
  is `{Indeterminate, ...}` with `::infy` / `::indet` (v0.6661). Exact numeric
  matrices, the `"Krylov"` method, and
  singular (`LinearSolve::sing1`) or rectangular (`LinearSolve::sqmat1`)
  matrices make an object that solves afresh on every application. Errors:
  `LinearSolveFunction::lslc` (wrong length), `LinearSolve::notrhsm` (bad mode).
- **Machine methods**, for a dense or SparseArray machine matrix:
  `Method -> "Multifrontal"` (sparse LU), `"Cholesky"` (`LinearSolve::npdef`
  when not positive definite -- for an arbitrary-precision SparseArray decided
  at its own precision by `PositiveDefiniteMatrixQ`, then solved at that
  precision; v0.6661, it was solved by LU), `"Krylov"` or
  `{"Krylov", Method -> "ConjugateGradient" | "BiCGSTAB" | "GMRES",
  "Preconditioner" -> "ILU0" | "ILUT" | "ILUTP" | None | Automatic | f,
  "MaxIterations" -> k, Tolerance -> t, "StartingVector" -> v}`. The Krylov
  default is BiCGSTAB with ILU0 (the reference's). Messages: `::kryme` (unknown
  method), `::krypre` (unknown preconditioner), `::krymit` (iteration limit:
  the last iterate is returned). Exact input with `"Krylov"` says `::kryinfp`
  and is solved exactly.
- **SparseArray coefficient matrix.** A machine SparseArray (real or complex,
  zero background) is solved by a native kernel (`src/sparse/sparse_la_solve.c`)
  without densifying: up to order 128 by a dense LAPACK LU (bit-identical to
  the dense matrix), above that by UMFPACK, or CHOLMOD first for a Hermitian
  matrix with a positive diagonal, when SuiteSparse is linked. Without
  SuiteSparse the sparse direct solver is a **band solver**
  (`src/sparse/sparse_la_band.c`): the matrix is renumbered by Reverse
  Cuthill-McKee when its natural band is wide, and factored in LAPACK band
  storage -- band Cholesky (`?pbtrf`) for a Hermitian matrix with a positive
  diagonal, the band LU with partial pivoting (`?gbtrf`) otherwise or when the
  Cholesky finds the matrix indefinite -- whenever the band costs at most an
  eighth of the dense LU and fits the densify cap. That covers tridiagonal and
  pentadiagonal systems, 2-D and 3-D finite-difference Laplacians and other
  banded / block-banded matrices in O(n kl^2) (a 10000 x 10000 pentadiagonal
  system: 5.4 s by the dense LU -> ms; the 7-point Laplacian on a 20^3 grid
  4.1 s -> 0.16 s; a tridiagonal 20000 x 20000, previously Krylov, now
  direct). A matrix whose band does not pay (fill spread over the whole
  matrix) takes the dense LU within the 2^27-element densify cap, and Krylov
  beyond it; that Krylov default is **iteratively refined** -- residuals in
  doubled precision (compensated products and sums), corrections by the same
  BiCGSTAB/ILU0 -- until the correction reaches rounding level, so it is as
  accurate as a direct solve (SIAM 100-digit problem 7, 20000 x 20000: 12
  correct digits -> 16). A matrix of order above 1000 that is **strictly
  diagonally dominant** with Varah condition bound `||A||_inf / min_i (|a_ii| -
  sum_j |a_ij|) <= 10^6` -- provably nonsingular and well conditioned -- skips
  the dense LU and takes that refined Krylov solve first (v0.6661; a scattered
  11020 x 11020 SPD system 7.6 s -> 27 ms, residual 2e-15 -> 9e-17); a run
  that does not converge falls back to the direct solve. An explicit
  `Method -> "Krylov"` keeps its own `Tolerance` and is not refined.
  The answer is a packed List (a SparseArray right-hand side gives a dense
  answer too). As in the reference, and unlike the dense matrix, a **singular**
  machine SparseArray gives `LinearSolve::sing` and stays unevaluated (even for
  a consistent b), and a **rectangular** one gives `LinearSolve::sqmat`. Exact,
  MPFR and symbolic SparseArrays behave exactly like the dense matrix
  (particular solutions, `::nosol`). An **arbitrary-precision** square real
  SparseArray (exact or MPFR entries, zero background) with a vector b is
  solved first by **mixed-precision iterative refinement**
  (`src/sparse/sparse_la_mpsolve.c`): the matrix rounded to machine numbers
  is factored once by the machine sparse backend above (band / dense LU,
  UMFPACK / CHOLMOD when linked; the Krylov solver when no direct factor
  fits), then `r = b - A x` is formed over the nonzeros in MPFR at the
  working precision + 64 bits, scaled to O(1), solved in machine arithmetic
  and added back, until the correction is below `2^-(p+4) |x|`. The
  corrections must contract geometrically (each at most half the last), which
  certifies the result: the error left is at most the last correction. Each
  pass gains about `-log10(cond(A) eps)` digits for one machine solve and one
  sparse MPFR product, so 60 digits of a 20000 x 20000 tridiagonal system
  take 0.08 s (it was `SparseArray::dense`, unevaluated) and of a 10000 x
  10000 pentadiagonal one 0.05 s (an hours-long dense MPFR LU); the answer
  carries the working precision, as the dense MPFR LU's does. A complex
  matrix, a matrix right-hand side, a matrix singular in machine arithmetic,
  or corrections that do not contract (`cond(A) eps` near 1) go to the dense
  path as before. An **exact rational** SparseArray of
  order >= 64 that is sparse (density < 10%), or that exceeds the densify cap,
  is solved by an exact sparse LU over FLINT `fmpq` with Markowitz-style
  pivoting (`src/sparse/sparse_la_exact.c`, v0.6191): fill-free systems cost
  O(nnz) rational operations (the exact 20000 x 20000 tridiagonal solves in
  0.04 s; it was refused at the cap; every fill entry is tracked -- a row
  whose fill was offset by exact cancellation used to miss its new columns,
  and a 400 x 400 grid-like system answered a wrong solution), a singular
  system gets the reference's
  particular solution (free unknowns 0) or `::nosol`; `Det` and `MatrixRank`
  of such matrices come from the same elimination. `Det` and `Inverse` of a machine
  SparseArray above order 128 use the same factorisation (`Inverse::sing`
  for a singular one); `Inverse` answers a List, as in the reference.

### LinearSolve: singular machine systems, conditioning, arbitrary precision
- A square machine system is solved by LU (`?gesv`); `LinearSolve::luc` when
  the infinity-norm rcond is below `10^6 eps`.
- An exactly singular square or a rectangular machine system answers the
  minimum-norm solution, as the reference does:
  `LinearSolve[{{1., 2.}, {2., 4.}}, {1., 2.}]` is `{0.2, 0.4}`. It is
  inconsistent (`LinearSolve::nosol`, unevaluated) when the residual exceeds
  `1e-12 |b|` (probed: `{1, 2 + 3*^-12}` solves, `{1, 2 + 5*^-12}` does not),
  and for a zero matrix even with a zero right-hand side.
- At arbitrary precision the tolerance-aware Gauss-Jordan on `[m | b]` answers
  with every free variable `0` (`LinearSolve[N[{{1, 2, 3}, {4, 5, 6}}, 30], N[{1, 2}, 30]]`
  is `{-1/3, 2/3, 0}` at 30 digits); a 54 x 54 complex system takes
  milliseconds (it took over 10 s).
- **TimeConstrained** is honoured inside the arbitrary-precision LU of
  `LinearSolve`, `LUDecomposition` and `Det`: the factorisation (worker
  threads, no evaluator step) and the loading of the matrix into MPFR arrays
  poll the deadline and unwind cleanly. A 10000 x 10000 factor at 60 digits
  ran more than 12 minutes past a 60 s cap; the overrun is now the time to
  free what was allocated (seconds at that size).

## Algorithm

matsol.c

Method-aware dispatcher for `RowReduce[m]` and `LinearSolve[m, b]`.

Both builtins accept an optional `Method -> "<name>"` argument (RowReduce as arg 2, LinearSolve as arg 3) and route to one of three explicit algorithms:

```text
  "Automatic"                  -- alias for "DivisionFreeRowReduction"
  "DivisionFreeRowReduction"   -- Bareiss-like fraction-free Gauss-Jordan
  "OneStepRowReduction"        -- classical Gauss-Jordan, one division per
                                  pivot per element of the pivot row
  "CofactorExpansion"          -- LinearSolve: Cramer's rule via Laplace
                                  cofactor expansion;
                                  RowReduce: identity-if-invertible (for a
                                  non-singular square matrix) with fallback
                                  to DivisionFreeRowReduction on
                                  singular / rectangular / empty input.
```

The DivisionFreeRowReduction workers are direct lifts of the previous bodies of `builtin_rowreduce` and `builtin_linearsolve` in src/linalg.c, so existing behaviour is preserved bit-for-bit when the user does not supply a Method option.

Algorithm choice for the four supported matrix families:

```text
  - Machine precision (Real)            -> OneStep is fastest; DivFree fine.
  - Bignum integer                      -> DivFree avoids GCD blow-up.
  - MPFR / arbitrary precision          -> Same as machine precision.
  - Symbolic                            -> DivFree avoids algebraic growth;
                                           CofactorExpansion gives the
                                           textbook Cramer form for small n.
```

## Implementation notes

**Algorithm.** `builtin_linearsolve` tries the following in order.

- `LinearSolve[m]` builds a `LinearSolveFunction` (`linsolvefn_make`).
- `Modulus -> p`: `linalg_mod_linearsolve` reduces `[m | b]` over the integers modulo `p`, with FLINT's `nmod_mat_rref` when `p` is prime and a Gauss-Jordan loop that looks for invertible pivots otherwise.
- `Method` naming `"Krylov"`, `"Multifrontal"` or `"Cholesky"`: the sparse solver `spla_linearsolve_call`, which also takes dense machine matrices.
- Machine numbers: `ndla_linearsolve` on the packed matrix, using an LU factorisation.
- Arbitrary precision numbers: one `mpfr_lu_factor` and two triangular solves for a square nonsingular matrix, otherwise the Gauss-Jordan elimination `rref_numeric_linearsolve`.
- Algebraic numbers: `flint_qqbar_alg_mat_solve` over the number field they generate.
- Everything else: `linearsolve_divfree` (fraction-free Gauss-Jordan in the style of Bareiss), `linearsolve_onestep`, or `linearsolve_cofactor`, as `Method` asks. `Automatic` takes the fraction-free one for exact entries and the one-step one when any entry is inexact.

**Data structures.** The exact eliminators use a flat row-major `Expr**` augmented matrix of `r` rows and `c + k` columns, with an array of pivot columns per row. A matrix of rank above 2 is read as a system whose leading dimensions together index the rows, and the trailing dimensions of `b` become trailing dimensions of the answer.

**Complexity / limits.** `O(r c (c + k))` arithmetic operations for elimination. In the symbolic eliminators a pivot that is zero only by a trigonometric or similar identity is not recognised as zero; simplify the matrix first. `Protected`.

- `Protected`.
- **Rational functions of symbols** (2026-11-27). A system over `Q(t1, ..., tk)`
  is solved from the reduced row echelon form of `[m | b]` computed natively on
  `fmpz_mpoly` (`RowReduce`'s path); each pivot row gives its variable, a free
  variable is 0, a pivot in the right-hand block is `LinearSolve::nosol`. The
  division-free loop multiplied and exactly divided unreduced rational
  functions through the evaluator: a 3 x 3 system over `Q(k, x)` with degree-12
  entries (the GeneralisedGoursat descent over a parameter) took 26 s, now 7 ms.
- The matrix `m` may be square or rectangular.
- The argument `b` may be a vector (in which case the result is a
  vector) or a matrix (in which case the result is a matrix whose
  `k`-th column solves `m . x == b[[All, k]]`).
- **FLINT acceleration** (when built with FLINT): a square, nonsingular,
  all-integer/rational system is solved exactly via `fmpq_mat_solve` in
  polynomial time; the unique solution matches the classical division-free
  result. Non-square, singular, or symbolic systems fall through to the
  classical solver (which handles rectangular / underdetermined / inconsistent
  cases). Exposed directly as `` FLINT`LinearSolve `` (see *Structural
  Manipulation*).
- **Algebraic-number entries** (when built with FLINT): when every entry of
  `m` and `b` is a constant algebraic number -- rationals combined with
  radicals of rationals, `I`, `Root` objects -- and at least one
  is irrational, the system is solved by Gauss-Jordan over the number field
  the atoms generate (a primitive element, native `nf_elem` arithmetic, exact
  zero tests). Results are written in a monomial basis of the original atoms
  (`a + b I + c Sqrt[3] + d I Sqrt[3]`). The answer, with every free variable
  0, is the same for every `Method`. A 12x12 system over `Q(I Sqrt[3])` that
  did not finish in 40 s takes about 2 ms. `Inverse` and `Det` take the same
  path, and so does `RowReduce` when its result is rational (a full-rank
  matrix's identity). When the entries are combinations of radical
  *products* (`I 2^(3/4) 3^(1/4)`), the field is generated by those
  monomials taken whole if that bounds a smaller degree than the separate
  radicals: the eigenvalue `I 24^(1/4)` lies in a degree-4 field, while
  `Q(I, 2^(1/4), 3^(1/4))` has degree 32, and building that made the exact
  null-space solve of `JordanDecomposition[{{0,1,0,0},{0,0,2,0},{0,0,0,3},{4,0,0,0}}]`
  take more than 30 s (now 0.02 s). `MATHILDA_NO_ALG_FIELD=1` disables it.
- Higher-rank tensor inputs are supported. A rank-N `m` with
  dimensions `{d_1, ..., d_{N-1}, n}` is interpreted as a
  `(d_1 * ... * d_{N-1}) x n` linear system whose leading dimensions
  combine into rows; `b` then has dimensions
  `{d_1, ..., d_{N-1}, e_1, ..., e_p}` and the result has dimensions
  `{n, e_1, ..., e_p}`. When `p == 0` the result is a flat vector of
  length `n`.
- For under-determined systems LinearSolve returns one particular
  solution, with every free (non-pivot) variable set to 0; `Solve`
  returns the general solution.
- Issues `LinearSolve::nosol` and returns unevaluated when no solution
  exists.
- Issues `LinearSolve::matrix` / `::lvec` / `::lvec1` and returns
  unevaluated for shape errors.
- Default method is fraction-free Gauss-Jordan elimination on the
  augmented matrix `[m | b]` (the same Bareiss-like routine used by
  `RowReduce` and `Inverse`), so exact integer, rational, and
  symbolic inputs flow through with no spurious denominator blow-up.
- Lives in `src/linalg/linsolve.c`.
- Accepts an optional `Method -> "<name>"` argument:
  - `Method -> Automatic` or `Method -> "Automatic"` — default (alias for `"DivisionFreeRowReduction"`).
  - `Method -> "DivisionFreeRowReduction"` — Bareiss-like fraction-free Gauss-Jordan on `[m | b]`. Recommended for exact / symbolic inputs.
  - `Method -> "OneStepRowReduction"` — classical Gauss-Jordan with one division per pivot per element on `[m | b]`. Each per-cell update is canonicalised via `Together` so symbolic rationals reduce. Fast on numeric matrices.
  - `Method -> "CofactorExpansion"` — Cramer's rule. Requires square non-singular `m`; emits `LinearSolve::cofnsq` on a non-square `m`, and `LinearSolve::cofsng` on a structurally singular `m`. For matrix `b` the rule is applied column-by-column.
- Unknown method names emit `LinearSolve::method` and the call remains unevaluated.
- A singular (or rectangular) machine-real system that has solutions gives the
  minimum-norm solution, as the reference does:
  `LinearSolve[{{1., 2.}, {2., 4.}}, {3., 6.}]` is `{0.6, 1.2}`. One machine
  operand makes the whole system machine (numeric contagion), so
  `LinearSolve[{{1, 2.}, {2, 4}}, {3, 6}]` is the same `{0.6, 1.2}`. An
  arbitrary-precision singular system sets each free variable to `0`. One with
  no solution emits `LinearSolve::nosol` once; neither recurses to
  `$RecursionLimit` any more.

**Attributes:** `Protected`.

## References

**See also:** [PseudoInverse](../../linear-algebra/PseudoInverse/), [RowReduce](../../linear-algebra/RowReduce/), [NullSpace](../../linear-algebra/NullSpace/), [Inverse](../../linear-algebra/Inverse/), [LinearSolveFunction](../../linear-algebra/LinearSolveFunction/), [Protected](../../expression-information/Protected/), [I](../../mathematical-constants/I/), [Root](../../solutions-of-equations/Root/)

- G. H. Golub and C. F. Van Loan, *Matrix Computations*, 4th ed., Johns Hopkins University Press, 2013 — solving linear systems by Gaussian elimination.
- L. N. Trefethen and D. Bau III, *Numerical Linear Algebra*, SIAM, 1997 — LU factorisation and triangular solves.
- Erwin H. Bareiss, "Sylvester's Identity and Multistep Integer-Preserving Gaussian Elimination", Mathematics of Computation 22 (1968).
- Source: [`src/linalg/linsolve.c`](https://github.com/stblake/mathilda/blob/main/src/linalg/linsolve.c)
- Specification: [`docs/spec/builtins/linear-algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/linear-algebra.md)
- Tests: [`tests/test_audit_linear_algebra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_linear_algebra.c)
- Tests: [`tests/test_compile_linalg.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_linalg.c)
- Tests: [`tests/test_find_fit.c`](https://github.com/stblake/mathilda/blob/main/tests/test_find_fit.c)
- Tests: [`tests/test_flint_bridge.c`](https://github.com/stblake/mathilda/blob/main/tests/test_flint_bridge.c)

## Notes & additional examples

### Options

| Option | Default | Meaning |
|---|---|---|
| `Method` | `Automatic` | The algorithm; see the list below. |
| `Modulus` | `0` | `0` is the ordinary solve. An integer `p >= 2` solves over the integers modulo `p`, for integer entries or rationals with an invertible denominator. A prime `p` always works; for a composite `p` the elimination needs an invertible pivot in every column it uses, otherwise the call stays unevaluated. |
| `ZeroTest` | `Automatic` | Only `Automatic` is accepted: an entry is zero when it is 0 after expansion as a polynomial in its symbols, or is an exact constant equal to 0. Any other value gives a message and leaves the call unevaluated. |

Values of `Method`:

- `Automatic`: chosen from the entries. Machine numbers use an LU factorisation, arbitrary precision numbers an LU at that precision, algebraic numbers elimination in their number field, and other exact or symbolic entries `"DivisionFreeRowReduction"`.
- `"DivisionFreeRowReduction"`: fraction-free elimination. Use it for exact and symbolic matrices, where fractions would swell.
- `"OneStepRowReduction"`: ordinary Gauss-Jordan elimination with one division per pivot.
- `"CofactorExpansion"`: Cramer's rule. Only for small square nonsingular systems.
- `"Cholesky"`: for a symmetric positive definite machine matrix, dense or sparse.
- `"Multifrontal"`: a direct sparse factorisation, for large sparse machine matrices.
- `"Krylov"`: an iterative method, for very large sparse machine matrices. `{"Krylov", opts}` passes settings to it. An exact system is solved exactly instead, with a message.

### Notes

- `LinearSolve[m, b]` returns an `x` with `m . x == b`. Exact input gives an exact answer. The right-hand side may be a matrix, one column per system, giving a matrix of solutions; `LinearSolve[m, IdentityMatrix[n]]` is the inverse.
- An inconsistent system gives `LinearSolve::nosol` and stays unevaluated. Use `LeastSquares` for the best approximate solution.
- An underdetermined system gives one solution with every free unknown 0; add vectors of `NullSpace[m]` for the others.
- `LinearSolve[m]` returns a `LinearSolveFunction` that is applied to right-hand sides.
