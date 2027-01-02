# LinearSolveFunction

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`LinearSolveFunction[dims, data]`**

represents a function, made by LinearSolve\[m\], that solves m . x == b for x.

<details>
<summary>Notes</summary>

f\[b\]  f\[B\]  f\[b, "T" | "C" | "J" | "N"\] solve for a vector or matrix b, or the transposed, conjugate- transposed or conjugated system. f\["Properties"\], f\["MatrixDimensions"\], f\["ConditionNumber"\] describe the factorisation. A machine matrix (dense or SparseArray) is factored once and the factor reused; exact, arbitrary-precision, singular and rectangular matrices solve afresh on each application.

</details>

## Examples (13)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= f = LinearSolve[{{2, 1}, {1, 3}}]; f[{1, 2}]
Out[1]= {1/5, 3/5}

In[2]:= f["MatrixDimensions"]
Out[2]= {2, 2}

In[3]:= LinearSolve[N[{{2, 1}, {1, 3}}]][{1., 2.}, "T"]
Out[3]= {0.2, 0.6}

In[4]:= LinearSolve[{{1, I}, {0, 2}}][{1, 1}, "C"]
Out[4]= {1, 1/2 + 1/2*I}
```

### Applications (9)

A one-argument LinearSolve returns the solver object

```mathematica
In[5]:= m = {{2, 1}, {1, 3}}; f = LinearSolve[m]; Head[f]
Out[5]= LinearSolveFunction
```

Applying it solves m . x == b

```mathematica
In[6]:= f[{1, 2}]
Out[6]= {1/5, 3/5}
```

A matrix of right-hand sides solves column by column

```mathematica
In[7]:= f[{{1, 0}, {0, 1}}] == Inverse[m]
Out[7]= True
```

Properties are queried with strings

```mathematica
In[8]:= f["MatrixDimensions"]
Out[8]= {2, 2}
```

The available properties

```mathematica
In[9]:= f["Properties"]
Out[9]= {"ConditionNumber", "getL", "getPermutations", "getU", "MatrixDimensions", "Properties"}
```

A machine matrix is factored once and reused

```mathematica
In[10]:= fn = LinearSolve[N[m]]; fn[{1., 2.}]
Out[10]= {0.2, 0.6}
```

A condition estimate taken from the factorization

```mathematica
In[11]:= Round[fn["ConditionNumber"]]
Out[11]= 3
```

The mode "C" solves with the conjugate transpose

```mathematica
In[12]:= fc = LinearSolve[{{1, I}, {0, 2}}]; fc[{1, 1}, "C"]
Out[12]= {1, 1/2 + 1/2*I}
```

A sparse banded matrix

```mathematica
In[13]:= s = SparseArray[{Band[{1, 1}] -> 4., Band[{1, 2}] -> -1., Band[{2, 1}] -> -1.}, {5, 5}]; Norm[s . LinearSolve[s][ConstantArray[1., 5]] - ConstantArray[1., 5]] < 10^-12
Out[13]= True
```

## Implementation notes

**Algorithm.** `LinearSolve[m]` (one argument plus options) calls `linsolvefn_make`, which returns the object `LinearSolveFunction[{rows, cols}, {key, m, {opts}}]`. A square machine matrix, dense or SparseArray, is factored once by `factor_of` into an `SpFactor` (UMFPACK, CHOLMOD, LAPACK or the band solver). A square arbitrary-precision matrix gets an MPFR LU (`mp_factor_of`) at its own precision. A singular symbolic matrix keeps its `LUDecomposition` (`symbolic_lu`). The factor is stored in an 8-entry LRU cache (`cache_put`) under a fresh `key`. Exact numeric, singular (`::sing1`) and rectangular (`::sqmat1`) matrices get `key = 0` and no factor. Applying the object calls `linsolvefn_apply`. It looks up the factor (`cache_get`) and, if the entry was evicted, recomputes it from the `m` the object carries. It then checks the right-hand side length (`LinearSolveFunction::lslc`) and solves. A machine factor loads `b` (vector or matrix, possibly complex) and runs `spf_solve`, with modes `"T"`/`"C"` as transposed solves and `"C"`/`"J"` by conjugating `b`. An MPFR factor runs `mpfr_lu_solve`. A symbolic one runs `symbolic_lu_solve`. Every other case goes through `solve_afresh`, which is `LinearSolve[m', b, opts]`. String arguments are properties (`property`): `"MatrixDimensions"`, `"Properties"`, and `"ConditionNumber"` (`1/rcond` of the factor, otherwise `Missing["NotAvailable"]`, as for `"getL"`, `"getU"` and `"getPermutations"`).

**Data structures.** `CacheEnt { key, SpFactor* f, MpfrLU* mp, Expr* lu, Expr* m, used }`. The entry records the matrix it factored, so an object whose `m` was replaced cannot reuse a stale factor. The object itself is an ordinary expression with `Protected` set by `linsolvefn_init`.

**Complexity / limits.** One `O(n^3)` factorisation (or the sparse equivalent) at construction, then `O(n^2)` (or `O(nnz(L+U))`) per application. A machine result is packed. The cache holds 8 factors, and older ones are refactored on demand. The `key` in the printed form is a session counter, not a stable identifier.

- `f[b]` solves `m . x == b` for a vector `b`, or for each column of a matrix `b`.
  `f[b, "T"]`, `f[b, "C"]` and `f[b, "J"]` solve with the transpose, the conjugate
  transpose and the conjugate of `m`. `f[b, "N"]` is the default.
- A square machine matrix (dense or SparseArray) is factored once at construction
  (UMFPACK, CHOLMOD, LAPACK or a band solver), and a square arbitrary-precision
  matrix by an MPFR LU at its own precision. The factor is kept in a small LRU
  cache under `key`. The object carries `m`, so an evicted factor is recomputed
  automatically.
- Exact numeric, singular (`LinearSolve::sing1`) and rectangular
  (`LinearSolve::sqmat1`) matrices give an object with `key` 0, which solves from
  scratch on each application.
- Properties: `f["MatrixDimensions"]`, `f["Properties"]` and
  `f["ConditionNumber"]` (machine factors only; otherwise
  `Missing["NotAvailable"]`, as for `"getL"`, `"getU"` and `"getPermutations"`).
- A right-hand side of the wrong length gives `LinearSolveFunction::lslc`, and an
  unknown mode gives `LinearSolve::notrhsm`. Attributes: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/)

- Source: [`src/linalg/linsolvefn.c`](https://github.com/stblake/mathilda/blob/main/src/linalg/linsolvefn.c)
- Specification: [`docs/spec/builtins/linear-algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/linear-algebra.md)

## Notes & additional examples

### Notes

- `LinearSolve[m]` returns `LinearSolveFunction[{rows, cols}, {key, m, {opts}}]`. Applying it to `b` solves `m . x == b`. A square machine or arbitrary-precision matrix is factored once and the factor is reused.
- A second argument picks the system: `"N"` (default), `"T"` (transpose), `"C"` (conjugate transpose), `"J"` (conjugate).
- A wrong-length right-hand side gives `LinearSolveFunction::lslc`. Singular (`LinearSolve::sing1`) and rectangular (`LinearSolve::sqmat1`) matrices give an object that solves from scratch on each call.
- The `key` in the printed form is a session counter, so do not rely on it. `"ConditionNumber"` is available only for machine factors, otherwise it is `Missing["NotAvailable"]`. Attributes: `Protected`.
