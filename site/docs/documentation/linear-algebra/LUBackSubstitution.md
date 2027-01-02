# LUBackSubstitution

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`LUBackSubstitution[{lu, p, c}, b]`**

Solves m . x == b from the LU decomposition {lu, p, c} that LUDecomposition\[m\] returns: forward substitution through the unit lower triangle of lu, back substitution through its upper triangle, applied to b\[\[p\]\]. b may be a vector or a matrix (one solution per column). Machine, arbitrary-precision and exact or symbolic entries are supported; the answer has the precision of lu and b together.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= LUBackSubstitution[LUDecomposition[{{1, 2}, {3, 4}}], {5, 6}]
Out[1]= {-4, 9/2}

In[2]:= LUBackSubstitution[LUDecomposition[{{1, 2}, {3, 4}}], {{5, 1}, {6, 0}}]
Out[2]= {{-4, -2}, {9/2, 3/2}}

In[3]:= LUBackSubstitution[LUDecomposition[{{1, 2 I}, {3, 4}}], {1, 1}]
Out[3]= {7/13 + 4/13*I, -2/13 - 3/13*I}

In[4]:= h = N[HilbertMatrix[256], 500]; x = LUBackSubstitution[LUDecomposition[h], N[ConstantArray[1, 256], 500]]; Precision[x]
Out[4]= 500.0
```

### Applications (7)

The triple {lu, permutation, condition}

```mathematica
In[5]:= m = {{2, 1, 1}, {4, -6, 0}, {-2, 7, 2}}; lu = LUDecomposition[m]
Out[5]= {{{2, 1, 1}, {2, -8, -2}, {-1, -1, 1}}, {1, 2, 3}, 0}
```

One forward and one back substitution

```mathematica
In[6]:= x = LUBackSubstitution[lu, {5, -2, 9}]
Out[6]= {1, 1, 2}
```

Check the solution

```mathematica
In[7]:= m . x
Out[7]= {5, -2, 9}
```

A matrix right-hand side solves column by column

```mathematica
In[8]:= LUBackSubstitution[lu, IdentityMatrix[3]] == Inverse[m]
Out[8]= True
```

Symbolic factors stay exact

```mathematica
In[9]:= LUBackSubstitution[LUDecomposition[{{a, b}, {c, d}}], {1, 0}] // Simplify
Out[9]= {d/(-b c + a d), c/(b c - a d)}
```

Machine factors

```mathematica
In[10]:= lun = LUDecomposition[N[m]]; Norm[N[m] . LUBackSubstitution[lun, {5., -2., 9.}] - {5, -2, 9}] < 10^-12
Out[10]= True
```

An arbitrary-precision factor keeps its precision

```mathematica
In[11]:= LUBackSubstitution[LUDecomposition[N[m, 30]], {5, -2, 9}]
Out[11]= {1.00000000000000000000000000000, 1.00000000000000000000000000000, 2.00000000000000000000000000000}
```

## Options & behaviour

- A permutation entry outside `1..n` (`2^32 + 1`, which narrowed to `1`) leaves the call unevaluated.

## Algorithm

src/linalg/lubacksub.c

LUBackSubstitution[{lu, p, c}, b] -- solve m . x == b from the triple LUDecomposition[m] returns, for a vector b or a matrix b (one solution column per column of b).

lu packs the unit lower-triangular L (strictly below the diagonal) and the upper-triangular U (on and above it); p is the 1-indexed row permutation

```text
with m[[p]] == L . U.  So m . x == b is L . U . x == b[[p]]: one forward
```

substitution through L, one back substitution through U -- O(n^2) per right-hand side, against O(n^3) for a fresh elimination.

Three kernels, chosen by the precision of lu and b together (as for any arithmetic, a machine number on either side makes the answer machine):

```text
  machine   doubles (real, or interleaved complex) read straight off a
            packed / NDArray buffer or a boxed list; the answer is packed
            and keeps b's presentation;
  MPFR      an MpfrLU (ludecomp_mpfr.c) at the minimum precision of the
            operands -- the same solver a LinearSolveFunction of an
            arbitrary-precision matrix uses;
  exact     the substitutions through the evaluator, so exact and symbolic
            entries stay exact (no simplification beyond evaluation).
```

Messages: ::matsq when lu is not a non-empty square matrix, ::lslc when b does not have n rows, ::singlu when U has an exact (or machine / MPFR) zero on its diagonal; the call then stays unevaluated.

```text
Compile[]: not lowered.  The first argument is the heterogeneous triple
```

{matrix, permutation, condition number}, which no compiled register carries (LUDecomposition, which produces it, is exempt for the same reason).

Ownership: standard builtin contract -- `res` is borrowed; every buffer allocated here is freed on every path.

## Implementation notes

**Algorithm.** `builtin_lubacksubstitution` solves `m . x == b` from the triple `{lu, p, c}` that `LUDecomposition[m]` returns. `lu` packs the unit lower `L` strictly below the diagonal and `U` on and above it, and `p` is the row permutation with `m[[p]] == L . U`. So the solve is one forward substitution through `L` on `b[[p]]`, then one back substitution through `U`. `lub_read_perm` validates `p`, and `lub_rhs_shape` accepts a vector `b` or a matrix `b` (one solution column per column). The kernel is chosen by the combined precision of `lu` and `b`. At machine precision, `lub_machine` / `lub_solve_double` read doubles (real or interleaved complex) directly from packed, `NDArray` or boxed input. Above 53 bits, an `MpfrLU` from `ludecomp_mpfr.c` works at the minimum operand precision. For exact or symbolic input, `lub_exact` runs the substitutions through the evaluator (`lub_axpy_sum`), so entries stay exact. Errors: `::matsq` (bad `lu`), `::lslc` (wrong number of rows in `b`), `::singlu` (a zero on `U`'s diagonal). Each leaves the call unevaluated.

**Data structures.** The permutation is read into an `int` array. The machine path keeps a column-major `n x n` factor and an `n x w` right-hand-side buffer and returns a packed result in `b`'s presentation.

**Complexity / limits.** `O(n^2)` per right-hand side, against `O(n^3)` for a new elimination. There is no `Compile[]` lowering, because the triple `{matrix, permutation, condition number}` is heterogeneous and no compiled register holds it.

- `Protected`.
- Two triangular solves on `b[[p]]`: forward through the unit lower triangle
  of `lu`, back through its upper triangle. `O(n^2)` per right-hand side, so
  factoring once and solving many times costs one elimination.
- The answer has the precision of `lu` and `b` together, as arithmetic does:
  - **machine** (a machine number on either side): doubles read straight off
    a packed array / `NDArray` or a list, real or complex; the result is packed
    and keeps `b`'s presentation (an `NDArray` `b` gives an `NDArray`);
  - **arbitrary precision** (MPFR entries, no machine number): MPFR at the
    smaller of the two precisions, real or complex — the same solver an
    arbitrary-precision `LinearSolveFunction` applies;
  - **exact / symbolic**: through the evaluator, exact throughout (no
    simplification beyond evaluation).
- Messages (the call stays unevaluated): `LUBackSubstitution::matsq` when
  `lu` is not a non-empty square matrix (a rectangular decomposition),
  `LUBackSubstitution::lslc` when `b` does not have `Length[lu]` rows,
  `LUBackSubstitution::singlu` when `U` has a zero on its diagonal. A first
  argument that is not a three-element list, or a `p` that is not a
  permutation of `1..n`, leaves the call unevaluated silently.
- Not lowered by `Compile[]`: its first argument is the heterogeneous triple
  `LUDecomposition` returns (exempt for the same reason).
- Lives in `src/linalg/lubacksub.c`.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [NDArray](../../linear-algebra/NDArray/), [LinearSolveFunction](../../linear-algebra/LinearSolveFunction/), [LUDecomposition](../../linear-algebra/LUDecomposition/)

- Source: [`src/linalg/lubacksub.c`](https://github.com/stblake/mathilda/blob/main/src/linalg/lubacksub.c)
- Specification: [`docs/spec/builtins/linear-algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/linear-algebra.md)
- Tests: [`tests/test_audit_linear_algebra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_linear_algebra.c)
- Tests: [`tests/test_mp_linalg.c`](https://github.com/stblake/mathilda/blob/main/tests/test_mp_linalg.c)

## Notes & additional examples

### Notes

- `LUBackSubstitution[{lu, p, c}, b]` solves `m . x == b` from the result of `LUDecomposition[m]`, in `O(n^2)` per right-hand side.
- `b` may be a vector or a matrix whose columns are separate right-hand sides.
- Machine, arbitrary-precision and exact/symbolic factors each keep their kind. A right-hand side of the wrong length stays unevaluated with `LUBackSubstitution::lslc`.
- Not lowered by `Compile[]`, because the factor triple is heterogeneous. Attributes: `Protected`. See also: `LUDecomposition`, `LinearSolve`.
