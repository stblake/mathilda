# HessenbergDecomposition

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`HessenbergDecomposition[m]`**

gives the Hessenberg decomposition of a numerical square matrix m as {p, h}: p unitary, h upper Hessenberg, and m == p . h . ConjugateTranspose\[p\].

<details>
<summary>Notes</summary>

Options: Pivoting -\> True also returns the balancing matrix d (m . d == d . p . h . ConjugateTranspose\[p\]); TargetStructure. Machine numbers use LAPACK gehrd + orghr; arbitrary-precision numbers a Householder reduction at the input precision, with the same reflector convention.  Exact input gives ::schurf, symbolic input ::schurn, a non-square argument ::matsq.

</details>

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= {p, h} = HessenbergDecomposition[{{1., 2., 3.}, {4., 5., 6.}, {7., 8., 10.}}]; h
Out[1]= {{1.0, -3.59701, -0.248069}, {-8.06226, 14.8, 2.4}, {0.0, 0.4, 0.2}}
```

### Applications (6)

The defining identity

```mathematica
In[2]:= m = N[{{1, 2, 3, 4}, {2, 1, 0, 1}, {3, 0, 2, 5}, {4, 1, 5, 3}}]; {p, h} = HessenbergDecomposition[m]; Norm[p . h . ConjugateTranspose[p] - m] < 10^-12
Out[2]= True
```

The first factor is unitary

```mathematica
In[3]:= Norm[p . ConjugateTranspose[p] - IdentityMatrix[4]] < 10^-12
Out[3]= True
```

The second factor is zero below the first subdiagonal

```mathematica
In[4]:= Chop[LowerTriangularize[h, -2]]
Out[4]= {{0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}}
```

With balancing, a third factor d

```mathematica
In[5]:= {pp, hh, dd} = HessenbergDecomposition[m, Pivoting -> True]; Norm[m . dd - dd . pp . hh . ConjugateTranspose[pp]] < 10^-12
Out[5]= True
```

Arbitrary precision keeps the input precision

```mathematica
In[6]:= {p2, h2} = HessenbergDecomposition[N[{{1, 2, 3}, {4, 5, 6}, {7, 8, 10}}, 30]]; Precision[h2]
Out[6]= 30.0
```

Numerical only: an exact matrix stays unevaluated

```mathematica
In[7]:= HessenbergDecomposition[{{1, 2}, {3, 4}}]
Out[7]= HessenbergDecomposition[{{1, 2}, {3, 4}}]
```

## Implementation notes

**Algorithm.** `builtin_hessenbergdecomposition` → `hess_run` validates the matrix and the options (`Pivoting`, `TargetStructure`; anything else is `::optx`). An exact matrix is refused with `::schurf` and a symbolic one with `::schurn`, both left unevaluated. `hess_dispatch` then routes by precision. At machine precision, `hess_machine` / `hess_machine_raw` call LAPACK `dgehrd` + `dorghr` (or `zgehrd` + `zunghr` for complex input) to get `{p, h}` with `m == p . h . ConjugateTranspose[p]`. With `Pivoting -> True`, `gebal` (job `'B'`) first gives the balancing matrix `d`, and the result is `{p, h, d}` with `m . d == d . p . h . ConjugateTranspose[p]`. Above 53 bits, `hess_mpfr` runs a Householder reduction at the input precision. It follows LAPACK's reflector convention (a real `beta` whose sign is opposite to `Re x0`), so its signs agree with the machine factors. Entries a reduction never touches are exact `0`.

**Data structures.** The machine path uses column-major `double` buffers (interleaved for complex) for `P`, `H` and `D`, and returns packed factors in the input's presentation. The MPFR path uses `mpfr_t` matrices that `hm_value` converts to `Expr`. `la_hessenberg_machine` is the shared helper. `Compile[]` lowers the machine case as a rank-3 `2 x n x n` array.

**Complexity / limits.** `10 n^3 / 3` flops for the reduction plus `4 n^3 / 3` to form `p`. The function is numerical only: exact or symbolic input stays unevaluated. Pivoting at arbitrary precision is computed at machine precision.

- `Protected` (the reference also sets `ReadProtected`; Mathilda never does).
  Options `Pivoting -> False | True` (`True` adds the balancing matrix `d` from
  LAPACK `gebal`, with `m . d == d . p . h . ConjugateTranspose[p]`) and
  `TargetStructure` (dense either way); any other option gives `::optx`.
- Numerical, as in the reference: an exact matrix gives `::schurf` ("received a
  matrix with infinite precision") and a symbolic one `::schurn`, both left
  unevaluated; a non-square argument gives `::matsq`.
- **Machine** (List, packed, `NDArray`): LAPACK `dgehrd` + `dorghr` (real) or
  `zgehrd` + `zunghr` (complex), new `mat_lapack_*` wrappers in
  `src/linalg/lapack.c`. The factors match the reference digit for digit (same
  reflector convention). A 2×2 matrix is already Hessenberg: `p` is the identity.
- **Arbitrary precision**: a Householder reduction at the input precision using
  LAPACK's reflector convention (`zlarfg`: a real `beta` of sign opposite to
  `Re x0`, and the last reflector that only makes a complex subdiagonal entry
  real), so the MPFR factors agree with the machine ones to machine precision.
  Entries the reduction never touches — `p`'s first row and column and `h`
  below the subdiagonal — are exact `0`, as in the reference. Pivoting at
  arbitrary precision is computed at machine precision.
- **Compile**: lowers for `_Real` / `_Complex` rank-2 operands. `{p, h}` is two
  `n × n` factors of one element type, i.e. a rank-3 `2 × n × n` machine array:
  the `ND_FNS` row uses the new `rank_rule` 6 (rank 2 → rank 3) and a delegate
  that stacks the interpreter's own `gehrd`/`orghr` factors, so the compiled
  answer equals the interpreted one element for element. Pivoting is not lowered.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [ReadProtected](../../expression-information/ReadProtected/), [True](../../control-flow/True/), [NDArray](../../linear-algebra/NDArray/)

- E. Anderson et al., *LAPACK Users' Guide*, 3rd ed. (SIAM, 1999): xGEHRD, xORGHR/xUNGHR, xGEBAL.
- Source: [`src/linalg/hessenberg.c`](https://github.com/stblake/mathilda/blob/main/src/linalg/hessenberg.c)
- Specification: [`docs/spec/builtins/linear-algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/linear-algebra.md)
- Tests: [`tests/test_audit_linear_algebra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_linear_algebra.c)
- Tests: [`tests/test_hessenberg.c`](https://github.com/stblake/mathilda/blob/main/tests/test_hessenberg.c)
- Tests: [`tests/test_option_defaults.c`](https://github.com/stblake/mathilda/blob/main/tests/test_option_defaults.c)

## Notes & additional examples

### Notes

- The result is `{p, h}` with `p` unitary, `h` upper Hessenberg and `m == p . h . ConjugateTranspose[p]`.
- `Pivoting -> True` also returns the balancing matrix `d`, with `m . d == d . p . h . ConjugateTranspose[p]`.
- The decomposition is numerical only. An exact matrix stays unevaluated (`::schurf`), and so does a symbolic one (`::schurn`). Arbitrary-precision input keeps its precision.
- Machine input uses LAPACK `gehrd`/`orghr` and compiles in `Compile[]`. Attributes: `Protected`.
