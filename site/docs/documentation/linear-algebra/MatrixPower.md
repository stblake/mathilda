# MatrixPower

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`MatrixPower[m, n]`**

gives the n-th matrix power of the square matrix m. MatrixPower\[m, n, v\] gives the n-th matrix power of the matrix m applied to the vector v. When n is negative, MatrixPower finds powers of the inverse of the matrix m. MatrixPower\[m, 0\] gives IdentityMatrix\[Length\[m\]\]. A non-integer (rational, real, complex or symbolic) n gives the principal power, exp(n log m).

## Examples (19)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (12)

```mathematica
In[1]:= MatrixPower[{{a, b}, {c, d}}, 2]
Out[1]= {{a^2 + b c, a b + b d}, {a c + c d, b c + d^2}}

In[2]:= MatrixPower[{{a, b}, {c, d}}, 2] == {{a, b}, {c, d}} . {{a, b}, {c, d}}
Out[2]= True

In[3]:= MatrixPower[{{a, b}, {c, d}}, -2] == Inverse[{{a, b}, {c, d}}] . Inverse[{{a, b}, {c, d}}]
Out[3]= True

In[4]:= MatrixPower[{{1, 1}, {1, 2}}, 10]
Out[4]= {{4181, 6765}, {6765, 10946}}

In[5]:= MatrixPower[{{1.2, 2.5, -3.2}, {0.7, -9.4, 5.8}, {-0.2, 0.3, 6.4}}, 5]
Out[5]= {{-1208.61, 19598.2, -12658.4}, {5784.51, -83315.1, 35420.6}, {-559.11, 1960.12, 11511.9}}

In[6]:= MatrixPower[{{2, 3, 0}, {4, 9, 0}, {0, 0, 4}}, 14]
Out[6]= {{25881337259836, 54508871401413, 0}, {72678495201884, 153068703863133, 0}, {0, 0, 268435456}}

In[7]:= MatrixPower[{{a, b}, {0, c}}, 4]
Out[7]= {{a^4, a^2 (a b + b c) + c^2 (a b + b c)}, {0, c^4}}

In[8]:= MatrixPower[{{1, 1}, {1, 2}}, 3, {1, 0}]
Out[8]= {5, 8}

In[9]:= MatrixPower[{{1, 2}, {3, 4}}, 0]
Out[9]= {{1, 0}, {0, 1}}

In[10]:= MatrixPower[{{5}}, -2]
Out[10]= {{1/25}}

In[11]:= MatrixPower[{{2, 1}, {1, 2}}, 1/2]
Out[11]= {{1/2 + 1/2 Sqrt[3], -1/2 + 1/2 Sqrt[3]}, {-1/2 + 1/2 Sqrt[3], 1/2 + 1/2 Sqrt[3]}}

In[12]:= MatrixPower[{{1., 2.}, {3., 4.}}, 0.5]
Out[12]= {{0.553689 + 0.464394*I, 0.806961 - 0.212426*I}, {1.21044 - 0.31864*I, 1.76413 + 0.145754*I}}
```

### Applications (7)

```mathematica
In[13]:= MatrixPower[{{1, 1}, {0, 1}}, 3]
Out[13]= {{1, 3}, {0, 1}}

In[14]:= MatrixPower[{{2, 0}, {0, 3}}, 2]
Out[14]= {{4, 0}, {0, 9}}

In[15]:= MatrixPower[{{2, 0}, {0, 4}}, -1]
Out[15]= {{1/2, 0}, {0, 1/4}}

In[16]:= MatrixPower[{{2, 0}, {0, 3}}, 2, {1, 1}]
Out[16]= {4, 9}

In[17]:= MatrixPower[{{2, 1}, {0, 2}}, -2]
Out[17]= {{1/4, -1/4}, {0, 1/4}}

In[18]:= MatrixPower[{{0, 1}, {1, 1}}, 10]
Out[18]= {{34, 55}, {55, 89}}

In[19]:= MatrixPower[{{0, 1}, {1, 1}}, 10][[1, 2]] == Fibonacci[10]
Out[19]= True
```

## Options & behaviour

### MatrixPower: negative powers of a singular matrix
`MatrixPower[m, -k]` says `MatrixPower::sing` (not `Inverse::sing`) when `m` is
singular, and for a machine matrix already when its 1-norm rcond is below
`100 eps` (probed: `2.22*^-14` is singular, `2.3*^-14` is not); between that and
`10^6 eps` it answers with `Inverse::luc`, as the reference does. An MPFR matrix
keeps its precision through the inverse.

- An integer exponent past int64 (`10^30`) takes the closed form of the matrix-function path: `MatrixPower[{{1, 1}, {0, 1}}, 10^30]` is `{{1, 10^30}, {0, 1}}`; a growing entry overflows through `Power` (`Overflow[]`).
- A List exponent is no exponent: `MatrixPower[m, {2, 3}]` stays unevaluated.

## Algorithm

MatrixPower[m, e] and MatrixPower[m, e, v].

Implements integer matrix exponentiation via square-and-multiply. Negative exponents are handled by composing with Inverse[m] (which lives

```text
in matinv.c).  Any other exponent (rational, real, complex, symbolic) is
```

the principal power, handed to matfunc_matrixpower (matfunc.c).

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

**Algorithm.** `builtin_matrixpower` computes `MatrixPower[m, e]` (and `MatrixPower[m, e, v]`) for integer exponents by binary exponentiation (square-and-multiply). After validating that `m` is a non-empty square rank-2 tensor (`MatrixPower::matsq`) and that the exponent is an Integer or BigInt that fits in `int64_t`, it loops over the bits of `|e|`, accumulating the product and repeatedly squaring the running matrix; each matrix product goes through `dot2` (the `Dot` kernel, via the local `mat_dot` wrapper) followed by a full `evaluate` pass so entries simplify. `e == 0` returns `IdentityMatrix[n]`. Negative exponents first compute `Inverse[m]` (in `inv.c`) as the base; if `Inverse` returns unevaluated (singular), the call is abandoned. If a third vector argument is supplied, the final matrix is dotted with it.

**Data structures / limits.** Operates directly on `Expr*` `List`-of-`List` matrices; no dense numeric buffer. Fractional exponents (`Rational` or `Real`) are explicitly unsupported — they emit `MatrixPower::fract` and return unevaluated rather than going through an eigendecomposition; symbolic and BigInt-too-large exponents also return unevaluated. Cost is O(log|e|) matrix multiplies.

- `Protected`.
- `MatrixPower[m, n]` effectively evaluates the product of a matrix with itself `n` times.
- When `n` is negative, `MatrixPower` finds powers of the inverse of the matrix `m`.
- `MatrixPower[m, 0]` returns `IdentityMatrix[Length[m]]`.
- `MatrixPower` works only on square matrices.
- Uses binary exponentiation (repeated squaring) for efficient computation.
- **A machine-real matrix stays a [packed list](../packed-arrays/index.md) throughout**,
  so each squaring is one `Dot` and reaches BLAS `dgemm`: `MatrixPower[A, 4]` on
  a 300 x 300 costs 0.69 ms, the two matrix products it is. An *integer* matrix
  is materialised first and stays exact, because the exact fourth power of an
  integer matrix is an integer matrix and a float64 buffer cannot hold one past
  2^53.
- **Non-integer exponents** (rational, real, complex or symbolic `n`) give the
  principal power, `exp(n log m)`, through the [MatrixFunction](#matrixfunction)
  machinery (`src/linalg/matfunc.c`): an exact matrix with an exact or symbolic
  `n` uses its Jordan form (`MatrixPower[{{2, 1}, {0, 2}}, s]` is
  `{{2^s, 2^(-1 + s) s}, {0, 2^s}}`); a machine matrix uses the complex Schur
  form -- the Bjorck--Hammarling square root for `n == 1/2`, Schur--Parlett with
  the closed-form derivatives of `z^n` otherwise; an MPFR matrix keeps its
  precision (Denman--Beavers square roots, `exp(n log m)`). An exact matrix with
  a machine `n` is computed in machine arithmetic. A real matrix whose power is
  real (no eigenvalue on the negative real axis) gets a real answer; a negative
  eigenvalue gives the principal complex power. A real exponent always takes
  this route, even an integer-valued one (`MatrixPower[m, 2.]`), as in the
  reference; the integer path is unchanged.
- `MatrixPower::zegev` for a negative power of a singular machine matrix;
  `MatrixPower::nosol` when a zero eigenvalue sits in a Jordan block
  (`MatrixPower[{{0., 1.}, {0., 0.}}, 0.5]`); the exact nilpotent case stays
  unevaluated without a message, as in the reference.
- Compile: `MatrixPower[m, s]` lowers for a real or complex rank-2 `m` and an
  integer OR real `s` (the A_NDFN trailing argument may be a Real register);
  when a real matrix's power is complex the compiled call declines to the
  interpreter, which gives the complex answer.

**Attributes:** `Protected`.

## References

**See also:** [Dot](../../linear-algebra/Dot/), [Power](../../arithmetic/Power/)

- R. A. Horn and C. R. Johnson, *Matrix Analysis*, 2nd ed., Cambridge University Press, 2013 — powers of matrices.
- G. H. Golub and C. F. Van Loan, *Matrix Computations*, 4th ed., Johns Hopkins University Press, 2013 — repeated multiplication and inversion.
- Source: [`src/linalg/matpow.c`](https://github.com/stblake/mathilda/blob/main/src/linalg/matpow.c)
- Specification: [`docs/spec/builtins/linear-algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/linear-algebra.md)
- Tests: [`tests/test_audit_linear_algebra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_linear_algebra.c)
- Tests: [`tests/test_compile_linalg.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_linalg.c)
- Tests: [`tests/test_linalg.c`](https://github.com/stblake/mathilda/blob/main/tests/test_linalg.c)
- Tests: [`tests/test_linalg_conformance.c`](https://github.com/stblake/mathilda/blob/main/tests/test_linalg_conformance.c)

## Notes & additional examples

### Notes

`MatrixPower[m, n]` computes the `n`-th power by repeated matrix multiplication. A negative exponent raises the inverse to the corresponding positive power, so it requires a non-singular matrix; `MatrixPower[m, 0]` returns the identity matrix of the right size. The three-argument form `MatrixPower[m, n, v]` applies the matrix power to a vector — equivalent to `MatrixPower[m, n] . v` but without forming the full power matrix. The last example is the classic identity for the Fibonacci `Q`-matrix: the powers of `{{0, 1}, {1, 1}}` carry consecutive Fibonacci numbers, with the off-diagonal entry of the `n`-th power equal to `Fibonacci[n]`. Because the arithmetic is exact (with automatic GMP bignum promotion), these powers stay exact for arbitrarily large `n`. Fractional exponents are not currently supported.
