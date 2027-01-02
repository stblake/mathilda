# Norm

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Norm[expr]`**

gives the 2-norm of a number, vector, or matrix (for a matrix the spectral norm, its largest singular value -- exact as a radical or Root for an exact matrix).

**`Norm[expr, p]`**

gives the p-norm: Abs\[expr\] for scalars; (Sum |xi|^p)^(1/p) for vectors with 1 \<= p \< Infinity; Max\[Abs\[expr\]\] for p == Infinity; induced operator norm for matrices when p is 1, 2, or Infinity.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (6)

```mathematica
In[1]:= Norm[{x, y, z}]
Out[1]= Sqrt[Abs[x]^2 + Abs[y]^2 + Abs[z]^2]

In[2]:= Norm[-2 + I]
Out[2]= Sqrt[5]

In[3]:= v = {1, 0, 1, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 0, 1}; Norm[v]
Out[3]= Sqrt[5]

In[4]:= Norm[{x, y, z}, p]
Out[4]= (Abs[x]^p + Abs[y]^p + Abs[z]^p)^(1/p)

In[5]:= Norm[{x, y, z}, Infinity]
Out[5]= Max[Abs[x], Abs[y], Abs[z]]

In[6]:= Norm[{{a11, a12}, {a21, a22}}, "Frobenius"]
Out[6]= Sqrt[Abs[a11]^2 + Abs[a12]^2 + Abs[a21]^2 + Abs[a22]^2]
```

### Applications (6)

```mathematica
In[7]:= Norm[{3, 4}]
Out[7]= 5

In[8]:= Norm[{a, b, c}]
Out[8]= Sqrt[Abs[a]^2 + Abs[b]^2 + Abs[c]^2]

In[9]:= Norm[{1, 2, 3, 4}, 1]
Out[9]= 10

In[10]:= Norm[{1, 2, 3, 4}, Infinity]
Out[10]= 4

In[11]:= Norm[{1, 2, 3, 4}, 3]
Out[11]= 10^(2/3)

In[12]:= N[Norm[{1, 2, 3}], 40]
Out[12]= 3.741657386773941385583748732316549301756
```

## Options & behaviour

### Norm: the spectral norm of an exact, symbolic or MPFR matrix
`Norm[m]` (`Norm[m, 2]`) of an exact or symbolic matrix is `Sqrt` of the
largest eigenvalue of the smaller Gram matrix `m . m^H` / `m^H . m`, in the
reference's form: `Norm[{{4, 1}, {0, 5}}]` is `Sqrt[21 + Sqrt[41]]`,
`Norm[{{1, 2, 3}, {4, 5, 6}}]` is `Sqrt[(91 + Sqrt[8065])/2]`, a 3 x 3 gives
`Sqrt[Root[...]]`, and a symbolic matrix a `Max` over the `Sqrt` of every
eigenvalue (it has no order). An MPFR matrix answers its largest singular value
(one-sided Jacobi) at the input precision; both were left unevaluated.

### Norm: symbolic entries, and a one-element vector or 1 x 1 matrix
A symbolic `SparseArray` answers as its `Normal` does, and both now agree with
the reference head for head: the numeric factor of an entry comes out of `Abs`
(`Norm[SparseArray[{{2 xb}}], 1]`, `..., Infinity]` and `..., "Frobenius"]` are
`2 Abs[xb]`, where `Abs[2 xb]` was given), and a single nonzero entry's 2-norm
is `Abs[x]`, not `Sqrt[Abs[x]^2]`: `Norm[{x}]`, `Norm[{x, 0}]`,
`Norm[{{x}}, "Frobenius"]` and `Norm[{x}, 3]` are `Abs[x]`. Neither is a `Norm`
rule. They are the reference's general `Abs` rule (a product's numeric factors
split off, see `Abs` in arithmetic.md) and `Power` rule
(`(Abs[u]^p)^q = Abs[u]^(p q)` for exact rationals). The matrix 2-norm of
`{{x}}` stays `Sqrt[x Conjugate[x]]`, the largest singular value, as there.

- A string order other than `"Frobenius"` is `Norm::ptype`, unevaluated. A scalar's `Norm[x, p]` is `Abs[x]` for every order `p`.
- An argument of unknown shape (a symbol, or any expression that is not a numeric quantity) leaves `Norm` unevaluated (issue #253, PR #301): `Norm[v] /. v -> {3, 4}` is `5`. Only a numeric scalar (`Norm[Pi]`, `Norm[I]`, `Norm[Infinity]`) becomes `Abs`.

## Algorithm

Vector and matrix norms.

```text
  Norm[x]       scalar  -> Abs[x]
  Norm[v]       vector  -> 2-norm
  Norm[v, p]    vector  -> p-norm, also Infinity
  Norm[m, "Frobenius"]  -> Frobenius norm (works on any tensor rank)

  Norm[m] / Norm[m, 2]  -> the spectral norm, the largest singular value:
      machine   LAPACK (ndla_matrix_norm_direct),
      MPFR      svd_mpfr_values at the input precision,
      exact / symbolic   Sqrt of the largest eigenvalue of the smaller Gram
                matrix m.m^H or m^H.m, as the reference answers it:
                Norm[{{4, 1}, {0, 5}}] is Sqrt[21 + Sqrt[41]], a 3 x 3
                gives Sqrt[Root[...]], and a symbolic matrix a Max of the
                Sqrt of every eigenvalue.
```

## Implementation notes

**Algorithm.** `builtin_norm` uses `get_tensor_dims` to classify the argument and then builds a symbolic norm expression that it evaluates. A rank-0 scalar reduces to `Abs[x]` (the `p` argument is rejected for scalars). For a rank-1 vector (or any tensor when `p` is the string `"Frobenius"`) it flattens to `Expr**` and assembles: `Norm[v, Infinity]` → `Max[Abs[v_i]]`; otherwise (default `p = 2`, or `"Frobenius"` → 2, or a user `p`) → `Power[Sum[Abs[v_i]^p], 1/p]`. Every `Abs`, `Power`, `Plus`, `Max` is created and run through the evaluator (`eval_and_free`), so exact/symbolic/complex entries produce exact symbolic norms.

**Limits.** Genuine matrix p-norms (e.g. the spectral 2-norm via the largest singular value) are not implemented — a rank-≥2 argument with a non-`"Frobenius"` `p` falls through to NULL and the call stays symbolic. Jagged arrays (`rank < 0`) also return NULL.

- `Protected`.
- For scalars, `Norm[z]` is `Abs[z]`.
- For vectors, `Norm[v]` defaults to the 2-norm: `Sqrt[v . Conjugate[v]]`.
- For vectors, `Norm[v, p]` is `Total[Abs[v]^p]^(1/p)`.
- For vectors, `Norm[v, Infinity]` is the $\infty$-norm given by `Max[Abs[v]]`.
- A numeric `p < 1` is no norm (the triangle inequality fails; `p = 0` divides by zero): `Norm::ptype`, and the call stays unevaluated (audit Norm#1).
- An infinite entry gives `Infinity` (`Norm[{Infinity, 1}]`), an `Indeterminate` one `Indeterminate`, through `Abs` of the infinities.
- `Norm[m, "Frobenius"]` gives the Frobenius norm of a matrix `m`.
- `Norm[m]` and `Norm[m, 2]` of a matrix are the spectral norm, the largest
  singular value: LAPACK for machine numbers, the MPFR SVD at the input
  precision for arbitrary-precision entries (an explicit `2` used to leave an
  arbitrary-precision matrix unevaluated).
- **Packed/NDArray fast path**: an inexact vector or matrix routes through the
  LAPACK-backed `ndla_norm` (`dlange`/`zlange`, and an SVD for the induced
  matrix 2-norm); `Norm` is on the packed-array `AWARE` list. A machine-precision
  vector (even a small unpacked `List`) is routed here too, so it does not hit
  the overflow described next; exact vectors keep their exact symbolic answer
  (`Norm[{1,2}] == Sqrt[5]`) and MPFR vectors stay on the symbolic path.
- **Overflow-safe 2-/p-norm**: the vector 2-norm uses LAPACK `dnrm2`'s
  running-scale recurrence (and the `p`-norm scales by the max component), so a
  well-scaled vector whose true norm is representable does not overflow to `inf`
  or underflow to `0` — `Norm[{1e200, 1e200}]` gives `1.414×10^200` (was `inf`),
  and `Normalize` of the same vector gives `{0.707…, 0.707…}` (was the zero
  vector).
- **`Compile[]`**: both `Norm[v]`/`Norm[m]` and the two-argument forms lower to a
  machine `Real`. Over a declared array argument the compiled body delegates to
  `ndla_norm` (the `V_NORM` opcode carries the literal `p`), covering
  `Norm[v, 1]`, `Norm[v, Infinity]`, `Norm[v, k]`, `Norm[v, 2.5]`, and the matrix
  `Norm[m, 1]` / `Norm[m, Infinity]` / `Norm[m, "Frobenius"]`. An induced matrix
  `p`-norm with `p ∉ {1, 2, Infinity}` has no LAPACK path and stays interpreted.
- **Inline vector**: a `Norm[{e1, …, en}, p]` over a `List` literal (rather than a
  declared array) compiles by expanding to the scalar arithmetic above
  (`Sqrt[Σ Abs[ei]^2]`, `Σ Abs[ei]`, `Max[Abs[ei]]`, `(Σ Abs[ei]^p)^(1/p)`), so a
  `Norm[{f[x], …}]` body auto-compiles inside `Plot`/`Table`/`NIntegrate`/`FindRoot`.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Infinity](../../mathematical-constants/Infinity/), [Abs](../../arithmetic/Abs/), [List](../../lists-and-iteration/List/), [Normalize](../../linear-algebra/Normalize/), [Real](../../expression-information/Real/), [Plot](../../graphics/Plot/), [Table](../../lists-and-iteration/Table/)

- Source: [`src/linalg/norm.c`](https://github.com/stblake/mathilda/blob/main/src/linalg/norm.c)
- Specification: [`docs/spec/builtins/linear-algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/linear-algebra.md)
- Tests: [`tests/test_audit_image_processing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_image_processing.c)
- Tests: [`tests/test_audit_linear_algebra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_linear_algebra.c)
- Tests: [`tests/test_audit_machine_learning.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_machine_learning.c)
- Tests: [`tests/test_audit_numerical_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_numerical_calculus.c)

## Notes & additional examples

### Notes

`Norm[expr]` gives the 2-norm of a scalar or vector; `Norm[expr, p]` gives the
p-norm (`Abs` for scalars; `(Sum |xi|^p)^(1/p)` for vectors with `1 <= p <
Infinity`; `Max[Abs[expr]]` for `p == Infinity`). Results stay exact for exact
input, and symbolic components are written with `Abs` so the formula is valid for
complex entries.
