# MatrixExp

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`MatrixExp[m]`**

gives the matrix exponential of the square matrix m. MatrixExp\[m, v\] gives the matrix exponential of m applied to the vector v, without forming MatrixExp\[m\] for a machine matrix. A symbolic m (MatrixExp\[a t\] with a numeric a, exact or machine) gives a sum of exponentials in t, in real Cos/Sin form for a real a. Options: Method -\> Automatic, Parameter -\> t (computes MatrixExp\[t m\]).

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= MatrixExp[{{1, 1}, {0, 1}}]
Out[1]= {{E, E}, {0, E}}

In[2]:= MatrixExp[{{1., 2.}, {3., 4.}}]
Out[2]= {{51.969, 74.7366}, {112.105, 164.074}}

In[3]:= MatrixExp[{{1., 2.}, {3., 4.}}, {1., 1.}]
Out[3]= {126.706, 276.179}

In[4]:= MatrixExp[{{1, -2}, {2, 1}}]
Out[4]= {{E Cos[2], -E Sin[2]}, {E Sin[2], E Cos[2]}}
```

### Applications (7)

A Jordan block: the exact engine sums derivatives over the Jordan form

```mathematica
In[5]:= MatrixExp[{{1, 1}, {0, 1}}]
Out[5]= {{E, E}, {0, E}}
```

A real matrix with eigenvalues ±I gives a real rotation

```mathematica
In[6]:= MatrixExp[{{0, 1}, {-1, 0}}]
Out[6]= {{Cos[1], Sin[1]}, {-Sin[1], Cos[1]}}
```

A nilpotent symbolic matrix: the series terminates

```mathematica
In[7]:= MatrixExp[{{0, 1}, {0, 0}} s]
Out[7]= {{1, s}, {0, 1}}
```

Diagonal input exponentiates entry by entry

```mathematica
In[8]:= MatrixExp[{{2, 0}, {0, 3}}]
Out[8]= {{E^2, 0}, {0, E^3}}
```

Machine input uses Padé scaling and squaring

```mathematica
In[9]:= Chop[MatrixExp[N[{{0, Pi}, {-Pi, 0}}]]]
Out[9]= {{-1.0, 0}, {0, -1.0}}
```

The machine answer agrees with the exact one

```mathematica
In[10]:= Chop[MatrixExp[N[{{0, 1}, {-1, 0}}]] - N[{{Cos[1], Sin[1]}, {-Sin[1], Cos[1]}}]]
Out[10]= {{0, 0}, {0, 0}}
```

A second argument gives the action MatrixExp[m] . v

```mathematica
In[11]:= MatrixExp[{{0, 1}, {0, 0}}, {a, b}]
Out[11]= {a + b, b}
```

## Algorithm

matfunc.c -- dispatchers for MatrixExp, MatrixLog, MatrixFunction and the non-integer exponents of MatrixPower.

Each head validates its arguments (the reference's messages: ::matsq for a List that is not a non-empty square matrix, ::vector / ::lslc for MatrixExp's second argument, ::argr / ::argt for a wrong argument count; anything that is not a List at all stays unevaluated silently), classifies the precision of its input with common_scan_inexact, and routes:

```text
  machine (<= 53 bits, a List of machine numbers or a float64/complex64
  buffer)      -> matfunc_machine.c, through na_load_matrix (which reads a
                  packed or visible NDArray directly) and back through
                  na_build_matrix_as with the input's presentation, so a
                  List, a packed List and an NDArray give the same bits;
  MPFR (> 53)  -> matfunc_mpfr.c at the input's precision (the answer keeps
                  it); a case the MPFR kernels decline (a function with no
                  MPFR kernel, a singular matrix) runs the exact engine on the
                  rationalised input and numericalises the result back;
  exact        -> matfunc_exact.c (Jordan form);
  symbolic     -> matfunc_symbolic.c, whatever the numbers: a matrix with a
                  free symbol in an entry (MatrixExp[{{1.5, 0.3}, {0.6,
                  -0.5}} t], issue #230) cannot be loaded by the numeric
                  kernels, so it is classified before the precision is.
```

The ND entry points ndla_matrixexp / ndla_matrixlog / ndla_matrixfunction (declared in ndlinalg.h) are these same routines: the builtins dispatch to them first when an argument is an NDArray, and Compile[] delegates to them (src/compile/compile_ndtables.c), so the compiled answer is the interpreted one by construction.

## Implementation notes

**Algorithm.** `builtin_matrixexp` → `matrixexp_impl` checks the argument (`::matsq`, and `::vector` / `::lslc` for the optional second argument). `operand_get` / `operand_classify` then assign the input to a precision class through `common_scan_inexact`. `expm_any` routes the three classes. At machine precision, `expm_machine` calls `mf_expm`, a Padé scaling-and-squaring method of degree 3/5/7/9/13 chosen by the Al-Mohy–Higham (2009) backward-error bounds, with the `ell(A, m)` correction against overscaling. If that kernel fails, it retries at 53-bit MPFR. Above 53 bits, `mf_mpfr_expm` works at the input precision and keeps a real input real. When that declines, `via_exact_numeric` rationalises the input, runs the exact engine and numericalises the result. Exact input goes to `mf_exact_apply` with `MFX_EXP`. That engine sums `f^(k)(λ)/k! C_{λ,k}` over the Jordan form, so `{{1, 1}, {0, 1}}` gives `{{E, E}, {0, E}}`. For a real exact matrix with complex eigenvalues, it applies `ComplexExpand` to get a real answer. `MatrixExp[m, v]` with a machine `v` uses `mf_expmv`, the truncated Taylor action of Al-Mohy–Higham (2011), and never forms `exp(m)`. Other cases use `exp(m) . v`.

**Data structures.** Machine kernels use column-major `double` buffers (interleaved re/im). `load_machine` reads a packed or visible `NDArray` directly through `na_load_matrix`, and `build_machine` returns the result in the input's presentation. MPFR kernels use `MfMat` (separate `re`/`im` `mpfr_t` arrays). The exact engine works on `Expr` trees.

**Complexity / limits.** About `O(n^3)` times `(degree + number of squarings)` at machine precision. `expmv` costs a handful of matrix–vector products per step. The exact path needs the Jordan form, so it depends on solving the characteristic polynomial and can give large expressions for symbolic entries. `ndla_matrixexp` is the same routine, and `Compile[]` delegates to it.

- `Protected`. Options `Method -> Automatic` (accepted; one algorithm per
  precision class) and `Parameter -> t` (computes `MatrixExp[t m]`).
- **SparseArray** `m` (v0.6188, `src/sparse/sparse_la_func.c`): a machine
  SparseArray answers a **SparseArray**, the reference's head, computed on the
  dense form within the 2^27-element densify cap. An exact or symbolic one
  answers a List through the dense path. An **MPFR** SparseArray answers a
  SparseArray exactly when its trace-shifted 1-norm is small,
  `Norm[s - Tr[s]/n IdentityMatrix[n], 1] <= 1/2` compared as a machine double
  (order 1 always qualifies), with the exponential's zeros left as the exact
  `0` background; any other MPFR SparseArray answers the dense List. The rule is
  the reference's, established on ~560 probes (orders 1-12; diagonal,
  triangular, nilpotent, banded, block, permutation and random real/complex
  patterns; 17-50 digits) with no exception. A machine SparseArray with no
  stored value but a machine background (`N` of a zero matrix) answers the
  identity SparseArray. `MatrixExp[s, v]` for a machine
  SparseArray runs the Al-Mohy–Higham truncated Taylor action on SpMV and
  never forms the exponential, so it scales with the SpMV: the 90000 x 90000
  2-D Laplacian takes 76 ms. The answer is a dense vector, as in the reference.
- **Exact and symbolic** `m`: the closed form over the Jordan form
  `m = S J S^-1`, written as `sum f^(k)(lambda)/k! C_(lambda,k)` with each
  coefficient matrix simplified on its own, so the answer is a short sum of
  `E^lambda` terms. A nilpotent block gives the finite series
  (`MatrixExp[{{0, 1}, {0, 0}}]` is `{{1, 1}, {0, 1}}`). A real exact matrix with
  complex eigenvalues is answered in real form via `ComplexExpand`
  (`MatrixExp[{{0, 1}, {-1, 0}}]` is `{{Cos[1], Sin[1]}, {-Sin[1], Cos[1]}}`).
- **Symbolic** `m` (issue #230, `src/linalg/matfunc_symbolic.c`; shared by
  `MatrixLog`, `MatrixFunction` and `MatrixPower`): a matrix with a free symbol
  is classified before its precision, cheapest structure first.
  - *Reducible*: block diagonal under a symmetric permutation, each block on
    its own (a numeric block by the numeric kernels):
    `MatrixExp[{{1. t, 0}, {0, 2. t}}]` is `{{E^(1. t), 0}, {0, E^(2. t)}}`.
  - *A common symbolic scalar*, `m = s B` with `B` numeric (`MatrixExp[a t]`,
    `MatrixExp[a (x + y)]`, `Parameter -> t`): `f(x s)` on the spectrum of `B`.
    A **machine** `B` goes through `mf_spectral`: the Schur form, eigenvalues
    clustered when they coincide to rounding or are defective-close relative
    to their coupling (`|l_i - l_j|^2 <= 16 u ||B|| c_ij`), each cluster's
    coefficient matrices `C_(c,k) = P_c N_c^k/k!` by the block Parlett
    recurrence on basis functions, checked against `sum C_(c,0) = I` and
    `sum mu_c C_(c,0) + C_(c,1) = B`. The answer is a sum of `E^(mu t)` with
    machine coefficients; a complex-conjugate pair of a real `B` is written as
    `E^(a t) (p Cos[b t] + q Sin[b t])`, so no imaginary rounding residue
    appears, and a defective cluster gives `t^k E^(mu t)` terms instead of
    huge cancelling coefficients. `MatrixExp[{{1.5, 0.3}, {0.6, -0.5}} t]` is
    `{{0.0397127/E^(0.586278 t) + 0.960287 E^(1.58628 t), ...}, ...}`;
    `MatrixExp[{{0., t}, {-t, 0.}}]` is `{{1. Cos[1. t], 1. Sin[1. t]}, ...}`
    (coefficients to rounding); `MatrixExp[{{2., 1.}, {-1., 0.}} t]` (computed
    eigenvalues `1 +- 9e-9`) is `{{1. E^(1. t) + 1. E^(1. t) t, ...}, ...}`.
    An **exact** `B` takes the exact engine on `B`, so the eigenvalues are
    `B`'s (`E^((1/2 + Sqrt[59/2]/5) t)`, not `Sqrt[47200 t^2]`) and an
    irreducible cubic or higher gives `RootSum[p, E^(#1 t) q(#1)/p'(#1) &]`
    in `B`'s characteristic polynomial; it evaluates to a number once `t` is
    one. An **MPFR** `B` runs the exact engine at `B`'s precision.
  - *Inexact without a common scalar* (`{{1.5, 0.3 t}, {0.6, -0.5}}`):
    rationalised, exact, numericalised.
  - *Exact*: a 2 x 2 by Sylvester's formula with the expanded discriminant
    (the reference's form; `{{a, b}, {c, d}}` in 1 ms), otherwise the Jordan
    engine, whose eigenvalues now carry expanded radicands.
  - Timings (2026-12-23): machine `a t` 2 x 2 0.2 ms, 6 x 6 1.3 ms,
    20 x 20 29 ms (all unevaluated before); exact `a t` 3 x 3 1.3 s -> 1.7 ms,
    4 x 4 13.6 s -> 3.4 ms (LC 151151 -> 1295), 6 x 6 > 60 s -> 52 ms;
    `{{a, b}, {c, d}}` 196 ms -> 1.2 ms. Numeric inputs are bit-identical.
- **Machine** `m` (real or complex): Pade scaling and squaring with the
  Al-Mohy--Higham (2009) degree selection (3/5/7/9/13) and `ell(A, m)`
  backward-error correction against overscaling. A real matrix gives a real
  packed result; a 1 x 1 matrix is the scalar `Exp` exactly. An overflowing
  machine result is retried at 53-bit MPFR.
- **MPFR** `m`: scaling and squaring with a truncated Taylor series whose degree
  and scaling are chosen for the working precision (guard bits for the
  squarings), so the answer keeps the input's precision.
- `MatrixExp[m, v]` for machine input never forms `exp(m)`: the Al-Mohy--Higham
  (2011) truncated-Taylor action with the `theta_m` table and the trace shift
  (falling back to `MatrixExp[m] . v` when that is cheaper). `v` must be a
  non-empty vector (`MatrixExp::vector`) of length `Length[m]`
  (`MatrixExp::lslc`).
- `MatrixExp::matsq` for a List that is not a non-empty square matrix; a
  non-List argument stays unevaluated silently.
- Packed / NDArray input reaches the kernels directly (on `pack.c`'s `AWARE`
  list; `ndla_matrixexp`); List, packed and NDArray answers are bit-identical.
- Compile: `MatrixExp[m]` (ND_FNS, rank 2) and `MatrixExp[m, v]` (ND_FN2S,
  rank rule `R2_MATVEC`) lower for real and complex operands.
- SparseArray: answered on the dense form (gate mode `SPG_DENSE`); the reference
  re-sparsifies a machine answer (see the sparse gate).

**Attributes:** `Protected`.

## References

**See also:** [Sqrt](../../arithmetic/Sqrt/), [MatrixFunction](../../linear-algebra/MatrixFunction/), [Eigenvalues](../../linear-algebra/Eigenvalues/), [Eigensystem](../../linear-algebra/Eigensystem/), [JordanDecomposition](../../linear-algebra/JordanDecomposition/), [Protected](../../expression-information/Protected/), [N](../../arithmetic/N/), [ComplexExpand](../../arithmetic/ComplexExpand/)

- A. H. Al-Mohy and N. J. Higham, A new scaling and squaring algorithm for the matrix exponential, *SIAM J. Matrix Anal. Appl.* 31 (2009) 970–989.
- A. H. Al-Mohy and N. J. Higham, Computing the action of the matrix exponential, *SIAM J. Sci. Comput.* 33 (2011) 488–511.
- Source: [`src/linalg/matfunc.c`](https://github.com/stblake/mathilda/blob/main/src/linalg/matfunc.c)
- Specification: [`docs/spec/builtins/linear-algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/linear-algebra.md)
- Tests: [`tests/test_audit_linear_algebra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_linear_algebra.c)
- Tests: [`tests/test_linalg_conformance.c`](https://github.com/stblake/mathilda/blob/main/tests/test_linalg_conformance.c)
- Tests: [`tests/test_matfunc.c`](https://github.com/stblake/mathilda/blob/main/tests/test_matfunc.c)
- Tests: [`tests/test_sparse_la_solve.c`](https://github.com/stblake/mathilda/blob/main/tests/test_sparse_la_solve.c)

## Notes & additional examples

### Notes

- Exact input goes through the Jordan form, so Jordan blocks give derivative terms. A real matrix with complex eigenvalues gets a real answer with `Cos` and `Sin`.
- Machine input uses Padé scaling and squaring. MPFR input keeps its precision. Packed, `NDArray` and `Compile[]` share the machine kernel.
- `MatrixExp[m, v]` gives `MatrixExp[m] . v`. For machine input it is computed directly as the action on `v`, without forming the exponential.
- A non-square argument gives `MatrixExp::matsq`. Attributes: `Protected`. See also: `MatrixLog`, `MatrixFunction`, `MatrixPower`.
