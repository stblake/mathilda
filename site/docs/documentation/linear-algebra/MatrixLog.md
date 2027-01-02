# MatrixLog

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`MatrixLog[m]`**

gives the principal matrix logarithm of the square matrix m. A real m with a negative real eigenvalue gives a complex result; a singular m has no logarithm.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= MatrixLog[{{2, 1}, {1, 2}}]
Out[1]= {{1/2 Log[3], 1/2 Log[3]}, {1/2 Log[3], 1/2 Log[3]}}

In[2]:= MatrixExp[MatrixLog[{{1., 2.}, {3., 4.}}]]
Out[2]= {{1.0 - 6.37385*^-17*I, 2.0 - 2.67941*^-16*I}, {3.0 - 1.14251*^-16*I, 4.0 - 7.73582*^-16*I}}
```

### Applications (7)

Inverts MatrixExp[{{1, 1}, {0, 1}}]

```mathematica
In[3]:= MatrixLog[{{E, E}, {0, E}}]
Out[3]= {{1, 1}, {0, 1}}
```

The logarithm of a unipotent matrix is nilpotent

```mathematica
In[4]:= MatrixLog[{{1, 1}, {0, 1}}]
Out[4]= {{0, 1}, {0, 0}}
```

Diagonal input: the scalar logarithm on the diagonal

```mathematica
In[5]:= MatrixLog[{{4, 0}, {0, 9}}]
Out[5]= {{Log[4], 0}, {0, Log[9]}}
```

An exact round trip

```mathematica
In[6]:= MatrixExp[MatrixLog[{{2, 1}, {0, 3}}]]
Out[6]= {{2, 1}, {0, 3}}
```

Machine input: inverse scaling and squaring on the Schur form

```mathematica
In[7]:= l = MatrixLog[N[{{2, 1}, {1, 3}}]]; Norm[MatrixExp[l] - {{2, 1}, {1, 3}}] < 10^-12
Out[7]= True
```

Negative eigenvalues land on the principal branch, +I Pi

```mathematica
In[8]:= Chop[MatrixLog[N[{{-1, 0}, {0, -1}}]]]
Out[8]= {{0.0 + 3.14159*I, 0}, {0, 0.0 + 3.14159*I}}
```

A singular matrix has no logarithm and stays unevaluated

```mathematica
In[9]:= MatrixLog[{{0, 0}, {0, 1}}]
Out[9]= MatrixLog[{{0, 0}, {0, 1}}]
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

**Algorithm.** `builtin_matrixlog` → `matrixlog_impl` requires one positional argument (`::argx`), accepts options through `parse_options`, classifies the operand and calls `logm_any`. At machine precision, `schur_machine` runs `mf_schur_fun` with `MF_KIND_LOG` on the complex Schur form `A = Q T Q^H`. A real matrix goes through the real Schur form (`dgees`) and `rsf2csf`, so a real negative eigenvalue lands on `+I Pi` exactly. The log uses inverse scaling and squaring: triangular square roots until `T` is close to `I`, a Gauss–Legendre partial-fraction Padé approximant of `log(I + X)`, then closed-form recomputation of the diagonal and superdiagonal. Above 53 bits, `mf_mpfr_logm` works at the input precision, with `via_exact_numeric` as fallback. Exact input uses `mf_exact_apply` with `MFX_LOG` over the Jordan form. A zero eigenvalue leaves the call unevaluated. The machine and MPFR kernels report it as `MF_ZEROEIG`, which `msg_zegev` turns into `::zegev`. The exact engine reports `::fnand` (Log not defined at 0).

**Data structures.** Column-major `double` buffers in the machine kernels and `MfMat` MPFR matrices above 53 bits. A real answer is returned as real when every eigenvalue's log is consistent with a real matrix function. Otherwise the result is a complex packed matrix.

**Complexity / limits.** `O(n^3)` for the Schur form plus a few triangular square roots. The principal logarithm exists only for nonsingular matrices. The exact path depends on the eigenvalues in closed form. `ndla_matrixlog` is the shared entry for `NDArray` and `Compile[]`.

- `Protected`. Option `Method -> Automatic`.
- **Exact and symbolic**: the Jordan-form closed form with `Log` and its
  derivatives (`MatrixLog[{{1, 1}, {0, 1}}]` is `{{0, 1}, {0, 0}}`;
  `MatrixLog[{{-1, 0}, {0, 2}}]` is `{{I Pi, 0}, {0, Log[2]}}`). A zero
  eigenvalue: `MatrixLog::fnand` (diagonalisable) or `MatrixLog::fnanc` (in a
  Jordan block), unevaluated.
- **Machine**: inverse scaling and squaring on the complex Schur form
  (Al-Mohy--Higham 2012): triangular square roots until `||T - I||` is within the
  Pade bound, the Gauss--Legendre partial-fraction Pade approximant of
  `log(I + X)`, then the diagonal and superdiagonal recomputed from closed forms
  (the unwinding-number formula). A real matrix goes through the real Schur form
  (triangularised by Givens rotations), so a negative real eigenvalue lands on
  `+I Pi` deterministically. A real matrix with no eigenvalue on the negative
  real axis gets a real answer (`MatrixLog[{{0., 1.}, {-1., 0.}}]` is real);
  a negative eigenvalue gives a complex answer. Singular: `MatrixLog::zegev`.
- **MPFR**: inverse scaling and squaring with Denman--Beavers square roots and
  the `atanh` series, at the input's precision; an eigenvalue on the branch cut
  is handled by rotating the matrix off the cut (`log A = i theta + log(e^(-i
  theta) A)`), located by a machine eigenvalue pass.
- Compile: lowers for real and complex rank-2 operands; a real matrix whose log
  is complex declines to the interpreter.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Log](../../elementary-functions/Log/)

- A. H. Al-Mohy and N. J. Higham, Improved inverse scaling and squaring algorithms for the matrix logarithm, *SIAM J. Sci. Comput.* 34 (2012) C153–C169.
- Source: [`src/linalg/matfunc.c`](https://github.com/stblake/mathilda/blob/main/src/linalg/matfunc.c)
- Specification: [`docs/spec/builtins/linear-algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/linear-algebra.md)
- Tests: [`tests/test_matfunc.c`](https://github.com/stblake/mathilda/blob/main/tests/test_matfunc.c)

## Notes & additional examples

### Notes

- The result is the principal logarithm. A negative real eigenvalue maps to `Log[|λ|] + I Pi`.
- A singular matrix has no logarithm, so the call stays unevaluated: `MatrixLog::fnand` for exact input, `MatrixLog::zegev` for machine input.
- Machine input uses inverse scaling and squaring on the Schur form. MPFR input keeps its precision, and exact input goes through the Jordan form.
- `MatrixLog` inverts `MatrixExp` on the principal branch. The examples recover `m` exactly for exact input and to rounding error for machine input. Attributes: `Protected`.
