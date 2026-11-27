---
source:
  - src/linalg/matfunc.c
  - src/linalg/matfunc_machine.c
  - src/linalg/matfunc_mpfr.c
  - src/linalg/matfunc_exact.c
references:
  - "A. H. Al-Mohy and N. J. Higham, Improved inverse scaling and squaring algorithms for the matrix logarithm, *SIAM J. Sci. Comput.* 34 (2012) C153–C169."
---
**Algorithm.** `builtin_matrixlog` → `matrixlog_impl` requires one positional argument (`::argx`), accepts options through `parse_options`, classifies the operand and calls `logm_any`. At machine precision, `schur_machine` runs `mf_schur_fun` with `MF_KIND_LOG` on the complex Schur form `A = Q T Q^H`. A real matrix goes through the real Schur form (`dgees`) and `rsf2csf`, so a real negative eigenvalue lands on `+I Pi` exactly. The log uses inverse scaling and squaring: triangular square roots until `T` is close to `I`, a Gauss–Legendre partial-fraction Padé approximant of `log(I + X)`, then closed-form recomputation of the diagonal and superdiagonal. Above 53 bits, `mf_mpfr_logm` works at the input precision, with `via_exact_numeric` as fallback. Exact input uses `mf_exact_apply` with `MFX_LOG` over the Jordan form. A zero eigenvalue leaves the call unevaluated. The machine and MPFR kernels report it as `MF_ZEROEIG`, which `msg_zegev` turns into `::zegev`. The exact engine reports `::fnand` (Log not defined at 0).

**Data structures.** Column-major `double` buffers in the machine kernels and `MfMat` MPFR matrices above 53 bits. A real answer is returned as real when every eigenvalue's log is consistent with a real matrix function. Otherwise the result is a complex packed matrix.

**Complexity / limits.** `O(n^3)` for the Schur form plus a few triangular square roots. The principal logarithm exists only for nonsingular matrices. The exact path depends on the eigenvalues in closed form. `ndla_matrixlog` is the shared entry for `NDArray` and `Compile[]`.
