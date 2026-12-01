/*
 * src/linalg/lapack.h
 *
 * Platform-papering wrapper for BLAS and LAPACK.
 *
 * Mathilda uses BLAS/LAPACK for the machine-precision linear-algebra
 * kernels (QRDecomposition, and eventually Inverse, LinearSolve,
 * Det, Eigenvalues, LeastSquares, ...).  We deliberately speak the
 * Fortran ABI directly rather than depending on LAPACKE because:
 *
 *   - Apple's Accelerate framework ships the Fortran ABI plus CBLAS
 *     but does NOT ship LAPACKE row-major wrappers, and requiring a
 *     Homebrew lapack package would defeat the zero-install property
 *     of Accelerate on macOS.
 *   - Every LAPACK distribution (Accelerate, OpenBLAS, MKL, Netlib)
 *     exposes the same Fortran ABI symbols (`dgeqp3_`, etc.).
 *   - The row-major <-> column-major transpose is cheap and lives
 *     once inside our load/store helpers.
 *
 * Build-time policy: this header is safe to include unconditionally.
 * When USE_LAPACK is undefined the body collapses, and a stub
 * `mathilda_lapack_probe()` is provided so callers compile cleanly
 * on systems without BLAS/LAPACK (the makefile auto-degrades to
 * USE_LAPACK=0 when no library is found).
 */

#ifndef MATHILDA_LINALG_LAPACK_H
#define MATHILDA_LINALG_LAPACK_H

#ifdef __cplusplus
extern "C" {
#endif

#ifdef USE_LAPACK
#include <stddef.h>

#if defined(MATHILDA_USE_ACCELERATE)
/*
 * Apple Accelerate.  Opt in to the modern LAPACK interface
 * (still Fortran ABI, but with the `__LAPACK_int` typedef which
 * lets Accelerate use a wider int on Apple Silicon if it ever
 * wants to).  Defining ACCELERATE_NEW_LAPACK before including
 * <Accelerate/Accelerate.h> is the documented way to do this.
 * Available since macOS 13.3.
 */
#  ifndef ACCELERATE_NEW_LAPACK
#    define ACCELERATE_NEW_LAPACK
#  endif
#  include <Accelerate/Accelerate.h>
#else
/*
 * Linux / *BSD / Solaris with a system BLAS/LAPACK.  cblas.h is
 * universally provided; LAPACK symbols are declared `extern`
 * below in the Fortran ABI, so we do not require <lapacke.h>.
 */
#  include <cblas.h>
#endif

#include <stdint.h>

/*
 * Fortran ABI LAPACK prototypes.
 *
 * These are the routines we currently call from Phase 3 (machine
 * QR kernel).  On Apple Accelerate they are already declared in
 * <Accelerate/Accelerate.h> via <vecLib/lapack.h>, so the
 * declarations are guarded out on macOS to avoid redeclaration
 * conflicts.
 *
 * Calling convention (all platforms with USE_LAPACK):
 *   - all scalar arguments passed by pointer
 *   - matrices in column-major order
 *   - `info` parameter receives the LAPACK status code
 *     (0 = success, <0 = bad argument index, >0 = numerical issue)
 *
 * See https://netlib.org/lapack/ for full specification.
 */
/* The trailing hidden CHARACTER lengths of a Fortran call: one size_t per
 * CHARACTER argument, appended after the last real argument, on the
 * gfortran / flang ABI (every non-Accelerate LAPACK); absent for Accelerate's
 * CLAPACK.  Every CHARACTER dummy LAPACK takes is CHARACTER*1, so the length
 * passed is always 1.  The prototypes below spell the size_t parameters out,
 * and EVERY call of a routine with a CHARACTER argument must end in the
 * matching MTH_FSTRLENk (k = number of CHARACTER arguments):
 *   - on wasm32 (emscripten) the linker type-checks the call against the
 *     definition, and a missing length is a link error ("function signature
 *     mismatch: dpotrf_ ... (i32 x5) -> void vs (i32 x6) -> void");
 *   - on native targets nothing checks it, and an omitted length is undefined
 *     behaviour that gfortran's sibling-call optimisation has turned into a
 *     wrong answer (dgees_/zgees_, v0.6208). */
#if defined(MATHILDA_USE_ACCELERATE)
#  define MTH_FSTRLEN1
#  define MTH_FSTRLEN2
#  define MTH_FSTRLEN3
#else
#  define MTH_FSTRLEN1 , (size_t)1
#  define MTH_FSTRLEN2 , (size_t)1, (size_t)1
#  define MTH_FSTRLEN3 , (size_t)1, (size_t)1, (size_t)1
#endif
#if !defined(MATHILDA_USE_ACCELERATE)

/* dgeqrf — compute QR factorization of a real M x N matrix
 *   A (M*N, column-major)         input/output
 *   tau (min(M,N))                output reflector scalars
 *   work (lwork)                  workspace
 */
void dgeqrf_(const int* m, const int* n, double* a, const int* lda,
             double* tau, double* work, const int* lwork, int* info);

/* dgeqp3 — QR factorization with column pivoting */
void dgeqp3_(const int* m, const int* n, double* a, const int* lda,
             int* jpvt, double* tau, double* work, const int* lwork,
             int* info);

/* dorgqr — form Q (M x K) from reflectors produced by dgeqrf/dgeqp3 */
void dorgqr_(const int* m, const int* n, const int* k, double* a,
             const int* lda, const double* tau, double* work,
             const int* lwork, int* info);

/* Complex variants (real and imaginary stored interleaved per element). */
void zgeqrf_(const int* m, const int* n, double* a, const int* lda,
             double* tau, double* work, const int* lwork, int* info);

void zgeqp3_(const int* m, const int* n, double* a, const int* lda,
             int* jpvt, double* tau, double* work, const int* lwork,
             double* rwork, int* info);

void zungqr_(const int* m, const int* n, const int* k, double* a,
             const int* lda, const double* tau, double* work,
             const int* lwork, int* info);

/* dgetrf -- LU factorisation with partial row pivoting.
 *   A (M*N, column-major)         input/output (L unit-lower, U upper)
 *   ipiv (min(M,N), 1-indexed)    row pivots; row i was swapped with ipiv[i]
 */
void dgetrf_(const int* m, const int* n, double* a, const int* lda,
             int* ipiv, int* info);

/* dpotrf -- Cholesky factorisation of a real symmetric positive-definite
 * matrix A = U^T U (UPLO='U') or A = L L^T (UPLO='L').  Reads / writes
 * only the selected triangle; the opposite triangle is untouched.
 *   info: 0 success, <0 bad arg, >0 leading minor not positive definite. */
void dpotrf_(const char* uplo, const int* n, double* a, const int* lda,
             int* info,
             size_t uplo_len);

/* dlange -- 1/inf/Frobenius norm of a real matrix.  `norm` is one of
 * '1', 'O' (1-norm), 'I' (inf-norm), 'F', 'E' (Frobenius), 'M' (max abs). */
double dlange_(const char* norm, const int* m, const int* n,
               const double* a, const int* lda, double* work,
               size_t norm_len);

/* dgecon -- reciprocal-condition estimate from a dgetrf factorisation. */
void dgecon_(const char* norm, const int* n, const double* a,
             const int* lda, const double* anorm, double* rcond,
             double* work, int* iwork, int* info,
             size_t norm_len);

/* Complex variants. */
void zgetrf_(const int* m, const int* n, double* a, const int* lda,
             int* ipiv, int* info);

/* zpotrf -- Cholesky factorisation of a complex Hermitian positive-definite
 * matrix A = U^H U (UPLO='U') or A = L L^H (UPLO='L'). */
void zpotrf_(const char* uplo, const int* n, double* a, const int* lda,
             int* info,
             size_t uplo_len);

double zlange_(const char* norm, const int* m, const int* n,
               const double* a, const int* lda, double* work,
               size_t norm_len);

void zgecon_(const char* norm, const int* n, const double* a,
             const int* lda, const double* anorm, double* rcond,
             double* work, double* rwork, int* info,
             size_t norm_len);

/* dgesdd -- divide-and-conquer SVD of a real m x n matrix.
 *   jobz     'A' = all m cols of U and all n rows of V^T (square U, V^T)
 *            'S' = "thin": first min(m,n) cols of U / rows of V^T
 *            'O' = overwrite A with U or V^T
 *            'N' = no singular vectors
 *   A (m*n, column-major)         destroyed on exit
 *   s (min(m,n))                  singular values, descending
 *   U (m*m or m*min(m,n))         left singular vectors, column-major
 *   VT (n*n or min(m,n)*n)        V^H rows, column-major
 *   work / lwork / iwork          workspace */
void dgesdd_(const char* jobz, const int* m, const int* n,
             double* A, const int* lda,
             double* s,
             double* U, const int* ldu,
             double* VT, const int* ldvt,
             double* work, const int* lwork, int* iwork, int* info,
             size_t jobz_len);

/* zgesdd -- divide-and-conquer SVD of a complex m x n matrix.
 * A, U, VT carry (re, im) pairs.  rwork is real, length depends on
 * (jobz, min(m,n)); LAPACK documents the formula. */
void zgesdd_(const char* jobz, const int* m, const int* n,
             double* A, const int* lda,
             double* s,
             double* U, const int* ldu,
             double* VT, const int* ldvt,
             double* work, const int* lwork,
             double* rwork, int* iwork, int* info,
             size_t jobz_len);

/* dggsvd3 -- generalized SVD of two real matrices A (m x n) and B (p x n).
 * Returns matrices U (m x m), V (p x p), Q (n x n), and integer
 * partition (k, l) of the singular values into alpha (length n) and
 * beta (length n).  See LAPACK documentation for the precise output
 * structure. */
void dggsvd3_(const char* jobu, const char* jobv, const char* jobq,
              const int* m, const int* n, const int* p,
              int* k_out, int* l_out,
              double* A, const int* lda, double* B, const int* ldb,
              double* alpha, double* beta,
              double* U, const int* ldu,
              double* V, const int* ldv,
              double* Q, const int* ldq,
              double* work, const int* lwork, int* iwork, int* info,
              size_t jobu_len, size_t jobv_len, size_t jobq_len);

/* zggsvd3 -- complex variant of dggsvd3. */
void zggsvd3_(const char* jobu, const char* jobv, const char* jobq,
              const int* m, const int* n, const int* p,
              int* k_out, int* l_out,
              double* A, const int* lda, double* B, const int* ldb,
              double* alpha, double* beta,
              double* U, const int* ldu,
              double* V, const int* ldv,
              double* Q, const int* ldq,
              double* work, const int* lwork,
              double* rwork, int* iwork, int* info,
              size_t jobu_len, size_t jobv_len, size_t jobq_len);

/* dgesv / zgesv -- solve the square system A X = B by LU factorisation.
 *   A (n*n, col-major)  overwritten with its LU factors
 *   ipiv (n)            row pivots
 *   B (n*nrhs, col-major) overwritten with the solution X */
void dgesv_(const int* n, const int* nrhs, double* a, const int* lda,
            int* ipiv, double* b, const int* ldb, int* info);
void zgesv_(const int* n, const int* nrhs, double* a, const int* lda,
            int* ipiv, double* b, const int* ldb, int* info);

/* dgetrs -- solve A X = B from an existing dgetrf LU factorisation. */
void dgetrs_(const char* trans, const int* n, const int* nrhs,
             const double* a, const int* lda, const int* ipiv,
             double* b, const int* ldb, int* info,
             size_t trans_len);

/* dgbtrf / dgbtrs -- LU factor (partial pivoting) and solve for a banded matrix
 * in LAPACK band storage (leading dimension 2*kl+ku+1; rows 0..kl-1 reserved for
 * fill-in, A(i,j) at AB[(kl+ku+i-j) + j*ldab]). */
void dgbtrf_(const int* m, const int* n, const int* kl, const int* ku,
             double* ab, const int* ldab, int* ipiv, int* info);
void dgbtrs_(const char* trans, const int* n, const int* kl, const int* ku,
             const int* nrhs, const double* ab, const int* ldab,
             const int* ipiv, double* b, const int* ldb, int* info,
             size_t trans_len);

/* dgetri / zgetri -- inverse from an existing dgetrf/zgetrf LU factorisation. */
void dgetri_(const int* n, double* a, const int* lda, const int* ipiv,
             double* work, const int* lwork, int* info);
void zgetri_(const int* n, double* a, const int* lda, const int* ipiv,
             double* work, const int* lwork, int* info);

/* dgeev / zgeev -- eigenvalues and (right) eigenvectors of a general matrix.
 * Real: eigenvalues arrive split as (wr, wi); complex conjugate pairs share a
 * packed VR column (LAPACK convention). Complex: eigenvalues in w, VR complex.*/
void dgeev_(const char* jobvl, const char* jobvr, const int* n,
            double* a, const int* lda, double* wr, double* wi,
            double* vl, const int* ldvl, double* vr, const int* ldvr,
            double* work, const int* lwork, int* info,
            size_t jobvl_len, size_t jobvr_len);
void zgeev_(const char* jobvl, const char* jobvr, const int* n,
            double* a, const int* lda, double* w,
            double* vl, const int* ldvl, double* vr, const int* ldvr,
            double* work, const int* lwork, double* rwork, int* info,
            size_t jobvl_len, size_t jobvr_len);

/* dsyev / zheev -- eigenvalues (ascending) and eigenvectors of a
 * symmetric / Hermitian matrix; A is overwritten with the eigenvectors. */
void dsyev_(const char* jobz, const char* uplo, const int* n,
            double* a, const int* lda, double* w,
            double* work, const int* lwork, int* info,
            size_t jobz_len, size_t uplo_len);
/* dsbevd -- eigenvalues (ascending) and optionally eigenvectors of a real
 * symmetric band matrix in LAPACK band storage AB (ldab >= kd + 1, the
 * upper triangle: AB[kd + i - j + j*ldab] = A[i, j], max(0, j-kd) <= i <= j),
 * by band reduction to tridiagonal form (dsbtrd, O(n^2 kd)) and divide and
 * conquer. */
void dsbevd_(const char* jobz, const char* uplo, const int* n, const int* kd,
             double* ab, const int* ldab, double* w, double* z, const int* ldz,
             double* work, const int* lwork, int* iwork, const int* liwork,
             int* info, size_t jobz_len, size_t uplo_len);
void zheev_(const char* jobz, const char* uplo, const int* n,
            double* a, const int* lda, double* w,
            double* work, const int* lwork, double* rwork, int* info,
            size_t jobz_len, size_t uplo_len);
void zheevd_(const char* jobz, const char* uplo, const int* n,
             double* a, const int* lda, double* w,
             double* work, const int* lwork, double* rwork, const int* lrwork,
             int* iwork, const int* liwork, int* info,
             size_t jobz_len, size_t uplo_len);

/* dggev / zggev -- generalized eigenproblem A x = lambda B x for a general
 * pencil.  Real: eigenvalues are (alphar + i*alphai)/beta with conjugate
 * pairs sharing a packed VR column (as dgeev); beta = 0 encodes an infinite
 * eigenvalue.  Complex: eigenvalues are alpha/beta, VR complex.  A and B are
 * both destroyed. */
void dggev_(const char* jobvl, const char* jobvr, const int* n,
            double* a, const int* lda, double* b, const int* ldb,
            double* alphar, double* alphai, double* beta,
            double* vl, const int* ldvl, double* vr, const int* ldvr,
            double* work, const int* lwork, int* info,
            size_t jobvl_len, size_t jobvr_len);
void zggev_(const char* jobvl, const char* jobvr, const int* n,
            double* a, const int* lda, double* b, const int* ldb,
            double* alpha, double* beta,
            double* vl, const int* ldvl, double* vr, const int* ldvr,
            double* work, const int* lwork, double* rwork, int* info,
            size_t jobvl_len, size_t jobvr_len);

/* dsygv / zhegv -- generalized symmetric-/Hermitian-definite eigenproblem
 * (itype=1: A x = lambda B x, B positive definite).  Eigenvalues ascending
 * in w (length n, real); eigenvectors overwrite A.  B is overwritten with
 * its Cholesky factor.  info > n means B was not positive definite. */
void dsygv_(const int* itype, const char* jobz, const char* uplo,
            const int* n, double* a, const int* lda,
            double* b, const int* ldb, double* w,
            double* work, const int* lwork, int* info,
            size_t jobz_len, size_t uplo_len);
void zhegv_(const int* itype, const char* jobz, const char* uplo,
            const int* n, double* a, const int* lda,
            double* b, const int* ldb, double* w,
            double* work, const int* lwork, double* rwork, int* info,
            size_t jobz_len, size_t uplo_len);

/* dgels / zgels -- least-squares / minimum-norm solve of A X = B (full rank).
 * B is max(m,n)*nrhs, col-major; the solution occupies its first n rows. */
void dgels_(const char* trans, const int* m, const int* n, const int* nrhs,
            double* a, const int* lda, double* b, const int* ldb,
            double* work, const int* lwork, int* info,
            size_t trans_len);
void zgels_(const char* trans, const int* m, const int* n, const int* nrhs,
            double* a, const int* lda, double* b, const int* ldb,
            double* work, const int* lwork, int* info,
            size_t trans_len);

/* dgesvd / zgesvd -- classic (QR-iteration) SVD.  jobu = jobvt = 'A' returns
 * full square U and V^H.  Complex variant needs rwork of length 5*min(m,n). */
void dgesvd_(const char* jobu, const char* jobvt, const int* m, const int* n,
             double* a, const int* lda, double* s,
             double* u, const int* ldu, double* vt, const int* ldvt,
             double* work, const int* lwork, int* info,
             size_t jobu_len, size_t jobvt_len);
void zgesvd_(const char* jobu, const char* jobvt, const int* m, const int* n,
             double* a, const int* lda, double* s,
             double* u, const int* ldu, double* vt, const int* ldvt,
             double* work, const int* lwork, double* rwork, int* info,
             size_t jobu_len, size_t jobvt_len);

/* dtrtrs / ztrtrs -- solve a triangular system A X = B (no workspace). */
void dtrtrs_(const char* uplo, const char* trans, const char* diag,
             const int* n, const int* nrhs, const double* a, const int* lda,
             double* b, const int* ldb, int* info,
             size_t uplo_len, size_t trans_len, size_t diag_len);
void ztrtrs_(const char* uplo, const char* trans, const char* diag,
             const int* n, const int* nrhs, const double* a, const int* lda,
             double* b, const int* ldb, int* info,
             size_t uplo_len, size_t trans_len, size_t diag_len);

/* dgees / zgees -- Schur factorization of a general matrix.  jobvs='V'
 * returns the Schur vectors in VS; sort='N' leaves the eigenvalues in their
 * natural (unordered) positions, so SELECT / BWORK are unreferenced -- pass
 * a null SELECT (the integer constant 0, a null pointer constant valid for a
 * function-pointer parameter -- NOT the NULL macro, which may be (void*)0 and
 * would violate -Werror=incompatible-pointer-types) and a NULL BWORK.  On
 * exit A holds the real quasi-triangular / complex triangular Schur form T
 * with A_in = VS * T * VS^H. */
typedef int (*mathilda_dgees_select_t)(const double*, const double*);
typedef int (*mathilda_zgees_select_t)(const double*);
/* gees takes its two CHARACTER arguments' hidden lengths (the gfortran ABI
 * appends a size_t per CHARACTER argument). Omitting them is the classic
 * C-calls-Fortran bug that gfortran >= 8's sibling-call optimisation turns
 * into stack corruption: on Linux (reference LAPACK / OpenBLAS) zgees of a
 * 91 x 91 complex matrix -- the blocked zlaqr0 path, n >= 75 -- returned a
 * unitary Q and a triangular T with Q T Q^H != A (residual 0.12). */
void dgees_(const char* jobvs, const char* sort, mathilda_dgees_select_t select,
            const int* n, double* a, const int* lda, int* sdim,
            double* wr, double* wi, double* vs, const int* ldvs,
            double* work, const int* lwork, int* bwork, int* info,
            size_t jobvs_len, size_t sort_len);
void zgees_(const char* jobvs, const char* sort, mathilda_zgees_select_t select,
            const int* n, double* a, const int* lda, int* sdim,
            double* w, double* vs, const int* ldvs,
            double* work, const int* lwork, double* rwork, int* bwork, int* info,
            size_t jobvs_len, size_t sort_len);

/* dgges / zgges -- generalized Schur (QZ) factorization of a matrix pencil
 * (A, B).  jobvsl='V', jobvsr='V' return the left/right Schur vectors
 * VSL/VSR; sort='N' (SELCTG / BWORK unreferenced -- pass null SELCTG / NULL
 * BWORK as above).  On exit A holds S, B holds T with A_in = VSL*S*VSR^H and
 * B_in = VSL*T*VSR^H.  Real eigenvalues are (alphar + i*alphai)/beta. */
typedef int (*mathilda_dgges_select_t)(const double*, const double*, const double*);
typedef int (*mathilda_zgges_select_t)(const double*, const double*);
void dgges_(const char* jobvsl, const char* jobvsr, const char* sort,
            mathilda_dgges_select_t selctg, const int* n,
            double* a, const int* lda, double* b, const int* ldb, int* sdim,
            double* alphar, double* alphai, double* beta,
            double* vsl, const int* ldvsl, double* vsr, const int* ldvsr,
            double* work, const int* lwork, int* bwork, int* info,
            size_t jobvsl_len, size_t jobvsr_len, size_t sort_len);
void zgges_(const char* jobvsl, const char* jobvsr, const char* sort,
            mathilda_zgges_select_t selctg, const int* n,
            double* a, const int* lda, double* b, const int* ldb, int* sdim,
            double* alpha, double* beta,
            double* vsl, const int* ldvsl, double* vsr, const int* ldvsr,
            double* work, const int* lwork, double* rwork, int* bwork, int* info,
            size_t jobvsl_len, size_t jobvsr_len, size_t sort_len);

/* dgebal / zgebal -- balance a general matrix (permute + scale, job='B') to
 * improve eigenvalue conditioning; dgebak / zgebak (side='R') apply the same
 * accumulated similarity to a set of columns.  Used to build the scaling /
 * permutation matrix d for SchurDecomposition[m, Pivoting -> True]. */
void dgebal_(const char* job, const int* n, double* a, const int* lda,
             int* ilo, int* ihi, double* scale, int* info,
             size_t job_len);
void zgebal_(const char* job, const int* n, double* a, const int* lda,
             int* ilo, int* ihi, double* scale, int* info,
             size_t job_len);
void dgebak_(const char* job, const char* side, const int* n,
             const int* ilo, const int* ihi, const double* scale,
             const int* m, double* v, const int* ldv, int* info,
             size_t job_len, size_t side_len);
void zgebak_(const char* job, const char* side, const int* n,
             const int* ilo, const int* ihi, const double* scale,
             const int* m, double* v, const int* ldv, int* info,
             size_t job_len, size_t side_len);

/* dgehrd / zgehrd -- reduce a general matrix to upper Hessenberg form by a
 * unitary similarity (rows/columns ilo..ihi); dorghr / zunghr -- form the
 * unitary Q from the reflectors.  HessenbergDecomposition. */
void dgehrd_(const int* n, const int* ilo, const int* ihi, double* a,
             const int* lda, double* tau, double* work, const int* lwork, int* info);
void zgehrd_(const int* n, const int* ilo, const int* ihi, double* a,
             const int* lda, double* tau, double* work, const int* lwork, int* info);
void dorghr_(const int* n, const int* ilo, const int* ihi, double* a,
             const int* lda, const double* tau, double* work, const int* lwork, int* info);
void zunghr_(const int* n, const int* ilo, const int* ihi, double* a,
             const int* lda, const double* tau, double* work, const int* lwork, int* info);
/* zlahqr -- the unblocked double-shift QR of a Hessenberg matrix (Schur form
 * and vectors); ztrevc -- eigenvectors of a triangular matrix. The fallback
 * of mat_lapack_zgees / zgeev when the blocked LAPACK path fails its
 * self-check (lapack.c, zlapack_verify). */
void zlahqr_(const int* wantt, const int* wantz, const int* n, const int* ilo,
             const int* ihi, double* h, const int* ldh, double* w, const int* iloz,
             const int* ihiz, double* z, const int* ldz, int* info);
void ztrevc_(const char* side, const char* howmny, const int* select, const int* n,
             double* t, const int* ldt, double* vl, const int* ldvl, double* vr,
             const int* ldvr, const int* mm, int* m, double* work, double* rwork,
             int* info, size_t side_len, size_t howmny_len);

/* Banded LU / Cholesky (the SparseArray band solver, src/sparse/sparse_la_band.c).
 * dgbtrf_ / dgbtrs_ are declared above. */
void zgbtrf_(const int* m, const int* n, const int* kl, const int* ku,
             double* ab, const int* ldab, int* ipiv, int* info);
void zgbtrs_(const char* trans, const int* n, const int* kl, const int* ku,
             const int* nrhs, const double* ab, const int* ldab,
             const int* ipiv, double* b, const int* ldb, int* info,
             size_t trans_len);
void dpbtrf_(const char* uplo, const int* n, const int* kd, double* ab,
             const int* ldab, int* info,
             size_t uplo_len);
void zpbtrf_(const char* uplo, const int* n, const int* kd, double* ab,
             const int* ldab, int* info,
             size_t uplo_len);
void dpbtrs_(const char* uplo, const int* n, const int* kd, const int* nrhs,
             const double* ab, const int* ldab, double* b, const int* ldb, int* info,
             size_t uplo_len);
void zpbtrs_(const char* uplo, const int* n, const int* kd, const int* nrhs,
             const double* ab, const int* ldab, double* b, const int* ldb, int* info,
             size_t uplo_len);

#endif /* !MATHILDA_USE_ACCELERATE */

#endif /* USE_LAPACK */

/*
 * Phase-1 probe.  Returns:
 *   1 when USE_LAPACK is defined AND the linked BLAS produces the
 *     correct answer for a trivial cblas_ddot call.
 *   0 when USE_LAPACK is undefined, OR the BLAS gave a wrong answer
 *     (which would indicate a misconfigured / corrupted distribution).
 *
 * Used by tests/test_lapack.c and by future linalg kernels that
 * want to gate LAPACK-only code paths at runtime.
 */
int mathilda_lapack_probe(void);

/* ---------------------------------------------------------------------
 * Thin C wrappers around the Fortran-ABI LAPACK QR routines.
 *
 *   - Hide the pointer-to-int Fortran calling convention.
 *   - Run a workspace query, allocate, dispatch, and free, so kernels
 *     only see a single function call.
 *   - Forward LAPACK's `info` code unchanged (0 success, <0 bad arg,
 *     >0 numerical issue) so the kernel can decide to fall back to
 *     the symbolic path.
 *
 * Matrices are passed in **column-major** layout (the native Fortran
 * convention).  Caller owns A, jpvt, tau buffers; the wrappers only
 * borrow them for the duration of the call.
 *
 * Complex variants (z*) take A and tau as flat double arrays with
 * interleaved (real, imag) pairs per element, matching the LAPACK
 * `complex*16` ABI.  A occupies `2 * lda * n` doubles; tau occupies
 * `2 * min(m, n)` doubles.
 *
 * All wrappers are stubs that return a negative info code when
 * USE_LAPACK is undefined, so call sites compile and link cleanly
 * without LAPACK.  The kernel detects the stub case and falls back to
 * the symbolic pipeline.
 * ------------------------------------------------------------------ */
int mat_lapack_dgeqrf(int m, int n, double* A, int lda, double* tau);
int mat_lapack_dgeqp3(int m, int n, double* A, int lda,
                      int* jpvt, double* tau);
int mat_lapack_dorgqr(int m, int n, int k, double* A, int lda,
                      const double* tau);

int mat_lapack_zgeqrf(int m, int n, double* A, int lda, double* tau);
int mat_lapack_zgeqp3(int m, int n, double* A, int lda,
                      int* jpvt, double* tau);
int mat_lapack_zungqr(int m, int n, int k, double* A, int lda,
                      const double* tau);

/* LU factorisation with partial pivoting.  Caller owns A (column-major,
 * lda*n doubles for real, 2*lda*n for complex) and ipiv (min(m,n) ints).
 * On return A holds Doolittle's L (strict lower, unit diag) and U (upper)
 * superimposed; ipiv[i] is the 1-indexed row that was swapped to row i. */
int mat_lapack_dgetrf(int m, int n, double* A, int lda, int* ipiv);
int mat_lapack_zgetrf(int m, int n, double* A, int lda, int* ipiv);

/* Cholesky factorisation.  `uplo` is 'U' or 'L' selecting which triangle
 * of A is referenced.  On success A's selected triangle holds the Cholesky
 * factor; the opposite triangle is untouched.  Returns LAPACK info:
 *   0    success (A is positive definite),
 *   <0   bad argument,
 *   >0   k means the k-th leading minor is not positive definite.
 * When USE_LAPACK is undefined the stubs return -1 so call sites can
 * route to an in-house Cholesky fallback. */
int mat_lapack_dpotrf(char uplo, int n, double* A, int lda);
int mat_lapack_zpotrf(char uplo, int n, double* A, int lda);

/* L-infinity norm of an m x n matrix.  `norm_kind` selects '1', 'I',
 * 'F', 'M'.  Returns the norm value (always >= 0).  When USE_LAPACK
 * is off the stub returns -1.0 so callers can detect the no-LAPACK case. */
double mat_lapack_dlange(char norm_kind, int m, int n,
                         const double* A, int lda);
double mat_lapack_zlange(char norm_kind, int m, int n,
                         const double* A, int lda);

/* Reciprocal condition-number estimate using an LU factorisation.
 * Caller provides the original-matrix norm `anorm` (typically computed
 * via mat_lapack_dlange / mat_lapack_zlange with the matching kind).
 * On success `*rcond` is in (0, 1] and approximates 1 / cond(A); on
 * failure (non-zero info) `*rcond` is untouched.  Returns LAPACK info
 * (0 success, <0 bad arg, >0 numerical issue). */
int mat_lapack_dgecon(char norm_kind, int n, const double* A_LU,
                      int lda, double anorm, double* rcond);
int mat_lapack_zgecon(char norm_kind, int n, const double* A_LU,
                      int lda, double anorm, double* rcond);

/* Banded factorisations in LAPACK band storage (column-major, n columns of
 * ldab doubles; complex: interleaved, 2*ldab doubles a column).
 *   gbtrf  LU with partial pivoting, ldab >= 2*kl + ku + 1, A(i,j) at row
 *          kl + ku + i - j of column j (rows 0..kl-1 hold the fill);
 *   pbtrf  Cholesky A = L L^H of a Hermitian positive-definite matrix,
 *          lower band: A(i,j), i >= j, at row i - j of column j (ldab >= kd + 1).
 * The solves take nrhs columns of b (leading dimension ldb). All return
 * LAPACK info; the stubs of a build without LAPACK return -1. */
int mat_lapack_dgbtrf(int n, int kl, int ku, double* ab, int ldab, int* ipiv);
int mat_lapack_zgbtrf(int n, int kl, int ku, double* ab, int ldab, int* ipiv);
int mat_lapack_dgbtrs(char trans, int n, int kl, int ku, int nrhs, const double* ab,
                      int ldab, const int* ipiv, double* b, int ldb);
int mat_lapack_zgbtrs(char trans, int n, int kl, int ku, int nrhs, const double* ab,
                      int ldab, const int* ipiv, double* b, int ldb);
int mat_lapack_dpbtrf(int n, int kd, double* ab, int ldab);
int mat_lapack_zpbtrf(int n, int kd, double* ab, int ldab);
int mat_lapack_dpbtrs(int n, int kd, int nrhs, const double* ab, int ldab, double* b, int ldb);
int mat_lapack_zpbtrs(int n, int kd, int nrhs, const double* ab, int ldab, double* b, int ldb);

/* Divide-and-conquer SVD wrappers.  `jobz` is 'A' (full square U/V^T),
 * 'S' (thin), 'N' (no vectors), or 'O' (overwrite A).  A is destroyed
 * on exit (callers must keep a copy if they need m later).  S has
 * length min(m, n); U has dimensions m x m ('A') or m x min(m,n) ('S');
 * VT has dimensions n x n ('A') or min(m,n) x n ('S').
 *
 * Complex (z) variants use interleaved (re, im) doubles in A, U, VT
 * and emit U / V^T entries in the same layout.
 *
 * Returns LAPACK info (0 success, <0 bad arg, >0 dbdsdc didn't converge).
 * Stubs return -1 when USE_LAPACK is undefined. */
int mat_lapack_dgesdd(char jobz, int m, int n, double* A, int lda,
                      double* S, double* U, int ldu,
                      double* VT, int ldvt);
int mat_lapack_zgesdd(char jobz, int m, int n, double* A, int lda,
                      double* S, double* U, int ldu,
                      double* VT, int ldvt);

/* Generalized SVD wrappers.  See LAPACK dggsvd3 / zggsvd3 for the
 * precise output layout (we forward k, l, alpha, beta, U, V, Q
 * unchanged).  A and B are destroyed on exit.  alpha and beta have
 * length n; together they encode the generalized singular values
 * (alpha[i] / beta[i] for those indices where beta > 0).
 *
 * `jobu`, `jobv`, `jobq` select which orthogonal/unitary factors are
 * computed (typically 'U', 'V', 'Q' for "yes" or 'N' for "no").
 *
 * Returns LAPACK info; stubs return -1 when USE_LAPACK is undefined. */
int mat_lapack_dggsvd3(char jobu, char jobv, char jobq,
                       int m, int n, int p,
                       int* k_out, int* l_out,
                       double* A, int lda, double* B, int ldb,
                       double* alpha, double* beta,
                       double* U, int ldu,
                       double* V, int ldv,
                       double* Q, int ldq);
int mat_lapack_zggsvd3(char jobu, char jobv, char jobq,
                       int m, int n, int p,
                       int* k_out, int* l_out,
                       double* A, int lda, double* B, int ldb,
                       double* alpha, double* beta,
                       double* U, int ldu,
                       double* V, int ldv,
                       double* Q, int ldq);

/* ---------------------------------------------------------------------
 * Higher-level solve / eigen / SVD wrappers used by lapack_bridge.c.
 * All matrices are column-major; complex variants carry interleaved
 * (re, im) doubles. Each returns the LAPACK info code (0 success, <0 bad
 * arg, >0 numerical issue); stubs return -1 without LAPACK.
 * ------------------------------------------------------------------ */

/* Solve A X = B (A n*n, B n*nrhs). On success A holds the LU factors, ipiv the
 * pivots, and B is overwritten with the solution X. */
int mat_lapack_dgesv(int n, int nrhs, double* A, int lda, int* ipiv,
                     double* B, int ldb);
int mat_lapack_zgesv(int n, int nrhs, double* A, int lda, int* ipiv,
                     double* B, int ldb);

/* Invert an already-factored matrix (dgetrf/zgetrf output in A + ipiv). */
int mat_lapack_dgetri(int n, double* A, int lda, const int* ipiv);
int mat_lapack_zgetri(int n, double* A, int lda, const int* ipiv);

/* General eigenproblem: eigenvalues and right eigenvectors (jobvl='N',
 * jobvr='V'). Real: (wr, wi) split, VR packed per LAPACK's real convention.
 * Complex: eigenvalues in w (2n interleaved), VR complex n*n. A is destroyed. */
int mat_lapack_dgeev(int n, double* A, int lda,
                     double* wr, double* wi, double* VR, int ldvr);
int mat_lapack_zgeev(int n, double* A, int lda,
                     double* w, double* VR, int ldvr);

/* Eigenvalues only (jobvl='N', jobvr='N'): (wr, wi) split for the real form,
 * w (2n interleaved) for the complex form. A is destroyed; no eigenvectors,
 * roughly half the work of the vector-bearing form. */
int mat_lapack_dgeev_values(int n, double* A, int lda, double* wr, double* wi);
int mat_lapack_zgeev_values(int n, double* A, int lda, double* w);

/* Symmetric / Hermitian eigenproblem (jobz='V', uplo='U'): eigenvalues
 * ascending in w (length n, real), eigenvectors overwrite A (columns). */
int mat_lapack_dsyev(int n, double* A, int lda, double* w);
int mat_lapack_zheev(int n, double* A, int lda, double* w);
/* zheevd (divide and conquer): eigenvalues ascending in w; with `vectors`, A
 * (complex interleaved, column-major) is overwritten by the unitary
 * eigenvector matrix.  Every answer with vectors is checked in O(n^2)
 * (A (V x) against V (diag(w) x)), as zgees/zgeev are, and reported as
 * info = -1001 when it fails, so the caller falls back. */
int mat_lapack_zheevd(int n, double* A, int lda, double* w, int vectors);

/* Eigenvalues only (jobz='N', uplo='U'): eigenvalues ascending in w; A is
 * used as scratch and does NOT receive eigenvectors. About half the work of
 * the jobz='V' form for a values-only request. */
int mat_lapack_dsyev_values(int n, double* A, int lda, double* w);

/* Real symmetric BAND eigenproblem (dsbevd, uplo='U').  A is the full n x n
 * symmetric matrix (row- or column-major: symmetric) of half-bandwidth kd;
 * it is read, not modified.  Eigenvalues ascending in w; with `vectors`, Z
 * (n x n, column-major) receives the orthonormal eigenvectors.  O(n^2 kd)
 * for the reduction against O(n^3) for dsyev on the full matrix. */
int mat_lapack_dsbevd(int n, int kd, const double* A, double* w, double* Z, int vectors);

/* The dense symmetric eigenproblem with the dsyev / dsyev_values contract
 * (A n x n, lda = n; eigenvalues ascending in w; with `vectors` the
 * eigenvectors overwrite A's columns; for values only A is scratch).
 * Values only: a narrow band (half-bandwidth <= n/64, n >= 128) goes to
 * dsbevd, O(n^2 kd); else, with n >= MTH_DSYEV_2STAGE_MIN_N on Accelerate,
 * dsyev_2stage, whose BLAS-3 band reduction beats dsytrd at large n;
 * otherwise (and with vectors) exactly dsyev / dsyev_values. */
#define MTH_DSYEV_2STAGE_MIN_N 800
int mat_lapack_dsyev_auto(int n, double* A, double* w, int vectors);

/* Generalized eigenproblem A x = lambda B x (jobvl='N', jobvr='V'). Real:
 * eigenvalues are (alphar[j] + i*alphai[j]) / beta[j] with VR packed per
 * LAPACK's real convention; beta[j] = 0 encodes an infinite eigenvalue.
 * Complex: eigenvalues alpha[j]/beta[j] (alpha, beta each 2n interleaved),
 * VR complex n*n. A and B are both destroyed. */
int mat_lapack_dggev(int n, double* A, int lda, double* B, int ldb,
                     double* alphar, double* alphai, double* beta,
                     double* VR, int ldvr);
int mat_lapack_zggev(int n, double* A, int lda, double* B, int ldb,
                     double* alpha, double* beta, double* VR, int ldvr);

/* Generalized symmetric-/Hermitian-definite eigenproblem, itype=1
 * (A x = lambda B x, B positive definite; jobz='V', uplo='U'): eigenvalues
 * ascending in w (length n, real), eigenvectors overwrite A. B is destroyed
 * (overwritten with its Cholesky factor). info > n signals B not positive
 * definite. */
int mat_lapack_dsygv(int n, double* A, int lda, double* B, int ldb, double* w);
int mat_lapack_zhegv(int n, double* A, int lda, double* B, int ldb, double* w);

/* Least squares min ||A X - B|| (trans='N', full rank). A is m*n; B is
 * ldb*nrhs with ldb = max(m,n); the solution occupies its first n rows. */
int mat_lapack_dgels(int m, int n, int nrhs, double* A, int lda,
                     double* B, int ldb);
int mat_lapack_zgels(int m, int n, int nrhs, double* A, int lda,
                     double* B, int ldb);

/* Classic SVD (jobu=jobvt='A'): full square U (m*m) and VT (n*n), S length
 * min(m,n). A is destroyed. */
int mat_lapack_dgesvd(int m, int n, double* A, int lda,
                      double* S, double* U, int ldu, double* VT, int ldvt);
int mat_lapack_zgesvd(int m, int n, double* A, int lda,
                      double* S, double* U, int ldu, double* VT, int ldvt);

/* Triangular solve A X = B (uplo='U', trans='N', diag='N'); B overwritten. */
int mat_lapack_dtrtrs(int n, int nrhs, const double* A, int lda,
                      double* B, int ldb);
int mat_lapack_ztrtrs(int n, int nrhs, const double* A, int lda,
                      double* B, int ldb);

/* Schur factorization (jobvs='V', sort='N'): on exit A holds the Schur form T
 * and VS holds the Schur vectors, with A_in = VS * T * VS^H.  Real: eigenvalues
 * split as (wr, wi), T real quasi-triangular.  Complex: eigenvalues in w (2n
 * interleaved), T complex upper-triangular.  A is destroyed (becomes T). */
int mat_lapack_dgees(int n, double* A, int lda,
                     double* wr, double* wi, double* VS, int ldvs);
int mat_lapack_zgees(int n, double* A, int lda, double* w, double* VS, int ldvs);

/* Generalized Schur / QZ (jobvsl=jobvsr='V', sort='N'): on exit A holds S, B
 * holds T, VSL / VSR hold the left / right Schur vectors, with
 * A_in = VSL*S*VSR^H and B_in = VSL*T*VSR^H.  Real: (alphar, alphai, beta)
 * split; S real quasi-triangular, T upper-triangular.  Complex: (alpha, beta)
 * each 2n interleaved; S, T upper-triangular.  A and B are destroyed. */
int mat_lapack_dgges(int n, double* A, int lda, double* B, int ldb,
                     double* alphar, double* alphai, double* beta,
                     double* VSL, int ldvsl, double* VSR, int ldvsr);
int mat_lapack_zgges(int n, double* A, int lda, double* B, int ldb,
                     double* alpha, double* beta,
                     double* VSL, int ldvsl, double* VSR, int ldvsr);

/* Balancing (permute + scale) and its back-transform, for Pivoting -> True.
 * mat_lapack_dgebal balances A in place and returns ilo/ihi/scale; feeding an
 * identity V (m == n) to mat_lapack_dgebak with side='R' reconstructs the
 * scaling/permutation matrix d = P*D (so A_in * d == d * balanced).  Complex
 * (z) variants take interleaved (re, im) doubles in A / V; scale is real. */
int mat_lapack_dgebal(char job, int n, double* A, int lda,
                      int* ilo, int* ihi, double* scale);
int mat_lapack_zgebal(char job, int n, double* A, int lda,
                      int* ilo, int* ihi, double* scale);
int mat_lapack_dgebak(char job, char side, int n, int ilo, int ihi,
                      const double* scale, int m, double* V, int ldv);
int mat_lapack_zgebak(char job, char side, int n, int ilo, int ihi,
                      const double* scale, int m, double* V, int ldv);

/* Hessenberg reduction (HessenbergDecomposition).  mat_lapack_dgehrd reduces
 * the column-major A in place over rows/columns ilo..ihi (1-based; 1..n for
 * the whole matrix): the upper Hessenberg H on and above the first
 * subdiagonal, the reflectors below it, scalars in tau (n - 1 entries; 2(n-1)
 * doubles for the complex form).  mat_lapack_dorghr then overwrites that same
 * A with the unitary Q (A_in = Q H Q^H).  Return the LAPACK info; stubs -1. */
int mat_lapack_dgehrd(int n, int ilo, int ihi, double* A, int lda, double* tau);
int mat_lapack_zgehrd(int n, int ilo, int ihi, double* A, int lda, double* tau);
int mat_lapack_dorghr(int n, int ilo, int ihi, double* A, int lda, const double* tau);
int mat_lapack_zunghr(int n, int ilo, int ihi, double* A, int lda, const double* tau);

#ifdef __cplusplus
}
#endif

#endif /* MATHILDA_LINALG_LAPACK_H */
