/* sig_buf.h — machine-buffer ingest and result emission for the signal heads.
 *
 * Every signal-processing head (src/signal/) has the same three layers: an
 * argument adapter, a kernel on raw machine buffers, and a result builder. This
 * header is the first and last of those, shared, so that the five surfaces a
 * numeric head is reached from — a plain List, a packed List, a visible
 * NDArray, a Compile[] delegate call and an auto-compiled body — all hand the
 * kernel the SAME buffer and get back the same answer.
 *
 * Precision policy (user decision, 2026-12-24): signal processing is MACHINE
 * PRECISION ONLY. An exact or arbitrary-precision number is numericalised to a
 * machine double on the way in; a non-numeric leaf (a symbol, a pattern) makes
 * the ingest fail, and the caller leaves the call unevaluated. There are no
 * MPFR kernels, so an answer never silently carries more precision than a
 * double.
 *
 * Data layout. A signal is rank 1 (n samples) or rank 2 (n samples x nch
 * channels, row-major: sample t of channel c is data[t*nch + c]). Time is
 * level 1, as in RecurrenceFilter and MATLAB's column convention. A complex
 * signal is stored as interleaved (re, im) doubles, which is exactly the
 * NDT_COMPLEX64 buffer layout, so a complex NDArray is read with zero copies.
 */
#ifndef MATHILDA_SIG_BUF_H
#define MATHILDA_SIG_BUF_H

#include <stdbool.h>
#include <stdint.h>
#include "expr.h"

typedef struct {
    double*     data;   /* n*nch doubles, or 2*n*nch interleaved (re, im) */
    int64_t     n;      /* samples (length of level 1) */
    int64_t     nch;    /* channels: 1 for a rank-1 signal */
    int         rank;   /* 1 or 2 */
    bool        cplx;   /* data is interleaved complex */
    bool        owned;  /* data was allocated by the ingest and must be freed */
    const Expr* like;   /* the NDArray operand (presentation source), or NULL */
} SigBuf;

/* Ingest flags. */
#define SIG_RANK1      1u   /* accept a rank-1 signal */
#define SIG_RANK2      2u   /* accept a rank-2 (time x channel) signal */
#define SIG_COMPLEX    4u   /* accept complex data (else a complex leaf declines) */
#define SIG_NONEMPTY   8u   /* decline an empty signal */
#define SIG_FORCE_CPLX 16u  /* always produce an interleaved complex buffer */

/* Read `e` (a List, packed List or NDArray of any dtype) into *out under
 * `flags`. Returns false, with *out zeroed, when `e` is not a rectangular
 * numeric array of an accepted rank, holds a non-numeric leaf, holds a complex
 * leaf without SIG_COMPLEX, or a value is not finite. A float64 (or complex64,
 * when complex data is acceptable) NDArray is borrowed with no copy. */
bool sig_buf_ingest(const Expr* e, unsigned flags, SigBuf* out);

/* Release an ingested buffer (frees only what the ingest allocated). */
void sig_buf_free(SigBuf* b);

/* A plain machine scalar argument: an exact or approximate real number as a
 * double. False for anything non-numeric, complex, or non-finite. */
bool sig_scalar_real(const Expr* e, double* out);

/* A machine-integer argument (Integer only; a Real that happens to be whole is
 * NOT accepted, matching the WL argument checks). */
bool sig_scalar_int(const Expr* e, int64_t* out);

/* A rank-1 list of real numbers (coefficients, frequencies, ...) as a fresh
 * malloc'd double array of length *n. False on anything else. */
bool sig_vector_real(const Expr* e, double** out, int64_t* n);

/* As sig_vector_real, but complex values are allowed: *out is interleaved
 * (re, im) of length 2*(*n), and *is_cplx reports whether any element had a
 * nonzero imaginary part (when false the imaginary halves are all zero). */
bool sig_vector_cplx(const Expr* e, double** out, int64_t* n, bool* is_cplx);

/* Build the answer from a malloc'd buffer (ownership transfers). `like` is the
 * operand whose presentation an array result inherits (an NDArray or a packed
 * List); with like == NULL the result is a packed List when packing is enabled
 * and the size reaches the packing threshold, and a plain List of boxed
 * numbers otherwise — the same rule every other List producer follows, so the
 * choice is never visible. `cplx` selects NDT_COMPLEX64 (interleaved) over
 * NDT_FLOAT64. The element type is a property of the OPERATION, never of the
 * data: a complex result whose imaginary parts happen to be zero stays complex,
 * so the interpreter and a statically-typed Compile[] register agree. */
Expr* sig_emit(const Expr* like, int rank, const int64_t* dims, double* buf, bool cplx);

/* Rank-1 convenience for sig_emit. */
Expr* sig_emit_vec(const Expr* like, int64_t n, double* buf, bool cplx);

/* A boxed machine number (Real, or Complex[Real, Real]). */
Expr* sig_box(double re, double im, bool cplx);

#endif /* MATHILDA_SIG_BUF_H */
