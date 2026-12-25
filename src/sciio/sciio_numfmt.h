/* sciio_numfmt.h -- exact decimal <-> double conversion for the text array
 * formats (Matrix Market).
 *
 * PARSE. sio_parse_double gives the correctly rounded double of a decimal
 * literal: the Clinger fast path (a significand below 2^53 and a power of ten
 * |q| <= 22 are both exact doubles, so one IEEE multiply or divide is exact),
 * else the Eisel-Lemire algorithm (the 19 leading significant digits times a
 * 128-bit power of five; proven sufficient for a significand that is exact),
 * and, for a literal with more than 19 significant digits whose two
 * truncation bounds round differently, strtod. Every answer is the one strtod
 * gives, at a fraction of its cost.
 *
 * PRINT. sio_format_double writes a shortest-form decimal that reads back to
 * the same double (Grisu2: always round-trips; the shortest such string in
 * all but a fraction of a percent of cases, where it is one digit longer).
 *
 * The power tables are computed exactly with GMP on first use. A caller about
 * to convert on worker threads calls sio_numfmt_init() first, on the main
 * thread (the lazy initialisation is not itself thread-safe).
 */
#ifndef MATHILDA_SCIIO_NUMFMT_H
#define MATHILDA_SCIIO_NUMFMT_H

#include <stdint.h>

/* Build the power tables (idempotent; main thread). */
void sio_numfmt_init(void);

/* Parse a decimal floating-point literal starting at p (no leading blanks)
 * and ending at or before `end`: [+-] digits [. digits] [(e|E|d|D) [+-] digits],
 * or "inf" / "infinity" / "nan" in any case. Returns the first byte after the
 * literal, or NULL when there is none. */
const char* sio_parse_double(const char* p, const char* end, double* out);

/* Parse a signed decimal integer at p. NULL when there are no digits or the
 * value does not fit an int64. */
const char* sio_parse_int64(const char* p, const char* end, int64_t* out);

/* Shortest round-trip text of d ("1.5", "-2e-30", "0", "inf", "nan") into
 * buf, which must hold SIO_DOUBLE_BUFSZ bytes; NUL-terminated; returns the
 * length. */
#define SIO_DOUBLE_BUFSZ 32
int sio_format_double(double d, char* buf);

/* Decimal text of v into buf (>= 21 bytes), NUL-terminated; returns the length. */
int sio_format_int64(int64_t v, char* buf);

#endif
