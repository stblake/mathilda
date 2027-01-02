/* sciio_table.h -- what the two tabular text formats (CSV / TSV and XLSX)
 * share: text decoding to UTF-8, date and time cells, and selecting rows and
 * columns of a table by position or by name.
 */
#ifndef MATHILDA_SCIIO_TABLE_H
#define MATHILDA_SCIIO_TABLE_H

#include "sciio_internal.h"

/* ---------------------------------------------------------------- text */

/* Convert buf[0..*len) (malloc'd, ownership taken) to UTF-8 and return the
 * buffer that holds the result, *len updated, with a trailing NUL. `enc` is the
 * "CharacterEncoding" option value or NULL for automatic: a byte-order mark
 * decides, else valid UTF-8 is kept, else the bytes are ISO 8859-1. A
 * byte-order mark is dropped. NULL on failure: *nomem set (message given), or
 * an unknown encoding name (*badenc set, no message). */
char* sio_decode_text(char* buf, int64_t* len, const char* enc, bool* nomem, bool* badenc);

/* Append the UTF-8 form of code point cp at p; returns the bytes written (1-4). */
int sio_put_utf8(uint32_t cp, char* p);

/* ------------------------------------------------------- dates and times */

typedef enum { SIO_MOMENT_NONE = 0, SIO_MOMENT_DATE, SIO_MOMENT_DATETIME, SIO_MOMENT_TIME } SioMomentKind;

typedef struct {
    int year, month, day, hour, minute;
    double second;
    bool fractional;     /* a fraction of a second was written */
    bool utc;            /* a zone was written; the fields are converted to UTC */
} SioMoment;

/* Parse all of p[0..n) as ISO 8601: YYYY-MM-DD, that with a time after a blank
 * or a T (HH, HH:MM, HH:MM:SS, HH:MM:SS.fff, then an optional Z or +HH:MM), or a
 * time alone (HH:MM, HH:MM:SS). Calendar-checked. */
SioMomentKind sio_moment_parse(const char* p, size_t n, SioMoment* m);
/* DateObject[...] / TimeObject[...] of a parsed moment. */
Expr* sio_moment_expr(SioMomentKind k, const SioMoment* m);

/* Civil date of a day count from 1970-01-01, and back. */
void sio_civil_from_days(int64_t z, int* y, int* m, int* d);
int64_t sio_days_from_civil(int y, int m, int d);

/* ----------------------------------------------------- missing and selection */

/* What stands for a missing cell: Missing["NotAvailable"], or the value of the
 * option "MissingValues" when one was given. */
Expr* sio_missing_cell(const SioRequest* rq);

/* A copy of the part spec `spec` with every String replaced by the 1-based
 * position of that name in labels[0..n). NULL after Import::noelem when a name
 * is not there. */
Expr* sio_spec_by_name(const Expr* spec, char* const* labels, int64_t n);

/* Rows and columns of a table. rows[0..nrows) are Lists, possibly of different
 * lengths (at most ncols), borrowed; `header` (borrowed, may be NULL) is the
 * List of column names. args[0], args[1] are the row and column specs, either
 * absent meaning All; column names are looked up in labels[0..nlabels). A
 * selection that keeps the row axis and the column axis keeps the header row
 * on top; a single row or a single column is the data alone. Positions count
 * data rows. $Failed after a message for a bad spec. */
Expr* sio_table_select(Expr* const* rows, int64_t nrows, int64_t ncols, const Expr* header,
                       char* const* labels, int64_t nlabels,
                       Expr* const* args, size_t nargs, const SioRequest* rq);

/* The option "HeaderLines": n or {rows, columns}. Automatic (or absent) leaves
 * *set false. False after Import::optx. */
bool sio_header_lines(const SioRequest* rq, bool* set, bool* is_pair, int64_t* rows, int64_t* cols);

#endif
