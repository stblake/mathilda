/* texttable.h -- whitespace-separated text for Import / ImportString: the
 * "Table" and "Words" formats, and the test ImportString applies to a string
 * whose format is not given. */
#ifndef MATHILDA_IO_TEXTTABLE_H
#define MATHILDA_IO_TEXTTABLE_H

#include "expr.h"
#include <stdbool.h>
#include <stddef.h>

/* All take text whose line ends are "\n" (files_crlf_normalize), NUL-terminated
 * at text[len], with U+0000 held as C0 80. The text is not changed. */

/* A list of rows, one per line, each the list of its fields: numbers as
 * numbers, everything else (and quoted fields) as strings. */
Expr* text_table(const char* text, size_t len);

/* The list of whitespace-separated words. */
Expr* text_words(const char* text, size_t len);

/* At least two adjacent non-blank lines, all with the same number of fields,
 * and nothing else but blank lines before and after them. */
bool text_is_tabular(const char* text, size_t len);

#endif
