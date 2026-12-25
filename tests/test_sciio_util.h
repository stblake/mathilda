/* test_sciio_util.h -- shared checks for the scientific I/O suite
 * (tests/test_sciio.c and the per-format sections it includes).
 *
 * Every check evaluates Mathilda source text, so the suite exercises Import /
 * Export exactly as a user does. Scratch files live in a per-process
 * directory under the system temporary directory (SCIIO_DIR), created by
 * sciio_test_setup() and removed by sciio_test_teardown().
 */
#ifndef MATHILDA_TEST_SCIIO_UTIL_H
#define MATHILDA_TEST_SCIIO_UTIL_H

#include "eval.h"
#include "parse.h"
#include "expr.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "ndarray.h"
#include "test_utils.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Directory for scratch files, with a trailing '/'. */
extern char SCIIO_DIR[512];

/* Evaluate `input` (after substituting every "$D" with SCIIO_DIR) and return
 * the result (caller frees). */
Expr* sciio_eval(const char* input);

/* `input` evaluates to True. */
#define SCIIO_TRUE(input) sciio_check_true(input, __FILE__, __LINE__)
/* `input` evaluates to something whose InputForm is `want`. */
#define SCIIO_IS(input, want) sciio_check_is(input, want, __FILE__, __LINE__)

void sciio_check_true(const char* input, const char* file, int line);
void sciio_check_is(const char* input, const char* want, const char* file, int line);

/* Count of checks run / failed (the suite exits nonzero when any failed). */
extern int sciio_checks, sciio_failures;

#endif
