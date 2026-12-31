/*
 * process.h -- external programs: Run and RunProcess.
 *
 *   Run["command"]            the shell runs command; its raw exit status.
 *   RunProcess[cmd, prop, in] a program started directly, without a shell; its
 *                             exit code, standard output and standard error.
 *
 * Semantics, messages and the documented differences from the reference are in
 * docs/spec/builtins/file-io.md; the implementation notes are in process.c.
 */
#ifndef MATHILDA_IO_PROCESS_H
#define MATHILDA_IO_PROCESS_H

#include "expr.h"
#include <stdbool.h>

Expr* builtin_run(Expr* res);
Expr* builtin_runprocess(Expr* res);

/* The kernel's own standard input carries a protocol (the front-end pipe mode):
 * commands started by Run read an empty input instead of swallowing it. */
void process_set_private_stdin(bool is_private);

/* Run a program found on the PATH, without a shell, with an empty standard
 * input and its output discarded, and wait for it: argv[0] is the name, the
 * vector ends with NULL. PROCESS_EXITED sets *code. A Ctrl-C or a passed
 * TimeConstrained deadline kills the program and gives PROCESS_ABORTED; the
 * evaluator's next poll raises the abort. No message is given.
 * Native Windows: the program is run by its full path, looked up in the
 * system directory and then the absolute PATH entries only (never the current
 * directory); no argument may contain a double quote or end in a backslash. */
typedef enum { PROCESS_EXITED, PROCESS_NOT_STARTED, PROCESS_ABORTED } ProcessOutcome;
ProcessOutcome process_run(const char* const* argv, int* code);

/* Register Run, RunProcess and the option names. Called from core_init(). */
void process_init(void);

#endif /* MATHILDA_IO_PROCESS_H */
