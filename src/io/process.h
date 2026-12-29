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

/* Register Run, RunProcess and the option names. Called from core_init(). */
void process_init(void);

#endif /* MATHILDA_IO_PROCESS_H */
