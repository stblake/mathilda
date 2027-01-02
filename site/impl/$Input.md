---
source: src/loadmodule.c
---
**What it is.** An ordinary variable whose value is a string. It starts as `""`.

**How it is set.** `readwrite_get`, the body of `Get`, calls
`mathilda_run_file_as(path, spec, ...)` with the name as the caller wrote it. That function
calls `mth_input_file_enter_as`, which saves the current values of `$InputFileName`,
``System`Private`$InputFileName`` and `$Input`, and stores the absolute path in the first two
and the given name in `$Input`. When the file ends, or an abort or `Throw` stops it,
`mth_input_file_leave` puts the three saved values back. Nested reads therefore restore the
name of the outer file.

**Limits.** Readers that have no name to give, such as the script runner in `src/repl.c` and the
loader of library modules, pass `NULL`, and then `$Input` is not changed. Binary MX files are decoded
without setting any of the three.
