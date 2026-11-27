---
source:
  - src/core.c
  - src/print.c
---
**Algorithm.** `core_init` registers `PrintTemporary` with the same C function as `Print`, `builtin_print` (`src/print.c`). It sets `g_print_output_form` and clears `g_apply_formats`, calls `print_standard` on each argument in turn, writes a newline and `fflush`es `stdout`. It returns `Null`.

**Data structures.** None beyond the argument trees. Output goes to `stdout`, or to whatever capture the pipe or `Block` redirection has installed.

**Complexity / limits.** Linear in the size of the printed output. Mathilda has no front end that can delete output, so the "temporary" text is permanent. User `Format` rules are not applied, as with `Print`.
