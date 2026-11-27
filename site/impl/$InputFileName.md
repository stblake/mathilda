---
source:
  - src/loadmodule.c
  - src/files.c
---
**Algorithm.** Not a builtin: a system variable. `files_init` sets it to `""`. Each file read (`Get`, a `-file` script, an internal module load) calls `mth_input_file_enter`, which saves the previous value, resolves the path with `realpath` (`_fullpath` on Windows; the name as given when that fails) and installs it. `mth_input_file_leave` restores the saved value when the read finishes.

**Data structures.** One string OwnValue, set through `input_file_set`. The save-and-restore pairs nest, so a `Get` inside a file sees its own path, and the outer file sees its path again afterwards.

**Complexity / limits.** Constant cost per file read (one `realpath`). It carries no attributes, so it is not Protected.
