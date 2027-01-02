---
source: src/loadmodule.c
---
**What it is.** A `Protected` variable holding a string, set once in `loadmodule_init`.

**How the value is found.** `lm_exe_dir` asks the operating system for the path of the running
executable and keeps its directory part. `loadmodule_init` strips trailing separators, except
for a lone `/`, and stores the rest. If the path of the executable cannot be found, the
variable is left without a value but is still `Protected`.

**Who reads it.** Nothing reads the symbol itself. The same C function, `lm_exe_dir`, is used
when the module loader looks for `src/internal` beside the program or in
`../share/mathilda/internal`, which is why a Mathilda binary finds its library files from any
working directory.
