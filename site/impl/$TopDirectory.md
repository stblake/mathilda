---
source: src/loadmodule.c
---
**What it is.** A `Protected` variable holding a string. `loadmodule_init` computes one
directory with `mathilda_installation_directory` and stores the same string under both
`$InstallationDirectory` and `$TopDirectory`.

**How the value is found.** The function looks up which directory actually serves the
bootstrap files (`src/internal/...` in a source tree, `share/mathilda/internal/...` in an
installed copy) and strips that known suffix. What is left is the top of the tree the running
program uses, so the value agrees with the files that were loaded. If no such directory is
found, neither variable gets a value.

**Who reads it.** No C code reads the symbol. It is set once and does not follow
`SetDirectory`.
