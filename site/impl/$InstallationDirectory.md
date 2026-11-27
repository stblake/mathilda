---
source:
  - src/loadmodule.c
---
**Algorithm.** Not a builtin: a Protected system variable set in `loadmodule_init` from `mathilda_installation_directory`. That function asks `mathilda_resolve_internal` which base serves the bootstrap `init.m` and strips the known suffix `src/internal/`, `share/mathilda/internal/` or `internal/` from it; with nothing resolvable it uses the executable's directory (`lm_exe_dir`). The result is canonicalised with `realpath` and trailing separators removed.

**Data structures.** One string OwnValue. `realpath` is called with a `NULL` buffer so the library allocates the result (a fixed buffer smaller than glibc's `PATH_MAX` crashed fortified builds, issue #129).

**Complexity / limits.** Computed once at startup; it always names the tree the running process loaded its bootstrap files from, whatever the working directory. Left unset when nothing resolves.
