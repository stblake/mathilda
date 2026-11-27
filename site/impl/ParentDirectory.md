---
source:
  - src/files.c
---
**Algorithm.** `builtin_parentdirectory` starts from the working directory (`cwd_dup`) when called with no arguments, or from `abs_existing` (`realpath`) of the given name, which must be an existing directory (`ParentDirectory::dirnex` otherwise). Each of the `n` steps (default 1) trims trailing separators and cuts at the last separator, keeping the separator of a root (`/` or a Windows `C:\`).

**Data structures.** One `malloc`'d canonical path, shortened in place.

**Complexity / limits.** One `realpath` call plus O(length × n). The root is its own parent, so a large `n` stops at the root. The result is canonical: symlinks in the input are resolved.
