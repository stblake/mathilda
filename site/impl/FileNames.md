---
source:
  - src/files.c
---
**Algorithm.** `builtin_filenames` reads the `IgnoreCase` option (default `Automatic`: case-insensitive on macOS and Windows) from `Options[FileNames]` and any trailing rule, then the directory list and depth (`Infinity` or a bignum is unlimited; `0` lists the working directory with bare names). For each form, `fn_search_form` moves any directory part of a string form onto the directories and compiles the rest with `regex_rules_build_opts` (anchored, with string-pattern wildcards). `fn_walk` lists each directory with `opendir`/`readdir`, keeps entries whose name matches, and recurses into subdirectories while depth allows.

**Data structures.** Matches collect in an `FnList` (a growable `Expr**`). At the end they are sorted with `qsort` on `expr_compare` and duplicates from overlapping forms are dropped.

**Complexity / limits.** O(entries visited × forms), plus an O(m log m) sort of the m matches. Subdirectories are detected with `lstat`, so symlinked directories are listed but not followed (no cycles). A directory that cannot be opened contributes nothing.
