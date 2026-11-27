---
source:
  - src/files.c
---
**Algorithm.** `builtin_absolutefilename` decodes its argument with `file_arg_path` (a `String` or `File["s"]`, with a leading `~` expanded) and canonicalises it with `abs_existing`, which is `realpath` (`_fullpath` on Windows). A path that does not exist emits `AbsoluteFileName::fdnfnd` and returns `$Failed`; a non-file argument emits `AbsoluteFileName::badfile` and stays unevaluated.

**Data structures.** No state: one temporary string from `file_arg_path` and the `malloc`'d result of `realpath`, both freed before return.

**Complexity / limits.** One `realpath` system call; cost is proportional to the path depth. Only existing paths can be made absolute, and symbolic links and `..` are resolved, so the result can differ textually from the input even for an absolute path.
