---
source:
  - src/readwrite.c
---
**Algorithm.** Not a builtin: an ordinary assignable variable. `readwrite_init` sets its OwnValue to `{"."}`. When `Get` (and so `Needs`) is given a relative file name that does not open as given, or a context name such as ``"A`B`"``, `readwrite_resolve` calls `rw_search_path`, which tries `<dir>/<name>` for each string entry of `$Path` in order and takes the first readable candidate.

**Data structures.** A `List` of strings held as the OwnValue of `SYM_DollarPath`. Each candidate is built with `rw_join`. A context name is turned into a stem (`A/B`) and tried with the suffixes `.m`, `.wl`, `/init.m`, `/init.wl`, `/Kernel/init.m` and `/Kernel/init.wl`.

**Complexity / limits.** One readability probe per directory per suffix, so a lookup is O(entries × suffixes). Empty strings and non-string entries are skipped; a `$Path` that is not a `List` searches only `"."`. An absolute name never consults `$Path`.
