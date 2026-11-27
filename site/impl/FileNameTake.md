---
source:
  - src/files.c
---
**Algorithm.** `builtin_filenametake` splits the name with `fnt_split` (a leading separator becomes a root component `""`; empty components and trailing separators are dropped), resolves the spec into a component range, and rejoins it with `fnt_join`. A spec of `n` / `-n` takes the first / last n; `{k}` takes the k-th (negative from the end); `{m, k}` takes m through k; no spec takes the last component. Indices outside the name select nothing.

**Data structures.** A transient `char**` component array, freed by `fnt_free`, and one joined string.

**Complexity / limits.** O(length of the name). Purely textual: no filesystem access. Any other spec emits `FileNameTake::seqso` and the call stays unevaluated.
