---
source:
  - src/core.c
  - src/dialog.c
  - src/repl.c
---
**Algorithm.** The parser reads `%` as `Out[-1]`, `%%…%` (k times) as `Out[-k]` and `%n` as `Out[n]`. `builtin_out` (`src/core.c`) treats `Out[]` as `Out[-1]`. A negative argument is converted to `$Line + n`, and the result is looked up with `apply_down_values` on `Out[n]`. A missing line, or a non-integer argument, returns `NULL` and the call stays unevaluated. The values are written by `mth_session_store_out` (`src/dialog.c`), which the interactive REPL and notebook-cell requests (`"cell": true`, `src/repl.c`) call for every statement. That includes one suppressed by `;` or evaluating to `Null`, with `out_value_unwrapped` stripping display wrappers.

**Data structures.** One DownValue `Out[n] -> value` per line on the `Out` symbol, and the `$Line` OwnValue set by `mth_session_set_line`.

**Complexity / limits.** A lookup scans the `Out` DownValues. Every stored result stays alive for the session. That is why batch runs (`-file` scripts and plain NDJSON requests) deliberately keep no history: a sweep would otherwise hold every large result. In those modes `$Line` is unset, so `%` and `Out[n]` stay symbolic. Attributes: `Listable`, `NHoldFirst`, `Protected`.
