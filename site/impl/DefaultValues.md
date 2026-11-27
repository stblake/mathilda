---
source: src/core.c
---
**Algorithm.** `builtin_default_values` walks the DownValues of `Default` (`symtab_get_down_values(SYM_Default)`) and keeps the rules that `symtab_default_value_rule` identifies as belonging to the requested symbol, i.e. `Default[f]`, `Default[f, i]` and `Default[f, i, n]`. It builds a shallow view chain of those rules and passes it to `rules_to_list`, which produces the inert `HoldPattern[Default[f, ...]] :> v` listing. A non-symbol argument emits `DefaultValues::sym` through `values_sym_error`.

**Data structures.** Defaults are stored where the matcher reads them, as DownValues of `Default` keyed by the first argument; the listing uses temporary `Rule` structs copied by value and freed after the list is built.

**Complexity / limits.** O(number of `Default` rules in the system). Built-in defaults implemented in C (`Default[Plus]`) are not DownValues and so are not listed.
