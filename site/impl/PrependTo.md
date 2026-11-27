---
source: src/core.c
---
**Algorithm.** `builtin_prepend_to` shares `append_to_entry`/`append_to_impl` with `AppendTo`, with `prepend = true`. The same checks apply (`::rvalue`, `Set::wrsym`, `::normal`), a LinkedList grows at the front in place through `ds_append_to`, an association uses `assoc_add_rules` with prepend order, and every other value is rebuilt by `builtin_prepend` and assigned back with `inplace_assign_back` (with `pack_offer` for numeric lists).

**Data structures.** The variable's OwnValue; the new list is a fresh argument array whose elements are refcount-shared with the old one.

**Complexity / limits.** The in-place fast path is append-only, so a plain list costs O(n) per `PrependTo` and a loop of n prepends is O(n^2); a LinkedList is O(1).
