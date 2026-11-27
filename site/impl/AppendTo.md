---
source: src/core.c
---
**Algorithm.** `builtin_append_to` enters `append_to_entry`, which for a `Part` target freezes the indices once with `lvalue_freeze_parts` and then calls `append_to_impl`. That checks the target (a non-symbol atom or a symbol without OwnValues gives `::rvalue`, a `Protected` variable `Set::wrsym`), evaluates the current value, and picks a path: a LinkedList grows in place via `ds_append_to`; a SparseArray goes through `Append`; an association appends by key (`assoc_try_inplace_update` or `assoc_add_rules`); a value owned only by the variable (`symtab_value_exclusively_owned`) grows in place, a packed buffer through `ndstruct_append_inplace`; otherwise `builtin_append` builds the new list, `pack_offer` repacks numeric accumulators, and `inplace_assign_back` stores it.

**Data structures.** The variable's OwnValue `Expr`; packed rank-1 buffers grow with capacity doubling; string lists `realloc` their argument array.

**Complexity / limits.** Amortised O(1) per call on an exclusively owned packed or string list, O(n) bandwidth-bound per call on the copying path, O(1) on a LinkedList.
