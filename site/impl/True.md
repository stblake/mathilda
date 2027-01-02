---
source:
  - src/attr.c
  - src/sym_names.c
  - src/boolean.c
  - src/match.c
---
**What it is.** `True` is an ordinary symbol with no value and no C handler. Its name is interned once as `SYM_True` in `sym_names.c`, so C code recognises it by comparing pointers and returns it with `expr_new_symbol(SYM_True)`.

**What reads it.** `builtin_and`, `builtin_or` and `builtin_not` in `boolean.c` fold it; `If`, `Which` and `TrueQ` in `cond.c` and the loops in `iter.c` test for it; the pattern matcher accepts a `/;` guard (`guard_all_true`) or a `?test` (`apply_pattern_test`) in `match.c` only when the result is exactly this symbol.

**Attributes.** The table in `attr.c` gives it `Protected`, and `attr_seed_locked` adds `Locked` at startup. An assignment to it issues `Set::wrsym`. A Boolean `NDArray` stores the value as a byte and shows it as this symbol.
