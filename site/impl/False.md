---
source:
  - src/attr.c
  - src/sym_names.c
---
**What it is.** `False` is an ordinary symbol with no value and no C handler. Its name is interned once as `SYM_False` in `sym_names.c`, so C code recognises it by comparing pointers and returns it with `expr_new_symbol(SYM_False)`.

**What reads it.** `And` and `Or` in `boolean.c` fold it, and `And` stops there without evaluating the rest. `If` in `cond.c` takes its second branch only for this symbol; for an undecided condition it stays unevaluated. `While` and `For` in `iter.c`, `TrueQ`, and the guards of the pattern matcher do not look for `False`: for them everything that is not `True` is a failure.

**Attributes.** The table in `attr.c` gives it `Protected`, and `attr_seed_locked` adds `Locked` at startup. An assignment to it issues `Set::wrsym`. A Boolean `NDArray` stores the value as a byte and shows it as this symbol.
