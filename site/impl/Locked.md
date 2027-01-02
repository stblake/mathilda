---
source: src/attr.c
---
**What it is.** An attribute name that `string_to_attribute` maps to the flag `ATTR_LOCKED`.

**Where it is read.** `attr_refuse_locked` in `src/attr.c` is called by `SetAttributes`,
`ClearAttributes` and the assignment to `Attributes[s]`; it emits `Attributes::locked` and the
change is dropped. In `src/core.c`, `core_protect_refuse_locked` does the same for `Protect` and
`Unprotect`, `core_clear_all_one` for `ClearAll` and `core_remove_one` for `Remove`. `Block`
checks the flag in `src/modular.c` before it gives a symbol a local value.

**Builtin symbols.** `attr_seed_locked` runs at the end of startup and locks a fixed list, among
them `True`, `False`, `I`, `List`, `Symbol`, `Remove`, `Locked` and `$Version`.
