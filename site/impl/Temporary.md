---
source:
  - src/attr.c
  - src/symtab.c
  - src/modular.c
---
**What it is.** The name of an attribute, stored as the bit `ATTR_TEMPORARY` in the attribute word of a symbol. The table in `attr.c` translates between the bit and the symbol `Temporary` for `Attributes`, `SetAttributes` and `ClearAttributes`.

**Who sets it.** `Module` in `modular.c` registers each of its variables with `symtab_temp_begin`, and `Unique` gives the bit to the symbols it creates.

**What reads it.** The symbol table. When a `Module` ends, `symtab_temp_release` tries to remove its variables (`temp_try_reclaim`). The number of references to the symbol is compared with the references from its own definitions. If there are no others, the definitions and the name are freed. If there are others, the symbol is kept, and a later pass (`temp_sweep_pass`) looks at it again.

**Without the bit.** The symbol stays until `Remove` is used.
