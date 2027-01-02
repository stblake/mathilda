---
source: src/attr.c
---
**What it is.** An attribute name. `string_to_attribute` in `src/attr.c` maps it to the flag
`ATTR_PROTECTED` in the symbol's `SymbolDef`. Nearly all builtin symbols receive it at startup,
from the table `builtin_attrs` or from the module that registers them.

**Where it is read.** The assignment code in `src/eval.c` tests the flag on the symbol that would
own the new rule and emits the `wrsym` message of the assignment function instead of storing the
rule. `Unset`, `Clear`, `ClearAll` and `Remove` in `src/core.c` make the same test.
`core_protect_one` and `core_unprotect_one` set and clear the flag. The evaluator also uses it as a hint: rules
of protected symbols rarely change, which helps caching.
