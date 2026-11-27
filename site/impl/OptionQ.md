---
source: src/options_builtin.c
---
**Algorithm.** `builtin_optionq` calls the recursive `is_option_item`: `True` if the argument passes `is_option_rule` (a `Rule`/`RuleDelayed` with a symbol or string name), or is a `List` every element of which is itself an option item (so nested and empty lists qualify). Anything else is `False`. A wrong argument count goes through `builtin_arg_error`.

**Data structures.** No allocation beyond the result symbol; the walk reads the argument in place.

**Complexity / limits.** O(size of the argument), recursive in the list nesting depth.
