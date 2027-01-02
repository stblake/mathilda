---
source: src/logic.c
---
**Algorithm.** `builtin_satisfiableq` is an exhaustive search through the truth table, not a clause-based solver. It reads the variables, either from the second argument or with `collect_vars`, and calls `bp_table`. The table is computed 64 rows at a time: each variable is a 64-bit word that holds its value in 64 assignments, and `bp_eval` walks the expression once per block and combines the words with bitwise operations. `visit_any_true` stops at the first block with a row that is true.

The rows are visited with all variables `True` first and the last variable changing fastest. If the expression contains a part that is not one of the named variables, `bp_eval` reports it and the answer is `False`.

**Data structures.** One 64-bit word per variable, and the list of variables, which is searched linearly with `expr_eq`.

**Complexity / limits.** At most 2^n/64 walks of the expression for n variables, and n is limited to 28. An expression that cannot be satisfied needs all of them. Attributes: `Protected`.
