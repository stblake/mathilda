---
source: src/logic.c
---
**Algorithm.** `builtin_tautologyq` reads the variables, either from the second argument or with `collect_vars`, and runs through the truth table with `bp_table`. The table is computed 64 rows at a time: each variable is a 64-bit word that holds its value in 64 assignments, and `bp_eval` walks the expression once per block and combines the words with bitwise and, or, exclusive or and complement. `visit_all_true` stops at the first block that contains a row with the value false.

If the expression contains a part that is neither a connective nor a truth value nor one of the named variables, `bp_eval` reports it and the answer is `False`.

**Data structures.** One 64-bit word per variable, and the list of variables, which is searched linearly with `expr_eq`.

**Complexity / limits.** At most 2^n/64 walks of the expression for n variables, and n is limited to 28. A tautology needs all of them, a counterexample usually shows early. No logical simplification is tried first. Attributes: `Protected`.
