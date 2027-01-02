---
source: src/replace.c
---
**Algorithm.** `builtin_replace_repeated` reads the limit from `Options[ReplaceRepeated]` and then from an explicit `MaxIterations` rule (`rr_max_iterations`), checks the rules with `reps_check`, and calls `apply_replace_repeated_nested`. A list whose first element is not a rule is taken as a list of rule sets: each set is run separately on the original expression and the results are collected in a list. Otherwise it is a fixed-point loop: one `ReplaceAll` pass (`apply_replace_all_nested`), evaluation of the result, and comparison with the previous expression by `expr_eq`. It ends when the two are equal.

A `Throw`, `Abort` or `Return` raised by a right-hand side is returned at once, so the rules are never applied to the sentinel itself. When the limit is used up, `ReplaceRepeated::rrlim` is issued and the last expression is the result.

**Data structures.** Only the current and the next expression are kept. Rules prepared with `Dispatch` are unwrapped once, before the loop.

**Complexity / limits.** Each pass walks the whole expression. There is no detection of cycles: `{a -> b, b -> a}` runs until the limit. Attributes: `Protected`.
