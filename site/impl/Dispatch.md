---
source: src/replace.c
---
**Algorithm.** `builtin_dispatch` only normalises: `Dispatch[Dispatch[r]]` to `Dispatch[r]`, a single rule to `Dispatch[{rule}]`, and leaves anything else alone. The work happens in the replacement engine: `dispatch_unwrap` marks a rule set as indexed, and `ReplaceAll`/`ReplaceRepeated` then build a `RuleIndex` with `rule_index_build`. Each rule is classified `RK_ATOM` (a literal atom), `RK_LIT` (a pattern-free compound left-hand side, keyed by the whole expression via `expr_hash`/`expr_eq`), `RK_HEAD` (a literal symbol head) or `RK_WILD` (pattern constructs, Flat/Orderless or Optional cases). At each node `do_replace_all_idx` merges the node's bucket candidates with the wild rules in original rule order, so the first match equals what the linear scan would find.

**Data structures.** An open-addressing hash table of `RuleBucket`s (power-of-two capacity), each holding ascending rule indices, plus a separate ascending array of wild-rule indices. The index is rebuilt per replacement call.

**Complexity / limits.** Replacement drops from O(nodes x rules) to roughly O(nodes x (bucket + wild)) for literal-heavy tables. `Replace`, `ReplaceList` and `ReplaceAt` accept a table but scan its rules linearly.
