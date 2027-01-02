---
source: src/match.c
---
**What it is.** `Pattern[name, patt]` is a pattern object without a C handler. The parser builds it from `x_`, `x__`, `x___` and `x : patt`. The attribute `HoldFirst` protects the name from being replaced by a value of the symbol.

**What reads it.** `match_internal_impl` in `match.c` binds the name to the expression in the `MatchEnv` of the current match, and then matches `patt`. If the name already has a binding, the new expression must be equal to it (`expr_eq`); otherwise this way of matching fails. Bindings made on a path that fails are undone. For a pattern that takes several arguments the name is bound to a `Sequence` of them.

After a match `replace_bindings` inserts the values into the right-hand side of the rule. Names of inner scoping constructs such as `Module` and `Function` are respected.

**Limits.** Repeated names cost one comparison of expressions for each attempt. Attributes: `HoldFirst`, `Protected`.
