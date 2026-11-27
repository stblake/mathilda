---
source: src/options_builtin.c
---
**Algorithm.** `builtin_filterrules` flattens the first argument with `fr_collect`, which walks nested lists and gathers every `Rule`/`RuleDelayed` (any other element emits `FilterRules::rep` through `mth_message` and declines). Each rule's left-hand side is tested against the spec by `fr_spec_match`: a symbol or string compares by name with `opt_name_eq` (context-insensitive, so `Foo` selects `"Foo"`), a list is an `Or` over its members, a rule contributes its own left-hand side (so `Options[f]` filters by f's option names), `Except[c]` and `Except[c, p]` negate, and anything else is a pattern run through `match` with a fresh `MatchEnv`. Matching rules are copied, in order, into the result list.

**Data structures.** A borrowed `Expr**` array of the collected rules (grown by doubling), plus an output array of copies (refcount bumps via `expr_copy`) wrapped by `list_from`.

**Complexity / limits.** O(r x s) for r rules and a spec of s alternatives, plus the matcher's cost for a pattern spec. Duplicates are never merged; no option-name validation is done.
