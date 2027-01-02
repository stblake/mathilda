---
source: src/match.c
---
**What it is.** `Condition[patt, test]`, written `patt /; test`, is a pattern object without a C handler. The attribute `HoldRest` keeps the test from being evaluated before there are values for the names in it.

**What reads it.** The matcher in `match.c` matches `patt` and runs the test as part of the continuation of the match. `eval_guard_true` inserts the current bindings into the test, evaluates it, and accepts only the symbol `True`. If the test fails the matcher goes back and looks for another assignment of the names, for example another division of a sequence. Nested conditions are tested from the inside out.

A condition on the right-hand side of a definition, also one at the end of `Module`, `With` or `Block`, is found when the rule is applied. If it fails, the rule counts as not matching and the next one is tried.

**Limits.** The test can be evaluated many times for one match, so it should be cheap and have no side effects. Attributes: `HoldRest`, `Protected`.
