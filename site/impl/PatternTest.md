---
source: src/match.c
---
**What it is.** `PatternTest[p, test]`, written `p?test`, is a pattern object without a C handler. The attribute `HoldRest` keeps the test function as it was written.

**What reads it.** `match_internal_impl` in `match.c` matches `p` first. Only if that succeeds, `apply_pattern_test` builds `test[expression]`, evaluates it, and accepts only the symbol `True`; then the match continues with the rest of the pattern. If `p` stands for a sequence, `match_args_internal` applies the test to each element of the run, and a run stops being possible at the first element that fails.

For common tests such as `IntegerQ` or `NumberQ` the call is an ordinary evaluation as well, so a user definition or a pure function can be used in the same way.

**Limits.** One evaluation per candidate. During backtracking the same element may be tested more than once, so the test should have no side effects. Attributes: `HoldRest`, `Protected`.
