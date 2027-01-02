---
source: src/iter.c
---
**Algorithm.** `builtin_do` calls `do_core`. Several iterators are turned into nested single loops; the inner ones are marked as internal, so that `Break` and `Return` leave all of them. One iterator is parsed into an `IterSpec`: a count, a range or a list. Anything that cannot be used as an iterator issues `Do::iterb`. For a symbolic range such as `{i, a, a + 2}` the list of values is formed first.

Three shortcuts are tried for suitable bodies: `numloop_do_count` and `numloop_do_range` run simple numeric updates on machine numbers, and `autocompile_run_closed_stmt` runs the whole loop as compiled code. They decline whenever the result could differ.

The general loop saves the value of the loop variable, assigns each new value, and evaluates the held body. The next value of an exact range is computed with `Plus`, so it stays exact. After each pass `iter_flow_classify` looks at the result: `Break` ends the loop, `Continue` has already skipped the rest of the body, `Return` supplies the value, and `Throw` or `Abort` is passed on after the variable has been restored.

**Data structures.** One `IterSpec` and the saved OwnValue of the variable.

**Complexity / limits.** One evaluation of the body per pass, and constant memory. Attributes: `HoldAll`, `Protected`.
