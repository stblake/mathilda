---
source: src/attr.c
---
**Algorithm.** `Hold` has no C function. The table `builtin_attrs` in `src/attr.c` gives it the
attributes `HoldAll` and `Protected`, and that is the whole implementation. When
`evaluate_step_core` in `src/eval.c` meets `Hold[...]`, it reads the attribute and copies the
arguments instead of evaluating them. With no function and no rule to apply, the expression is
unchanged and evaluation stops.

Two things still happen to a held argument: `Evaluate[expr]` at the top of an argument is
evaluated, and a `Sequence[...]` is spliced into the argument list. `HoldAllComplete`, the
attribute of `HoldComplete`, switches off both.

**Structural functions.** `Part`, `Length`, `Map`, `ReplaceAll` and others treat `Hold[...]` like
any other expression. The contents stay unevaluated because the result has the head `Hold`
again.

**Complexity / limits.** Arguments are shared by reference, so holding costs nothing that
depends on their size.
