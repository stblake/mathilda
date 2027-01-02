---
source: src/attr.c
---
**Algorithm.** `HoldComplete` has no C function. The table `builtin_attrs` in `src/attr.c` gives
it the attributes `HoldAllComplete` and `Protected`, and the evaluator does the rest. In
`evaluate_step_core` in `src/eval.c` the flag `hold_all_complete` has these effects:

- every argument is copied without evaluation, including `Evaluate[...]`;
- `Sequence[...]` is not spliced;
- the wrapper `Unevaluated` is not removed;
- upvalues attached to symbols in the arguments are not looked up.

`is_hold_head` in `src/core.c` lists it among the wrappers that `ReleaseHold` removes.
`MakeExpression` returns its result inside `HoldComplete`.

**Complexity / limits.** Constant time beyond the walk over the argument list; the arguments
are shared, not copied deeply.
