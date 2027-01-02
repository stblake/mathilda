---
source: src/core.c
---
**Algorithm.** The work is done by the evaluator. While `evaluate_step_core` in `src/eval.c`
collects the arguments of a call, each argument that the hold attributes protect is checked for
the head `Evaluate`. If it is found, and the function does not have `HoldAllComplete`, the
content is evaluated and the wrapper dropped. With zero or several arguments each one is
evaluated and the results are wrapped in `Sequence`, which the next pass splices into the
argument list.

In a position that is not held, `Evaluate[expr]` is an ordinary function call.
`builtin_evaluate` in `src/core.c` then returns its argument, which has already been evaluated,
or a `Sequence` of several.

**Complexity / limits.** One head comparison per held argument, besides the evaluation itself.
Nested occurrences such as `Hold[f[Evaluate[x]]]` are not searched for. Attribute: `Protected`.
