---
source: src/eval.c
---
**Algorithm.** `Unevaluated` has no C function. The table in `src/attr.c` gives it the attributes
`HoldAllComplete` and `Protected`, so it does not evaluate its own argument. The rest is a pass in
`evaluate_step_core` in `src/eval.c`, which runs after the arguments have been evaluated and
`Sequence` objects spliced. Every argument of the form `Unevaluated[expr]` in a position that was
not held is replaced by `expr`. Then the builtin function or the rules of the head are applied.

The evaluator records which arguments it stripped. If no definition of the head applies, the
wrapper is put back, so that the call is displayed as it was written.

Wrappers in held positions are remembered by address and left alone. Under `HoldAllComplete` the
pass is skipped.

**Complexity / limits.** One head comparison per argument. Only a wrapper that is a whole argument
counts.
