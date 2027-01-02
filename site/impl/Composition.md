---
source: src/core.c
---
**Algorithm.** Two parts of the system work together.

`builtin_composition` calls `composition_simplify`, which removes `Identity` and cancels adjacent pairs
of `f` and `InverseFunction[f]` in either order, repeating until no pair is left. No arguments give
`Identity`, and one argument gives the function itself. If nothing changes, the composition stays
as it is, since it is a normal form.

The application `Composition[f1, ..., fn][args]` is handled in `evaluate_step_core` in `src/eval.c`, which
builds `f1[f2[... fn[args]]]` and lets the evaluator continue. Only the innermost function receives
several arguments.

**Attributes.** `Flat`, `OneIdentity` and `Protected`. The attribute `Flat` merges nested compositions.

**Complexity / limits.** Linear in the number of functions, except that cancelling many pairs rescans the
list after each one. Inverses are recognised only in the form `InverseFunction[f]`.
