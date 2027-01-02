---
source: src/core.c
---
**Algorithm.** `builtin_right_composition` shares the function `composition_simplify` with `Composition`:
`Identity` is removed, adjacent pairs of `f` and `InverseFunction[f]` cancel until none is left, no
arguments give `Identity`, and one argument gives the function itself.

The application is handled in `evaluate_step_core` in `src/eval.c`, in the same branch as for
`Composition`. The functions are taken from the front of the list instead of the back: the first one
receives all the arguments, and each following one receives the previous result.

**Attributes.** `Flat`, `OneIdentity` and `Protected`.

**Complexity / limits.** Linear in the number of functions. The operator `/*` binds less tightly than `@*`, so
`f @* g /* h` applies `f @* g` first and then `h`. A mixture of the two heads is not rewritten into one.
