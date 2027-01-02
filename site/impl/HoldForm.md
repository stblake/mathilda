---
source: src/core.c
---
**Algorithm.** `HoldForm` has no C function. `core_init` in `src/core.c` gives it the attributes
`HoldAll` and `Protected`, so the evaluator leaves its arguments alone. `Evaluate` and
`Sequence` inside it behave as they do in `Hold`.

**Display.** The printers treat the wrapper as transparent: `HoldForm[expr]` is written as `expr`,
with parentheses where the surrounding expression needs them. This holds for the text output in
`src/print.c`, for the LaTeX writer, and for boxes, where `src/boxes.c` produces a `TagBox`
around the boxes of `expr` so that the wrapper can be read back. `FullForm` writes it out.

**Release.** `is_hold_head` in `src/core.c` lists `HoldForm` among the heads that `ReleaseHold`
strips. `N` does not go inside it.

**Complexity / limits.** No cost beyond that of an ordinary expression.
