---
source: src/context.c
---
**Algorithm.** `builtin_end` takes no argument and calls `context_end`, which removes the top frame of the context stack with `frame_pop`. The frame contains the context and the search path that were in force when it was opened, and both are restored. The name of the context that was current until then is returned as a string. Then `$Context` and `$ContextPath` are published again as values of these symbols. If the stack is empty, `End::noctx` is issued and `End[]` stays unevaluated.

**Data structures.** A linked stack of `CtxFrame` records, pushed by `Begin` and `BeginPackage`. Each holds the former context, a copy of the former search path, and the kind of the frame.

**Complexity / limits.** Linear in the length of the saved path. No symbol is removed or changed; only the way in which the parser resolves names from the next input on is different. An input is parsed completely before it is evaluated, so the change does not affect the line that contains `End[]`. Attributes: `Protected`.
