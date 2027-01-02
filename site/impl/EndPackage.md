---
source: src/context.c
---
**Algorithm.** `builtin_end_package` takes no argument and calls `context_end_package`. This function looks for the innermost frame that was opened by `BeginPackage`. If there is none, `EndPackage::noctx` is issued and the call stays unevaluated. Frames above it, which come from a `Begin` without an `End`, are removed first. Then the package frame is removed with `frame_pop`, which restores the former context and search path. Finally the context of the package is put at the front of the restored path, unless it is already there, and `$Context` and `$ContextPath` are published again. The result is `Null`, not the name of the context as for `End`.

**Data structures.** The linked stack of `CtxFrame` records that `Begin` and `BeginPackage` push. The field for the kind of a frame tells packages from plain contexts.

**Complexity / limits.** Linear in the length of the search path and in the number of open frames. No symbols are copied or exported: a public symbol is found afterwards because its context is on the path. Attributes: `Protected`.
