---
source: src/context.c
---
**Algorithm.** `builtin_begin_package` checks that the first argument is a string and reads the optional list of needed contexts, then calls `context_begin_package`. The name must be absolute, not beginning with a backquote, and must end in one; otherwise `BeginPackage::cxt` is issued and the call stays unevaluated. The function

1. pushes a frame of the kind `FRAME_PACKAGE` with the current context and a copy of the search path;
2. makes the new context the current one;
3. replaces the search path by the new context, the needed contexts without repetitions, and ``System` ``;
4. adds the context to `$Packages`.

`$Context` and `$ContextPath` are then published again as values of these symbols. The result is `Null`.

**Data structures.** A linked stack of `CtxFrame` records, which `Begin`, `End` and `EndPackage` use as well. Contexts are plain strings; the parser asks this module to which context a new name belongs.

**Complexity / limits.** Linear in the length of the search path. Files are not loaded: a needed context is only put on the path, and `Needs` or `Get` has to read the package. Attributes: `Protected`.
