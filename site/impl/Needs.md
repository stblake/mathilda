---
source: src/context.c
---
**Algorithm.** `builtin_needs` (`src/context.c`) parses the specification: a context string, or `"ctx`" -> "alias`"` or `-> None`. It validates the specification with `is_valid_context_name`, emitting `Needs::cxt`, `Needs::cxru` or `Needs::string` through `needs_msg`/`mth_message`. Unless `context_packages_contains(ctx)` reports the package as already loaded, it calls `readwrite_get` on the file, or on the context name resolved along `$Path`. The rule forms save and then restore `$ContextPath` around the load, which undoes the package's own `EndPackage` extension, and the alias form records the alias in `$ContextAliases`. If the context still does not exist afterwards, it emits `Needs::nocont` and returns `Get`'s value. Otherwise the plain form puts the context on `$ContextPath` with `path_prepend`, and the call returns `Null`.

**Data structures.** The `$Packages`, `$ContextPath` and `$ContextAliases` OwnValues, read and replaced through `own_value`/`publish_own`.

**Complexity / limits.** The cost of reading the package once, after which a call is a linear membership test on `$Packages`. Load-once is keyed on the context name, not the file, so a second `Needs` does not reload a changed or deleted file. Use `Get` to force a reload.
