---
source: src/context.c
---
**Algorithm.** `context_init` publishes the initial list `{"Mathilda`", "System`", "Global`"}`. `BeginPackage` (except for internal kernel packages) records each package context with `packages_prepend`, which uses `prepend_unique` to move the context to the front or insert it there. `context_packages_contains` checks a context with `list_has_string`, extended by the kernel-context table. `Needs` uses that check to load each package once.

**Data structures.** An ordinary OwnValue holding a `List` of context strings, newest first.

**Complexity / limits.** Membership is linear in the number of loaded packages. The list holds names only: assigning to it changes what `Needs` considers loaded, but it does not unload anything.
