---
source: src/context.c
---
**Algorithm.** `context_init` (`src/context.c`) publishes an empty `Association` with `publish_own`. `Needs["ctx`" -> "alias`"]` adds a key through `add_alias`, which updates the `Association` in place, or rebuilds it from its valid rules when the value is a list or malformed. While a qualified name is being resolved, `alias_rewrite` reads `$ContextAliases` defensively: it accepts an `Association` or a `List` of rules and skips entries that are not context strings. It rewrites the longest matching alias prefix, so `al`x` becomes `Pkg`x`.

**Data structures.** An ordinary OwnValue (an `Association` of string rules). The context code reads it directly through `own_value`.

**Complexity / limits.** Each qualified-name lookup is linear in the number of aliases. The value is user-assignable, and malformed entries are ignored rather than rejected.
