---
source: src/purefunc.c
---
**What it is.** `Slot[n]` is a placeholder. `#` is read as `Slot[1]`, `#n` as `Slot[n]` and `#name` as `Slot["name"]`. On its own it stays unevaluated.

**What reads it.** `apply_pure_function` in `purefunc.c` calls `substitute_slots` on the body when a pure function is applied. The worker `slots_rec` copies the body and replaces

- `Slot[n]` by the n-th argument;
- `Slot[0]` by the function itself;
- `Slot["key"]` by the value with that key, if the first argument is an association.

A slot without an argument issues `Function::slotn` and stays. The worker does not enter a nested `Function` that uses slots too, because its slots are its own. It does enter one with named parameters. Parts of the body without slots are shared and not copied.

**Limits.** The body is not evaluated during the substitution. Attributes: `NHoldAll`, `Protected`.
