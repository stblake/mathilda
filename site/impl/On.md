---
source: src/message.c
---
**Algorithm.** `builtin_on` (`HoldAll`) shares `off_on_spec` with `Off` and calls `off_set` with `on = 1`. That removes the matching key from the switched-off set, swapping the last entry into the hole. `On[s::t]` removes `"s::t"`, `On[s]` removes `"s::*"`, a `List` recurses, and an unsupported spec is `On::mgre`. The result is `Null`.

**Data structures.** The same flat array of `"head::tag"` strings that `Off` fills.

**Complexity / limits.** O(k) for k switched-off keys. `On` undoes only the exact key that `Off` added. `On[f::m]` does not re-enable a message that `Off[f]` or `Off[General::m]` switched off, because those are separate keys, and `On[General::tag]` does not undo an `Off[s::tag]`. Turning on a message that was never off does nothing.
