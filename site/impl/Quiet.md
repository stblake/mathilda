---
source: src/message.c
---
**Algorithm.** `builtin_quiet` reads the second argument first. It accepts `All`, `None`, a message name `f::tag`, a name `General::tag` that stands for that tag under every head, the name of a message group as a string, or a list of these; anything else issues `Quiet::anmlist`. Then it pushes a frame with this specification on the stack of active `Quiet` frames (`quiet_push`), evaluates the held expression, and pops the frame. A `Throw` or `Abort` is passed on after the frame has been removed.

Every message goes through the function `mth_message_v`. It asks `quiet_cover_index` for a frame whose specification covers the message. If there is one the text is not printed.

`Check` and `Quiet` are nested by position: a silenced message is recorded only for the `Check` calls inside the frame that silenced it. So `Quiet[Check[...]]` detects the message, and `Check[Quiet[...]]` does not.

**Data structures.** A stack of frames, each with a pointer to its specification. `TimeConstrained` saves the height of the stack and restores it when a timeout leaves the region.

**Complexity / limits.** O(1) per call, plus a scan of the active frames for each message issued. Attributes: `HoldAll`, `Protected`.
