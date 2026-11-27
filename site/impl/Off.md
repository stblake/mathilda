---
source: src/message.c
---
**Algorithm.** `builtin_off` (`HoldAll`) walks its arguments with `off_on_spec`. A message name `s::t` adds the key `"s::t"` to the switched-off set (`off_set`). A bare symbol `s` adds `"s::*"`, which switches off every message of `s`. A `List` recurses into its elements. Anything else, such as a message-group string, is `Off::mgre`. The result is `Null`. The message funnel consults the set with `mth_msg_is_off`, which tries `head::tag`, then `General::tag`, then `head::*`. A match returns before the message is printed, noted for `Check`, or appended to `$MessageList`, so for the rest of the session the message behaves as if it were never generated.

**Data structures.** A flat, growable array of `"head::tag"` C strings. It is usually empty, and the funnel skips the scan entirely when it is.

**Complexity / limits.** The check is O(k) string comparisons for k switched-off keys, and nothing at all when k is 0. The setting is session-wide, unlike `Quiet`, which covers one evaluation. `Off[General::tag]` covers `tag` under every head. Message groups (``"Global`*"``, named groups) are not supported. `Off[General::stop]` also lifts the three-printings-per-calculation limit.
