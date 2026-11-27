---
source:
  - src/message.c
  - src/dialog.c
---
**Algorithm.** `$MessageList` is an ordinary OwnValue that the message funnel maintains. `mth_message_list_reset` sets it to `{}`. `mth_session_set_line` (`src/dialog.c`) calls it at the start of every input line, which every front end goes through: REPL lines, pipe requests and notebook statements. `Dialog` calls it again for its own local copy. Each message that will actually be shown is appended by `message_list_append` as `HoldForm[MessageName[head, "tag"]]`. The append happens in the funnel after the `Off` check and after the `Quiet` cover test, so a message that is switched off or silenced is never listed. A message past its third printing in one calculation (`General::stop`) is still listed even though it is no longer printed.

**Data structures.** One `List` of `HoldForm[sym::tag]` values on the `$MessageList` symbol. An append rebuilds the list and stores it with `symtab_set_bookkeeping_value`, which does not bump the evaluation clock, so recording a message does not invalidate memoised fixed points.

**Complexity / limits.** An append is O(m) in the length of the current list, which stays small because it is reset at every input. A `-file` script is one input, so the list accumulates over the whole script. Being an ordinary variable, it can be scoped with `Block[{$MessageList = {}}, ...]`.
