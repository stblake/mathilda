---
source:
  - src/match.c
  - src/attr.c
---
**What it is.** `HoldPattern` is a wrapper without a C handler. The attribute table in `attr.c` gives it `HoldAll` and `Protected`; the first is all that is needed to keep the argument unevaluated.

**What reads it.** The matcher in `match.c` ignores the wrapper: a pattern `HoldPattern[p]` is matched as `p`. In an argument list `match_args_internal` removes the wrappers before it determines how many arguments each pattern can take, so a sequence such as `HoldPattern[__]` still matches several arguments.

`DownValues`, `OwnValues` and the related functions wrap the left-hand sides they return in `HoldPattern`, so that the rules can be looked at without being applied. An assignment to `DownValues[f]` accepts rules in this form. `ReleaseHold` treats it like `Hold`.

**Limits.** It is transparent only as part of a pattern. In the expression that is being matched it is an ordinary head. Attributes: `HoldAll`, `Protected`.
