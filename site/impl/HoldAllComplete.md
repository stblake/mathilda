---
source: src/attr.c
---
**What it is.** An attribute name. `string_to_attribute` in `src/attr.c` maps it to the flag
`ATTR_HOLDALLCOMPLETE`, which is a separate bit and not a combination of `HoldFirst` and
`HoldRest`. The builtin heads that carry it include `HoldComplete`, `Unevaluated`,
`InterpretationBox` and the notation functions.

**Where it is read.** `evaluate_step_core` in `src/eval.c` computes `hold_all_complete` from the
flag. If it is set, all arguments are copied unevaluated, `Evaluate[...]` is not forced, the
passes that splice `Sequence`, strip `Unevaluated` and flatten `Flat` calls are skipped, and
upvalues of the arguments are not tried. Builtin functions and downvalues of the head are
applied as usual, which is how such a head can do useful work.
