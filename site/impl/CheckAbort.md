---
source: src/funcprog.c
---
**Algorithm.** `builtin_checkabort` first reads an optional `PropagateAborts -> True | False | Automatic` (the default is `Automatic`, stored as `Options[CheckAbort]` by `abort_init`). It saves and clears any enclosing AbortProtect state, so its body runs unprotected, and evaluates `expr`. An abort counts as caught when the result is the in-flight `Abort[]` sentinel, when the sticky interrupt flag is still raised (an abort a callee swallowed), or when `cf_poll` reports a tripped `TimeConstrained`/`MemoryConstrained` frame. On a catch, it consumes the sentinel (`eval_unwind_consumed`), clears the interrupt flag and the constraint trip, and evaluates `failexpr` under AbortProtect. `True` then re-raises the abort, and `False` absorbs it. `Automatic` re-raises only a constraint's abort (`cf_restore_trip` hands it back to its owner) and absorbs `Abort[]` and Ctrl-C. An absorbed timeout is spent (`tc_frame_spent`) and never fires again.

**Data structures.** Locals that save the protection depth, the pending flag and the caught trip index. The constraint frames live in `src/memacct.c`.

**Complexity / limits.** O(1) beyond evaluating the two arguments. A `Throw` passes through unchanged. An abort raised inside `failexpr` waits until `failexpr` ends and then propagates. `HoldAll`, `Protected`.
