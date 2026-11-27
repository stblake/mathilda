---
source:
  - src/funcprog.c
  - src/core.c
  - src/eval.c
---
**Algorithm.** `builtin_abort` (in `src/funcprog.c`, registered in `core_init`) returns `NULL`, which leaves the node `Abort[]` in place. That unevaluated node is the in-flight sentinel: `eval_is_inflight_abort` recognises it, and every enclosing call returns it unchanged on the ordinary return path until a `CheckAbort` or the top level consumes it. The top level turns it into `$Aborted`. The abort is also made sticky with `mth_interrupt_request()`, the flag an interactive Ctrl-C raises. A callee that only inspects a value (a numeric solver that sees a non-numeric sample) therefore cannot swallow it, because the evaluator's next poll raises it again. Inside an `AbortProtect` (`g_abort_protect_depth > 0`), the call only sets `g_abort_pending` and returns `Null`, so the protected body runs on.

**Data structures.** The sentinel node itself, plus two globals: the AbortProtect depth, which is registered with the TimeConstrained unwind through `tc_register_unwind_counter`, and the pending flag.

**Complexity / limits.** O(1) to raise. The cost of the unwind is one check per enclosing frame, with no `setjmp`/`longjmp`, so every frame runs its own cleanup. `Catch`, `Check` and `Quiet` do not stop an abort; only `CheckAbort` and the top level consume it. `Interrupt[]` is not implemented.
