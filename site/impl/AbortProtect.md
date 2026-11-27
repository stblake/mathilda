---
source: src/funcprog.c
---
**Algorithm.** `builtin_abortprotect` increments `g_abort_protect_depth`, evaluates its held argument, and decrements the depth again. While the depth is positive, `builtin_abort` records the request in `g_abort_pending` instead of raising the sentinel, so the body runs to completion. Afterwards `abort_deferred_due` decides whether a deferred abort must fire now: a recorded `Abort[]` or an interactive interrupt once the outermost protection has ended, or a `MemoryConstrained`/`TimeConstrained` trip that `cf_poll` reports as actionable. If one is due, the body's value is discarded and a fresh `Abort[]` sentinel is returned.

**Data structures.** The global protection depth (registered with the TimeConstrained unwind) and the pending flag. Constraint frames record the protection depth at their entry (`protect_base` in `src/memacct.c`), so a constraint opened outside an `AbortProtect` defers to it, and one opened inside does not.

**Complexity / limits.** O(1) bookkeeping around the body. A `CheckAbort` inside the protected body runs its own body unprotected and absorbs the abort it catches, so `AbortProtect[CheckAbort[Abort[], h]; rest]` runs `h` and then `rest`. `HoldAll`, `Protected`.
