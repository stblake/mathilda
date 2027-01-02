---
source:
  - src/core.c
  - src/eval.c
  - src/memacct.c
---
**What it is.** `$Aborted` is an inert symbol, interned as `SYM_DollarAborted`, with no value and no handler. It is the final form of an abort, not the signal itself. While an abort is on its way through the evaluator it is the sentinel `Abort[]`, which loops and sequences pass on.

**Who produces it.** `eval_report_uncaught_abort` in `eval.c` turns a sentinel that reaches the top level into `$Aborted`. `TimeConstrained` (`core.c`) and `MemoryConstrained` (`memacct.c`) return it when their own limit was the one that broke and no third argument was given. `RunProcess` and the URL reader use it for a process that was stopped.

**Who reads it.** Internal callers that run a step under a time budget, such as `Integrate` and `Minimize`, compare the result with this symbol to see that the step ran out of time.
