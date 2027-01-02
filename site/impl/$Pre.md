---
source:
  - src/repl_hooks.c
  - src/repl.c
---
**What it is.** A session hook: a global symbol with a docstring and no value, registered by `repl_hooks_init`. It has no C handler and no attributes.

**What reads it.** Only the interactive loop in `repl.c`. After an input has been parsed the loop calls `repl_apply_pre` with the unevaluated expression. That helper checks whether the symbol has an OwnValue; if not, it hands the expression back unchanged. Otherwise `hook_call_eval` builds `$Pre[input]` and evaluates it with the ordinary evaluator. Whether the function sees the input before or after evaluation is therefore decided by its Hold attributes, as in any call.

**Order.** `$PreRead`, parsing, `$Pre`, evaluation, `$Post`, the assignment of `Out[n]`, `$PrePrint`, printing. The pipe protocol used by notebooks and a script run with `-file` do not call the hook.
