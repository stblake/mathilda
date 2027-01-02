---
source:
  - src/repl_hooks.c
  - src/repl.c
---
**What it is.** A session hook: a global symbol with a docstring and no value, registered by `repl_hooks_init`. It has no C handler and no attributes, so it is set and cleared like any variable.

**What reads it.** Only the interactive loop in `repl.c`. After the input has been evaluated the loop calls `repl_apply_post`. That helper checks whether the symbol has an OwnValue; if not, it hands the result back unchanged. Otherwise `hook_call_eval` builds `$Post[result]` and evaluates it with the ordinary evaluator, so rules, attributes and messages work as in any call.

**Order.** `$PreRead`, parsing, `$Pre`, evaluation, `$Post`, the assignment of `Out[n]`, `$PrePrint`, printing. The pipe protocol used by notebooks and a script run with `-file` do not call the hook.
