---
source:
  - src/repl_hooks.c
  - src/repl.c
---
**What it is.** A session hook: a global symbol with a docstring and no value, registered by `repl_hooks_init`. It has no C handler and no attributes, so it is set and cleared like any variable.

**What reads it.** Only the interactive loop in `repl.c`. When the result has been stored in `Out[n]`, the loop calls `repl_apply_pre_print` with the result that is about to be printed. The helper checks whether the symbol has an OwnValue; if not, the result is printed as it is. Otherwise `hook_call_eval` evaluates `$PrePrint[result]`, and only the printed text comes from that value.

**Order.** `$PreRead`, parsing, `$Pre`, evaluation, `$Post`, the assignment of `Out[n]`, `$PrePrint`, printing. The pipe protocol used by notebooks and a script run with `-file` do not call the hook.
