---
source:
  - src/repl_hooks.c
  - src/repl.c
---
**What it is.** A session hook, and the only one that works on text. It is a global symbol with a docstring and no value, registered by `repl_hooks_init`, without a C handler or attributes.

**What reads it.** Only the interactive loop in `repl.c`. Before parsing, the loop passes the input to `repl_apply_pre_read`. If the symbol has no OwnValue the helper returns a copy of the text. Otherwise it wraps the text in a string expression and evaluates `$PreRead["text"]` through `hook_call_eval`. A string result is parsed in place of the input. Any other result issues `$PreRead::strret` through `mth_message`, and the original text is parsed.

**Order.** `$PreRead`, parsing, `$Pre`, evaluation, `$Post`, the assignment of `Out[n]`, `$PrePrint`, printing. The pipe protocol used by notebooks and a script run with `-file` do not call the hook.
