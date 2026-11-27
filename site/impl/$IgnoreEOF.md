---
source: src/dialog.c
---
**Algorithm.** `$IgnoreEOF` is a plain variable, not a builtin. `dialog_init` gives it the OwnValue `False`. The only reader is `dlg_ignore_eof`, which `dialog_run` calls when its reader returns end of input. The keystroke is ignored, and the dialog prompts again, only when the value is the symbol `True` and the reader is interactive (`g_io.interactive`, a terminal). Any other value, or a non-interactive source, ends the dialog with the value of its last line.

**Data structures.** One OwnValue `Rule` on the `$IgnoreEOF` symbol, read directly with `symtab_get_own_values` (not evaluated).

**Complexity / limits.** O(1) per end-of-input event. It has no effect outside `Dialog`: the top-level REPL's end-of-file handling does not consult it. At the end of a pipe or a `-file` script, the dialog ends whatever its value. It has no attributes, so it can be assigned or `Block`-scoped freely.
