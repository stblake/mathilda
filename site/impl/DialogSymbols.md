---
source: src/dialog.c
---
**Algorithm.** `DialogSymbols` is an inert option name of `Dialog`. Its value must be a `List` of symbols and `sym = value` assignments, each symbol at most once. `dlg_check_symbols` enforces this and emits `Dialog::lvlist`, `Dialog::lvsym` or `Dialog::dup` otherwise, which leaves the `Dialog` call unevaluated. `dialog_run` appends the entries to the Block specification after `$Line`, `$MessageList` and `$Epilog`, and opens it with `mth_block_enter`. The symbols therefore get `Block` semantics: their global values are hidden for the dialog, the `sym = value` entries start at `value`, and `mth_block_leave` restores everything on exit, including when a `TimeConstrained` timeout unwinds through the dialog.

**Data structures.** The entries are borrowed straight into the Block frame's spec array. Symbol names are interned, so the duplicate check compares pointers.

**Complexity / limits.** O(k²) duplicate check for k symbols, which is negligible in practice. The default, `{}`, is stored in `Options[Dialog]`. The symbol is `Protected`.
