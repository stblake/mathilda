---
source: src/dialog.c
---
**Algorithm.** `DialogProlog` is an inert option name of `Dialog`. `dlg_take_option` records the right-hand side of `DialogProlog -> e` or `DialogProlog :> e` (the first setting in the call wins, then `Options[Dialog]`). `dialog_run` evaluates it once, after the Block frame has localised `$Line`, `$MessageList`, `$Epilog` and the `DialogSymbols`, and before `Dialog`'s first argument. The default `Null` is skipped. A `Throw` or abort out of the prolog leaves `Dialog` before any line is read and propagates to the caller.

**Data structures.** A borrowed pointer to the unevaluated option value. `dialog_init` stores the defaults as `Options[Dialog] = {DialogProlog -> Null, DialogSymbols -> {}}`, so `SetOptions[Dialog, DialogProlog :> ...]` changes the default.

**Complexity / limits.** One evaluation per dialog. Because `Dialog` is `HoldAll`, the rule's right-hand side is not evaluated before the dialog starts, whichever of `->` and `:>` is used; `:>` is the idiomatic form. The symbol is `Protected`.
