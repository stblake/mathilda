---
source: src/linkedlist.c
---
**Algorithm.** `builtin_push` (attributes `HoldFirst`, `Protected`) takes exactly two arguments (`builtin_arg_error`). `stack_target_value` resolves the held first argument. A symbol with no value gives `Push::rvalue`. Anything else is evaluated. If the value is a LinkedList, `ll_would_cycle` first checks that storing `e` would not make the list contain itself (`Push::llcyc`). Then `ll_push_back` appends a copy of `e` in place, and the call returns the list. If the value is a plain or packed List (`stack_plain_list`), the call is rewritten as `AppendTo[target, e]`, which rebinds the variable. Any other value gives `Push::normal`.

**Data structures.** The LinkedList back run: one slot write into the last chunk, or a new chunk of twice the capacity when it is full. A typed list stays typed while `e` is a machine number of the same kind. Otherwise the list is converted to boxed slots once.

**Complexity / limits.** `O(1)` on a LinkedList. `O(n)` on a List, since `AppendTo` copies. With `Pop` it gives a last-in first-out stack, and with `PopFirst` a first-in first-out queue.
