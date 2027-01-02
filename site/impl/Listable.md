---
source: src/attr.c
---
**What it is.** An attribute name that `string_to_attribute` in `src/attr.c` maps to the flag
`ATTR_LISTABLE`.

**Where it is read.** In `evaluate_step_core` in `src/eval.c`. After the arguments are evaluated,
`listable_arg_kinds` classifies them in one pass: lists, associations, `SparseArray` and
`LinkedList` objects. Lists are threaded element by element. Associations are
handled by `assoc_thread_listable`, and a `LinkedList` by `ll_thread_listable`.

**Numeric arrays.** If the argument is a packed list and the function has a kernel for numeric
arrays, as `Sin` and `Plus` have, the kernel computes the whole array at once and no threading
takes place. The result is the same.
