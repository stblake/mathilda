---
source: src/list/listpredicates.c
---
**Algorithm.** `builtin_listq` passes its evaluated argument to the helper `is_listq` and
returns `True` or `False`. The helper accepts a function node whose head is the symbol `List`,
and a packed list, which is one numeric buffer in memory but stands for a `List`. The elements
are never examined.

**Other containers.** An association, a `SparseArray` and a `LinkedList` have heads of their
own and give `False`.

**Complexity / limits.** Constant time, whatever the length. A call without exactly one argument
stays unevaluated. Attribute: `Protected`.
