---
source: src/core.c
---
**Algorithm.** `builtin_releasehold` calls `release_hold_recursive` on its argument. At each node:

- if the head is `Hold`, `HoldForm`, `HoldPattern` or `HoldComplete` (`is_hold_head`), the node is
  replaced by its argument, or by `Sequence[...]` if it does not have exactly one, and the
  contents are not searched;
- otherwise the head and all arguments are processed in the same way, and the node is rebuilt
  only if one of them changed.

The evaluator then evaluates the returned expression, which is where the released code runs.

**Data structures.** Plain recursion over the expression tree. Unchanged parts are shared by
reference count.

**Complexity / limits.** The walk visits every node outside the wrappers, and compares rebuilt
parts with the originals. A call without exactly one argument stays unevaluated. Attribute:
`Protected`.
