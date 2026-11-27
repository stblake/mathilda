---
source: src/pvec_ops.c
---
**Algorithm.** `builtin_pvectorq` takes exactly one argument and returns `True` when it is an `EXPR_PVEC` atom, otherwise `False`. It only checks the expression type and never inspects the elements. With any other argument count the call stays unevaluated.

**Data structures.** None. The test reads the tag of the tagged-union `Expr`.

**Complexity / limits.** `O(1)`. A List with the same elements is `False`, and so is `Normal[v]`. The pattern `_PVector` gives the same answer through `MatchQ`. Registered in `pvec_init` with `Protected`.
