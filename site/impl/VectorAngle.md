---
source: src/stats/means_extra.c
---
**Algorithm.** `builtin_vectorangle` evaluates the norms of both vectors first and declines if either is zero. Then there are two cases.

Exact or symbolic vectors use the definition `ArcCos[u . Conjugate[v]/(Norm[u] Norm[v])]`. The evaluator simplifies the argument and recognises the special values of `ArcCos`.

If any component is an inexact number, the formula is `2 ArcTan[|a + b|, |a - b|]`, where `a` and `b` are the vectors divided by their norms. The cosine is flat near 0 and `Pi`, so for nearly parallel vectors `ArcCos` of a rounded cosine would lose about half of the digits. The arctangent form keeps them, and its result can never be complex or outside the range from 0 to `Pi`.

**Data structures.** None of its own. The call is rewritten in terms of `Norm`, `Dot`, `Plus` and `ArcTan`, which work at the precision of the components.

**Complexity / limits.** Linear in the length of the vectors. Both arguments must be lists of equal, nonzero length. Attribute: `Protected`; the function is not `Listable`, since its arguments are lists.
