---
source: src/core.c
---
**Algorithm.** `builtin_activate` accepts exactly one argument and calls `activate_recursive`,
which copies the expression tree. A node of the form `Inactive[h]` with one argument is replaced
by the activated copy of `h`; every other function node is rebuilt from its activated head and
arguments. Since a call such as `Inactive[Integrate][f, x]` has the node `Inactive[Integrate]` as
its head, the walk handles calls without a special case. The evaluator then evaluates the
returned expression, and the functions run.

**Data structures.** Plain recursion over the expression tree. Atoms are shared by reference
count.

**Complexity / limits.** One visit per node, plus the cost of evaluating the activated functions. A
call with another number of arguments stays unevaluated. Attribute: `Protected`.
