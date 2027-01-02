---
source: src/core.c
---
**Algorithm.** `builtin_leafcount` reads the option `Heads` and calls `leaf_count_internal`. The walk uses
an explicit stack of pending nodes instead of recursion, so expressions of any depth can be
counted. An atom adds 1. A function node adds nothing itself; its head (unless
`Heads -> False`) and its arguments are pushed on the stack.

Since rational and complex numbers are stored as `Rational[p, q]` and `Complex[a, b]`, they count as
three leaves. An association counts its head and its values, not its keys. A `LinkedList` is
counted like the list that it stands for.

**Complexity / limits.** Linear in the number of nodes. Large integers count as one leaf whatever their
size. One or two arguments are accepted. Attribute: `Protected`.
