---
source: src/core.c
---
**Algorithm.** `builtin_bytecount` calls `byte_count_internal`, which walks the expression with an
explicit stack, so that deep nesting cannot overflow the C stack, and adds `byte_count_node` for
each node. A node costs `sizeof(Expr)` plus its own storage:

- a symbol or string: its characters;
- a function node: one pointer for each argument;
- a big integer: its GMP limbs; an MPFR number: its significand;
- a packed list or `NDArray`: the dimensions and the numeric buffer;
- a `SparseArray`: the index arrays and the stored values; a `LinkedList`: its blocks.

**Limits.** Shared nodes are counted at every occurrence, as if the expression were copied. Overhead
of the memory allocator, and the definitions of the symbols that occur, are not included.

**Complexity.** Linear in the number of nodes; constant for a packed list. Attribute:
`Protected`.
