---
source: src/attr.c
---
**What it is.** A plain symbol with the attribute `Protected` that names a domain. It has no value; functions compare their arguments
with the interned name `SYM_Integers`.

**Element.** `element_decide` in `src/simp/simp_builtins.c` decides membership. Explicit numbers are decided by their type. For a symbolic
expression it looks at the assumptions in force and applies closure rules, for example that sums and products of integers are integers. An exact constant is
decided by its algebraic normal form, or by a numerical value that is clearly not an integer.

**Solvers.** `Solve` with this domain goes to `src/solve/solveint.c`, which chooses among methods for Diophantine equations. `Reduce` uses
`src/solve/reduce_int.c`, and the numerical optimisers round and branch on the variables.
