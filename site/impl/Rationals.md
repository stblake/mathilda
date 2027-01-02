---
source: src/attr.c
---
**What it is.** A plain symbol with the attribute `Protected` that names a domain. It has no value; functions compare their arguments with
the interned name `SYM_Rationals`.

**Element.** In `src/simp/simp_builtins.c`, `element_decide` accepts integers and fractions at once. For other exact constants it calls
`exact_constant_in`: an algebraic number is converted to a canonical form, which shows whether it is rational, and a number such as
`Pi`, `E` or `Log[2]`, alone or in a simple combination with algebraic numbers, is known to be transcendental. Cases that are open or
not covered stay unevaluated. For symbols the assumptions in force are searched.

**Solvers.** `src/solve/solve.c` and `src/solve/reduce.c` accept the domain.
