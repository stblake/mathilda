---
source: src/attr.c
---
**What it is.** A plain symbol with the attribute `Protected` that names a domain. It has no value; functions compare their arguments with the
interned name `SYM_Complexes`.

**Who reads it.** `builtin_element` in `src/simp/simp_builtins.c` answers membership questions. In the solvers it means "no restriction": `src/solve/solve.c` and
`src/solve/solveinv.c` handle it like a call without a domain and return all complex branches. `src/solve/reduce.c` distinguishes an explicit
`Complexes` from a missing domain where that changes which variables are taken as real. `NSolve` accepts it in the same position.
In boxes the symbol is a template that is displayed as a double-struck C.
