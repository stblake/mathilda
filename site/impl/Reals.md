---
source: src/attr.c
---
**What it is.** A plain symbol with the attribute `Protected` that names a domain. It has no value; functions compare their arguments with the
interned name `SYM_Reals`.

**Element.** `element_decide` in `src/simp/simp_builtins.c` accepts explicit real numbers, and symbolic expressions that the assumptions prove to
be real (`prov_re`). An exact number whose numerical value has a clearly nonzero imaginary part is rejected. Anything
else stays undecided.

**Solvers.** `Solve` and `Reduce` select real algorithms: sign analysis for one variable, Fourier-Motzkin elimination for linear
inequalities (`src/solve/reduce_fm.c`) and cylindrical algebraic decomposition for polynomial systems (`src/solve/reduce_cad.c`).
`Simplify` and `Integrate` read the domain from assumptions.
