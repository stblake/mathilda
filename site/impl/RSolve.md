---
source: src/calculus/rsolve.c
references:
  - "M. Petkovsek, H. S. Wilf, D. Zeilberger, *A = B* (A K Peters, 1996)."
  - "S. Elaydi, *An Introduction to Difference Equations*, 3rd ed. (Springer, 2005)."
---
**Algorithm.** `rs_dispatch` checks the arguments and calls ``RSolve`Main`` in `src/internal/RSolve.m`, which is loaded on first use. `mainImpl` splits the input into recurrences and initial conditions. `solveSingle` tries, for a linear equation, `firstOrder` (product and sum), `constBasis` (characteristic roots) with `constParticular` or `convolutionParticular`, `twoTermBasis` (Gamma quotients), and `hyperBasis` (algorithm Hyper, with reduction of order). `solveSystem` eliminates to one equation. `solveNonlinear` handles first-order power laws, Chebyshev maps and fractional linear maps. The initial conditions are then solved for the constants with `Solve`, and `verify` substitutes the result into the equations.

**Data structures.** A linear equation is a list of coefficients indexed by shift. Solutions are ordinary expressions in `n`, with constants `C[1]`, `C[2]`, ...

**Complexity / limits.** Hyper enumerates factors of the leading and trailing coefficients, so its cost grows with their number of factors. Orders above 5 need constant coefficients. The attribute is `Protected`.
