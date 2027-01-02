---
source: src/calculus/rsolve.c
---
**Algorithm.** `RSolveValue` shares `rs_dispatch` with `RSolve` and calls the same ``RSolve`Main`` (`src/internal/RSolve.m`) with its value flag set. The equation is classified and solved as for `RSolve`: a product and a sum for first order, characteristic roots for constant coefficients, quotients of `Gamma` for two terms, algorithm Hyper for polynomial coefficients, elimination for systems, and special first-order nonlinear forms. Each solution is checked by substitution. The value flag makes `mainImpl` return the expressions or pure functions instead of a list of rules, and `$Failed` instead of `{}`.

**Data structures.** As for `RSolve`: coefficient lists indexed by shift, and expressions in `n` with constants `C[k]`.

**Complexity / limits.** The cost is that of `RSolve`. An equation with no method stays unevaluated. The attribute is `Protected`.
