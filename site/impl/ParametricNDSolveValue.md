---
source: src/internal/NDSolveParametric.m
---
**Algorithm.** The C builtin in `ndsolve.c` loads `NDSolveParametric.m` on first use and separates ranges, parameters and options. `Make` stores them in a `ParametricFunction`. When that gets numbers, `solveAt` replaces the parameters and calls `NDSolveValue`. A first derivative uses `sensitivityAt`: every unknown `u` gets a partner for its derivative with respect to the parameter, and the differentiated equations are added to the system. `NDSolveValue` solves the larger system once. So the derivative is about as accurate as the solution, and no difference quotient is taken.

**Data structures.** The `ParametricFunction` holds the unevaluated equations and expression, the ranges, the parameter names, and the options.

**Complexity / limits.** Each call costs one `NDSolveValue`, and a derivative costs one with twice the number of unknowns. Results are not cached. Higher and mixed derivatives are not supported. Method choice and precision are those of `NDSolve`. The attribute is `Protected`.
