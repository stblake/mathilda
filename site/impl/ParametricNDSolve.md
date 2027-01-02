---
source: src/internal/NDSolveParametric.m
---
**Algorithm.** The C builtin in `ndsolve.c` loads `NDSolveParametric.m` on first use and separates ranges, parameters and options. For each requested function `Make` builds a `ParametricFunction` that stores the unevaluated problem, and the result is a list of rules. When such a function gets numbers, `solveAt` replaces the parameters in the equations, ranges and expression and calls `NDSolveValue`. The result is then an `InterpolatingFunction`.

**Data structures.** One `ParametricFunction` for each unknown, with the equations, the ranges, the parameter names, and the options.

**Complexity / limits.** Building the rules costs almost nothing. Each call costs one `NDSolveValue`, and a system of several functions is solved again for each of them. Results are not cached. Method choice and precision are those of `NDSolve`. The attribute is `Protected`.
