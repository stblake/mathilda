---
source: src/internal/NDSolveParametric.m
---
**Algorithm.** `ParametricFunction` is a container with rules for two cases. Applied to as many numbers as it has parameters, it calls `solveAt`, which inserts the numbers in the stored problem and runs `NDSolveValue`. `Derivative` with a single 1 turns it into a sensitivity function, and `sensitivityAt` solves the equations together with their derivatives with respect to that parameter.

**Data structures.** The parts are the kind, the held equations, the held expression, the ranges, the parameter names, the parameter specifications, and the options.

**Complexity / limits.** One `NDSolveValue` for each call, without a cache. Arguments that are not numbers leave it unevaluated. The attributes are `HoldAll` and `Protected`.
