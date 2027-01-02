---
source: src/numerical_calculus/ndsolve.c
---
**Algorithm.** `builtin_ndsolvevalue` is a wrapper around `NDSolve`. `nd_and_to_list` turns equations joined by `&&` into a list. `nd_collect_unknowns` gathers every function that the equations differentiate. Then `NDSolve` is called with these unknowns and the remaining arguments unchanged. The first solution is substituted into the second argument with `ReplaceAll`, and the result is evaluated. If `NDSolve` cannot solve the problem, the input is returned. During the solution a depth counter makes the messages appear under the name `NDSolveValue`.

**Data structures.** None of its own. The solution is the list of rules from `NDSolve`. `Options[NDSolveValue]` is a copy of `Options[NDSolve]`.

**Complexity / limits.** The cost is that of `NDSolve`. All its problem types, methods and options are available, and its precision behaviour is the same. The second argument is evaluated before the call, so a function such as `Length[y["Grid"]]` must be applied to the result instead. The attribute is `Protected`.
