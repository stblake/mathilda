---
source: src/numerical_calculus/ndsolve.c
---
**Algorithm.** `builtin_ndsolvevalue` is a thin wrapper over `NDSolve`. `nd_and_to_list` first turns an `And` of equations into a list. `nd_collect_unknowns` then gathers every function the equations differentiate (`Derivative[...][u][...]`, in order of appearance; `WhenEvent` items are skipped). If there are none, it emits `NDSolveValue::dvnf` and returns unevaluated. Otherwise it calls `NDSolve[eqns, {u1, ...}, ranges..., opts]` with the remaining arguments passed through unchanged. While the solve runs, `g_nd_value_depth` is incremented so that diagnostics are issued under `NDSolveValue`. The counter is registered with `tc_register_unwind_counter`, so it is restored if a `TimeConstrained` abort fires. Finally the second argument is evaluated with `ReplaceAll` and the first rule set. An unevaluated `NDSolve` gives an unevaluated `NDSolveValue`.

**Data structures.** None of its own. The solution is the `{{u -> InterpolatingFunction[...]}, ...}` rule list returned by `NDSolve`. `Options[NDSolveValue]` is a copy of `Options[NDSolve]`, made at init.

**Complexity / limits.** The cost is that of the underlying `NDSolve`: ODE initial- and boundary-value problems, method-of-lines PDEs, and finite elements over a region (`{x, y} ∈ reg`). Every form, option and event that `NDSolve` accepts is accepted here. Only the first solution branch is used.
