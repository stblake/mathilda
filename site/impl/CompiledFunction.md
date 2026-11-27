---
source:
  - src/compile/compiled_function.c
  - src/eval.c
---
**Algorithm.** `CompiledFunction` is the head of the object `builtin_compile` returns. The object is an `EXPR_COMPILED` atom wrapping a `struct CompiledFunction`. When the evaluator sees it in head position (`src/eval.c`), it calls `compiled_function_apply`. That function checks the arity (`CompiledFunction::cfct` on a mismatch, leaving the call unevaluated) and threads over `List` arguments first when the object was built with `RuntimeAttributes -> Listable` (`cf_thread`). It then boxes each argument into a typed `CompileValue` (`cf_box`: machine integer, real, complex, or an `NDArray` for a rank-n argument) and runs the bytecode program. If boxing fails (a symbolic argument), the body did not compile, or the run reports overflow or underflow, `cf_fallback` substitutes the arguments into the original body (`replace_bindings`) and evaluates it in the interpreter, so the object always returns what the uncompiled expression would.

**Data structures.** A refcounted `struct CompiledFunction`, shared by every copy of the object: the parameter names (interned pointers, pinned by a `params` list), their `CompileType`s, the original body for fallback and printing, the `CompiledProgram*` (`NULL` when the body is outside the compilable subset), the runtime attributes, the compile flags, and the `WorkingPrecision` in bits. Small arities box onto the stack (`CF_APPLY_STACK_ARGS`).

**Complexity / limits.** A compiled call costs the boxing plus the bytecode run, with no `Expr` allocation for scalar work. A fallback call costs a full interpreted evaluation. The object prints as `CompiledFunction[{x, ...}, body]`, but that printed form is only a display: typing it creates an ordinary unevaluated expression, not a callable object. `AtomQ` is `True` for the object, so it has no parts beyond part 0. The `CompiledFunction` symbol is `HoldAll`, `NHoldAll` and `Protected` (set in `compiled_function_init`).
