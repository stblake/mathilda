# Abort

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Abort[]`**

Aborts the current evaluation.  The abort unwinds every enclosing computation (Catch does not stop it) up to the nearest CheckAbort, or to the top level, where the result is $Aborted and a -file script stops.  Inside AbortProtect it takes effect when the protected evaluation finishes.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= CheckAbort[Map[If[# == 2, Abort[], #] &, {1, 2, 3}], "aborted"]
Out[1]= "aborted"

In[2]:= ap = 0; CheckAbort[AbortProtect[Abort[]; ap = 1]; ap = 2, {"ab", ap}]
Out[2]= {"ab", 1}
```

### Applications (7)

The abort unwinds the Plus and reaches CheckAbort

```mathematica
In[3]:= CheckAbort[1 + Abort[], "aborted"]
Out[3]= "aborted"
```

It leaves a loop at once

```mathematica
In[4]:= CheckAbort[Table[If[k == 3, Abort[], k^2], {k, 5}], "stopped at k = 3"]
Out[4]= "stopped at k = 3"
```

```mathematica
In[5]:= CheckAbort[Catch[Abort[]; 1], "Catch does not stop it"]
Out[5]= "Catch does not stop it"

In[6]:= CheckAbort[Quiet[Check[Abort[], "check"]], "neither do Check and Quiet"]
Out[6]= "neither do Check and Quiet"
```

Block scoping is restored before the handler runs

```mathematica
In[7]:= y = 1; CheckAbort[Block[{y = 5}, Abort[]], y]
Out[7]= 1
```

An aborting head unwinds the call too

```mathematica
In[8]:= CheckAbort[(Abort[])["E"], "head aborted"]
Out[8]= "head aborted"
```

Inside AbortProtect it waits for the body to end

```mathematica
In[9]:= CheckAbort[AbortProtect[Abort[]; "body finished"], "then the abort fired"]
Out[9]= "then the abort fired"
```

## Implementation notes

**Algorithm.** `builtin_abort` (in `src/funcprog.c`, registered in `core_init`) returns `NULL`, which leaves the node `Abort[]` in place. That unevaluated node is the in-flight sentinel: `eval_is_inflight_abort` recognises it, and every enclosing call returns it unchanged on the ordinary return path until a `CheckAbort` or the top level consumes it. The top level turns it into `$Aborted`. The abort is also made sticky with `mth_interrupt_request()`, the flag an interactive Ctrl-C raises. A callee that only inspects a value (a numeric solver that sees a non-numeric sample) therefore cannot swallow it, because the evaluator's next poll raises it again. Inside an `AbortProtect` (`g_abort_protect_depth > 0`), the call only sets `g_abort_pending` and returns `Null`, so the protected body runs on.

**Data structures.** The sentinel node itself, plus two globals: the AbortProtect depth, which is registered with the TimeConstrained unwind through `tc_register_unwind_counter`, and the pending flag.

**Complexity / limits.** O(1) to raise. The cost of the unwind is one check per enclosing frame, with no `setjmp`/`longjmp`, so every frame runs its own cleanup. `Catch`, `Check` and `Quiet` do not stop an abort; only `CheckAbort` and the top level consume it. `Interrupt[]` is not implemented.

**Attributes:** `Protected`.

## References

**See also:** [CheckAbort](../../control-flow/CheckAbort/), [AbortProtect](../../control-flow/AbortProtect/), [Throw](../../control-flow/Throw/), [NIntegrate](../../numerical-calculus/NIntegrate/), [Map](../../data-structures/Map/), [Table](../../lists-and-iteration/Table/), [Block](../../scoping-constructs/Block/), [Module](../../scoping-constructs/Module/)

- Source: [`src/funcprog.c`](https://github.com/stblake/mathilda/blob/main/src/funcprog.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_abort.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort.c)
- Tests: [`tests/test_abort_poison.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort_poison.c)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_dialog.c`](https://github.com/stblake/mathilda/blob/main/tests/test_dialog.c)

## Notes & additional examples

### Notes

- `Abort[]` unwinds every enclosing computation, including loops, `Map`, `Table`, user functions, `Block`/`Module` (whose scoping is restored), `Catch`, `Check`, `Quiet` and `TimeConstrained`, up to the nearest `CheckAbort`. At the top level the result is `$Aborted`, and a `-file` script prints `$Aborted` and stops.
- Inside `AbortProtect`, the call yields `Null` and the protected body runs to its end. The abort takes effect when the outermost `AbortProtect` returns.
- The abort is sticky: a callee that only inspects a value, such as a numeric solver given a non-numeric sample, cannot swallow it. In the interactive REPL, Ctrl-C raises the same abort.
- Attributes: `Protected`. `Interrupt[]` is not implemented.
- See also: `CheckAbort`, `AbortProtect`, `$Aborted`, `Throw`, `TimeConstrained`.
