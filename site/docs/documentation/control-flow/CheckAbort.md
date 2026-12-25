# CheckAbort

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`CheckAbort[expr, failexpr]`**

evaluates expr, returning failexpr if an abort occurs. Throws pass through.  Scoping constructs inside expr are unwound before failexpr runs.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= CheckAbort[Map[If[# == 2, Abort[], #] &, {1, 2, 3}], "aborted"]
Out[1]= "aborted"

In[2]:= ap = 0; CheckAbort[AbortProtect[Abort[]; ap = 1]; ap = 2, {"ab", ap}]
Out[2]= {"ab", 1}
```

### Applications (8)

The handler value replaces the aborted computation

```mathematica
In[3]:= CheckAbort[Map[If[# == 2, Abort[], #] &, {1, 2, 3}], "aborted"]
Out[3]= "aborted"
```

Without an abort, the value of the body

```mathematica
In[4]:= CheckAbort[2 + 3, "never"]
Out[4]= 5
```

Side effects before the abort remain

```mathematica
In[5]:= CheckAbort[x = 1; Abort[]; x = 2, x]
Out[5]= 1
```

A Throw passes through

```mathematica
In[6]:= Catch[CheckAbort[Throw[7], "not an abort"]]
Out[6]= 7
```

The default absorbs an Abort[]

```mathematica
In[7]:= CheckAbort[CheckAbort[Abort[], "inner"], "outer"]
Out[7]= "inner"
```

PropagateAborts -> True passes it on after the handler

```mathematica
In[8]:= CheckAbort[CheckAbort[Abort[], "inner", PropagateAborts -> True], "outer"]
Out[8]= "outer"
```

The default passes a timeout on to its TimeConstrained

```mathematica
In[9]:= CheckAbort[TimeConstrained[CheckAbort[Pause[1], "inner"], 0.1, "timed out"], "outer"]
Out[9]= "timed out"
```

The handler itself is abort-protected

```mathematica
In[10]:= r = {}; CheckAbort[CheckAbort[Abort[], Abort[]; AppendTo[r, "handler finished"]], r]
Out[10]= {"handler finished"}
```

## Implementation notes

**Algorithm.** `builtin_checkabort` first reads an optional `PropagateAborts -> True | False | Automatic` (the default is `Automatic`, stored as `Options[CheckAbort]` by `abort_init`). It saves and clears any enclosing AbortProtect state, so its body runs unprotected, and evaluates `expr`. An abort counts as caught when the result is the in-flight `Abort[]` sentinel, when the sticky interrupt flag is still raised (an abort a callee swallowed), or when `cf_poll` reports a tripped `TimeConstrained`/`MemoryConstrained` frame. On a catch, it consumes the sentinel (`eval_unwind_consumed`), clears the interrupt flag and the constraint trip, and evaluates `failexpr` under AbortProtect. `True` then re-raises the abort, and `False` absorbs it. `Automatic` re-raises only a constraint's abort (`cf_restore_trip` hands it back to its owner) and absorbs `Abort[]` and Ctrl-C. An absorbed timeout is spent (`tc_frame_spent`) and never fires again.

**Data structures.** Locals that save the protection depth, the pending flag and the caught trip index. The constraint frames live in `src/memacct.c`.

**Complexity / limits.** O(1) beyond evaluating the two arguments. A `Throw` passes through unchanged. An abort raised inside `failexpr` waits until `failexpr` ends and then propagates. `HoldAll`, `Protected`.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [Abort](../../control-flow/Abort/), [AbortProtect](../../control-flow/AbortProtect/), [Throw](../../control-flow/Throw/), [NIntegrate](../../numerical-calculus/NIntegrate/), [Map](../../data-structures/Map/), [Table](../../lists-and-iteration/Table/), [Block](../../scoping-constructs/Block/), [Module](../../scoping-constructs/Module/)

- Source: [`src/funcprog.c`](https://github.com/stblake/mathilda/blob/main/src/funcprog.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_abort.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort.c)
- Tests: [`tests/test_abort_poison.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort_poison.c)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_discrete_region_plot.c`](https://github.com/stblake/mathilda/blob/main/tests/test_discrete_region_plot.c)

## Notes & additional examples

### Notes

- `CheckAbort[expr, failexpr]` gives the value of `expr`, or of `failexpr` if an abort occurs while `expr` runs. Scoping constructs inside `expr` are unwound before `failexpr` runs, and a `Throw` passes through unchanged.
- `failexpr` is abort-protected: an abort raised inside it waits until it ends and then propagates.
- `Options[CheckAbort]` is `{PropagateAborts -> Automatic}`. `True` re-raises the caught abort after `failexpr`, and `False` absorbs it. `Automatic` absorbs `Abort[]` and Ctrl-C but passes a `TimeConstrained`/`MemoryConstrained` abort on to the constraint that owns it. An absorbed timeout never fires again.
- Attributes: `HoldAll`, `Protected`.
- See also: `Abort`, `AbortProtect`, `Check`, `Catch`, `TimeConstrained`, `MemoryConstrained`.
