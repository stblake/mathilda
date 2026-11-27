# AbortProtect

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`AbortProtect[expr]`**

evaluates expr, saving any abort requested inside it until the evaluation is complete; the abort then takes effect.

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

The protected body finishes, then the abort skips the rest

```mathematica
In[3]:= ap = 0; CheckAbort[AbortProtect[Abort[]; ap = 1]; ap = 2, {"aborted", ap}]
Out[3]= {"aborted", 1}
```

With no abort it is transparent

```mathematica
In[4]:= CheckAbort[AbortProtect[2 + 3], "never"]
Out[4]= 5
```

Nested: the abort waits for the outermost protection

```mathematica
In[5]:= log = {}; CheckAbort[AbortProtect[AbortProtect[Abort[]; AppendTo[log, 1]]; AppendTo[log, 2]]; AppendTo[log, 3], log]
Out[5]= {1, 2}
```

A CheckAbort inside absorbs the abort it catches

```mathematica
In[6]:= AbortProtect[CheckAbort[Abort[], "caught inside"]; "rest runs"]
Out[6]= "rest runs"
```

A constraint abort also waits for the protected body

```mathematica
In[7]:= done = False; MemoryConstrained[AbortProtect[Range[10^5]; done = True], 10^4, {"constraint", done}]
Out[7]= {"constraint", True}
```

Without the protection the body is cut short

```mathematica
In[8]:= done = False; MemoryConstrained[Range[10^5]; done = True, 10^4, {"constraint", done}]
Out[8]= {"constraint", False}
```

```mathematica
In[9]:= Attributes[AbortProtect]
Out[9]= {HoldAll, Protected}
```

## Implementation notes

**Algorithm.** `builtin_abortprotect` increments `g_abort_protect_depth`, evaluates its held argument, and decrements the depth again. While the depth is positive, `builtin_abort` records the request in `g_abort_pending` instead of raising the sentinel, so the body runs to completion. Afterwards `abort_deferred_due` decides whether a deferred abort must fire now: a recorded `Abort[]` or an interactive interrupt once the outermost protection has ended, or a `MemoryConstrained`/`TimeConstrained` trip that `cf_poll` reports as actionable. If one is due, the body's value is discarded and a fresh `Abort[]` sentinel is returned.

**Data structures.** The global protection depth (registered with the TimeConstrained unwind) and the pending flag. Constraint frames record the protection depth at their entry (`protect_base` in `src/memacct.c`), so a constraint opened outside an `AbortProtect` defers to it, and one opened inside does not.

**Complexity / limits.** O(1) bookkeeping around the body. A `CheckAbort` inside the protected body runs its own body unprotected and absorbs the abort it catches, so `AbortProtect[CheckAbort[Abort[], h]; rest]` runs `h` and then `rest`. `HoldAll`, `Protected`.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [Abort](../../control-flow/Abort/), [CheckAbort](../../control-flow/CheckAbort/), [Throw](../../control-flow/Throw/), [NIntegrate](../../numerical-calculus/NIntegrate/), [Map](../../data-structures/Map/), [Table](../../lists-and-iteration/Table/), [Block](../../scoping-constructs/Block/), [Module](../../scoping-constructs/Module/)

- Source: [`src/funcprog.c`](https://github.com/stblake/mathilda/blob/main/src/funcprog.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_abort.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort.c)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_interrupt.c`](https://github.com/stblake/mathilda/blob/main/tests/test_interrupt.c)
- Tests: [`tests/test_memory_constrained.c`](https://github.com/stblake/mathilda/blob/main/tests/test_memory_constrained.c)

## Notes & additional examples

### Notes

- `AbortProtect[expr]` evaluates `expr` to completion even if `Abort[]` is called inside it, where `Abort[]` then yields `Null`. The recorded abort takes effect when the outermost `AbortProtect` returns.
- An interactive Ctrl-C, and a `MemoryConstrained` or `TimeConstrained` abort raised inside the body, are deferred the same way. A constraint opened inside the protected body still fires normally within it.
- A `CheckAbort` inside the body runs its own body unprotected and absorbs the abort it catches, so nothing is left pending afterwards.
- Attributes: `HoldAll`, `Protected`.
- See also: `Abort`, `CheckAbort`, `MemoryConstrained`, `TimeConstrained`.
