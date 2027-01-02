# $Aborted

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`$Aborted`**

is the result of a computation that was stopped, by Abort\[\], by an interrupt, or by TimeConstrained and MemoryConstrained when their limit is reached.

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

The time limit stopped the loop

```mathematica
In[3]:= TimeConstrained[While[True], 0.05]
Out[3]= $Aborted
```

A third argument replaces $Aborted

```mathematica
In[4]:= TimeConstrained[While[True], 0.05, "too slow"]
Out[4]= "too slow"
```

The same for a limit in bytes

```mathematica
In[5]:= MemoryConstrained[Range[10^7]; 1, 1000]
Out[5]= $Aborted
```

An abort ends the whole input, not only the element

```mathematica
In[6]:= {1, Abort[], 2}
Out[6]= $Aborted
```

CheckAbort catches it before it becomes $Aborted

```mathematica
In[7]:= CheckAbort[Abort[]; 1, "stopped"]
Out[7]= "stopped"
```

Testing for it

```mathematica
In[8]:= tryFor[t_] := If[TimeConstrained[Pause[0.3]; "done", t] === $Aborted, "timed out", "finished"]; {tryFor[0.05], tryFor[5]}
Out[8]= {"timed out", "finished"}
```

```mathematica
In[9]:= Attributes[$Aborted]
Out[9]= {Locked, Protected}
```

## Implementation notes

**What it is.** `$Aborted` is an inert symbol, interned as `SYM_DollarAborted`, with no value and no handler. It is the final form of an abort, not the signal itself. While an abort is on its way through the evaluator it is the sentinel `Abort[]`, which loops and sequences pass on.

**Who produces it.** `eval_report_uncaught_abort` in `eval.c` turns a sentinel that reaches the top level into `$Aborted`. `TimeConstrained` (`core.c`) and `MemoryConstrained` (`memacct.c`) return it when their own limit was the one that broke and no third argument was given. `RunProcess` and the URL reader use it for a process that was stopped.

**Who reads it.** Internal callers that run a step under a time budget, such as `Integrate` and `Minimize`, compare the result with this symbol to see that the step ran out of time.

**Attributes:** `Locked`, `Protected`.

## References

**See also:** [Abort](../../control-flow/Abort/), [CheckAbort](../../control-flow/CheckAbort/), [AbortProtect](../../control-flow/AbortProtect/), [Throw](../../control-flow/Throw/), [NIntegrate](../../numerical-calculus/NIntegrate/), [Map](../../data-structures/Map/), [Table](../../lists-and-iteration/Table/), [Block](../../scoping-constructs/Block/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)

## Notes & additional examples

### Notes

- `$Aborted` is a symbol without a value. It is the result of an input stopped by `Abort[]` or by an interrupt (Ctrl-C), and of `TimeConstrained` and `MemoryConstrained` when their limit is reached and no replacement was given.
- Returning `$Aborted` from a function does not abort anything; `Abort[]` does.
- Attributes: `Locked`, `Protected`.
