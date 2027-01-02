# $KernelCount

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`$KernelCount`**

gives the number of running parallel subkernels; always 0 in Mathilda, so parallel functions evaluate serially.

## Examples (4)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (4)

No parallel subkernels are ever launched

```mathematica
In[1]:= $KernelCount
Out[1]= 0
```

The branch a package takes on a single kernel

```mathematica
In[2]:= If[$KernelCount == 0, "serial", "parallel"]
Out[2]= "serial"
```

The main kernel has ID 0 and no subkernels

```mathematica
In[3]:= {$KernelID, $KernelCount}
Out[3]= {0, 0}
```

A read-only system constant

```mathematica
In[4]:= Attributes[$KernelCount]
Out[4]= {Protected}
```

## Implementation notes

**Algorithm.** No computation. `system_constants_init` (`src/core.c`) binds `$KernelCount` once at startup through `register_system_constant`, as ``expr_new_integer(0)``. That helper stores an OwnValue and sets `Protected`. Mathilda is a single standalone kernel with no notebook front end, no cloud and no parallel subkernels, so this is the value such a kernel reports. Packages read it to choose a code path.

**Data structures.** A single OwnValue in the symbol's `SymbolDef`. Reading it is one OwnValue lookup.

**Complexity / limits.** O(1). The value never changes during a session. `Protected` blocks assignment, so `Set` emits `Set::wrsym` and the constant keeps its value. Parallel functions see a count of `0` and evaluate serially.

**Attributes:** `Protected`.

## References

**See also:** [$Notebooks](../../expression-information/$Notebooks/), [$FrontEnd](../../expression-information/$FrontEnd/), [$CloudEvaluation](../../expression-information/$CloudEvaluation/), [$KernelID](../../expression-information/$KernelID/), [False](../../control-flow/False/), [Null](../../control-flow/Null/), [Protected](../../expression-information/Protected/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

- `$KernelCount` is always `0`. Mathilda runs one kernel and does not launch subkernels.
- It is `Protected`. `$KernelCount = 3` emits `Set::wrsym` and the value stays `0`.
- It is not `$ProcessorCount`, which counts the logical processors on the machine.
