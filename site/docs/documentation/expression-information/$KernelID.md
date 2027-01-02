# $KernelID

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`$KernelID`**

gives the ID of the current kernel among parallel subkernels; 0 for the main kernel.

## Examples (4)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (4)

The main kernel

```mathematica
In[1]:= $KernelID
Out[1]= 0
```

True in every Mathilda session

```mathematica
In[2]:= $KernelID == 0
Out[2]= True
```

The ID is 0 and there are no subkernels

```mathematica
In[3]:= {$KernelID, $KernelCount}
Out[3]= {0, 0}
```

A read-only system constant

```mathematica
In[4]:= Attributes[$KernelID]
Out[4]= {Protected}
```

## Implementation notes

**Algorithm.** No computation. `system_constants_init` (`src/core.c`) binds `$KernelID` once at startup through `register_system_constant`, as ``expr_new_integer(0)`, the ID of the main kernel`. That helper stores an OwnValue and sets `Protected`. Mathilda is a single standalone kernel with no notebook front end, no cloud and no parallel subkernels, so this is the value such a kernel reports. Packages read it to choose a code path.

**Data structures.** A single OwnValue in the symbol's `SymbolDef`. Reading it is one OwnValue lookup.

**Complexity / limits.** O(1). The value never changes during a session. `Protected` blocks assignment, so `Set` emits `Set::wrsym` and the constant keeps its value.

**Attributes:** `Protected`.

## References

**See also:** [$Notebooks](../../expression-information/$Notebooks/), [$FrontEnd](../../expression-information/$FrontEnd/), [$CloudEvaluation](../../expression-information/$CloudEvaluation/), [$KernelCount](../../expression-information/$KernelCount/), [False](../../control-flow/False/), [Null](../../control-flow/Null/), [Protected](../../expression-information/Protected/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

- `$KernelID` is `0`, the ID of the main kernel. Mathilda has no parallel subkernels, so no other value occurs.
- It is `Protected` and cannot be reassigned.
