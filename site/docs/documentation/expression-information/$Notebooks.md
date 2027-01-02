# $Notebooks

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`$Notebooks`**

is True if a notebook front end is in use; always False in Mathilda.

## Examples (4)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (4)

Mathilda runs without a notebook front end

```mathematica
In[1]:= $Notebooks
Out[1]= False
```

The usual branch on output style

```mathematica
In[2]:= If[$Notebooks, "notebook", "text"]
Out[2]= "text"
```

No notebook and no front-end object

```mathematica
In[3]:= {$Notebooks, $FrontEnd}
Out[3]= {False, Null}
```

A read-only system constant

```mathematica
In[4]:= Attributes[$Notebooks]
Out[4]= {Protected}
```

## Implementation notes

**Algorithm.** No computation. `system_constants_init` (`src/core.c`) binds `$Notebooks` once at startup through `register_system_constant`, as ``expr_new_symbol(SYM_False)``. That helper stores an OwnValue and sets `Protected`. Mathilda is a single standalone kernel with no notebook front end, no cloud and no parallel subkernels, so this is the value such a kernel reports. Packages read it to choose a code path.

**Data structures.** A single OwnValue in the symbol's `SymbolDef`. Reading it is one OwnValue lookup.

**Complexity / limits.** O(1). The value never changes during a session. `Protected` blocks assignment, so `Set` emits `Set::wrsym` and the constant keeps its value.

**Attributes:** `Protected`.

## References

**See also:** [$FrontEnd](../../expression-information/$FrontEnd/), [$CloudEvaluation](../../expression-information/$CloudEvaluation/), [$KernelID](../../expression-information/$KernelID/), [$KernelCount](../../expression-information/$KernelCount/), [False](../../control-flow/False/), [Null](../../control-flow/Null/), [Protected](../../expression-information/Protected/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

- `$Notebooks` is always `False` in Mathilda. That includes sessions driven through the NDJSON pipe protocol.
- It is `Protected` and cannot be reassigned.
