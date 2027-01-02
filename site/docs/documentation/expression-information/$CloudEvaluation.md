# $CloudEvaluation

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`$CloudEvaluation`**

is True if the evaluation is happening in a cloud kernel; always False in Mathilda.

## Examples (4)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (4)

A standalone kernel never runs in the cloud

```mathematica
In[1]:= $CloudEvaluation
Out[1]= False
```

The usual way a package branches on it

```mathematica
In[2]:= If[TrueQ[$CloudEvaluation], "cloud", "local"]
Out[2]= "local"
```

The three session-environment flags together

```mathematica
In[3]:= {$CloudEvaluation, $Notebooks, $FrontEnd}
Out[3]= {False, False, Null}
```

A read-only system constant

```mathematica
In[4]:= Attributes[$CloudEvaluation]
Out[4]= {Protected}
```

## Implementation notes

**Algorithm.** No computation. `system_constants_init` (`src/core.c`) binds `$CloudEvaluation` once at startup through `register_system_constant`, as ``expr_new_symbol(SYM_False)``. That helper stores an OwnValue and sets `Protected`. Mathilda is a single standalone kernel with no notebook front end, no cloud and no parallel subkernels, so this is the value such a kernel reports. Packages read it to choose a code path.

**Data structures.** A single OwnValue in the symbol's `SymbolDef`. Reading it is one OwnValue lookup.

**Complexity / limits.** O(1). The value never changes during a session. `Protected` blocks assignment, so `Set` emits `Set::wrsym` and the constant keeps its value.

**Attributes:** `Protected`.

## References

**See also:** [$Notebooks](../../expression-information/$Notebooks/), [$FrontEnd](../../expression-information/$FrontEnd/), [$KernelID](../../expression-information/$KernelID/), [$KernelCount](../../expression-information/$KernelCount/), [False](../../control-flow/False/), [Null](../../control-flow/Null/), [Protected](../../expression-information/Protected/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

- `$CloudEvaluation` is always `False`: Mathilda has no cloud kernel. It exists so that packages which test it take their local code path.
- It is `Protected`. An assignment such as `$CloudEvaluation = True` emits `Set::wrsym` and the value stays `False`.
