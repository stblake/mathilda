# $FrontEnd

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`$FrontEnd`**

is the front end currently in use; Null when there is none, as in Mathilda.

## Examples (4)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (4)

No front end is attached, so the value is Null

```mathematica
In[1]:= $FrontEnd
```

The test packages use to detect a bare kernel

```mathematica
In[2]:= $FrontEnd === Null
Out[2]= True
```

The value Null is a symbol

```mathematica
In[3]:= Head[$FrontEnd]
Out[3]= Symbol
```

A read-only system constant

```mathematica
In[4]:= Attributes[$FrontEnd]
Out[4]= {Protected}
```

## Implementation notes

**Algorithm.** No computation. `system_constants_init` (`src/core.c`) binds `$FrontEnd` once at startup through `register_system_constant`, as ``expr_new_symbol(SYM_Null)``. That helper stores an OwnValue and sets `Protected`. Mathilda is a single standalone kernel with no notebook front end, no cloud and no parallel subkernels, so this is the value such a kernel reports. Packages read it to choose a code path.

**Data structures.** A single OwnValue in the symbol's `SymbolDef`. Reading it is one OwnValue lookup.

**Complexity / limits.** O(1). The value never changes during a session. `Protected` blocks assignment, so `Set` emits `Set::wrsym` and the constant keeps its value.

**Attributes:** `Protected`.

## References

**See also:** [$Notebooks](../../expression-information/$Notebooks/), [$CloudEvaluation](../../expression-information/$CloudEvaluation/), [$KernelID](../../expression-information/$KernelID/), [$KernelCount](../../expression-information/$KernelCount/), [False](../../control-flow/False/), [Null](../../control-flow/Null/), [Protected](../../expression-information/Protected/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

- `$FrontEnd` is `Null` in every Mathilda session, including the REPL and the NDJSON pipe protocol. Neither of these is a front-end object that front-end functions could address.
- It is `Protected`, so it cannot be reassigned. Use `$Notebooks` for a plain Boolean test.
