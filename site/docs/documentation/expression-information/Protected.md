# Protected

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Protected`**

is an attribute that prevents a symbol's values from being changed. Protect and Unprotect set and clear it. Built-in functions have it.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

Builtin functions are protected

```mathematica
In[1]:= Attributes[Sin]
Out[1]= {Listable, NumericFunction, Protected}
```

Protect sets the attribute and lists the names it changed

```mathematica
In[2]:= c = 299792458; Protect[c]
Out[2]= {"c"}
```

The assignment is refused with a message, and the value stays

```mathematica
In[3]:= c = 3; c
Out[3]= 299792458
```

After Unprotect it can be changed

```mathematica
In[4]:= Unprotect[c]; c = 3; c
Out[4]= 3
```

Clear does not touch a protected symbol

```mathematica
In[5]:= f[x_] := x + 1; SetAttributes[f, Protected]; Clear[f]; f[1]
Out[5]= 2
```

## Implementation notes

**What it is.** An attribute name. `string_to_attribute` in `src/attr.c` maps it to the flag
`ATTR_PROTECTED` in the symbol's `SymbolDef`. Nearly all builtin symbols receive it at startup,
from the table `builtin_attrs` or from the module that registers them.

**Where it is read.** The assignment code in `src/eval.c` tests the flag on the symbol that would
own the new rule and emits the `wrsym` message of the assignment function instead of storing the
rule. `Unset`, `Clear`, `ClearAll` and `Remove` in `src/core.c` make the same test.
`core_protect_one` and `core_unprotect_one` set and clear the flag. The evaluator also uses it as a hint: rules
of protected symbols rarely change, which helps caching.

**Attributes:** `Protected`.

## References

- Source: [`src/attr.c`](https://github.com/stblake/mathilda/blob/main/src/attr.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

`Protected` is an attribute. Assignments to a symbol that has it, and attempts to clear it, are
refused with a message such as `Set::wrsym`. `Protect[s]` and `Unprotect[s]` set and remove
it. Protect the functions of a package when they are finished, so that a user cannot redefine
them by accident.

An expression such as `f[Sin[x_]] := ...` is a definition for `f` and is not affected by the
protection of `Sin`. The protection of a symbol does not prevent `Block` from giving it a
temporary value.
