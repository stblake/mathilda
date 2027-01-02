# EndPackage

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`EndPackage[]`**

restores the state saved by BeginPackage and prepends the

<details>
<summary>Notes</summary>

just-closed package context to $ContextPath so its exported symbols are visible under short names. Returns Null.

</details>

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

```mathematica
In[1]:= BeginPackage["Units`"]; $ContextPath
Out[1]= {"Units`", "System`"}
```

A small package with one function

```mathematica
In[2]:= toFeet[m_] := m/0.3048; Context[toFeet]
Out[2]= "Units`"
```

The former context is back and the package is first on the search path

```mathematica
In[3]:= EndPackage[]; {$Context, $ContextPath}
Out[3]= {"Global`", {"Units`", "Global`", "Mathilda`", "System`"}}
```

So its function is found by the short name

```mathematica
In[4]:= {toFeet[3.048], Names["Units`*"]}
Out[4]= {10.0, {"toFeet"}}
```

A Begin that is still open is closed too

```mathematica
In[5]:= BeginPackage["Left`"]; Begin["`Private`"]; EndPackage[]; $Context
Out[5]= "Global`"
```

Opened again, the package is not listed twice

```mathematica
In[6]:= BeginPackage["Units`"]; EndPackage[]; Count[$ContextPath, "Units`"]
Out[6]= 1
```

```mathematica
In[7]:= MemberQ[$Packages, "Units`"]
Out[7]= True
```

Without an open package EndPackage::noctx is issued

```mathematica
In[8]:= Quiet[Check[EndPackage[], "no package open"]]
Out[8]= "no package open"
```

And the call stays as it is

```mathematica
In[9]:= Head[Quiet[EndPackage[]]]
Out[9]= EndPackage
```

```mathematica
In[10]:= Attributes[EndPackage]
Out[10]= {Protected}
```

## Implementation notes

**Algorithm.** `builtin_end_package` takes no argument and calls `context_end_package`. This function looks for the innermost frame that was opened by `BeginPackage`. If there is none, `EndPackage::noctx` is issued and the call stays unevaluated. Frames above it, which come from a `Begin` without an `End`, are removed first. Then the package frame is removed with `frame_pop`, which restores the former context and search path. Finally the context of the package is put at the front of the restored path, unless it is already there, and `$Context` and `$ContextPath` are published again. The result is `Null`, not the name of the context as for `End`.

**Data structures.** The linked stack of `CtxFrame` records that `Begin` and `BeginPackage` push. The field for the kind of a frame tells packages from plain contexts.

**Complexity / limits.** Linear in the length of the search path and in the number of open frames. No symbols are copied or exported: a public symbol is found afterwards because its context is on the path. Attributes: `Protected`.

**Attributes:** `Protected`.

## References

- Source: [`src/context.c`](https://github.com/stblake/mathilda/blob/main/src/context.c)
- Specification: [`docs/spec/builtins/scoping-constructs.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/scoping-constructs.md)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_clearall_remove_protect.c`](https://github.com/stblake/mathilda/blob/main/tests/test_clearall_remove_protect.c)
- Tests: [`tests/test_context.c`](https://github.com/stblake/mathilda/blob/main/tests/test_context.c)
- Tests: [`tests/test_mx.c`](https://github.com/stblake/mathilda/blob/main/tests/test_mx.c)

## Notes & additional examples

### Notes

- `EndPackage[]` ends the package opened by `BeginPackage`. It restores `$Context` and `$ContextPath` and puts the context of the package in front of `$ContextPath`. Its value is `Null`.
- Symbols that were created in the package context itself are public. Those made between ``Begin["`Private`"]`` and `End[]` have a longer full name and are not found by their short name.
- If a public name already exists in ``Global` ``, the one that comes first on the path is used.
- Attributes: `Protected`.
