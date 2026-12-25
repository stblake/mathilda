# DeclarePackage

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`DeclarePackage["context`", {"name1", "name2", ...}]`**

declares that Needs\["context\`"\]

<details>
<summary>Notes</summary>

should automatically be executed if a symbol with any of the specified names is ever used. The symbols are created in context\`, which is put on $ContextPath; returns "context\`".

</details>

## Examples (1)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= DeclarePackage["FreshTestPkg`", {"freshTestF"}]
Out[1]= "FreshTestPkg`"
```

## Implementation notes

**Attributes:** `Protected`.

## References

**See also:** [$ContextPath](../../scoping-constructs/$ContextPath/), [OwnValues](../../assignment-and-rules/OwnValues/)

- Source: [`src/context.c`](https://github.com/stblake/mathilda/blob/main/src/context.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_context.c`](https://github.com/stblake/mathilda/blob/main/tests/test_context.c)
