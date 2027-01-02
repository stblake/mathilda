# BeginPackage

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BeginPackage["ctx`"]`**

sets the current context to "ctx\`" and restricts

**`BeginPackage["ctx`", {"need1`", ...}]`**

additionally prepends the

<details>
<summary>Notes</summary>

$ContextPath to {"ctx\`", "System\`"}, matching the standard package prologue. listed contexts to $ContextPath.

</details>

## Examples (13)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (13)

Before the package

```mathematica
In[1]:= {$Context, $ContextPath}
Out[1]= {"Global`", {"Global`", "Mathilda`", "System`"}}
```

New symbols now belong to the package, and only its own and the system symbols are found

```mathematica
In[2]:= BeginPackage["Geometry`"]; {$Context, $ContextPath}
Out[2]= {"Geometry`", {"Geometry`", "System`"}}
```

Naming area makes it public; then the private part begins

```mathematica
In[3]:= area; Begin["`Private`"]
Out[3]= "Geometry`Private`"
```

```mathematica
In[4]:= half[x_] := x/2; area[b_, h_] := half[b h]; $Context
Out[4]= "Geometry`Private`"

In[5]:= End[]
Out[5]= "Geometry`Private`"
```

The package stays on the search path

```mathematica
In[6]:= EndPackage[]; {$Context, First[$ContextPath]}
Out[6]= {"Global`", "Geometry`"}
```

```mathematica
In[7]:= area[3, 4]
Out[7]= 6
```

The helper is not visible outside

```mathematica
In[8]:= {Names["Geometry`*"], half[10]}
Out[8]= {{"area"}, half[10]}
```

The second argument lists the packages that this one uses

```mathematica
In[9]:= BeginPackage["Solids`", {"Geometry`"}]; $ContextPath
Out[9]= {"Solids`", "Geometry`", "System`"}
```

```mathematica
In[10]:= prism[b_, h_, l_] := area[b, h] l; EndPackage[]; prism[3, 4, 10]
Out[10]= 60

In[11]:= {MemberQ[$Packages, "Geometry`"], MemberQ[$Packages, "Solids`"]}
Out[11]= {True, True}
```

A context name ends in a backquote

```mathematica
In[12]:= Quiet[Check[BeginPackage["Geometry"], "not a context"]]
Out[12]= "not a context"
```

```mathematica
In[13]:= Attributes[BeginPackage]
Out[13]= {Protected}
```

## Implementation notes

**Algorithm.** `builtin_begin_package` checks that the first argument is a string and reads the optional list of needed contexts, then calls `context_begin_package`. The name must be absolute, not beginning with a backquote, and must end in one; otherwise `BeginPackage::cxt` is issued and the call stays unevaluated. The function

1. pushes a frame of the kind `FRAME_PACKAGE` with the current context and a copy of the search path;
2. makes the new context the current one;
3. replaces the search path by the new context, the needed contexts without repetitions, and ``System` ``;
4. adds the context to `$Packages`.

`$Context` and `$ContextPath` are then published again as values of these symbols. The result is `Null`.

**Data structures.** A linked stack of `CtxFrame` records, which `Begin`, `End` and `EndPackage` use as well. Contexts are plain strings; the parser asks this module to which context a new name belongs.

**Complexity / limits.** Linear in the length of the search path. Files are not loaded: a needed context is only put on the path, and `Needs` or `Get` has to read the package. Attributes: `Protected`.

**Attributes:** `Protected`.

## References

- Source: [`src/context.c`](https://github.com/stblake/mathilda/blob/main/src/context.c)
- Specification: [`docs/spec/builtins/scoping-constructs.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/scoping-constructs.md)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_clearall_remove_protect.c`](https://github.com/stblake/mathilda/blob/main/tests/test_clearall_remove_protect.c)
- Tests: [`tests/test_context.c`](https://github.com/stblake/mathilda/blob/main/tests/test_context.c)
- Tests: [`tests/test_import_url.c`](https://github.com/stblake/mathilda/blob/main/tests/test_import_url.c)

## Notes & additional examples

### Notes

- ``BeginPackage["name`"]`` makes ``name` `` the current context and sets `$ContextPath` to ``{"name`", "System`"}``, so that symbols of the session cannot get into the package by accident. Its value is `Null`.
- ``BeginPackage["name`", {"need1`", ...}]`` puts the contexts of other packages on the path as well.
- `EndPackage[]` restores the former state and puts the new context in front of `$ContextPath`.
- Symbols are created when an input is read, not when it is evaluated. Put `BeginPackage`, `Begin`, `End` and the definitions on separate inputs or lines of a file.
- Attributes: `Protected`.
