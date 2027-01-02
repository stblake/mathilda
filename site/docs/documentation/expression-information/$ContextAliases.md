# $ContextAliases

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

$ContextAliases is an Association of context aliases "alias\`" -\> "ctx\`": a symbol written alias\`name is read as ctx\`name. Needs\["ctx\`" -\> "alias\`"\] adds entries; it may also be assigned directly.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

A fresh session has no aliases

```mathematica
In[1]:= $ContextAliases
Out[1]= <||>
```

The aliases are held in an Association

```mathematica
In[2]:= Head[$ContextAliases]
Out[2]= Association
```

Load a temporary package under an alias; the alias now maps to the real context

```mathematica
In[3]:= pkg = FileNameJoin[{$TemporaryDirectory, "mthB6AliasDemo.m"}]; Export[pkg, "BeginPackage[\"B6Alias`\"]; cube::usage = \"cube[x]\"; Begin[\"`Private`\"]; cube[x_] := x^3; End[]; EndPackage[]", "Text"]; Needs["B6Alias`" -> "ba`", pkg]; $ContextAliases
Out[3]= <|"ba`" -> "B6Alias`"|>
```

A qualified name written with the alias reaches the package's symbol

```mathematica
In[4]:= ba`cube[2]
Out[4]= 8
```

The aliased package stays off $ContextPath

```mathematica
In[5]:= MemberQ[$ContextPath, "B6Alias`"]
Out[5]= False
```

Remove the temporary package file

```mathematica
In[6]:= DeleteFile[pkg]
```

## Implementation notes

**Algorithm.** `context_init` (`src/context.c`) publishes an empty `Association` with `publish_own`. `Needs["ctx`" -> "alias`"]` adds a key through `add_alias`, which updates the `Association` in place, or rebuilds it from its valid rules when the value is a list or malformed. While a qualified name is being resolved, `alias_rewrite` reads `$ContextAliases` defensively: it accepts an `Association` or a `List` of rules and skips entries that are not context strings. It rewrites the longest matching alias prefix, so `al`x` becomes `Pkg`x`.

**Data structures.** An ordinary OwnValue (an `Association` of string rules). The context code reads it directly through `own_value`.

**Complexity / limits.** Each qualified-name lookup is linear in the number of aliases. The value is user-assignable, and malformed entries are ignored rather than rejected.

**Attributes:** none registered.

## References

**See also:** [$Packages](../../expression-information/$Packages/), [Needs](../../expression-information/Needs/), [Association](../../data-structures/Association/), [List](../../lists-and-iteration/List/)

- Source: [`src/context.c`](https://github.com/stblake/mathilda/blob/main/src/context.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_needs.c`](https://github.com/stblake/mathilda/blob/main/tests/test_needs.c)

## Notes & additional examples

### Notes

- `$ContextAliases` is an `Association` of `"alias`" -> "Context`"` rules. A qualified name `alias`x` is read as `Context`x`. When several aliases match, the longest one wins.
- `Needs["Ctx`" -> "alias`"]` adds an entry and keeps `Ctx`` off `$ContextPath`. The value can also be assigned directly, and a list of rules is accepted as well as an `Association`.
- Entries that are not context strings are ignored when names are resolved.
