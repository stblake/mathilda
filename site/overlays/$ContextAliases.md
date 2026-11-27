### Worked examples

```mathematica
In[1]:= $ContextAliases  (* a fresh session has no aliases *)
```

```mathematica
In[1]:= Head[$ContextAliases]  (* the aliases are held in an Association *)
```

```mathematica
In[1]:= pkg = FileNameJoin[{$TemporaryDirectory, "mthB6AliasDemo.m"}]; Export[pkg, "BeginPackage[\"B6Alias`\"]; cube::usage = \"cube[x]\"; Begin[\"`Private`\"]; cube[x_] := x^3; End[]; EndPackage[]", "Text"]; Needs["B6Alias`" -> "ba`", pkg]; $ContextAliases  (* load a temporary package under an alias; the alias now maps to the real context *)
```

```mathematica
In[1]:= ba`cube[2]  (* a qualified name written with the alias reaches the package's symbol *)
```

```mathematica
In[1]:= MemberQ[$ContextPath, "B6Alias`"]  (* the aliased package stays off $ContextPath *)
```

```mathematica
In[1]:= DeleteFile[pkg]  (* remove the temporary package file *)
```

### Notes

- `$ContextAliases` is an `Association` of `"alias`" -> "Context`"` rules. A qualified name `alias`x` is read as `Context`x`. When several aliases match, the longest one wins.
- `Needs["Ctx`" -> "alias`"]` adds an entry and keeps `Ctx`` off `$ContextPath`. The value can also be assigned directly, and a list of rules is accepted as well as an `Association`.
- Entries that are not context strings are ignored when names are resolved.
