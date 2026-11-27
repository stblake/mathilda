### Worked examples

```mathematica
In[1]:= pkgFile = FileNameJoin[{$TemporaryDirectory, "mthB6NeedsDemo.m"}]; Export[pkgFile, "BeginPackage[\"B6Demo`\"]; sq::usage = \"sq[x]\"; Begin[\"`Private`\"]; sq[x_] := x^2; End[]; EndPackage[]", "Text"]; FileExistsQ[pkgFile]  (* write a tiny package to a temporary file *)
```

```mathematica
In[1]:= Needs["B6Demo`", pkgFile]  (* load it from that file; Needs returns Null *)
```

```mathematica
In[1]:= sq[7]  (* the exported symbol is reachable by its short name *)
```

```mathematica
In[1]:= {MemberQ[$Packages, "B6Demo`"], First[$ContextPath]}  (* the context is recorded in $Packages and put at the front of $ContextPath *)
```

```mathematica
In[1]:= DeleteFile[pkgFile]; Needs["B6Demo`", pkgFile]  (* the file is gone, yet Needs succeeds: an already loaded package is not read again *)
```

```mathematica
In[1]:= Needs["NoSuchContextB6`"]  (* no file on $Path: Get::noopen, then Needs::nocont, and the value of Get is returned *)
```

```mathematica
In[1]:= Needs["NoTick"]  (* not a context name: Needs::cxt, and the call stays unevaluated *)
```

### Notes

- `Needs["ctx`"]` calls `Get["ctx`"]` only when `ctx`` is not yet in `$Packages`. In either case it then puts `ctx`` on `$ContextPath`. `Needs["ctx`", "file"]` loads `"file"` instead.
- `Needs["ctx`" -> "alias`"]` keeps `ctx`` off `$ContextPath` and records the alias in `$ContextAliases`. `Needs["ctx`" -> None]` only loads the package.
- If the load does not create the context, `Needs::nocont` is emitted and `Get`'s value is returned (`$Failed` when no file was found). A malformed argument emits `Needs::cxt`, `Needs::cxru` or `Needs::string`.
- Attributes: `Protected`.
