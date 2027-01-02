# Needs

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Needs["context`"]`**

loads the package for context\` with Get\["context\`"\] unless context\` is already in $Packages, then adds context\` to $ContextPath.

**`Needs["context`", "file"]`**

loads file instead when context\` is not already in $Packages.

**`Needs["context`" -> "alias`"]`**

loads context\` without adding it to $ContextPath and adds "alias\`" -\> "context\`" to $ContextAliases, so alias\`sym names context\`sym.

**`Needs["context`" -> None]`**

loads context\` and changes neither $ContextPath nor $ContextAliases.

<details>
<summary>Notes</summary>

Returns Null. If loading does not create context\`, Needs::nocont is issued and the value of the Get is returned ($Failed when no file was found).

</details>

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

MyPkg.m on $Path exports f

```mathematica
In[1]:= Needs["MyPkg`"]; f[3]
Out[1]= f[3]
```

Other` is not on $ContextPath

```mathematica
In[2]:= Needs["Other`" -> "O`"]; O`g[2]
Out[2]= O`g[2]
```

```mathematica
In[3]:= $ContextAliases
Out[3]= <||>
```

### Applications (7)

Write a tiny package to a temporary file

```mathematica
In[4]:= pkgFile = FileNameJoin[{$TemporaryDirectory, "mthB6NeedsDemo.m"}]; Export[pkgFile, "BeginPackage[\"B6Demo`\"]; sq::usage = \"sq[x]\"; Begin[\"`Private`\"]; sq[x_] := x^2; End[]; EndPackage[]", "Text"]; FileExistsQ[pkgFile]
Out[4]= True
```

Load it from that file; Needs returns Null

```mathematica
In[5]:= Needs["B6Demo`", pkgFile]
```

The exported symbol is reachable by its short name

```mathematica
In[6]:= sq[7]
Out[6]= 49
```

The context is recorded in $Packages and put at the front of $ContextPath

```mathematica
In[7]:= {MemberQ[$Packages, "B6Demo`"], First[$ContextPath]}
Out[7]= {True, "B6Demo`"}
```

The file is gone, yet Needs succeeds: an already loaded package is not read again

```mathematica
In[8]:= DeleteFile[pkgFile]; Needs["B6Demo`", pkgFile]
```

No file on $Path: Get::noopen, then Needs::nocont, and the value of Get is returned

```mathematica
In[9]:= Needs["NoSuchContextB6`"]
Out[9]= $Failed
```

Not a context name: Needs::cxt, and the call stays unevaluated

```mathematica
In[10]:= Needs["NoTick"]
Out[10]= Needs["NoTick"]
```

## Implementation notes

**Algorithm.** `builtin_needs` (`src/context.c`) parses the specification: a context string, or `"ctx`" -> "alias`"` or `-> None`. It validates the specification with `is_valid_context_name`, emitting `Needs::cxt`, `Needs::cxru` or `Needs::string` through `needs_msg`/`mth_message`. Unless `context_packages_contains(ctx)` reports the package as already loaded, it calls `readwrite_get` on the file, or on the context name resolved along `$Path`. The rule forms save and then restore `$ContextPath` around the load, which undoes the package's own `EndPackage` extension, and the alias form records the alias in `$ContextAliases`. If the context still does not exist afterwards, it emits `Needs::nocont` and returns `Get`'s value. Otherwise the plain form puts the context on `$ContextPath` with `path_prepend`, and the call returns `Null`.

**Data structures.** The `$Packages`, `$ContextPath` and `$ContextAliases` OwnValues, read and replaced through `own_value`/`publish_own`.

**Complexity / limits.** The cost of reading the package once, after which a call is a linear membership test on `$Packages`. Load-once is keyed on the context name, not the file, so a second `Needs` does not reload a changed or deleted file. Use `Get` to force a reload.

- `Protected`. Returns `Null`.
- Load-once: a context created by `BeginPackage` (from any file, or typed in)
  is listed in `$Packages`, and `Needs` does not read it again. `Get` always
  re-reads.
- `Get["ctx`"]` finds the file along `$Path` (see `Get`): ``"A`B`"`` is
  `A/B.m`, `A/B.wl`, `A/B/init.m`, `A/B/init.wl`, `A/B/Kernel/init.m` or
  `A/B/Kernel/init.wl`.
- The rule forms put back the `$ContextPath` the package's own `EndPackage`
  extended, so only the alias (if any) makes the context reachable.
- Messages, all through the Quiet/Check funnel:
  - `Needs::nocont` when the load does not create `ctx``. The value of the
    `Get` is returned (`$Failed`, after `Get::noopen`, when no file was found).
  - `Needs::cxt` for a string that is not a context name (`"NoTick"`,
    ``"`Rel`"``, ``"A``B`"``).
  - `Needs::cxru` for anything else at position 1, including a rule whose
    right side is neither a context string nor `None`.
  - `Needs::string` for a non-string file, `Needs::argt` for a wrong
    argument count. The call stays unevaluated.

**Attributes:** `Protected`.

## References

**See also:** [$Packages](../../expression-information/$Packages/), [$ContextPath](../../scoping-constructs/$ContextPath/), [$ContextAliases](../../expression-information/$ContextAliases/), [Protected](../../expression-information/Protected/), [Null](../../control-flow/Null/), [BeginPackage](../../scoping-constructs/BeginPackage/), [Get](../../file-io/Get/), [$Path](../../file-io/$Path/)

- Source: [`src/context.c`](https://github.com/stblake/mathilda/blob/main/src/context.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_context.c`](https://github.com/stblake/mathilda/blob/main/tests/test_context.c)
- Tests: [`tests/test_needs.c`](https://github.com/stblake/mathilda/blob/main/tests/test_needs.c)

## Notes & additional examples

### Notes

- `Needs["ctx`"]` calls `Get["ctx`"]` only when `ctx`` is not yet in `$Packages`. In either case it then puts `ctx`` on `$ContextPath`. `Needs["ctx`", "file"]` loads `"file"` instead.
- `Needs["ctx`" -> "alias`"]` keeps `ctx`` off `$ContextPath` and records the alias in `$ContextAliases`. `Needs["ctx`" -> None]` only loads the package.
- If the load does not create the context, `Needs::nocont` is emitted and `Get`'s value is returned (`$Failed` when no file was found). A malformed argument emits `Needs::cxt`, `Needs::cxru` or `Needs::string`.
- Attributes: `Protected`.
