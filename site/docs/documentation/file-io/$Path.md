# $Path

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

$Path is the list of directories (strings) that Get and Needs search, in order, for a relative file name or a package context. Default {"."}; extend it with AppendTo\[$Path, "dir"\].

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= $Path
Out[1]= {"."}

In[2]:= f = FileNameJoin[{$TemporaryDirectory, "mthdoc_spec_path.m"}]; WriteString[f, "Range[4]^2"]; Close[f]; Block[{$Path = {$TemporaryDirectory}}, Get["mthdoc_spec_path.m"]]
Out[2]= {1, 4, 9, 16}

In[3]:= DeleteFile[f]; {$Path, FileExistsQ[f]}
Out[3]= {{"."}, False}

In[4]:= Attributes[$Path]
Out[4]= {}
```

### Applications (8)

The default search path is just the working directory

```mathematica
In[5]:= $Path
Out[5]= {"."}
```

A file outside the working directory

```mathematica
In[6]:= f = FileNameJoin[{$TemporaryDirectory, "mthdoc_path_b5.m"}]; WriteString[f, "Range[4]^2"]; Close[f];
```

A bare name is not found with the default path

```mathematica
In[7]:= Quiet[Get["mthdoc_path_b5.m"]]
Out[7]= $Failed
```

Adding the temporary directory lets Get find it

```mathematica
In[8]:= Block[{$Path = Append[$Path, $TemporaryDirectory]}, Get["mthdoc_path_b5.m"]]
Out[8]= {1, 4, 9, 16}
```

A one-line package file

```mathematica
In[9]:= g = FileNameJoin[{$TemporaryDirectory, "MthDocPkgB5.m"}]; WriteString[g, "BeginPackage[\"MthDocPkgB5`\"]; mthDocB5Val = 99; EndPackage[];"]; Close[g];
```

A context name maps to Name.m along the path

```mathematica
In[10]:= Block[{$Path = {$TemporaryDirectory}}, Get["MthDocPkgB5`"]]; MthDocPkgB5`mthDocB5Val
Out[10]= 99
```

Block restored the default

```mathematica
In[11]:= $Path
Out[11]= {"."}
```

Clean up

```mathematica
In[12]:= DeleteFile[{f, g}]
```

## Implementation notes

**Algorithm.** Not a builtin: an ordinary assignable variable. `readwrite_init` sets its OwnValue to `{"."}`. When `Get` (and so `Needs`) is given a relative file name that does not open as given, or a context name such as ``"A`B`"``, `readwrite_resolve` calls `rw_search_path`, which tries `<dir>/<name>` for each string entry of `$Path` in order and takes the first readable candidate.

**Data structures.** A `List` of strings held as the OwnValue of `SYM_DollarPath`. Each candidate is built with `rw_join`. A context name is turned into a stem (`A/B`) and tried with the suffixes `.m`, `.wl`, `/init.m`, `/init.wl`, `/Kernel/init.m` and `/Kernel/init.wl`.

**Complexity / limits.** One readability probe per directory per suffix, so a lookup is O(entries × suffixes). Empty strings and non-string entries are skipped; a `$Path` that is not a `List` searches only `"."`. An absolute name never consults `$Path`.

**Attributes:** none registered.

## References

**See also:** [Get](../../file-io/Get/), [Needs](../../expression-information/Needs/), [List](../../other-advanced/List/), [Block](../../scoping-constructs/Block/)

- Source: [`src/readwrite.c`](https://github.com/stblake/mathilda/blob/main/src/readwrite.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)

## Notes & additional examples

### Notes

- `$Path` is the list of directories that `Get` and `Needs` search, in order, for a relative file name or a package context. The default is `{"."}`.
- A context ``"A`B`"`` is looked for as `A/B.m`, `A/B.wl`, `A/B/init.m`, `A/B/init.wl`, `A/B/Kernel/init.m` and `A/B/Kernel/init.wl` under each directory.
- Extend it with `AppendTo[$Path, "dir"]`, or scope a change with `Block`.
- It has no attributes, so it can be assigned. A value that is not a list falls back to searching `"."`.
