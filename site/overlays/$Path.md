### Worked examples

```mathematica
In[1]:= $Path  (* the default search path is just the working directory *)
```

```mathematica
In[1]:= f = FileNameJoin[{$TemporaryDirectory, "mthdoc_path_b5.m"}]; WriteString[f, "Range[4]^2"]; Close[f];  (* a file outside the working directory *)
```

```mathematica
In[1]:= Quiet[Get["mthdoc_path_b5.m"]]  (* a bare name is not found with the default path *)
```

```mathematica
In[1]:= Block[{$Path = Append[$Path, $TemporaryDirectory]}, Get["mthdoc_path_b5.m"]]  (* adding the temporary directory lets Get find it *)
```

```mathematica
In[1]:= g = FileNameJoin[{$TemporaryDirectory, "MthDocPkgB5.m"}]; WriteString[g, "BeginPackage[\"MthDocPkgB5`\"]; mthDocB5Val = 99; EndPackage[];"]; Close[g];  (* a one-line package file *)
```

```mathematica
In[1]:= Block[{$Path = {$TemporaryDirectory}}, Get["MthDocPkgB5`"]]; MthDocPkgB5`mthDocB5Val  (* a context name maps to Name.m along the path *)
```

```mathematica
In[1]:= $Path  (* Block restored the default *)
```

```mathematica
In[1]:= DeleteFile[{f, g}]  (* clean up *)
```

### Notes

- `$Path` is the list of directories that `Get` and `Needs` search, in order, for a relative file name or a package context. The default is `{"."}`.
- A context ``"A`B`"`` is looked for as `A/B.m`, `A/B.wl`, `A/B/init.m`, `A/B/init.wl`, `A/B/Kernel/init.m` and `A/B/Kernel/init.wl` under each directory.
- Extend it with `AppendTo[$Path, "dir"]`, or scope a change with `Block`.
- It has no attributes, so it can be assigned. A value that is not a list falls back to searching `"."`.
