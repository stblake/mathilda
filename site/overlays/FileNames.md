### Worked examples

```mathematica
In[1]:= fs = FileNameJoin[{$TemporaryDirectory, #}] & /@ {"mthdoc_fn_a.m", "mthdoc_fn_b.m", "mthdoc_fn_c.txt", "mthdoc_fn_D.M"}; Scan[(WriteString[#, "1"]; Close[#]) &, fs];  (* four scratch files *)
```

```mathematica
In[1]:= FileNameTake /@ FileNames["mthdoc_fn_*", $TemporaryDirectory]  (* a wildcard form in a given directory *)
```

```mathematica
In[1]:= FileNameTake /@ FileNames["mthdoc_fn_*.m", $TemporaryDirectory, IgnoreCase -> False]  (* case-sensitive matching *)
```

```mathematica
In[1]:= FileNameTake /@ FileNames["mthdoc_fn_*.m", $TemporaryDirectory, IgnoreCase -> True]  (* case-insensitive matching also picks up .M *)
```

```mathematica
In[1]:= FileNameTake /@ FileNames[{"mthdoc_fn_*.txt", "mthdoc_fn_a*"}, $TemporaryDirectory]  (* a list of forms, merged and sorted *)
```

```mathematica
In[1]:= FileNameTake /@ FileNames[RegularExpression["mthdoc_fn_[ab]\\.m"], $TemporaryDirectory]  (* a regular expression *)
```

```mathematica
In[1]:= SetDirectory[$TemporaryDirectory]; r = FileNames["mthdoc_fn_*.txt", IgnoreCase -> False]; ResetDirectory[]; r  (* without a directory argument, names in the working directory come back bare *)
```

```mathematica
In[1]:= DeleteFile[fs]; FileNames["mthdoc_fn_*", $TemporaryDirectory]  (* clean up: nothing matches now *)
```

### Notes

- Forms may be string patterns (`*` matches any run of characters), `StringExpression`s, `RegularExpression`s, or a list of these; they match each entry's name.
- The result is sorted canonically without duplicates, and directories count as entries.
- The default `IgnoreCase -> Automatic` follows the host: case-insensitive on macOS and Windows, case-sensitive elsewhere. Pass it explicitly for portable results.
- The third argument is the depth (`Infinity` for the whole tree). Symlinked directories are not followed. Attributes: `Protected`.
