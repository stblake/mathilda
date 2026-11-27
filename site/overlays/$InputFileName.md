### Worked examples

```mathematica
In[1]:= $InputFileName  (* empty outside any file read *)
```

```mathematica
In[1]:= f = FileNameJoin[{$TemporaryDirectory, "mthdoc_ifn_b5.m"}]; WriteString[f, "{$InputFileName === AbsoluteFileName[\"" <> f <> "\"], FileNameTake[$InputFileName]}"]; Close[f];  (* a file that inspects its own name *)
```

```mathematica
In[1]:= Get[f]  (* inside the read, the variable holds the absolute path *)
```

```mathematica
In[1]:= $InputFileName  (* restored to empty once Get returns *)
```

```mathematica
In[1]:= DeleteFile[f]  (* clean up *)
```

```mathematica
In[1]:= Attributes[$InputFileName]  (* no attributes *)
```

### Notes

- Set while a `-file` script runs, and while `Get` or an internal module load reads a file; restored afterwards, so nested reads see the innermost file.
- The path is made absolute with `realpath` (symlinks resolved), so it matches `AbsoluteFileName` of the file.
- Outside any file read, including at the interactive prompt, it is `""`.
- No attributes.
