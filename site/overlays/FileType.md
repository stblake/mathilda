### Worked examples

```mathematica
In[1]:= FileType[$TemporaryDirectory]  (* an existing directory *)
```

```mathematica
In[1]:= f = FileNameJoin[{$TemporaryDirectory, "mthdoc_ft_b5.txt"}]; WriteString[f, "x"]; Close[f]; FileType[f]  (* a regular file *)
```

```mathematica
In[1]:= FileType[File[f]]  (* File objects are accepted *)
```

```mathematica
In[1]:= DeleteFile[f]; FileType[f]  (* nothing there: None *)
```

```mathematica
In[1]:= FileType["~"]  (* a leading ~ is the home directory *)
```

### Notes

- `FileType["name"]` is `File`, `Directory`, or `None` when nothing exists there.
- Symbolic links are followed.
- A non-file argument emits `FileType::badfile` and the call stays unevaluated.
- Attributes: `Protected`.
