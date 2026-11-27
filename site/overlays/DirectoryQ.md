### Worked examples

```mathematica
In[1]:= DirectoryQ[$TemporaryDirectory]  (* an existing directory *)
```

```mathematica
In[1]:= f = FileNameJoin[{$TemporaryDirectory, "mthdoc_dq_b5.txt"}]; WriteString[f, "x"]; Close[f]; DirectoryQ[f]  (* a regular file is not a directory *)
```

```mathematica
In[1]:= DeleteFile[f]; DirectoryQ[f]  (* nor is a missing path *)
```

```mathematica
In[1]:= DirectoryQ["~"]  (* a leading ~ expands to the home directory *)
```

```mathematica
In[1]:= {DirectoryQ[42], DirectoryQ[{"/"}]}  (* any non-file argument, a list included, is False *)
```

### Notes

- `DirectoryQ["name"]` is `True` only for an existing directory; symbolic links are followed.
- Any other argument, including a number or a list, gives `False` rather than staying unevaluated.
- `File["name"]` and a leading `~` are accepted.
- Attributes: `Protected`.
