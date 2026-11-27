### Worked examples

```mathematica
In[1]:= f = FileNameJoin[{$TemporaryDirectory, "mthdoc_del_b5.txt"}]; WriteString[f, "x"]; Close[f]; FileExistsQ[f]  (* create a file *)
```

```mathematica
In[1]:= DeleteFile[f]  (* Null on success *)
```

```mathematica
In[1]:= FileExistsQ[f]  (* the file is gone *)
```

```mathematica
In[1]:= Quiet[DeleteFile[f]]  (* deleting it again gives $Failed (with DeleteFile::fdnfnd) *)
```

```mathematica
In[1]:= Quiet[DeleteFile[$TemporaryDirectory]]  (* a directory is refused (DeleteFile::fdir) *)
```

```mathematica
In[1]:= gs = FileNameJoin[{$TemporaryDirectory, #}] & /@ {"mthdoc_del_b5a.txt", "mthdoc_del_b5b.txt"}; Scan[(WriteString[#, "y"]; Close[#]) &, gs]; DeleteFile[gs]  (* a list deletes every file *)
```

```mathematica
In[1]:= FileExistsQ /@ gs  (* both are gone *)
```

### Notes

- `DeleteFile["file"]` or `DeleteFile[{"file1", ...}]` returns `Null` on success and `$Failed` if any file is missing, is a directory, or cannot be removed.
- In a list, the remaining files are still deleted after a failure.
- A directory is never deleted (`DeleteFile::fdir`).
- `File["name"]` and a leading `~` are accepted. Attributes: `Protected`.
