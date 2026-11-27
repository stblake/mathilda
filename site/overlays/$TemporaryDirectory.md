### Worked examples

```mathematica
In[1]:= {StringQ[$TemporaryDirectory], DirectoryQ[$TemporaryDirectory]}  (* a string naming an existing directory *)
```

```mathematica
In[1]:= StringEndsQ[$TemporaryDirectory, "/"]  (* a trailing separator is stripped *)
```

```mathematica
In[1]:= f = FileNameJoin[{$TemporaryDirectory, "mthdoc_tmp_b5.txt"}]; WriteString[f, "scratch"]; Close[f];  (* a scratch file in the temporary directory *)
```

```mathematica
In[1]:= {FileType[f], ReadString[f]}  (* the file exists and reads back *)
```

```mathematica
In[1]:= DeleteFile[f]; FileExistsQ[f]  (* clean up: the file is gone *)
```

```mathematica
In[1]:= Attributes[$TemporaryDirectory]  (* the variable is Protected *)
```

### Notes

- The value comes from `TMPDIR`, else `TEMP` or `TMP`, else `/tmp` (`C:\Windows\Temp` on Windows).
- A trailing separator is dropped, so joining a leaf with `FileNameJoin` gives a clean path.
- The value is fixed at startup. Use unique file names under it, and `DeleteFile` what you create.
- Attributes: `Protected`.
