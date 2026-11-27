### Worked examples

```mathematica
In[1]:= AbsoluteFileName["."] === Directory[]  (* the working directory, canonical *)
```

```mathematica
In[1]:= AbsoluteFileName["/usr/bin/../bin"]  (* dot-dot components are resolved *)
```

```mathematica
In[1]:= f = FileNameJoin[{$TemporaryDirectory, "mthdoc_abs_b5.txt"}]; WriteString[f, "x"]; Close[f];  (* create a file *)
```

```mathematica
In[1]:= AbsoluteFileName[f] === AbsoluteFileName[AbsoluteFileName[f]]  (* the result is a fixed point *)
```

```mathematica
In[1]:= FileNameTake[AbsoluteFileName[f]]  (* the leaf name is kept *)
```

```mathematica
In[1]:= DeleteFile[f]; Quiet[AbsoluteFileName[f]]  (* a missing path gives $Failed (with AbsoluteFileName::fdnfnd) *)
```

### Notes

- The argument must name an existing file or directory; otherwise the result is `$Failed` with `AbsoluteFileName::fdnfnd`.
- Symbolic links and `..` are resolved, so the result is canonical and can differ from a path that was already absolute.
- `File["name"]` and a leading `~` are accepted.
- Attributes: `Protected`.
