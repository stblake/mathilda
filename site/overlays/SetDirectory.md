### Worked examples

```mathematica
In[1]:= old = Directory[];  (* remember where we are *)
```

```mathematica
In[1]:= SetDirectory[$TemporaryDirectory] === AbsoluteFileName[$TemporaryDirectory]  (* returns the new directory, canonicalised *)
```

```mathematica
In[1]:= DirectoryStack[] === {old}  (* the old directory was pushed *)
```

```mathematica
In[1]:= Quiet[SetDirectory["/no/such/dir/mthdoc"]]  (* an unusable directory gives $Failed (with SetDirectory::cdir) *)
```

```mathematica
In[1]:= Length[DirectoryStack[]]  (* the stack is unchanged by the failure *)
```

```mathematica
In[1]:= ResetDirectory[] === old  (* restore the starting directory *)
```

```mathematica
In[1]:= SetDirectory[] === AbsoluteFileName[$HomeDirectory]  (* with no argument, go home *)
```

```mathematica
In[1]:= ResetDirectory[] === old  (* and back again *)
```

### Notes

- `SetDirectory["dir"]` makes `dir` the working directory and pushes the old one onto `DirectoryStack[]`; `SetDirectory[]` goes to `$HomeDirectory`.
- The return value is the new working directory as a canonical absolute path.
- An unusable directory emits `SetDirectory::cdir`, returns `$Failed`, and leaves the stack alone.
- `File["dir"]` and a leading `~` are accepted. Attributes: `Protected`.
