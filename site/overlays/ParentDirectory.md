### Worked examples

```mathematica
In[1]:= ParentDirectory["/usr/bin"]  (* the parent of an existing directory *)
```

```mathematica
In[1]:= ParentDirectory["/usr/bin", 2]  (* a second argument climbs n levels *)
```

```mathematica
In[1]:= ParentDirectory["/"]  (* the root is its own parent *)
```

```mathematica
In[1]:= ParentDirectory["/usr", 5]  (* climbing stops at the root *)
```

```mathematica
In[1]:= ParentDirectory[] === ParentDirectory[Directory[]]  (* no argument means the working directory *)
```

```mathematica
In[1]:= Quiet[ParentDirectory["/no/such/mthdoc"]]  (* a missing directory stays unevaluated (ParentDirectory::dirnex) *)
```

### Notes

- `ParentDirectory["dir"]` requires an existing directory and returns a canonical absolute path with no trailing separator.
- For a purely textual parent of any name, use `DirectoryName`, which keeps a trailing separator and needs no filesystem.
- `ParentDirectory["dir", n]` climbs `n` levels; the root is its own parent.
- Attributes: `Protected`.
