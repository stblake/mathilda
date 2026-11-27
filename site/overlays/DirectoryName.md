### Worked examples

```mathematica
In[1]:= DirectoryName["/usr/local/bin/x"]  (* the directory part keeps its trailing separator *)
```

```mathematica
In[1]:= DirectoryName["/usr/local/bin/x", 2]  (* a second argument repeats the step *)
```

```mathematica
In[1]:= DirectoryName["a//b///c.txt"]  (* runs of separators collapse to one *)
```

```mathematica
In[1]:= DirectoryName["c.txt"]  (* a bare name has no directory part *)
```

```mathematica
In[1]:= DirectoryName["/a/b/"]  (* a trailing separator is dropped before the last component *)
```

```mathematica
In[1]:= DirectoryName["a\\b\\c.txt", OperatingSystem -> "Windows"]  (* Windows conventions treat a backslash as a separator *)
```

```mathematica
In[1]:= DirectoryName[File["/x/y/z.m"]]  (* File objects are accepted *)
```

### Notes

- `DirectoryName["name"]` is purely textual; the file need not exist.
- The result keeps a trailing separator (`"/usr/local/bin/"`), unlike `ParentDirectory`, which returns a canonical path without one and requires the directory to exist.
- `DirectoryName["name", n]` applies the step `n` times. `OperatingSystem -> "Windows"` also treats `\` as a separator.
- It does not thread over lists. Attributes: `Protected`.
