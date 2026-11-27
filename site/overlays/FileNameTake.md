### Worked examples

```mathematica
In[1]:= FileNameTake["a/b/c.txt"]  (* the last component by default *)
```

```mathematica
In[1]:= FileNameTake["a/b/c.txt", 2]  (* the first two components, rejoined *)
```

```mathematica
In[1]:= FileNameTake["a/b/c.txt", -2]  (* the last two *)
```

```mathematica
In[1]:= FileNameTake["a/b/c.txt", {2}]  (* just the second *)
```

```mathematica
In[1]:= FileNameTake["/a/b/c.txt", 1]  (* the root is a component of an absolute name *)
```

```mathematica
In[1]:= {FileNameTake["a/b/c.txt", {5}], FileNameTake["a/b/c.txt", 10]}  (* an index out of range gives ""; a count is capped at the whole name *)
```

```mathematica
In[1]:= FileNameTake["a/b/"]  (* a trailing separator is ignored *)
```

### Notes

- Components are those `FileNameSplit` gives: a leading separator is the root component, and empty components are dropped.
- Specs: none (the last component), `n` or `-n` (first or last n; the whole name if fewer), `{k}`, and `{m, k}`.
- An index outside the name gives `""` rather than an error; an unrecognised spec emits `FileNameTake::seqso`.
- Purely textual. Attributes: `Protected`.
