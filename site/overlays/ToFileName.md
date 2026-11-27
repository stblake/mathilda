### Worked examples

```mathematica
In[1]:= ToFileName[{"a", "b"}, "c.m"]  (* directories and a file name *)
```

```mathematica
In[1]:= ToFileName[{"a", "b"}]  (* directories alone end with a separator *)
```

```mathematica
In[1]:= ToFileName["a", "c.m"]  (* a single directory string *)
```

```mathematica
In[1]:= ToFileName[{"/", "usr", "lib"}, "x.so"]  (* a separator-only piece is the root *)
```

```mathematica
In[1]:= ToFileName[{"a/", "", "/b"}, "c"]  (* empty pieces are skipped and separators never double *)
```

```mathematica
In[1]:= ToFileName[{"a", "b"}, "c.m"] === FileNameJoin[{"a", "b", "c.m"}]  (* the same result as FileNameJoin here *)
```

### Notes

- `ToFileName` is the legacy file-name builder; `FileNameJoin` is the modern equivalent.
- Each directory is followed by exactly one `/`, so `ToFileName[{"a", "b"}]` is `"a/b/"`.
- Empty pieces are skipped, and doubled separators are collapsed at the joins.
- Attributes: `Protected`.
