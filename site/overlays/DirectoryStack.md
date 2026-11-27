### Worked examples

```mathematica
In[1]:= DirectoryStack[]  (* empty at the start of a session *)
```

```mathematica
In[1]:= old = Directory[]; SetDirectory[$TemporaryDirectory]; SetDirectory[$HomeDirectory]; Length[DirectoryStack[]]  (* one entry per SetDirectory *)
```

```mathematica
In[1]:= DirectoryStack[] === {AbsoluteFileName[$TemporaryDirectory], old}  (* the most recent entry comes first *)
```

```mathematica
In[1]:= ResetDirectory[]; ResetDirectory[]; DirectoryStack[]  (* two pops empty it again *)
```

```mathematica
In[1]:= Directory[] === old  (* and the session is back where it started *)
```

### Notes

- `DirectoryStack[]` lists the directories `SetDirectory` left behind, most recent first.
- `ResetDirectory[]` returns to the first entry and removes it.
- Arguments are ignored, so `DirectoryStack[1]` is the stack too.
- Attributes: `Protected`.
