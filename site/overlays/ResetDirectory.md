### Worked examples

```mathematica
In[1]:= old = Directory[]; SetDirectory[$TemporaryDirectory]; SetDirectory[$HomeDirectory]; Length[DirectoryStack[]]  (* two changes push two entries *)
```

```mathematica
In[1]:= ResetDirectory[] === AbsoluteFileName[$TemporaryDirectory]  (* the first pop returns to the temporary directory *)
```

```mathematica
In[1]:= ResetDirectory[] === old  (* the second returns to the start *)
```

```mathematica
In[1]:= DirectoryStack[]  (* the stack is empty again *)
```

```mathematica
In[1]:= Quiet[ResetDirectory[]] === old  (* on an empty stack it stays put (ResetDirectory::dtop) *)
```

### Notes

- `ResetDirectory[]` returns to the directory the most recent `SetDirectory` left, and returns that directory.
- On an empty stack it emits `ResetDirectory::dtop` and returns the current directory.
- Pair every `SetDirectory` with a `ResetDirectory`, so a script leaves the working directory as it found it.
- Attributes: `Protected`.
