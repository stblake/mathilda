### Worked examples

```mathematica
In[1]:= s = StringToStream["x + 1\n2 y\n3"];  (* an input stream over a string *)
```

```mathematica
In[1]:= {Head[s], First[s]}  (* an InputStream named "String" *)
```

```mathematica
In[1]:= Read[s]  (* read one expression *)
```

```mathematica
In[1]:= ReadList[s]  (* the remaining expressions *)
```

```mathematica
In[1]:= Close[s]  (* Close returns the stream name *)
```

```mathematica
In[1]:= t = StringToStream["3.5 7 abc"]; {Read[t, Number], Read[t, Number], Read[t, Word]}  (* typed reads work as on a file *)
```

```mathematica
In[1]:= Close[t]; Quiet[StringToStream[42]]  (* a non-string gives $Failed (with StringToStream::string) *)
```

### Notes

- `StringToStream["string"]` opens an input stream over a copy of the string, as `InputStream["String", id]`.
- `Read`, `ReadList`, `ReadString`, `Skip`, `StreamPosition`, `SetStreamPosition` and `Close` work on it exactly as on a file stream; `Close` returns `"String"`.
- The id differs per call, so compare streams by handle, not by printed form.
- A non-string argument emits `StringToStream::string` and gives `$Failed`. Attributes: `Protected`.
