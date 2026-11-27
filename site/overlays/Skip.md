### Worked examples

```mathematica
In[1]:= s = StringToStream["10 20 30 40 50"];  (* a stream of numbers *)
```

```mathematica
In[1]:= Read[s, Number]  (* read one *)
```

```mathematica
In[1]:= Skip[s, Number]  (* skip the next; Null on success *)
```

```mathematica
In[1]:= Read[s, Number]  (* so the next read sees the third *)
```

```mathematica
In[1]:= Skip[s, Number, 5]  (* skipping past the end gives EndOfFile *)
```

```mathematica
In[1]:= Close[s]; t = StringToStream["line1\nline2\nline3"]; Skip[t, Record]; Read[t, Record]  (* skip a whole record *)
```

```mathematica
In[1]:= Close[t]  (* close the stream *)
```

### Notes

- `Skip[stream, type]` reads and discards one object exactly as `Read` would read it; `Skip[stream, type, n]` skips `n`.
- It returns `Null`, or `EndOfFile` if the stream ends first.
- Options such as `RecordSeparators` and `WordSeparators` are passed through to `Read`.
- Attributes: `Protected`.
