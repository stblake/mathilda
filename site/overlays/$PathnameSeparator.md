### Worked examples

```mathematica
In[1]:= $PathnameSeparator  (* the host separator *)
```

```mathematica
In[1]:= StringLength[$PathnameSeparator]  (* always a single character *)
```

```mathematica
In[1]:= FileNameJoin[{"a", "b", "c.txt"}] === StringRiffle[{"a", "b", "c.txt"}, $PathnameSeparator]  (* the separator FileNameJoin uses by default *)
```

```mathematica
In[1]:= StringSplit[FileNameJoin[{"x", "y", "z"}], $PathnameSeparator]  (* split a joined name back apart *)
```

```mathematica
In[1]:= Attributes[$PathnameSeparator]  (* the variable is Protected *)
```

### Notes

- `"/"` on Unix and macOS, `"\\"` on Windows.
- It is the default separator of `FileNameJoin`; an explicit `OperatingSystem` option on `FileNameJoin` or `FileNameSplit` overrides it per call.
- Attributes: `Protected`.
