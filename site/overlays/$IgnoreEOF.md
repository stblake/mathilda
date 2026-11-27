### Worked examples

```mathematica
In[1]:= $IgnoreEOF  (* the default *)
```

```mathematica
In[1]:= Head[$IgnoreEOF]  (* a plain Boolean symbol value *)
```

```mathematica
In[1]:= Block[{$IgnoreEOF = True}, $IgnoreEOF]  (* it can be scoped *)
```

```mathematica
In[1]:= $IgnoreEOF  (* the Block restored it *)
```

```mathematica
In[1]:= Attributes[$IgnoreEOF]  (* not Protected: it is a user setting *)
```

```mathematica
In[1]:= Context[$IgnoreEOF]
```

### Notes

- `$IgnoreEOF` controls what an end-of-file character typed at a terminal does inside a `Dialog`. With `False`, the default, it ends the dialog with the value of its last line. With `True`, it is ignored, and the dialog continues until a `Return`.
- It applies only to a dialog reading from an interactive terminal. At the end of a pipe or a `-file` script the dialog ends whatever the value, and the top-level REPL does not consult it.
- Only the symbol `True` enables it; any other value behaves as `False`.
- See also: `Dialog`, `Return`.
