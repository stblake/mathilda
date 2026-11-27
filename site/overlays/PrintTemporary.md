### Worked examples

```mathematica
In[1]:= PrintTemporary["working..."]  (* the text is printed; the returned value is Null *)
```

```mathematica
In[1]:= PrintTemporary["a = ", 1 + 1]  (* several arguments are printed side by side, as with Print *)
```

```mathematica
In[1]:= Table[PrintTemporary["step ", i]; i^2, {i, 3}]  (* a progress message inside a loop does not change the result *)
```

```mathematica
In[1]:= res = PrintTemporary["done"]; res === Null  (* the value is Null *)
```

```mathematica
In[1]:= Attributes[PrintTemporary]  (* only Protected *)
```

### Notes

- `PrintTemporary` uses the same C routine as `Print` (`builtin_print`). It writes its arguments in sequence, ends with a newline, flushes and returns `Null`.
- With no notebook front end there is nothing to remove the output later, so it stays visible. This differs from a notebook, where the temporary cell disappears once the evaluation finishes.
- Its display rules behave as `Print`'s: user `Format` definitions are not applied.
