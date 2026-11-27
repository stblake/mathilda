### Worked examples

```mathematica
In[1]:= $FrontEnd  (* no front end is attached, so the value is Null *)
```

```mathematica
In[1]:= $FrontEnd === Null  (* the test packages use to detect a bare kernel *)
```

```mathematica
In[1]:= Head[$FrontEnd]  (* the value Null is a symbol *)
```

```mathematica
In[1]:= Attributes[$FrontEnd]  (* a read-only system constant *)
```

### Notes

- `$FrontEnd` is `Null` in every Mathilda session, including the REPL and the NDJSON pipe protocol. Neither of these is a front-end object that front-end functions could address.
- It is `Protected`, so it cannot be reassigned. Use `$Notebooks` for a plain Boolean test.
