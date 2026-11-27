### Worked examples

```mathematica
In[1]:= $Notebooks  (* Mathilda runs without a notebook front end *)
```

```mathematica
In[1]:= If[$Notebooks, "notebook", "text"]  (* the usual branch on output style *)
```

```mathematica
In[1]:= {$Notebooks, $FrontEnd}  (* no notebook and no front-end object *)
```

```mathematica
In[1]:= Attributes[$Notebooks]  (* a read-only system constant *)
```

### Notes

- `$Notebooks` is always `False` in Mathilda. That includes sessions driven through the NDJSON pipe protocol.
- It is `Protected` and cannot be reassigned.
