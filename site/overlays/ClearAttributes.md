### Worked examples

```mathematica
In[1]:= SetAttributes[g, {Orderless, Flat}]; g[3, g[1, 2]]  (* A head with two attributes *)
In[2]:= ClearAttributes[g, Orderless]; Attributes[g]  (* Remove one of them *)
In[3]:= g[3, g[1, 2]]  (* Still flattened, no longer sorted *)
In[4]:= ClearAttributes[g, {Flat, Listable}]; Attributes[g]  (* A list; removing an attribute that is not set does nothing *)
In[5]:= SetAttributes[{p, q}, HoldAll]; ClearAttributes[{p, q}, HoldAll]; {p[1 + 1], q[2 + 2]}  (* Several symbols *)
In[6]:= SetAttributes[h, HoldFirst]; ClearAttributes[h, HoldAll]; Attributes[h]  (* HoldAll is one attribute, so HoldFirst alone stays *)
In[7]:= k[x_] := x^2; Protect[k]; ClearAttributes[k, Protected]; k[x_] := x^3; k[2]  (* The same as Unprotect *)
In[8]:= SetAttributes["r", Listable]; ClearAttributes["r", Listable]; r[{1, 2}]  (* The symbol can be given by its name *)
```

### Notes

`ClearAttributes[s, attr]` removes attributes from `s` and returns `Null`. Values are not
affected; `ClearAll[s]` removes values and attributes together. Removing an attribute does not
undo its past effect: expressions that were already sorted or flattened stay as they are. The
attributes of a `Locked` symbol cannot be removed, and that includes `Locked` itself.
