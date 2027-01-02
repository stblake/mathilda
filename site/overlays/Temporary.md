### Worked examples

```mathematica
In[1]:= Module[{t}, Attributes[t]]  (* The local variables of a Module have this attribute *)
In[2]:= Module[{t = 5}, t^2]; Names["t$*"]  (* After the Module the symbol is gone *)
In[3]:= counter = Module[{k = 0}, (++k) &]; {counter[], counter[], Length[Names["k$*"]]}  (* A variable that is still used by a function stays *)
In[4]:= Attributes[Evaluate[Unique[]]]  (* Symbols made by Unique have it as well *)
In[5]:= SetAttributes[s, Temporary]; Attributes[s]  (* It can be set like other attributes *)
In[6]:= ClearAttributes[s, Temporary]; Attributes[s]
```

### Notes

- `Temporary` is an attribute. A symbol that has it is removed when nothing refers to it any more.
- `Module` and `Unique` give it to the symbols they create. That keeps the symbol table small in long computations.
- A local variable that is part of a result, or of a definition that still exists, stays in use and keeps its value.
- To keep such a symbol in any case, remove the attribute with `ClearAttributes`.
