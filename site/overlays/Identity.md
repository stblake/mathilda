### Worked examples

```mathematica
In[1]:= Identity[x]  (* Returns its argument *)
In[2]:= Identity[1 + 1]  (* The argument is evaluated as usual *)
In[3]:= Map[Identity, {1, 2, 3}]  (* The list is unchanged *)
In[4]:= GroupBy[{1, 2, 1, 3, 2, 1}, Identity]  (* Group equal elements *)
In[5]:= Composition[f, Identity]  (* The neutral element of composition *)
In[6]:= Composition @@ {}  (* The composition of no functions *)
In[7]:= InverseFunction[Identity]  (* It is its own inverse *)
In[8]:= scale[v_, f_: Identity] := f /@ v; {scale[{1, 4}], scale[{1, 4}, Sqrt]}  (* A default for an optional function argument *)
In[9]:= Fold[#2[#1] &, 16, {Sqrt, Identity, Log2}]  (* A step in a list of functions that does nothing *)
```

### Notes

`Identity[expr]` gives the value of `expr`. Use it where a function is required but nothing should be
done. It is equivalent to the pure function `# &` for one argument. It does not hold its argument, and with
any number of arguments other than one it stays unevaluated.
