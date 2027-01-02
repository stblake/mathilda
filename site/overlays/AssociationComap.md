### Worked examples

```mathematica
In[1]:= AssociationComap[{f, g}, x]
```

```mathematica
In[1]:= AssociationComap[{Total, Max, Min}, {3, 1, 2}]  (* several summaries of one dataset, labelled by function *)
```

```mathematica
In[3]:= AssociationComap[{Mean, Median, Variance}, {2, 3, 5, 7, 11}]
In[4]:= AssociationComap[{Sin, Cos, Tan}, Pi/3]  (* A small table of values, labelled by function *)
In[5]:= AssociationComap[{f, g}][x]  (* The operator form *)
In[6]:= Map[AssociationComap[{Min, Max}], {{4, 8, 6}, {1, 9}}]  (* One record for each dataset *)
In[7]:= AssociationComap[{f, g, f}, x]  (* A repeated function appears once *)
In[8]:= AssociationComap[{PrimeQ, OddQ, # > 10 &}, 13]  (* Pure functions are labelled by themselves *)
In[9]:= AssociationMap[f, {x, y}]  (* The other way round: one function, several arguments *)
In[10]:= AssociationComap[{}, x]
```

### Notes

`AssociationComap[{f1, f2, ...}, x]` is the reverse of `AssociationMap`: it
applies each function to the *same* value `x` and labels the results by the
functions, giving `<|f1 -> f1[x], f2 -> f2[x], ...|>`. It is a compact way to
compute several named summaries of one object — for instance `Total`, `Max`, and
`Min` of a list — in a single keyed record. The first argument must be a list of
functions.
