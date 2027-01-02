### Worked examples

```mathematica
In[1]:= Prepend[{2, 3, 4}, 1]
In[2]:= Prepend[f[b, c], a]  (* works on any head, not just List *)
In[3]:= Prepend[<|a -> 1, b -> 2|>, c -> 3]  (* a rule goes to the front of the association *)
```

```mathematica
In[4]:= Prepend[{}, x]
In[5]:= Prepend[{{3, 4}, {5, 6}}, {1, 2}]  (* A new first row *)
In[6]:= Prepend[a + b, c]  (* The result is evaluated, so a sum is put in order *)
In[7]:= Prepend[<|a -> 1, b -> 2|>, b -> 5]  (* An existing key moves to the front with its new value *)
In[8]:= Prepend[0][{1, 2}]  (* The operator form *)
In[9]:= list = {2, 3}; Prepend[list, 1]; list  (* The variable does not change; PrependTo would change it *)
In[10]:= Prepend[Accumulate[{1, 2, 3, 4}], 0]  (* Partial sums that start at 0 *)
In[11]:= Fold[Prepend, {}, {a, b, c}]  (* Builds the list in reverse *)
```

### Notes

`Prepend` adds the element at the front while keeping the original head, so it is not
restricted to lists. For an association the argument must be a rule (or rules); it is
placed first, and if its key already exists the old entry is dropped from its former
position. `Append` is the tail-side counterpart.
