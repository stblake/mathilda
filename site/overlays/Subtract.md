### Worked examples

```mathematica
In[1]:= 7 - 3
Out[1]= 4

In[2]:= Subtract[7, 3]
Out[2]= 4

In[3]:= a - b - c
Out[3]= a - b - c
```

```mathematica
In[4]:= Subtract[10, 3/4]  (* exact arithmetic *)
In[5]:= Subtract[{5, 6}, {1, 2}]  (* lists of equal length subtract element by element *)
In[6]:= {5, 6} - 1  (* a number is subtracted from every element *)
In[7]:= FullForm[p - q]  (* stored as a sum with a term multiplied by -1 *)
In[8]:= Fold[Subtract, 10, {1, 2, 3}]  (* repeated subtraction, ((10 - 1) - 2) - 3 *)
In[9]:= Subtract[Infinity, Infinity]  (* no value can be assigned *)
```

### Notes

`x - y` is rewritten to `Plus[x, Times[-1, y]]`, so subtraction inherits Plus's flattening and canonical ordering rather than existing as a distinct head in the result.
