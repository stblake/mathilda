### Worked examples

```mathematica
In[1]:= 10/4
Out[1]= 5/2

In[2]:= Divide[10, 4]
Out[2]= 5/2

In[3]:= a/b
Out[3]= a/b
```

```mathematica
In[4]:= Divide[{2, 4, 6}, {1, 2, 3}]  (* lists of equal length divide element by element *)
In[5]:= Divide[6, 4.]  (* a machine number on either side gives a machine number *)
In[6]:= Divide[2 + 3 I, 1 - I]  (* complex numbers stay exact *)
In[7]:= FullForm[p/q]  (* a symbolic quotient is stored as a product with a power -1 *)
In[8]:= Divide[1, 0]  (* with the message Power::infy *)
In[9]:= Fold[Divide, 120, {2, 3, 4}]  (* repeated division, ((120/2)/3)/4 *)
```

### Notes

`x / y` is rewritten by the evaluator to `Times[x, Power[y, -1]]`, so it inherits Times's flattening and ordering; integer quotients auto-reduce to an exact `Rational`.
