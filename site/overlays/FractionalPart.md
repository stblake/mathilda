---
status: Stable
---
### Worked examples

```mathematica
In[1]:= FractionalPart[2.7]
Out[1]= 0.7
```

```mathematica
In[1]:= FractionalPart[-2.7]
Out[1]= -0.7
```

```mathematica
In[1]:= FractionalPart[7/2]
Out[1]= 1/2
```

```mathematica
In[1]:= IntegerPart[-2.7] + FractionalPart[-2.7]
Out[1]= -2.7
```

```mathematica
In[5]:= FractionalPart[Pi]  (* an exact constant gives an exact answer *)
In[6]:= N[FractionalPart[10^20 Sqrt[2]], 10]  (* digits of Sqrt[2] from the 21st decimal on, with no loss of accuracy *)
In[7]:= FractionalPart[{1.5, -1/4, 3}]  (* threads over lists; an integer gives 0 *)
In[8]:= FractionalPart[3.5 - 2.25 I]  (* a complex number is treated part by part *)
In[9]:= {FractionalPart[-27/10], Mod[-27/10, 1]}  (* Mod[x, 1] is never negative, unlike FractionalPart *)
```

### Notes

`FractionalPart[x]` is `x - IntegerPart[x]`, so it carries the **sign of `x`**:
`FractionalPart[-2.7] = -0.7`, not `0.3`. It preserves the input's precision and
keeps exact inputs exact (`FractionalPart[7/2] = 1/2`). `FractionalPart` is
`Listable`, and reconstructs the number with `IntegerPart`.
