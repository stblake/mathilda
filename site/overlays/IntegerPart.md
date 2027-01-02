---
status: Stable
---
### Worked examples

```mathematica
In[1]:= IntegerPart[2.7]
Out[1]= 2
```

```mathematica
In[1]:= IntegerPart[-2.7]
Out[1]= -2
```

```mathematica
In[1]:= IntegerPart[7/2]
Out[1]= 3
```

```mathematica
In[1]:= IntegerPart[{2.7, -2.7, 7/2, -7/2}]
Out[1]= {2, -2, 3, -3}
```

```mathematica
In[5]:= IntegerPart[Pi^10]  (* exact numeric expressions are evaluated as accurately as needed *)
In[6]:= IntegerPart[10^30 Sqrt[2]]  (* the first 31 digits of Sqrt[2] as an integer *)
In[7]:= IntegerPart[3.7 - 2.2 I]  (* the real and imaginary parts separately *)
In[8]:= {Floor[-2.7], IntegerPart[-2.7], Round[-2.7], Ceiling[-2.7]}  (* the four ways to round a negative number *)
In[9]:= IntegerPart[x]  (* symbolic: nothing is known about x *)
```

### Notes

`IntegerPart[x]` truncates **toward zero**, so `IntegerPart[-2.7] = -2` — unlike
`Floor`, which rounds toward `-Infinity` and would give `-3`. Exact inputs return
exact integers, and `IntegerPart` is `Listable`, threading over a vector of mixed
reals and rationals. Together with `FractionalPart` it splits any number as
`IntegerPart[x] + FractionalPart[x] == x`.
