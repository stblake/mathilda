### Worked examples

```mathematica
In[1]:= Integrate[Exp[-x^2], {x, -Infinity, Infinity}]  (* As a limit of integration *)
In[2]:= Sum[1/k^2, {k, 1, Infinity}]  (* As a limit of summation *)
In[3]:= Limit[(1 + 1/n)^n, n -> Infinity]
In[4]:= {1/Infinity, Infinity + 10^100, -3 Infinity}
In[5]:= Infinity - Infinity  (* Undefined combinations give Indeterminate *)
In[6]:= {Exp[-Infinity], ArcTan[Infinity], Log[Infinity]}  (* Limiting values of functions *)
In[7]:= FullForm[Infinity]
In[8]:= Flatten[{1, {2, {3, {4}}}}, Infinity]  (* To any depth, as a level specification *)
In[9]:= {Infinity > 10^1000, Max[3, Infinity]}
```

### Notes

`Infinity` is the positive infinite quantity. It is used as a limit in `Integrate`, `Sum`, `Product` and `Limit`, and as "no limit" in level specifications.

- It is stored as `DirectedInfinity[1]`. `-Infinity` is `DirectedInfinity[-1]`, and `ComplexInfinity` is an infinity without a direction.
- Arithmetic with it follows limits. `Infinity - Infinity` and `0 Infinity` are `Indeterminate` and give a message.
- It is not a number: `NumberQ[Infinity]` is `False`. The precision of an exact number is `Infinity`.
- See also: `ComplexInfinity`, `DirectedInfinity`, `Indeterminate`.
