### Worked examples

```mathematica
In[1]:= InverseGudermannian[1.]
In[2]:= ArcSinh[Tan[1.]]  (* The same value for an angle below Pi/2 *)
In[3]:= NIntegrate[Sec[t], {t, 0, 1}]  (* The defining integral *)
In[4]:= InverseGudermannian[0]
In[5]:= InverseGudermannian[Pi/2]  (* The pole at a right angle *)
In[6]:= N[InverseGudermannian[Pi/4], 30]
In[7]:= N[Log[1 + Sqrt[2]], 30]  (* The closed form of the same number *)
In[8]:= D[InverseGudermannian[x], x]
In[9]:= InverseGudermannian[{0., 30., 60., 80.} Degree]  (* Spacing of the parallels on a Mercator map *)
In[10]:= Gudermannian[InverseGudermannian[0.7]]
```

### Notes

`InverseGudermannian[z]` is `2 ArcTanh[Tan[z/2]]`. For real `|z| < Pi/2` it equals `ArcSinh[Tan[z]]` and the integral of `Sec` from 0 to `z`. The argument is an angle in radians. In map making it is the ordinate of latitude `z` in the Mercator projection.

- Outside `-Pi/2 < z < Pi/2` the value is complex and takes the branch of `ArcTanh`.
- Exact angles other than 0 and `Pi/2` stay symbolic. Use `N` for the value.
- See also: `Gudermannian`, `Sec`.
