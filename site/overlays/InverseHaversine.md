### Worked examples

```mathematica
In[1]:= InverseHaversine[1/4]  (* The angle whose haversine is 1/4 *)
In[2]:= InverseHaversine[{0, 1/2, 3/4, 1}]
In[3]:= InverseHaversine[0.2]
In[4]:= Haversine[InverseHaversine[0.2]]  (* Back to the start *)
In[5]:= N[InverseHaversine[1/3], 30]
In[6]:= InverseHaversine[2.]  (* Outside 0 to 1 the value is complex *)
In[7]:= D[InverseHaversine[x], x]
In[8]:= InverseHaversine[x]  (* Symbolic arguments stay *)
In[9]:= chord = 1.; InverseHaversine[(chord/2)^2]  (* Central angle of a chord of length 1 in the unit circle *)
In[10]:= N[Pi/3]
```

### Notes

`InverseHaversine[z]` is `2 ArcSin[Sqrt[z]]`. For `0 <= z <= 1` it is the angle in `[0, Pi]` whose haversine is `z`; the result is in radians.

- For other real `z` the value is complex and takes the branch of `ArcSin`.
- `InverseHaversine[Haversine[x]]` is not simplified, because it equals `x` only on `[0, Pi]`.
- Near `z = 1` the inverse is ill conditioned: a small change of `z` moves the angle by the square root of that change.
- See also: `Haversine`, `ArcSin`.
