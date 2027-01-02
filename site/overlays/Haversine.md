### Worked examples

```mathematica
In[1]:= Haversine[Pi/3]  (* Exact at the angles where the sine closes *)
In[2]:= Haversine[{0, Pi/2, Pi}]  (* Threads over lists *)
In[3]:= Haversine[0.5]  (* A machine number *)
In[4]:= N[Haversine[1], 30]  (* Thirty digits *)
In[5]:= {Haversine[1.0*^-9], (1 - Cos[1.0*^-9])/2}  (* No cancellation near 0, unlike the cosine form *)
In[6]:= Haversine[1. + 2. I]  (* Complex arguments *)
In[7]:= D[Haversine[x], x]
In[8]:= Series[Haversine[x], {x, 0, 6}]
In[9]:= {lat1, lon1, lat2, lon2} = {51.5, -0.13, 48.86, 2.35} Degree;
In[10]:= h = Haversine[lat2 - lat1] + Cos[lat1] Cos[lat2] Haversine[lon2 - lon1];
In[11]:= 6371 InverseHaversine[h]  (* Great-circle distance from London to Paris in km, by the haversine formula *)
```

### Notes

`Haversine[z]` is `Sin[z/2]^2`, which equals `(1 - Cos[z])/2`. The argument is in radians.

- A symbolic argument, and an exact one whose sine has no closed form, stays unevaluated.
- On the real line the value lies between 0 and 1 and has period 2 Pi.
- `Integrate` does not know this head. Write `Sin[x/2]^2` to integrate it.
- See also: `InverseHaversine`, `Sin`.
