### Worked examples

```mathematica
In[1]:= RatCanonCancel[(x^2 - 1)/(x - 1) + (y^2 - 4)/(y - 2)]  (* each term is cancelled separately *)
```

```mathematica
In[1]:= RatCanonCancel[1/x + 1/y]  (* a sum of fractions is not combined *)
```

```mathematica
In[1]:= RatCanonCancel[(y - 1)/(y^(1/3) - 1)]  (* a radical generator with relation g^3 = y *)
```

```mathematica
In[1]:= RatCanonCancel[(x^2 - 2)/(x - Sqrt[2])]  (* a constant radical cancelled by a number-field GCD *)
```

```mathematica
In[1]:= RatCanonCancel[(E^(2 x) - 1)/(E^x - 1)]  (* an exponential tower *)
```

```mathematica
In[1]:= Cancel[(x^2 - 1)/(x - 1) + (y^2 - 4)/(y - 2)]  (* the user-level Cancel gives the same answer *)
```

```mathematica
In[1]:= RatCanonCancel[1.5/x]  (* inexact input declines *)
```

### Notes

- This is an internal test entry point of the rat_canon engine in Cancel mode, the path `Cancel` tries first on exact input. Use `Cancel` in normal work.
- Each top-level term of a sum is reduced separately, and a sum of fractions is not combined.
- Radical generators (`y^(1/3)`, `Sqrt[2]`) carry their minimal relations, so pre-formed cancellations such as `(y - 1)/(y^(1/3) - 1)` close. A constant radical left in the denominator is cancelled by a number-field GCD.
- It declines and stays unevaluated on inexact input and on forms outside the tower. If any term declines, the whole call does.
- Attributes: `Protected`.
